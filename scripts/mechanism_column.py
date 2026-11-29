"""Terrain-aware surface-to-300 hPa monthly-mean moisture transport.

q and wind are monthly means; submonthly q'v' is absent. The upper boundary
is 300 hPa. Only above-ground pressure-level values are used. The shallow
surface remainder is filled by the lowest above-ground level value.
This is a mean-flow moisture-convergence diagnostic, NOT budget closure.
"""
import json
import numpy as np
import pandas as pd
import xarray as xr
from statsmodels.stats.multitest import multipletests
from mechanism_maps import regression_map
from pdo_wpsh_mechanism import OUT,WORK,CONTROLS,relation
from easm_rain import land_mask,gpcc_grid
from mechanism_prepare import DATA

LEVELS=np.array([300,400,500,600,700,850,925,1000])
G=9.80665
RADIUS=6371200.


def integrate(flux,pressure,ps):
    """Pressure integration, inputs (level,time,lat,lon), Pa and Pa."""
    total=np.zeros_like(ps,dtype=float)
    for i in range(len(pressure)-1):
        dp=np.clip(ps-pressure[i],0,pressure[i+1]-pressure[i])
        both=ps>=pressure[i+1]
        mean=np.where(both,(flux[i]+flux[i+1])*.5,flux[i])
        total+=dp*mean
    total+=np.maximum(ps-pressure[-1],0)*flux[-1]
    return total/G


def convergence(qu,qv,lat,lon):
    phi=np.deg2rad(lat);lam=np.deg2rad(lon);cosphi=np.cos(phi)[None,:,None]
    dx=np.gradient(qu,lam,axis=2,edge_order=2)
    dy=np.gradient(qv*cosphi,phi,axis=1,edge_order=2)
    return -(dx+dy)/(RADIUS*cosphi)*86400


def main():
    arrays={}
    folder=WORK/'data/column'
    for var in ['uwnd','vwnd','shum']:
        aa=[]
        for lev in LEVELS:
            with xr.open_dataset(folder/f'ncep_{var}_{lev}_1948_2014.nc') as d:
                assert float(d.level.item())==lev
                a=d[var].squeeze(drop=True).sortby('lat').load()
                if var=='shum':
                    assert a.attrs['units']=='grams/kg';a=a/1000
                aa.append(a)
        arrays[var]=xr.concat(aa,dim=xr.IndexVariable('pressure',LEVELS*100))
    with xr.open_dataset(folder/'ncep_pres_surface_1948_2014.nc') as d:
        ps=d.pres.squeeze(drop=True).sortby('lat').load()
        if ps.attrs['units'] in ['millibars','hPa','mb']:
            ps=ps*100
        elif ps.attrs['units'] not in ['Pascals','Pa','pascal']:
            raise ValueError('Unrecognized surface pressure units')
    u,v,q=xr.align(arrays['uwnd'],arrays['vwnd'],arrays['shum'],join='exact')
    ps=ps.interp(lat=u.lat,lon=u.lon)
    assert np.array_equal(ps.time,u.time) and np.isfinite(ps).all()
    qu=integrate((u*q).values,LEVELS*100,ps.values)
    qv=integrate((v*q).values,LEVELS*100,ps.values)
    mfc=convergence(qu,qv,u.lat.values,u.lon.values)
    ds=xr.Dataset({k:(('time','lat','lon'),a) for k,a in [('qu',qu),('qv',qv),('mfc',mfc)]},
                  coords=dict(time=u.time,lat=u.lat,lon=u.lon))
    ds=ds.sel(time=ds.time.dt.month.isin([6,7,8])).groupby('time.year').mean('time')
    ds.attrs.update(pressure_integral='Surface to 300 hPa; trapezoidal layers; lowest above-ground value fills partial surface layer',
        transport='Products of monthly mean specific humidity and winds; excludes submonthly eddies',
        convergence='-divergence on sphere, centered finite differences; mm/day; no evaporation or storage closure')
    ds.to_netcdf(WORK/'cache/ncep_column_jja.nc')
    mask=land_mask(gpcc_grid(DATA/'precip.mon.total.v2018.nc'),DATA/'precip.mon.total.v2018.nc')
    mask=mask.astype(float).interp(lat=ds.lat,lon=ds.lon,method='nearest')>.5
    region=ds.mfc.where(mask).sel(lat=slice(27,33),lon=slice(110,122))
    mfcindex=region.weighted(np.cos(np.deg2rad(region.lat))).mean(('lat','lon')).to_series()
    rows=[]
    for tag in ['obs_era5','obs_ncep','obs_ncep_long']:
        d=pd.read_csv(OUT/f'{tag}_annual.csv',index_col='year');d['mfc_yangtze']=mfcindex
        for name,x,y,c in [('wpsh_to_mfc','wpsh','mfc_yangtze',['pdo_jja']+CONTROLS),
                            ('mfc_to_rain','mfc_yangtze','rain_yangtze',['pdo_jja']+CONTROLS),
                            ('mfc_to_rain_given_wpsh','mfc_yangtze','rain_yangtze',['wpsh','pdo_jja']+CONTROLS),
                            ('pdo_to_mfc','pdo_jja','mfc_yangtze',CONTROLS)]:
            row=relation(d,x,y,c);row.update(case=tag,test=name);rows.append(row)
        # Keep mfc index separate from the predeclared primary input set.
        d[['mfc_yangtze']].to_csv(OUT/f'{tag}_column_index.csv',float_format='%.10g')
        products=[]
        for name,x,c in [('pdo','pdo_jja',CONTROLS),('wpsh','wpsh',['pdo_jja']+CONTROLS)]:
            r=xr.Dataset()
            for var in ds:
                sub=ds[var].sel(lat=slice(5,45),lon=slice(95,155))
                maps=regression_map(sub,d,x,c)
                for statistic in maps:r[var+'_'+statistic]=maps[statistic]
            products.append(r.expand_dims(predictor=[name]))
        r=xr.concat(products,dim='predictor');r.attrs.update(ds.attrs)
        r.to_netcdf(OUT/f'{tag}_column_maps.nc')
    tab=pd.DataFrame(rows);tab['q_bh']=multipletests(tab.p_hac,method='fdr_bh')[1]
    tab.to_csv(OUT/'column_links.csv',index=False,float_format='%.8g')
    (OUT/'column_configuration.json').write_text(json.dumps(dict(ds.attrs),indent=2)+'\n')
    print('Saved terrain-aware column transport and convergence diagnostics',flush=True)


if __name__=='__main__':main()
