"""Land rain, 850-hPa streamfunction and monthly-mean moisture transport maps.

The humidity-times-wind product is NOT column integrated transport and does
NOT include submonthly eddy covariance. Never label it moisture convergence.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import xarray as xr
from scipy import signal,stats
from statsmodels.stats.multitest import multipletests
from pdo_wpsh_mechanism import OUT,WORK,ROOT,zdata,CONTROLS


def regression_map(field,frame,x,controls):
    d=frame[[x]+controls].dropna()
    a=field.sel(year=d.index).transpose('year',...)
    z=zdata(d)
    X=np.column_stack([np.ones(len(z)),z[x],z[controls],np.linspace(-1,1,len(z))])
    flat=a.values.reshape(len(z),-1)
    mask=np.isfinite(flat).all(axis=0)
    Y=flat[:,mask].astype(float)
    P=np.linalg.pinv(X);beta=P@Y;err=Y-X@beta
    h=P[1,:,None]*err
    var=np.sum(h*h,axis=0)
    for lag in range(1,5):var+=2*(1-lag/5)*np.sum(h[lag:]*h[:-lag],axis=0)
    var*=len(z)/(len(z)-X.shape[1])
    t=beta[1]/np.sqrt(np.maximum(var,1e-25))
    p=2*stats.t.sf(abs(t),len(z)-X.shape[1])
    q=multipletests(p,method='fdr_bh')[1]
    result={}
    for name,v in [('beta',beta[1]),('p_hac',p),('q_bh',q)]:
        full=np.full(flat.shape[1],np.nan);full[mask]=v
        result[name]=xr.DataArray(full.reshape(a.shape[1:]),dims=a.dims[1:],coords={c:a[c] for c in a.dims[1:]})
    return xr.Dataset(result)


def main():
    summaries=[]
    # Rainfall maps in the same observational windows, and historical members.
    for tag in ['obs_era5','obs_ncep','obs_ncep_long','access_historical_r1','access_historical_r2','access_historical_r5']:
        frame=pd.read_csv(OUT/f'{tag}_annual.csv',index_col='year')
        with xr.open_dataset(WORK/'cache'/f'{tag}_rain.nc') as d:rain=d.rain.load()
        out=[]
        for name,x,controls in [('pdo','pdo_jja',CONTROLS),('wpsh','wpsh',['pdo_jja']+CONTROLS),
                                 ('pdo_given_wpsh','pdo_jja',['wpsh']+CONTROLS)]:
            m=regression_map(rain,frame,x,controls).expand_dims(predictor=[name]);out.append(m)
            summaries.append(dict(case=tag,predictor=name,valid_land_cells=int(np.isfinite(m.beta).sum()),
                fdr05_cells=int((m.q_bh<.05).sum()),raw_p05_cells=int((m.p_hac<.05).sum())))
        maps=xr.concat(out,dim='predictor');maps.attrs.update(units='mm/day per predictor SD',
            inference='HAC4 including linear time trend; BH separately across finite land cells of each map')
        maps.to_netcdf(OUT/f'{tag}_rain_maps.nc')
    # Independent physical diagnostic from observed actual winds and humidity.
    with xr.open_dataset(WORK/'cache/ncep_uv850_1948_2014.nc') as d:uv=d.load()
    with xr.open_dataset(WORK/'data/ncep_shum_850_1948_2014.nc') as d:
        q=d.shum.squeeze(drop=True).sortby('lat').load()
        units=q.attrs['units']
        if units in ['kg/kg','kg kg-1']:
            q=q*1000
        elif units not in ['grams/kg','g/kg','g kg-1']:
            raise ValueError(f'Unrecognized humidity units: {units}')
    u,v,q=xr.align(uv.u,uv.v,q,join='exact')
    fields=xr.Dataset({'u850':u,'v850':v,'q850':q,'qu850':q*u,'qv850':q*v})
    fields=fields.sel(time=fields.time.dt.month.isin([6,7,8])).groupby('time.year').mean('time')
    fields.attrs['moisture_definition']='JJA mean of monthly mean q times monthly mean wind, g/kg m/s at 850 hPa; excludes transient eddies; not column-integrated flux or a moisture budget'
    fields.to_netcdf(WORK/'cache/ncep_physical_jja.nc')
    with xr.open_dataset(OUT/'ncep_1948_2014.nc') as d:sf=d.sf_jja.load()/1e6
    for tag in ['obs_ncep_long','obs_ncep','obs_era5']:
        frame=pd.read_csv(OUT/f'{tag}_annual.csv',index_col='year')
        out=[]
        for name,x,controls in [('pdo','pdo_jja',CONTROLS),('wpsh','wpsh',['pdo_jja']+CONTROLS)]:
            result=xr.Dataset()
            for v in fields:
                maps=regression_map(fields[v],frame,x,controls)
                for stat in maps:result[f'{v}_{stat}']=maps[stat]
            sfmaps=regression_map(sf,frame,x,controls)
            # Preserve wider SF map on distinct dimensions.
            for stat in sfmaps:result[f'sf_{stat}']=sfmaps[stat].rename(lat='sf_lat',lon='sf_lon')
            out.append(result.expand_dims(predictor=[name]))
        result=xr.concat(out,dim='predictor')
        result.attrs.update(fields.attrs)
        result.to_netcdf(OUT/f'{tag}_circulation_maps.nc')
    # Area-average northward moisture transport on the southwest WPSH flank.
    # Fixed physical box, not selected to maximize a coefficient.
    box=fields.sel(lat=slice(15,25),lon=slice(110,125))
    moisture=box.qv850.weighted(np.cos(np.deg2rad(box.lat))).mean(('lat','lon')).to_series()
    from pdo_wpsh_mechanism import relation
    physical=[]
    for tag in ['obs_era5','obs_ncep','obs_ncep_long']:
        d=pd.read_csv(OUT/f'{tag}_annual.csv',index_col='year');d['qv850_flank']=moisture
        for name,x,y,c in [('wpsh_to_qv','wpsh','qv850_flank',['pdo_jja']+CONTROLS),
                            ('qv_to_yangtze','qv850_flank','rain_yangtze',['pdo_jja']+CONTROLS),
                            ('pdo_to_qv','pdo_jja','qv850_flank',CONTROLS)]:
            r=relation(d,x,y,c);r.update(case=tag,test=name);physical.append(r)
    physical=pd.DataFrame(physical)
    physical['q_bh']=multipletests(physical.p_hac,method='fdr_bh')[1]
    physical.to_csv(OUT/'physical_links.csv',index=False,float_format='%.8g')
    (OUT/'map_summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    print('Saved land rainfall and physical circulation diagnostics',flush=True)


if __name__=='__main__':main()
