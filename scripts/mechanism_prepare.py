"""Prepare aligned existing PDO, WPSH, raw rainfall and tropical SST indices.

Large inputs/cache live on E:, compact annual analysis inputs are committed.
The tropical SST indices are computed from each simulation's own native grid.
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import xarray as xr
from easm_rain import gpcc_grid, land_mask

ROOT = Path(__file__).resolve().parents[1]
DATA = Path('E:/Sandro Dachuang')
WORK = DATA/'pdo_wpsh_mechanism_20261129'
OUT = ROOT/'results/pdo_wpsh_mechanism'
BOXES = {'nino34': (-5, 5, 190, 240), 'nino4': (-5, 5, 160, 210),
         'tio': (-20, 20, 40, 100)}
RAINBOX = {'yangtze': (27, 33, 110, 122), 'south_china': (20, 27, 105, 120),
           'north_china': (33, 40, 110, 120), 'east_china': (15, 45, 100, 130)}
SOURCES = []


def open_input(path):
    path = Path(path)
    if str(path) not in [s['file'] for s in SOURCES]:
        SOURCES.append(dict(file=str(path), bytes=path.stat().st_size,
                            mtime_ns=path.stat().st_mtime_ns))
    return xr.open_dataset(path)


def seasonal(series, months, winter=False):
    s = series[series.index.month.isin(months)]
    y = s.index.year + ((s.index.month == 12).astype(int) if winter else 0)
    result = s.groupby(y).mean()
    count = s.groupby(y).count()
    return result[count == 3].rename_axis('year')


def monthly_index(da):
    return pd.Series(da.values, index=pd.to_datetime([f'{int(y):04d}-{int(m):02d}-01'
                     for y, m in zip(da.time.dt.year.values, da.time.dt.month.values)]))


def sst_indices(path, var):
    cache = WORK/'cache'/f'{Path(path).stem}_tropical.csv'
    if cache.exists():
        # Register provenance even when cached.
        with open_input(path):
            pass
        return pd.read_csv(cache, index_col=0, parse_dates=True)
    with open_input(path) as d:
        out = {}
        for name, (s,n,w,e) in BOXES.items():
            a = d[var]
            if 'j' in a.dims:
                lat, lon = d.latitude, d.longitude % 360
                mask = (lat >= s) & (lat <= n) & (lon >= w) & (lon <= e)
                jj, ii = np.where(mask.values)
                select = dict(j=slice(jj.min(), jj.max()+1), i=slice(ii.min(),ii.max()+1))
                # Spherical Jacobian weights on curvilinear grid; tropical grid
                # is rectilinear but has variable meridional spacing.
                la, lo = np.deg2rad(lat.values), np.unwrap(np.deg2rad(lon.values), axis=1)
                laj,lai=np.gradient(la); loj,loi=np.gradient(lo)
                area=np.abs(laj*loi-lai*loj)*np.cos(la)
                weight=xr.DataArray(area,dims=lat.dims,coords=lat.coords).where(mask,0).isel(**select)
                a=a.isel(**select).load().weighted(weight.fillna(0)).mean(('j','i'))
            else:
                a=a.sortby('lat').sel(lat=slice(s,n),lon=slice(w,e)).load()
                a=a.weighted(np.cos(np.deg2rad(a.lat))).mean(('lat','lon'))
            out[name]=monthly_index(a)
    result=pd.DataFrame(out)
    result.to_csv(cache)
    return result


def rain(path,var,first,last,grid,mask):
    with open_input(path) as d:
        a=d[var].sel(time=slice(str(first),str(last))).sortby('lat')
        a=a.sel(lat=slice(12,48),lon=slice(97,133))
        a=a.sel(time=a.time.dt.month.isin([6,7,8])).load()
        if var=='pr':
            assert 's-1' in a.attrs.get('units','')
            a=a*86400
        else:
            a=a/a.time.dt.days_in_month
        a=a.groupby('time.year').mean('time')
        # GPCC is already on the target grid. Re-interpolating its exact nodes
        # would unnecessarily propagate NaNs from coastal ocean neighbours.
        a=(a.interp(lat=grid[0],lon=grid[1]) if var=='pr' else a.sel(lat=grid[0],lon=grid[1])).where(mask)
        return a.astype('float32')


def build_case(tag, pdo_path, wpsh_path, sst, r, first,last):
    with open_input(pdo_path) as d:
        pc=monthly_index(d.pdo_pc)
        smooth=monthly_index(d.pdo_pc_smooth)
    with open_input(wpsh_path) as d:
        w=d.pc_reference.sel(mode=1).to_series()
        regional=d.regional_sf_reference.to_series()
    frame=pd.DataFrame(index=pd.Index(np.arange(first,last+1),name='year'))
    frame['pdo_jja']=seasonal(pc,[6,7,8])
    frame['pdo_mam']=seasonal(pc,[3,4,5])
    frame['pdo_108month_jja']=seasonal(smooth,[6,7,8])
    frame['wpsh']=w
    frame['wpsh_core']=regional
    for name in BOXES:
        frame[name+'_jja']=seasonal(sst[name],[6,7,8])
        frame[name+'_djf']=seasonal(sst[name],[12,1,2],True)
    for name,(s,n,w,e) in RAINBOX.items():
        sub=r.sel(lat=slice(s,n),lon=slice(w,e))
        frame['rain_'+name]=sub.weighted(np.cos(np.deg2rad(sub.lat))).mean(('lat','lon')).to_series()
    frame.to_csv(OUT/f'{tag}_annual.csv',float_format='%.10g')
    xr.Dataset({'rain':r}).to_netcdf(WORK/'cache'/f'{tag}_rain.nc',encoding={'rain':dict(zlib=True,complevel=4)})
    print('Prepared',tag,len(frame),flush=True)


def main():
    (WORK/'cache').mkdir(parents=True,exist_ok=True); OUT.mkdir(parents=True,exist_ok=True)
    gpcc=DATA/'precip.mon.total.v2018.nc'
    grid=gpcc_grid(gpcc); mask=land_mask(grid,gpcc)
    obs=sst_indices(DATA/'sst.mnmean.v4.nc','sst')
    r=rain(gpcc,'precip',1948,2014,grid,mask)
    build_case('obs_era5','results/task2_obs.nc','results/task7_wpsh_eof/era5_1979_2020.nc',obs,r.sel(year=slice(1979,2014)),1979,2014)
    build_case('obs_ncep','results/task2_obs.nc','results/task7_wpsh_eof/ncep_1979_2020.nc',obs,r.sel(year=slice(1979,2014)),1979,2014)
    longfile=OUT/'ncep_1948_2014.nc'
    if longfile.exists():
        build_case('obs_ncep_long','results/task2_obs.nc',longfile,obs,r,1948,2014)
    for m in [1,2,5]:
        ssts={}
        for exp,first,last in [('historical',1900,2014),('ssp245',2015,2100),('ssp585',2015,2100)]:
            suffix=f'ACCESS-CM2_{exp}_r{m}i1p1f1_gn_'+('185001-201412' if exp=='historical' else '201501-210012')+'.nc'
            sst=sst_indices(DATA/'ACCESS-CM2_data'/('tos_Omon_'+suffix),'tos')
            ssts[exp]=sst
            if exp!='historical':
                sst=pd.concat([ssts['historical'],sst]).sort_index()
            r=rain(DATA/'ACCESS-CM2_data'/('pr_Amon_'+suffix),'pr',first,last,grid,mask)
            pdo=ROOT/'results'/(f'task2_r{m}.nc' if exp=='historical' else f'task4_{exp}_r{m}.nc')
            wpsh=ROOT/f'results/task7_wpsh_eof/access_{"ssp245" if exp=="historical" else exp}_r{m}.nc'
            build_case(f'access_{exp}_r{m}',pdo,wpsh,sst,r,first,last)
    manifest=dict(inputs=SOURCES,rain_regions=RAINBOX,sst_regions=BOXES,
        rain_units='mm/day; equal-weight mean of June July August rates; GPCC land cells only',
        sst_weights='cos(latitude) on ERSST; spherical local-coordinate Jacobian on ACCESS native curvilinear grid',
        pdo='Existing task2/task4 EOF1 PC, not recomputed or mode-searched',
        historical_wpsh='Existing Task7 SSP245 concatenated-fit historical section; SSP585-fit historical section sensitivity required',
        preparation='Raw regional SST seasonal means; standardized and linearly detrended within each statistical analysis window later')
    (OUT/'input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
