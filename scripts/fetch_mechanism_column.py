"""Download NCEP pressure-level regional fields for moisture-budget diagnostics."""
from concurrent.futures import ThreadPoolExecutor
import json
import time
import requests
import xarray as xr
from fetch_mechanism_support import download,BASE


def job(item):
    var,lev=item
    suffix=f'pressure/{var}.mon.mean.nc' if lev else 'surface/pres.sfc.mon.mean.nc'
    url='https://psl.noaa.gov/thredds/ncss/grid/Datasets/ncep.reanalysis.derived/'+suffix
    params=dict(var=var,north=50,south=0,west=90,east=160,horizStride=1,timeStride=1,
                time_start='1948-01-01T00:00:00Z',time_end='2014-12-01T00:00:00Z',accept='netcdf4')
    if lev:params['vertCoord']=lev
    url=requests.Request('GET',url,params=params).prepare().url
    path=BASE/'data/column'/f'ncep_{var}_{lev or "surface"}_1948_2014.nc'
    for attempt in range(3):
        try:
            result=download(url,path);result.update(variable=var,pressure_hPa=lev)
            print('Downloaded',path.name,flush=True)
            return result
        except requests.RequestException:
            if attempt==2:raise
            time.sleep(2)


if __name__=='__main__':
    jobs=[(var,lev) for var in ['uwnd','vwnd','shum'] for lev in [1000,925,850,700,600,500,400,300]]+[('pres',None)]
    with ThreadPoolExecutor(max_workers=3) as pool:records=list(pool.map(job,jobs))
    # NetCDF/HDF reads only on main thread.
    for r in records:
        with xr.open_dataset(r['path']) as d:
            assert d.sizes['time']==804
            if r['pressure_hPa']:assert float(d.level.item())==r['pressure_hPa']
            r['units']=d[r['variable']].attrs['units']
    (BASE/'data/column/download_manifest.json').write_text(json.dumps(records,indent=2)+'\n')
