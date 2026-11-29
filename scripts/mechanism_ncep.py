"""Fetch manageable chunks and calculate the long NCEP WPSH index."""
from pathlib import Path
import sys
import json
import numpy as np
import xarray as xr
from fetch_wpsh_winds import fetch_ncep
from wpsh_streamfunction import canonical_wind, regional_products, eof_analysis

ROOT=Path(__file__).resolve().parents[1]
WORK=Path('E:/Sandro Dachuang/pdo_wpsh_mechanism_20261129')
sys.path.insert(0,str(WORK/'python_packages'))

if __name__=='__main__':
    chunks=[(1948,1969),(1970,1991),(1992,2014)]
    for first,last in chunks:
        out=WORK/'data'/f'ncep_{first}_{last}'
        fetch_ncep(out,first,last)
    winds=[]
    for var in ['uwnd','vwnd']:
        arrays=[]
        for first,last in chunks:
            path=WORK/'data'/f'ncep_{first}_{last}'/f'ncep_{var}_850_{first}_{last}.nc'
            with xr.open_dataset(path) as d:
                arrays.append(canonical_wind(d,var).load())
        winds.append(xr.concat(arrays,dim='time'))
    products=regional_products(*winds,1948,2014,(1948,2014),1)
    eof=eof_analysis(products.sf_detrended_seasonal,(1948,2014))
    result=xr.merge([products,eof])
    out=ROOT/'results/pdo_wpsh_mechanism/ncep_1948_2014.nc'
    result.attrs['description']='Extended NCEP/NCAR 850 hPa WPSH; same Task7 solver and EOF convention; 1948-2014 linear seasonal detrend'
    result.to_netcdf(out,encoding={v:dict(zlib=True,complevel=4) for v in result.data_vars})
    # Retain actual winds and low-level q*v diagnostic separately from the rotational index.
    ds=xr.Dataset({name:a.sortby('lat').sel(lat=slice(0,50),lon=slice(90,160))
                   for name,a in zip(['u','v'],winds)})
    ds.to_netcdf(WORK/'cache/ncep_uv850_1948_2014.nc',encoding={v:dict(zlib=True,complevel=4) for v in ds})
    print('Saved extended NCEP index',float(eof.variance_fraction.sel(mode=1)),flush=True)
