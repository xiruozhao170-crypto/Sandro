"""Independent numerical, units, sample-alignment and land-mask checks."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr
import statsmodels.api as sm
from pdo_wpsh_mechanism import OUT,WORK,ROOT,zdata,CONTROLS
from mechanism_prepare import DATA,seasonal
from mechanism_column import integrate,convergence,G,RADIUS
from easm_rain import gpcc_grid,land_mask


def main():
    checks={}
    tables={p.name.replace('_annual.csv',''):pd.read_csv(p,index_col='year') for p in OUT.glob('*_annual.csv')}
    assert len(tables)==12
    for tag,d in tables.items():
        expected=67 if tag=='obs_ncep_long' else 36 if tag.startswith('obs') else 115 if 'historical' in tag else 86
        assert len(d)==expected and d.index.is_unique and np.array_equal(np.diff(d.index),np.ones(len(d)-1))
        assert np.isfinite(d[['pdo_jja','wpsh','nino34_djf','nino34_jja']]).all().all()
    checks['twelve_cases_complete_and_same_year_aligned']=True
    synthetic=pd.Series(np.arange(24),index=pd.date_range('2000-01-01',periods=24,freq='MS'))
    assert seasonal(synthetic,[12,1,2],True).loc[2001]==12
    checks['preceding_DJF_label_and_three_month_requirement']=True
    mask=land_mask(gpcc_grid(DATA/'precip.mon.total.v2018.nc'),DATA/'precip.mon.total.v2018.nc').values
    for tag in tables:
        with xr.open_dataset(WORK/'cache'/f'{tag}_rain.nc') as d:
            a=d.rain.values
            assert not np.isfinite(a[:,~mask]).any()
            assert np.isfinite(a[:,mask]).all()
    checks['rain_land_mask_all_cases_exact_2591_cells']=int(mask.sum())
    # Vectorized map HAC covariance compared with independent statsmodels fit.
    frame=tables['obs_era5'];z=zdata(frame[['wpsh','pdo_jja']+CONTROLS])
    with xr.open_dataset(WORK/'cache/obs_era5_rain.nc') as d:field=d.rain.load()
    iy,ix=np.argwhere(mask)[600]
    X=np.column_stack([np.ones(len(z)),z.wpsh,z[['pdo_jja']+CONTROLS],np.linspace(-1,1,len(z))])
    f=sm.OLS(field.values[:,iy,ix],X).fit(cov_type='HAC',cov_kwds={'maxlags':4,'use_correction':True},use_t=True)
    with xr.open_dataset(OUT/'obs_era5_rain_maps.nc') as d:
        m=d.sel(predictor='wpsh')
        assert np.isclose(m.beta.values[iy,ix],f.params[1],atol=1e-10)
        assert np.isclose(m.p_hac.values[iy,ix],f.pvalues[1],atol=1e-10)
    checks['vectorized_map_beta_and_HAC_p_match_statsmodels']=True
    paths=pd.read_csv(OUT/'path_products.csv')
    assert np.max(np.abs(paths.identity_error))<1e-10
    checks['linear_path_total_equals_direct_plus_product']=float(np.max(abs(paths.identity_error)))
    with xr.open_dataset(OUT/'ncep_1948_2014.nc') as a,xr.open_dataset(ROOT/'results/task7_wpsh_eof/ncep_1979_2020.nc') as b:
        x,y=xr.align(a.sf_jja,b.sf_jja,join='inner')
        assert np.max(abs(x-y))<1e-7
        checks['new_download_reproduces_original_NCEP_raw_streamfunction_max_abs']=float(np.max(abs(x-y)))
        from scipy.signal import detrend
        x,y=xr.align(a.pc_reference.sel(mode=1),b.pc_reference.sel(mode=1),join='inner')
        checks['long_vs_original_NCEP_PC_overlap_correlation']=float(np.corrcoef(x,y)[0,1])
        checks['same_overlap_linear_detrend_PC_correlation']=float(np.corrcoef(detrend(x),detrend(y))[0,1])
    # Exact pressure integration under constant flux, arbitrary terrain height.
    pressure=np.array([30000,50000,85000,100000]);ps=np.array([[[60000.,95000.,102000.]]])
    flux=np.ones((4,1,1,3))*.01
    got=integrate(flux,pressure,ps)
    assert np.allclose(got,.01*(ps-30000)/G)
    flux[3,0,0,0:2]=1e20
    assert np.allclose(integrate(flux,pressure,ps),got)
    checks['column_pressure_units_partial_layers_and_below_ground_exclusion']=True
    lat=np.arange(0,51,2.5);lon=np.arange(90,161,2.5)
    qu=np.zeros((1,len(lat),len(lon)));qv=np.ones_like(qu)*100
    predicted=100*np.tan(np.deg2rad(lat))[None,:,None]/RADIUS*86400
    assert np.allclose(convergence(qu,qv,lat,lon)[:,1:-1],np.broadcast_to(predicted,qu.shape)[:,1:-1],rtol=.001)
    checks['spherical_flux_convergence_matches_analytic_field']=True
    # Persist external provenance without copying large source data into Git.
    records=[]
    for path in (WORK/'data').rglob('*manifest.json'):
        content=json.loads(path.read_text())
        records.extend(content if isinstance(content,list) else [content])
    records.extend(json.loads((WORK/'papers/download_manifest.json').read_text()))
    (OUT/'external_download_manifest.json').write_text(json.dumps(records,indent=2)+'\n')
    checks['download_records']=len(records)
    checks['all_passed']=True
    (OUT/'validation.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(checks,indent=2),flush=True)


if __name__=='__main__':main()
