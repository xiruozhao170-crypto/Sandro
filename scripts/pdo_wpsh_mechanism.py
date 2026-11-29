"""Direct PDO-WPSH-rainfall associations with explicit ENSO adjustment.

Primary specification fixed before inspecting results:
JJA PDO -> JJA WPSH, control preceding DJF and concurrent JJA Nino3.4;
JJA WPSH -> three predefined land rainfall boxes, control PDO and both ENSO terms.
All annual inputs are linearly detrended and standardized within their own period.
HAC t tests, BH FDR within stated families; paired moving-block bootstrap CIs.
Path products are statistical indirect associations, not identified causal effects.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import signal, stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/pdo_wpsh_mechanism'
WORK=Path('E:/Sandro Dachuang/pdo_wpsh_mechanism_20261129')
SEED=20261129
B=3999
REGIONS=['yangtze','south_china','north_china']
CONTROLS=['nino34_djf','nino34_jja']


def zdata(frame):
    a=signal.detrend(frame.to_numpy(float),axis=0,type='linear')
    return pd.DataFrame(a/a.std(axis=0,ddof=1),index=frame.index,columns=frame.columns)


def block_indices(n, block, b=B, seed=SEED):
    """Circular paired moving-block bootstrap, preserving local dependence."""
    rng=np.random.default_rng(seed)
    starts=rng.integers(0,n,size=(b,int(np.ceil(n/block))))
    return ((starts[:,:,None]+np.arange(block))%n).reshape(b,-1)[:,:n]


def fit(x,y,c=None,maxlags=4):
    x,y=np.asarray(x),np.asarray(y)
    c=np.empty((len(x),0)) if c is None else np.asarray(c)
    trend=np.linspace(-1,1,len(x))
    design=np.column_stack([np.ones(len(x)),x,c,trend])
    result=sm.OLS(y,design).fit(cov_type='HAC',cov_kwds={'maxlags':maxlags,'use_correction':True},use_t=True)
    nuisance=np.column_stack([np.ones(len(x)),c,trend])
    rx=x-nuisance@np.linalg.lstsq(nuisance,x,rcond=None)[0]
    ry=y-nuisance@np.linalg.lstsq(nuisance,y,rcond=None)[0]
    return dict(r=float(np.corrcoef(rx,ry)[0,1]),beta=float(result.params[1]),
                p_hac=float(result.pvalues[1]),se_hac=float(result.bse[1]),
                r2=float(result.rsquared),n=len(x),hac_lags=maxlags,
                condition_number=float(np.linalg.cond(design)))


def boot_relation(x,y,c,indices):
    a=np.column_stack([x,y,c]); s=a[indices]
    nuisance=np.concatenate([np.ones((*indices.shape,1)),s[:,:,2:]],axis=2)
    inv=np.linalg.pinv(nuisance)
    residual=s[:,:,:2]-nuisance@(inv@s[:,:,:2])
    cross=np.sum(residual[:,:,0]*residual[:,:,1],axis=1)
    xx=np.sum(residual[:,:,0]**2,axis=1); yy=np.sum(residual[:,:,1]**2,axis=1)
    return cross/np.sqrt(xx*yy),cross/xx


def relation(frame,x,y,controls,block=5,maxlags=4,b=B):
    d=frame[[x,y]+controls].dropna()
    z=zdata(d); a=z[x].values; v=z[y].values; c=z[controls].values
    row=fit(a,v,c,maxlags)
    indices=block_indices(len(z),block,b)
    br,bb=boot_relation(a,v,c,indices)
    row.update(r_lo=float(np.quantile(br,.025)),r_hi=float(np.quantile(br,.975)),
               beta_lo=float(np.quantile(bb,.025)),beta_hi=float(np.quantile(bb,.975)),
               block=block,first=int(d.index.min()),last=int(d.index.max()),
               x=x,y=y,controls=','.join(controls))
    return row


def path_product(frame,region,block=5):
    cols=['pdo_jja','wpsh','rain_'+region]+CONTROLS
    z=zdata(frame[cols].dropna()); x,m,y=z.iloc[:,0].values,z.iloc[:,1].values,z.iloc[:,2].values
    c=z[CONTROLS].values
    a=fit(x,m,c)['beta']; b=fit(m,y,np.column_stack([x,c]))['beta']
    direct=fit(x,y,np.column_stack([m,c]))['beta']; total=fit(x,y,c)['beta']
    indices=block_indices(len(z),block)
    _,aa=boot_relation(x,m,c,indices)
    _,bb=boot_relation(m,y,np.column_stack([x,c]),indices)
    ab=aa*bb
    return dict(region=region,n=len(z),a=a,b=b,indirect=a*b,
                lo=float(np.quantile(ab,.025)),hi=float(np.quantile(ab,.975)),
                direct=direct,total=total,identity_error=total-direct-a*b,block=block)


def main():
    rows=[]; paths=[]; lagrows=[]; sensitivity=[]; periods=[]
    frames={p.name.replace('_annual.csv',''):pd.read_csv(p,index_col='year') for p in sorted(OUT.glob('*_annual.csv'))}
    for tag,d in frames.items():
        specs=[('pdo_wpsh_raw','pdo_jja','wpsh',[]),
               ('pdo_wpsh_adjusted','pdo_jja','wpsh',CONTROLS),
               ('spring_pdo_wpsh','pdo_mam','wpsh',['nino34_djf']),
               ('pdo_wpsh_nino4','pdo_jja','wpsh',['nino34_djf','nino4_jja']),
               ('pdo_wpsh_tio','pdo_jja','wpsh',CONTROLS+['tio_jja']),
               ('pdo_wpsh_core','pdo_jja','wpsh_core',CONTROLS),
               ('djf_enso_wpsh','nino34_djf','wpsh',['nino34_jja','pdo_jja']),
               ('jja_enso_wpsh','nino34_jja','wpsh',['nino34_djf','pdo_jja'])]
        specs += [(f'wpsh_rain_{r}','wpsh','rain_'+r,['pdo_jja']+CONTROLS) for r in REGIONS]
        specs += [(f'pdo_rain_{r}','pdo_jja','rain_'+r,CONTROLS) for r in REGIONS]
        for name,x,y,c in specs:
            row=relation(d,x,y,c)
            row.update(case=tag,test=name); rows.append(row)
        for region in REGIONS:
            for block in [5,10]:
                row=path_product(d,region,block); row['case']=tag; paths.append(row)
        # Same-scale low-frequency sensitivity; no causal lead interpretation.
        low=d[['pdo_jja','wpsh']+CONTROLS].rolling(9,center=True,min_periods=9).mean().dropna()
        for controls,name in [([], 'lowfreq_raw'),(CONTROLS,'lowfreq_adjusted')]:
            row=relation(low,'pdo_jja','wpsh',controls,block=15,maxlags=10)
            row.update(case=tag,test=name,exploratory=True); sensitivity.append(row)
        # Slow PDO background moderating the prior-winter ENSO relation.
        c=d[['pdo_108month_jja','wpsh']+CONTROLS].dropna()
        z=zdata(c); z['interaction']=z.pdo_108month_jja*z.nino34_djf
        # Do not detrend / rescale the interaction after multiplying.
        row=fit(z.interaction,z.wpsh,z[['pdo_108month_jja']+CONTROLS],maxlags=8)
        row.update(case=tag,test='pdo_x_djf_enso',n=len(z),exploratory=True)
        sensitivity.append(row)
        for lead in range(-3,4):
            # Positive lead means PDO in year t-lead, WPSH in year t.
            lag=d.copy();lag['pdo_lead']=d.pdo_jja.shift(lead)
            row=relation(lag,'pdo_lead','wpsh',CONTROLS,b=999)
            row.update(case=tag,lead=lead);lagrows.append(row)
        # Check dependence on block length and autocorrelation correction.
        for block in [3,10]:
            row=relation(d,'pdo_jja','wpsh',CONTROLS,block=block,maxlags=block)
            row.update(case=tag,test=f'primary_block{block}');sensitivity.append(row)
        if tag.startswith('access_historical'):
            m=tag.rsplit('_',1)[1]
            with __import__('xarray').open_dataset(ROOT/f'results/task7_wpsh_eof/access_ssp585_{m}.nc') as w:
                alternate=d.copy(); alternate['wpsh']=w.pc_reference.sel(mode=1).to_series().reindex(d.index)
            row=relation(alternate,'pdo_jja','wpsh',CONTROLS)
            row.update(case=tag,test='historical_wpsh_ssp585_fit');sensitivity.append(row)
        print('Analysed',tag,flush=True)
    table=pd.DataFrame(rows);table['q_bh']=np.nan
    # Primary family: all 12 direct PDO-WPSH conditional tests, including
    # dependent reanalysis robustness checks; no independence is claimed.
    for name in table.test.unique():
        ids=table.test==name
        table.loc[ids,'q_bh']=multipletests(table.loc[ids,'p_hac'],method='fdr_bh')[1]
    # Rainfall regional tests constitute one family across all three regions/cases.
    for prefix in ['wpsh_rain_','pdo_rain_']:
        ids=table.test.str.startswith(prefix)
        table.loc[ids,'q_bh']=multipletests(table.loc[ids,'p_hac'],method='fdr_bh')[1]
    table.to_csv(OUT/'associations.csv',index=False,float_format='%.8g')
    pd.DataFrame(paths).to_csv(OUT/'path_products.csv',index=False,float_format='%.8g')
    lagtable=pd.DataFrame(lagrows)
    for tag in frames:
        ids=lagtable.case==tag
        lagtable.loc[ids,'p_holm']=multipletests(lagtable.loc[ids,'p_hac'],method='holm')[1]
    lagtable['q_bh_all_lags_and_cases']=multipletests(lagtable.p_hac,method='fdr_bh')[1]
    lagtable.to_csv(OUT/'lag_sensitivity.csv',index=False,float_format='%.8g')
    stable=pd.DataFrame(sensitivity)
    select=stable.test=='pdo_x_djf_enso'
    stable.loc[select,'q_bh_interaction']=multipletests(stable.loc[select,'p_hac'],method='fdr_bh')[1]
    stable.to_csv(OUT/'sensitivity.csv',index=False,float_format='%.8g')
    # Quantify Task7 spread without silently treating 3 runs as 3 models.
    for exp in ['ssp245','ssp585']:
        for m in [1,2,5]:
            with __import__('xarray').open_dataset(ROOT/f'results/task7_wpsh_eof/access_{exp}_r{m}.nc') as w:
                s=w.pc_reference.sel(mode=1).to_series()
            h=s.loc[1900:2014].values;f=s.loc[2015:2100].values
            ih=block_indices(len(h),5,seed=SEED);jf=block_indices(len(f),5,seed=SEED+1)
            ratio=f[jf].std(axis=1,ddof=1)/h[ih].std(axis=1,ddof=1)
            rate=(f[jf]>1.5).mean(axis=1)-(h[ih]>1.5).mean(axis=1)
            periods.append(dict(case=f'access_{exp}_r{m}',sd_ratio=f.std(ddof=1)/h.std(ddof=1),
                sd_ratio_lo=np.quantile(ratio,.025),sd_ratio_hi=np.quantile(ratio,.975),
                event_rate_change_pp=100*((f>1.5).mean()-(h>1.5).mean()),
                event_rate_lo_pp=100*np.quantile(rate,.025),event_rate_hi_pp=100*np.quantile(rate,.975)))
    pd.DataFrame(periods).to_csv(OUT/'task7_uncertainty.csv',index=False,float_format='%.8g')
    config=dict(seed=SEED,bootstrap_replicates=B,primary_block_years=5,
                bootstrap='Paired circular moving blocks; percentile 95% CIs; series detrended/standardized before resampling',
                test='OLS Newey-West HAC, 4 lags, Student t; linear detrend and sample-SD scaling within each common complete analysis window',
                multiple_testing='BH across cases separately for each test; rainfall tests pooled across three fixed regions and all cases; lag tests Holm within each case plus BH across all 84 lag/case tests; BH across 12 interaction tests',
                primary='JJA PDO vs JJA WPSH adjusted for preceding DJF and concurrent JJA Nino3.4',
                low_frequency='9-year centered means of annual JJA variables, block15, HAC10; exploratory only, few independent decadal episodes',
                path='a*b from WPSH~PDO+ENSO and rain~WPSH+PDO+ENSO; statistical indirect association, not causal mediation',
                caveats=['Contemporaneous ENSO control can remove part of a physical pathway; conditional coefficient is not the total PDO effect.',
                         'Reanalyses share observations and model scenarios share historical realizations; not independent replications.',
                         'Existing scenario-specific PDO EOFs differ; coefficient differences are not automatically changes of a fixed physical mode.',
                         'Observational sample cannot identify an exogenous PDO forcing; no causal identification or moisture budget closure.'])
    (OUT/'analysis_configuration.json').write_text(json.dumps(config,indent=2)+'\n')


if __name__=='__main__':main()
