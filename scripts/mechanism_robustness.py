"""Blocked held-out association skill and leave-one-year-out influence."""
import numpy as np
import pandas as pd
from scipy import signal
from pdo_wpsh_mechanism import OUT,CONTROLS,zdata,fit


def blocked_score(frame,cols,fold=5,gap=2):
    d=frame[['wpsh']+cols].dropna();n=len(d)
    time=(d.index.values-d.index.values.mean())/d.index.values.std()
    X=np.column_stack([np.ones(n),time,d[cols].values]);y=d.wpsh.values
    pred=np.full(n,np.nan);clim=np.full(n,np.nan)
    for start in range(0,n,fold):
        stop=min(start+fold,n);test=np.arange(start,stop)
        train=np.ones(n,dtype=bool);train[max(0,start-gap):min(n,stop+gap)]=False
        coef=np.linalg.lstsq(X[train],y[train],rcond=None)[0]
        pred[test]=X[test]@coef;clim[test]=y[train].mean()
    return 1-np.sum((y-pred)**2)/np.sum((y-clim)**2)


if __name__=='__main__':
    rows=[]
    for path in sorted(OUT.glob('*_annual.csv')):
        tag=path.name.replace('_annual.csv','');d=pd.read_csv(path,index_col='year')
        baseline=blocked_score(d,CONTROLS);full=blocked_score(d,CONTROLS+['pdo_jja'])
        correlations=[]
        for year in d.index:
            a=d.drop(index=year)[['pdo_jja','wpsh']+CONTROLS].dropna()
            # Correct detrending with actual years after omitting one year.
            trend=np.column_stack([np.ones(len(a)),a.index.values])
            v=a.values-trend@np.linalg.lstsq(trend,a.values,rcond=None)[0]
            z=pd.DataFrame(v/v.std(axis=0,ddof=1),columns=a.columns)
            C=np.column_stack([np.ones(len(z)),z[CONTROLS]])
            xy=z[['pdo_jja','wpsh']].values;rr=xy-C@np.linalg.lstsq(C,xy,rcond=None)[0]
            correlations.append(np.corrcoef(rr.T)[0,1])
        rows.append(dict(case=tag,cv_r2_enso=baseline,cv_r2_enso_pdo=full,cv_delta_r2=full-baseline,
            leave_one_out_r_min=min(correlations),leave_one_out_r_max=max(correlations)))
    pd.DataFrame(rows).to_csv(OUT/'blocked_validation.csv',index=False,float_format='%.8g')
