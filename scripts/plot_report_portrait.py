"""Portrait print layouts from saved numerical fields; no analysis is refitted."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cf
from easm_plots import _sym_levels,_map_axis
from task1_compare import pattern_corr
from task4_historical_comparison import load_differences

ROOT=Path(__file__).resolve().parents[1]; RES=ROOT/'results'
OUT=ROOT/'figures/report_portrait';OUT.mkdir(exist_ok=True)
MEMBERS=[f'r{i}' for i in range(1,6)];SCENARIOS=['ssp245','ssp585']
INPUTS={};OUTPUTS={}
plt.rcParams.update({'font.size':8,'axes.titlesize':9,'savefig.facecolor':'white'})
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(path):
    INPUTS[path.relative_to(ROOT).as_posix()]=sha(path)
    if path.suffix=='.csv':return pd.read_csv(path)
    with xr.open_dataset(path) as d:return d.load()
def save(fig,name):
    for ext in ['png','pdf']:
        p=OUT/f'{name}.{ext}';fig.savefig(p,dpi=220,bbox_inches='tight')
        OUTPUTS[p.relative_to(ROOT).as_posix()]=sha(p)
    plt.close(fig)
def maps(fields,titles,name,title,rain=False,shape=(5,2),levels=None):
    proj=ccrs.PlateCarree() if rain else ccrs.PlateCarree(central_longitude=180)
    fig,axs=plt.subplots(*shape,figsize=(7.5,10.0 if rain else 7.5),subplot_kw={'projection':proj},layout='constrained')
    levels=levels if levels is not None else _sym_levels(*[f[0] for f in fields])
    for i,(ax,(v,lat,lon),label) in enumerate(zip(axs.flat,fields,titles)):
        im=ax.contourf(lon,lat,v,levels=levels,cmap='BrBG' if rain else 'RdBu_r',transform=ccrs.PlateCarree(),extend='both')
        if rain:_map_axis(ax)
        else:
            ax.coastlines(lw=.5);ax.add_feature(cf.LAND,facecolor='.85')
        ax.tick_params(labelsize=7)
        ax.set_title(f'({chr(97+i)}) {label}',fontsize=8)
    fig.colorbar(im,ax=list(axs.flat),orientation='horizontal',fraction=.035,pad=.025,aspect=35,
                 label='mm/day' if rain else 'SST regression pattern (°C per normalized PC1)')
    fig.suptitle(title,fontsize=11)
    save(fig,name)
def main():
    hist=[read(RES/f'task1_pdo_{tag}.nc') for tag in ['ersst']+[f'access_{m}' for m in MEMBERS]]
    labels=[]
    for i,d in enumerate(hist):
        label='ERSSTv4 (obs)' if i==0 else f'ACCESS-CM2 {MEMBERS[i-1]}'
        label+=f'\nEOF1 {float(d.variance_fraction[0])*100:.1f}%'
        if i:label+=f', r(obs)={pattern_corr(d.eof1,hist[0].eof1):.2f}'
        labels.append(label)
    lim=max(float(abs(d.eof1).max()) for d in hist)
    maps([(d.eof1.values,d.lat.values,d.lon.values) for d in hist],labels,'task1_pdo_members',
         'Historical PDO SST patterns | 1900–2014',shape=(3,2),levels=np.linspace(-lim,lim,21))
    cases=[(s,m) for m in MEMBERS for s in SCENARIOS]
    future={c:read(RES/f'task4_{c[0]}_{c[1]}.nc') for c in cases}
    historical={m:read(RES/f'task2_{m}.nc') for m in MEMBERS}
    for variable,name,title,rain in [
        ('pdo_eof','Task4_T4-1_Future_PDO_EOF1_by_member','Future PDO SST patterns',False),
        ('rain_diff','Task4_T4-6_Composite_Difference_by_member','Future JJA rainfall composite (positive − negative)',True),
        ('change','Task4_T4-7-8_Composite_Difference_SSP_minus_Historical','Change in JJA rainfall composite: future − historical',True)]:
        fields=[];labels=[]
        for s,m in cases:
            d=future[s,m]
            v=d.rain_diff-historical[m].rain_diff if variable=='change' else d[variable]
            fields.append((v.values,d.rlat.values if rain else d.lat.values,d.rlon.values if rain else d.lon.values))
            label=f'{s.upper()} {m}'
            if not rain:label+=f' | EOF1 {d.attrs["pdo_eof1_varfrac"]*100:.1f}%'
            labels.append(label)
        maps(fields,labels,name,title+'\nACCESS-CM2 | 2015–2100'+(' minus 1900–2014' if variable=='change' else ''),rain)
    fig,axs=plt.subplots(5,2,figsize=(7.5,10),sharex=True,sharey=True,layout='constrained')
    for i,(ax,c) in enumerate(zip(axs.flat,cases)):
        d=future[c];t=pd.DatetimeIndex(d.time.values);v=d.pdo_pc.values
        ax.fill_between(t,v,0,where=v>0,color='#e15759',lw=0)
        ax.fill_between(t,v,0,where=v<=0,color='#4e79a7',lw=0)
        ax.plot(t,d.pdo_pc_smooth,color='k',lw=.9);ax.axhline(0,color='k',lw=.4)
        ax.set_ylim(-4,4);ax.grid(alpha=.25)
        ax.set_title(f'({chr(97+i)}) {c[0].upper()} {c[1]} | pos={d.attrs["n_pos"]}, neg={d.attrs["n_neg"]}',fontsize=8)
    for ax in axs[:,0]:ax.set_ylabel('PC1')
    for ax in axs[-1]:ax.set_xlabel('Year')
    fig.suptitle('Future PDO PC1 and 9-year running mean\nACCESS-CM2 | 2015–2100',fontsize=11)
    save(fig,'Task4_T4-2_Future_PC1_by_member')
    d=read(RES/'task7_wpsh_eof/access_summary.csv');x=np.arange(len(d));colors=['#3477a1']*3+['#bc653b']*3
    fig,axs=plt.subplots(2,1,figsize=(7,7.5),layout='constrained')
    axs[0].bar(x,d.sd_change_percent,color=colors)
    axs[0].scatter(x,d.nearest_sd_change_percent,marker='x',color='k',label='Nearest-extension sensitivity')
    axs[0].set(ylabel='Standard deviation change (%)',title='(a) 2015–2100 relative to 1900–2014');axs[0].legend(fontsize=8)
    axs[1].bar(x-.18,d.strong_event_rate_historical_percent,width=.36,label='1900–2014 (115 years)')
    axs[1].bar(x+.18,d.strong_event_rate_future_percent,width=.36,label='2015–2100 (86 years)',color='#bc653b')
    axs[1].set(ylabel='Strong-event frequency (%)',title='(b) PC1 > 1.5 historical-period SD');axs[1].legend(fontsize=8);axs[1].margins(y=.25)
    for ax in axs:
        ax.set_xticks(x,[f'{r.scenario.upper()}\n{r.member}' for r in d.itertuples()]);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
    fig.suptitle('ACCESS-CM2 WPSH: historical and future comparison',fontsize=11)
    save(fig,'access_period_comparison')
    d=read(RES/'pdo_wpsh_mechanism/task7_uncertainty.csv')
    fig,axs=plt.subplots(2,1,figsize=(7,7.5),layout='constrained')
    for ax,(mid,lo,hi,zero,title,xlab) in zip(axs,[('sd_ratio','sd_ratio_lo','sd_ratio_hi',1,'(a) WPSH variability','Future / historical standard deviation'),('event_rate_change_pp','event_rate_lo_pp','event_rate_hi_pp',0,'(b) Strong-event frequency','Future − historical event rate (percentage points)')]):
        for i,r in enumerate(d.itertuples()):
            color='#27689e' if 'ssp245' in r.case else '#b2453e'
            ax.plot([getattr(r,lo),getattr(r,hi)],[i,i],color=color);ax.plot(getattr(r,mid),i,'o',color=color)
        ax.axvline(zero,color='.5',lw=.8)
        ax.set(yticks=range(6),yticklabels=[s.replace('access_','').upper() for s in d.case],ylim=(5.5,-.5),title=title,xlabel=xlab)
    fig.suptitle('Future WPSH changes | 95% block-bootstrap intervals',fontsize=11)
    save(fig,'M6_Task7_change_uncertainty')
    from plot_pdo_wpsh_mechanism import forest
    d=read(RES/'pdo_wpsh_mechanism/associations.csv')
    fig,axs=plt.subplots(3,1,figsize=(7.5,11.5),layout='constrained')
    for j,(ax,region,title) in enumerate(zip(axs,['yangtze','south_china','north_china'],['Yangtze: 27–33°N, 110–122°E','South China: 20–27°N, 105–120°E','North China: 33–40°N, 110–120°E'])):
        forest(ax,d,f'wpsh_rain_{region}',f'({chr(97+j)}) {title}',True);ax.tick_params(labelsize=7);ax.title.set_fontsize(9)
    fig.suptitle('WPSH–rainfall relationships | adjusted for PDO and ENSO',fontsize=11)
    save(fig,'M3_WPSH_regional_rainfall')
    assert all(sha(ROOT/p)==v for p,v in INPUTS.items())
    (RES/'report_portrait_validation.json').write_text(json.dumps({'numerical_inputs_unchanged':True,'inputs':INPUTS,'outputs':OUTPUTS},indent=2)+'\n')
    print(f'Created {len(OUTPUTS)//2} portrait layouts; {len(INPUTS)} numerical inputs unchanged.')
if __name__=='__main__':main()
