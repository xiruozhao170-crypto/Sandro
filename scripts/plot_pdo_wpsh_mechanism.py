"""Publication/export figures for the PDO-WPSH mechanism audit."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from pdo_wpsh_mechanism import ROOT,OUT

FIG=ROOT/'figures/pdo_wpsh_mechanism'
ORDER=['obs_era5','obs_ncep','obs_ncep_long']+[f'access_{exp}_r{m}' for exp in ['historical','ssp245','ssp585'] for m in [1,2,5]]
LABELS={'obs_era5':'ERA5 / observations 1979-2014','obs_ncep':'NCEP / observations 1979-2014',
        'obs_ncep_long':'NCEP / observations 1948-2014'}
for exp,period in [('historical','1900-2014'),('ssp245','2015-2100'),('ssp585','2015-2100')]:
    for m in [1,2,5]:LABELS[f'access_{exp}_r{m}']=f'ACCESS {exp.upper()} r{m} ({period})'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.titleweight':'bold','savefig.facecolor':'white'})
BLUE='#27689e';RED='#b2453e';GREEN='#287e69';GRAY='#76818c'


def save(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=240,bbox_inches='tight')
    fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight')
    plt.close(fig)


def forest(ax,table,test,title,labels=False):
    for i,tag in enumerate(ORDER):
        r=table[(table.case==tag)&(table.test==test)].iloc[0]
        color=BLUE if i<3 else GREEN if i<6 else RED
        ax.plot([r.r_lo,r.r_hi],[i,i],color=color,lw=1.6)
        sig=r.q_bh<.05
        ax.plot(r.r,i,'o',color=color,mfc=color if sig else 'white',ms=6,mew=1.5)
    ax.axvline(0,color=GRAY,lw=.8)
    for h in [2.5,5.5,8.5]:ax.axhline(h,color='0.88',lw=.7)
    ax.set(xlim=(-.85,.85),ylim=(len(ORDER)-.5,-.7),yticks=range(len(ORDER)),
           yticklabels=[LABELS[t] for t in ORDER] if labels else [],xlabel='Correlation / partial correlation',title=title)
    ax.grid(axis='x',color='0.92')


def correlation_figure(a):
    fig,axs=plt.subplots(1,2,figsize=(13,7),sharey=True)
    forest(axs[0],a,'pdo_wpsh_raw','(a) PDO versus WPSH',True)
    forest(axs[1],a,'pdo_wpsh_adjusted','(b) Adjusted for winter + summer ENSO')
    axs[0].set_yticks(range(len(ORDER)),[LABELS[t] for t in ORDER])
    fig.suptitle('Direct PDO-WPSH link: weak observational support and member dependence',fontsize=15,y=1.02)
    fig.text(.5,-.01,'JJA indices; linear trends removed. Bars: 95% paired block-bootstrap CI (5-year blocks).\nFilled circles: BH q < 0.05 from HAC tests within each panel. Reanalyses and scenarios are not independent models.',ha='center',fontsize=9)
    fig.tight_layout();save(fig,'M1_PDO_WPSH_direct_association')


def axis_map(ax,extent):
    ax.set_extent(extent,ccrs.PlateCarree());ax.coastlines(resolution='110m',lw=.6)
    ax.add_feature(cfeature.BORDERS,lw=.25)
    gl=ax.gridlines(draw_labels=True,linewidth=.3,color='gray',alpha=.5)
    gl.top_labels=False;gl.right_labels=False;gl.xlabel_style={'size':8};gl.ylabel_style={'size':8}


def maps_figure():
    # Same-period physical mechanism diagram, using ERA5 WPSH and observed rain.
    with xr.open_dataset(OUT/'obs_era5_rain_maps.nc') as d:r=d.load()
    with xr.open_dataset(OUT/'obs_era5_circulation_maps.nc') as d:c=d.load()
    fig,axs=plt.subplots(2,2,figsize=(13,10),subplot_kw={'projection':ccrs.PlateCarree()},layout='constrained')
    for j,pred in enumerate(['pdo','wpsh']):
        rr=r.sel(predictor=pred);cc=c.sel(predictor=pred)
        ax=axs[0,j];axis_map(ax,[95,165,5,45])
        cf=ax.contourf(cc.sf_lon,cc.sf_lat,cc.sf_beta,levels=np.linspace(-3,3,21),cmap='RdBu_r',extend='both')
        qq=ax.quiver(cc.lon.values[::2],cc.lat.values[::2],cc.qu850_beta.values[::2,::2],cc.qv850_beta.values[::2,::2],
                     scale=180,width=.004,color='#20252a')
        ax.quiverkey(qq,.82,-.08,10,'10 g kg$^{-1}$ m s$^{-1}$',labelpos='E',coordinates='axes',fontproperties={'size':8})
        ax.add_patch(Rectangle((110,15),15,10,fill=False,ec='#b06d22',lw=1.5))
        ax.set_title(f'({chr(97+j)}) {"PDO | ENSO" if pred=="pdo" else "WPSH | PDO, ENSO"}\n850-hPa streamfunction + moisture-transport anomaly',fontsize=10)
        fig.colorbar(cf,ax=ax,shrink=.7,label='10$^6$ m$^2$ s$^{-1}$ per index SD',pad=.03)
        ax=axs[1,j];axis_map(ax,[100,130,15,45]);ax.set_facecolor('#eef1f2')
        cf=ax.contourf(rr.lon,rr.lat,rr.beta,levels=np.linspace(-1.2,1.2,17),cmap='BrBG',extend='both')
        lo,la=np.meshgrid(rr.lon,rr.lat);sig=(rr.q_bh.values<.05)
        # Thin dots visually without changing the inference or saved masks.
        dot=sig & ((np.indices(sig.shape).sum(axis=0)%3)==0)
        ax.scatter(lo[dot],la[dot],s=2,color='black',transform=ccrs.PlateCarree())
        ax.add_patch(Rectangle((110,27),12,6,fill=False,ec='#b06d22',lw=1.5))
        ax.set_title(f'({chr(99+j)}) Land rainfall regression; {int(sig.sum())} / {int(np.isfinite(rr.beta).sum())} cells q < 0.05',fontsize=10)
        fig.colorbar(cf,ax=ax,shrink=.7,label='mm day$^{-1}$ per index SD',pad=.03)
    fig.suptitle('Observed circulation and land rainfall links, 1979-2014\nERA5 WPSH / ERSST PDO and ENSO / GPCC rain / NCEP winds and humidity',fontsize=13)
    fig.supxlabel('Arrows: JJA mean of monthly q × wind at 850 hPa; not vertically integrated transport or a closed moisture budget.\nShading and arrows are regression patterns; only rain stippling denotes field-wise FDR significance.',fontsize=9)
    save(fig,'M2_Observed_circulation_moisture_rainfall')


def rainfall_figure(a):
    fig,axs=plt.subplots(1,3,figsize=(16,7),sharey=True)
    for j,(region,title) in enumerate([('yangtze','Yangtze: 27-33N, 110-122E'),('south_china','South China: 20-27N, 105-120E'),('north_china','North China: 33-40N, 110-120E')]):
        forest(axs[j],a,f'wpsh_rain_{region}',title,j==0)
    axs[0].set_yticks(range(len(ORDER)),[LABELS[t] for t in ORDER])
    fig.suptitle('WPSH-rainfall link after controlling PDO and winter / summer ENSO',fontsize=15,y=1.01)
    fig.text(.5,-.01,'Land-only area means. Bars: 95% paired 5-year block-bootstrap CI. Filled circles: BH q < 0.05 across all 36 regional tests.',ha='center',fontsize=9)
    fig.tight_layout();save(fig,'M3_WPSH_regional_rainfall')


def paths_figure(a):
    p=pd.read_csv(OUT/'path_products.csv');p=p[p.block==5]
    fig,axs=plt.subplots(1,2,figsize=(14,7),gridspec_kw={'width_ratios':[1.1,1]})
    ax=axs[0];ax.set(xlim=(-.04,1.02),ylim=(0,1));ax.axis('off')
    positions={'PDO':(.12,.68),'WPSH':(.75,.68),'Yangtze rain':(.75,.2),'ENSO\nDJF + JJA':(.12,.2)}
    for name,(x,y) in positions.items():
        ax.add_patch(FancyBboxPatch((x-.11,y-.065),.23,.13,boxstyle='round,pad=.02',fc='#edf3f6',ec='#597386'))
        ax.text(x+.005,y,name,ha='center',va='center',fontsize=12)
    def arrow(p1,p2,color,ls='-'):
        ax.add_patch(FancyArrowPatch(p1,p2,arrowstyle='-|>',mutation_scale=15,lw=2,color=color,linestyle=ls))
    arrow((.26,.68),(.61,.68),GRAY,'--');arrow((.75,.59),(.75,.29),BLUE)
    arrow((.25,.25),(.67,.59),RED);arrow((.12,.29),(.12,.59),GRAY)
    rr=a[(a.case=='obs_era5')&(a.test=='pdo_wpsh_adjusted')].iloc[0]
    ry=a[(a.case=='obs_era5')&(a.test=='wpsh_rain_yangtze')].iloc[0]
    ax.text(.43,.77,f'a = {rr.beta:+.2f}\n95% CI [{rr.beta_lo:+.2f}, {rr.beta_hi:+.2f}]',ha='center',fontsize=10)
    ax.text(.73,.43,f'b = {ry.beta:+.2f}\nq = {ry.q_bh:.3f}',ha='right',fontsize=10,bbox=dict(fc='white',ec='none',alpha=.9))
    pp=p[(p.case=='obs_era5')&(p.region=='yangtze')].iloc[0]
    ax.text(.48,.02,f'ERA5 indirect association a × b = {pp.indirect:+.3f}\n95% CI [{pp.lo:+.3f}, {pp.hi:+.3f}]',ha='center',fontsize=11)
    ax.set_title('(a) Observational path audit, 1979-2014')
    ax=axs[1]
    for i,tag in enumerate(ORDER):
        rr=p[(p.case==tag)&(p.region=='yangtze')].iloc[0]
        ax.plot([rr.lo,rr.hi],[i,i],color=BLUE,lw=1.4);ax.plot(rr.indirect,i,'o',color=BLUE,ms=5)
    ax.axvline(0,color=GRAY,lw=.8)
    ax.set(yticks=range(len(ORDER)),yticklabels=[LABELS[t].replace(' / observations','').replace('ACCESS ','') for t in ORDER],
           ylim=(11.5,-.6),xlabel='Standardized indirect association a × b',title='(b) PDO → WPSH → Yangtze rainfall')
    ax.yaxis.tick_right();ax.tick_params(axis='y',labelsize=8)
    fig.suptitle('The missing link is tested explicitly; causal mediation is not established',fontsize=14,y=1.01)
    fig.text(.5,-.02,'All path models include winter and summer ENSO. Bars: pointwise 95% paired block-bootstrap CI.\nPath arrows express regression hypotheses; contemporaneous observational data do not identify causal effects.',ha='center',fontsize=9)
    fig.tight_layout();save(fig,'M4_Mechanism_path_audit')


def sensitivities():
    lag=pd.read_csv(OUT/'lag_sensitivity.csv');s=pd.read_csv(OUT/'sensitivity.csv')
    fig,axs=plt.subplots(1,2,figsize=(14,7),gridspec_kw={'width_ratios':[1.3,1]})
    vals=np.array([lag[lag.case==tag].sort_values('lead').r.values for tag in ORDER])
    ax=axs[0];im=ax.imshow(vals,vmin=-.7,vmax=.7,cmap='RdBu_r',aspect='auto')
    ax.set(xticks=range(7),xticklabels=range(-3,4),yticks=range(12),yticklabels=[LABELS[t] for t in ORDER],
           xlabel='PDO lead (years); positive = PDO earlier',title='(a) ENSO-adjusted annual lag correlations')
    for i,tag in enumerate(ORDER):
        for j,r in enumerate(lag[lag.case==tag].sort_values('lead').itertuples()):
            ax.text(j,i,f'{r.r:+.2f}'+('*' if r.p_holm<.05 else ''),ha='center',va='center',fontsize=8,color='black')
    fig.colorbar(im,ax=ax,shrink=.65,label='Partial correlation')
    ax=axs[1]
    for i,tag in enumerate(ORDER):
        r=s[(s.case==tag)&(s.test=='lowfreq_adjusted')].iloc[0]
        ax.plot([r.r_lo,r.r_hi],[i,i],color=GREEN,lw=1.5);ax.plot(r.r,i,'o',color=GREEN,ms=5)
    ax.axvline(0,color=GRAY,lw=.8)
    ax.set(xlim=(-1,1),ylim=(11.5,-.5),yticks=range(12),yticklabels=[],xlabel='Partial correlation',title='(b) Matched 9-year means (exploratory)')
    fig.suptitle('Timing and time-scale sensitivity',fontsize=15,y=1.01)
    fig.text(.5,-.02,'* Holm p < 0.05 across 7 lags within a case; recent-observation lead-2 signals have BH q = 0.134 across all 84 tests.\nRight: indices and ENSO smoothed identically; 15-year bootstrap blocks. Both panels are exploratory; centered smoothing gives no causal lead evidence.',ha='center',fontsize=9)
    fig.tight_layout();save(fig,'M5_Lag_and_decadal_sensitivity')


def future_figure():
    d=pd.read_csv(OUT/'task7_uncertainty.csv')
    fig,axs=plt.subplots(1,2,figsize=(12,5),sharey=True)
    for i,r in enumerate(d.itertuples()):
        color=BLUE if 'ssp245' in r.case else RED
        for ax,mid,lo,hi in [(axs[0],r.sd_ratio,r.sd_ratio_lo,r.sd_ratio_hi),
                             (axs[1],r.event_rate_change_pp,r.event_rate_lo_pp,r.event_rate_hi_pp)]:
            ax.plot([lo,hi],[i,i],color=color,lw=2);ax.plot(mid,i,'o',color=color,ms=6)
    axs[0].axvline(1,color=GRAY,lw=1);axs[1].axvline(0,color=GRAY,lw=1)
    axs[0].set(yticks=range(6),yticklabels=[t.replace('access_','').upper() for t in d.case],ylim=(5.5,-.6),
               xlabel='Future / historical standard deviation',title='(a) WPSH variability')
    axs[1].set(xlabel='Future − historical event rate (percentage points)',title='(b) Strong-event frequency (index > 1.5)')
    fig.suptitle('Task 7: positive point estimates do not imply six significant changes',fontsize=14)
    fig.text(.5,-.02,'Historical 1900-2014 versus future 2015-2100; original historical-normalized Task7 index.\nBars: pointwise 95% circular 5-year block-bootstrap CI, 3,999 resamples; no ensemble / multimodel inference.',ha='center',fontsize=9)
    fig.tight_layout();save(fig,'M6_Task7_change_uncertainty')


def column_figure():
    with xr.open_dataset(OUT/'obs_era5_column_maps.nc') as d:maps=d.load()
    links=pd.read_csv(OUT/'column_links.csv')
    fig=plt.figure(figsize=(13,10),layout='constrained');grid=fig.add_gridspec(2,2)
    for j,pred in enumerate(['pdo','wpsh']):
        ax=fig.add_subplot(grid[0,j],projection=ccrs.PlateCarree());axis_map(ax,[100,145,10,42])
        d=maps.sel(predictor=pred)
        cf=ax.contourf(d.lon,d.lat,d.mfc_beta,levels=np.linspace(-2,2,17),cmap='BrBG',extend='both')
        qu=ax.quiver(d.lon.values[::2],d.lat.values[::2],d.qu_beta.values[::2,::2],d.qv_beta.values[::2,::2],scale=1000,width=.004)
        ax.quiverkey(qu,.65,-.12,50,'50 kg m$^{-1}$ s$^{-1}$',labelpos='E',coordinates='axes',fontproperties={'size':8})
        ax.add_patch(Rectangle((110,27),12,6,fill=False,ec='#a65b13',lw=1.4))
        ax.set_title(f'({chr(97+j)}) {"PDO | ENSO" if pred=="pdo" else "WPSH | PDO, ENSO"}\nMean-flow moisture convergence + transport',fontsize=10)
        fig.colorbar(cf,ax=ax,shrink=.7,label='mm day$^{-1}$ per index SD')
    tests=[('wpsh_to_mfc','(c) WPSH versus Yangtze moisture convergence'),('mfc_to_rain_given_wpsh','(d) Moisture convergence versus Yangtze rain')]
    for j,(test,title) in enumerate(tests):
        ax=fig.add_subplot(grid[1,j])
        for i,tag in enumerate(ORDER[:3]):
            r=links[(links.case==tag)&(links.test==test)].iloc[0]
            ax.plot([r.r_lo,r.r_hi],[i,i],color=BLUE,lw=2)
            ax.plot(r.r,i,'o',ms=7,color=BLUE,mfc=BLUE if r.q_bh<.05 else 'white')
            qlabel=f'= {r.q_bh:.3f}' if r.q_bh>=.001 else '< 0.001'
            ax.text(.98,i+.22,f'r = {r.r:+.2f}, q {qlabel}',ha='right',fontsize=9)
        ax.axvline(0,color=GRAY,lw=.8)
        ax.set(xlim=(-.6,1),ylim=(2.6,-.7),yticks=range(3),yticklabels=['ERA5 1979-2014','NCEP 1979-2014','NCEP 1948-2014'],
               xlabel='Partial correlation (95% block-bootstrap CI)',title=title)
        ax.tick_params(axis='y',labelsize=9)
    fig.suptitle('Moisture-budget pathway: terrain-aware surface-to-300 hPa diagnostic',fontsize=14)
    fig.supxlabel('Maps: 1979-2014, ERA5 WPSH and NCEP monthly fields; positive shading = convergence, not observed rainfall.\nLower panels: ENSO and PDO controlled; panel (d) also controls WPSH. Filled points: HAC-based BH q < 0.05.\nMonthly q × wind omits submonthly eddies; no evaporation/storage closure. Surface partial layers use the lowest above-ground level.',fontsize=9)
    save(fig,'M7_Column_moisture_convergence')


def main():
    FIG.mkdir(parents=True,exist_ok=True)
    a=pd.read_csv(OUT/'associations.csv')
    correlation_figure(a);maps_figure();rainfall_figure(a);paths_figure(a);sensitivities();future_figure();column_figure()
    (OUT/'figure_manifest.json').write_text(json.dumps([str(p.relative_to(ROOT)).replace('\\','/') for p in sorted(FIG.glob('*'))],indent=2)+'\n')
    print('Saved seven figure pairs',flush=True)


if __name__=='__main__':main()
