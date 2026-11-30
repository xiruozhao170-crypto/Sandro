"""Reflow the existing proposal/results schematic for legible A4 printing.

No estimates are recalculated. Values are read from the same saved CSVs as the
large-format mechanism schematic. The original figure is retained unchanged.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'results/pdo_wpsh_mechanism'
OUT=ROOT/'figures/pdo_wpsh_mechanism'

def main():
    associations=pd.read_csv(DATA/'associations.csv')
    physical=pd.read_csv(DATA/'physical_links.csv')
    column=pd.read_csv(DATA/'column_links.csv')
    select=lambda f,c,t:f[(f.case==c)&(f.test==t)].iloc[0]
    direct=select(associations,'obs_era5','pdo_wpsh_adjusted')
    rain=select(associations,'obs_era5','wpsh_rain_yangtze')
    models=associations[associations.case.str.startswith('access_') & (associations.test=='wpsh_rain_yangtze')]
    transport=physical[physical.test=='wpsh_to_qv']
    conv=column[column.test=='mfc_to_rain_given_wpsh']
    to_conv=select(column,'obs_era5','wpsh_to_mfc')
    assert len(models)==9 and (models.r>0).all()
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'pdf.fonttype':42})
    fig=plt.figure(figsize=(6.30,6.70),facecolor='white')
    ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
    ink='#203448';teal='#147a72';muted='#647384';edge='#cbd6de';orange='#a86a22'
    def t(x,y,s,size=8.3,weight='normal',color=ink,ha='center'):
        return ax.text(x,y,s,fontsize=size,weight=weight,color=color,ha=ha,va='center',linespacing=1.2)
    def b(x,y,w,h,color='#f4f7fa',border=edge):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=0.012',fc=color,ec=border,lw=.8))
    def a(start,end,dashed=False,color=teal):
        ax.add_patch(FancyArrowPatch(start,end,arrowstyle='-|>',mutation_scale=10,lw=1.3,
                     color=color,linestyle='--' if dashed else '-',shrinkA=2,shrinkB=2))
    t(.5,.976,'PDO–EASM: proposal framework and project findings',10.3,'bold')
    t(.02,.938,'(a) Proposal hypotheses',9.2,'bold',ha='left')
    for x,pos in [(.02,True),(.515,False)]:
        b(x,.677,.465,.235)
        cx=x+.2325
        t(cx,.890,'Positive PDO' if pos else 'Negative PDO',9.3,'bold', '#c6534b' if pos else '#287dad')
        cool,warm='#3e8db8','#d56b61'
        ax.add_patch(Ellipse((cx,.844),.23,.052,fc=cool if pos else warm,ec='none'))
        for dx in [-.14,.14]:
            ax.add_patch(Ellipse((cx+dx,.844),.093,.046,fc=warm if pos else cool,ec='none'))
            t(cx+dx,.844,'Warm' if pos else 'Cool',8,color='white')
        t(cx,.844,'Cool' if pos else 'Warm',8.5,'bold','white')
        t(cx,.804,'North Pacific SST pattern',8)
        a((cx,.791),(cx,.770),True,muted)
        t(cx,.751,'Stronger WPSH / weaker EASM' if pos else 'Weaker WPSH / stronger EASM',8)
        a((cx,.735),(cx,.716),True,muted)
        t(cx,.695,'North DRY · Yangtze WET · South DRY' if pos else 'North WET · Yangtze DRY · South WET',8)
    t(.5,.653,'EASM strength above is a proposal hypothesis; no separate index was calculated.',8,color=muted)
    t(.02,.617,'(b) Conditional relationships in this project',9.2,'bold',ha='left')
    # Put evidence in the boxes: this remains legible at the report's actual size.
    b(.02,.470,.27,.105)
    b(.365,.470,.27,.105,'#eaf5f1',teal)
    b(.71,.470,.27,.105,'#eaf5f1',teal)
    t(.155,.551,'PDO background',9,'bold')
    t(.155,.515,f'ERA5 r = {direct.r:.3f}\nMember / period dependent',8)
    t(.5,.551,'WPSH',9.5,'bold',teal)
    t(.5,.515,'Interannual circulation\nvariability',8.3)
    t(.845,.551,'Yangtze rainfall',9,'bold',teal)
    t(.845,.515,f'ACCESS: 9/9 positive\nr = {models.r.min():.3f}–{models.r.max():.3f}',8.3)
    a((.29,.535),(.365,.535),True,muted)
    a((.635,.535),(.71,.535))
    t(.845,.450,f'ERA5 r = {rain.r:.3f}',8.3,color=teal)
    b(.02,.292,.42,.113,'#eaf5f1',teal)
    b(.56,.292,.42,.113,'#f4f7fa')
    t(.23,.378,'Western-flank northward',8.5,'bold')
    t(.23,.355,'850 hPa moisture transport',8.5)
    t(.23,.321,f'WPSH link: r = {transport.r.min():.3f}–{transport.r.max():.3f}',8.2,color=teal)
    t(.77,.378,'Yangtze column moisture',8.5,'bold')
    t(.77,.355,'convergence',8.5)
    t(.77,.321,f'Rainfall link: r = {conv.r.min():.3f}–{conv.r.max():.3f}',8.2,color=teal)
    a((.43,.470),(.23,.405))
    a((.57,.470),(.77,.405),True,orange)
    a((.96,.405),(.96,.470))
    t(.5,.268,f'WPSH–convergence: ERA5 r = {to_conv.r:.3f}; 95% interval includes zero.',8,color=orange)
    b(.02,.157,.96,.087,'#fdf7ed','#dfbb81')
    t(.5,.218,'Future WPSH standard deviation: +2.4% to +27.3%',9,'bold',orange)
    t(.5,.184,'Six point estimates increase; only SSP585 r5 has a 95% interval wholly above no change.',8)
    t(.5,.134,'Full PDO → WPSH → rainfall path: ERA5 indirect estimate −0.072; interval [−0.258, 0.123].',8,color=muted)
    t(.5,.112,'Solid links: more consistent associations. Dashed links: hypotheses or sensitive associations.',8,color=muted)
    t(.5,.091,'Arrow directions organise the interpretation; they do not establish causality.',8,color=muted)
    b(.02,.018,.96,.051)
    t(.5,.044,'MIROC6 finding  →  ACCESS comparison  →  WPSH–moisture–rainfall focus',8.8,'bold')
    fig.savefig(OUT/'PDO_EASM_summary_A4.pdf')
    fig.savefig(OUT/'PDO_EASM_summary_A4.png',dpi=180)
    plt.close(fig)
    print('Saved A4 print layout; numerical analysis unchanged.')

if __name__=='__main__':main()
