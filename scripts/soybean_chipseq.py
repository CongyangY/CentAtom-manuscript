"""Plot the measured ChIP tracks and independent full-window CentAtom calls."""
from functools import lru_cache
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from style_utils import ANALYSES_ROOT, configure_matplotlib, save_pub_figure, despine

LOCAL = ANALYSES_ROOT / 'soybean_pan20/chipseq'
DATA = Path(__file__).resolve().parents[1] / 'benchmarks/soybean_chipseq'
if not DATA.is_dir():
    DATA = LOCAL
PANELS = [('Chr08','ZH13','SoyC01'), ('Chr09','Wm82','ZH13'),
          ('Chr13','ZH13','Wm82'), ('Chr18','Wm82','ZH13')]
RED, BLUE, TEAL = '#AC2846', '#184D79', '#008578'
INK, MUTED, GREY = '#172F47', '#51677B', '#E3EAF0'

@lru_cache(maxsize=2)
def table(name):
    return pd.read_table(DATA/name)

def window(sample, chrom, kb):
    t = table('window_tracks.tsv.gz')
    return t[(t['sample']==sample) & (t.chrom==chrom) & (t.kb==kb)]

def span(t):
    return t.start0.iloc[0]/1e6,t.end0.iloc[-1]/1e6

def physical(ax, sample, chrom, limits, rep=False, label=True):
    a = table('window_atoms.tsv.gz')
    a = a[(a['sample']==sample) & (a.chrom==chrom)]
    layers = [(a.track.str.startswith('CentGm'),BLUE)]
    if rep:
        layers.append((a.track=='REP',TEAL))
    for j,(mask,color) in enumerate(layers):
        y = len(layers)-1-j
        ax.axhspan(y+.09,y+.91,color=GREY,lw=0)
        m = a.loc[mask]
        ax.broken_barh(list(zip(m.start0/1e6,(m.end0-m.start0)/1e6)),(y+.09,.82),
                       facecolors=color,edgecolors='none',antialiased=False)
    ax.set(xlim=limits,ylim=(0,len(layers)))
    if rep:
        ax.set_yticks([.5,1.5],['REP','CentGm-like'],fontsize=6.2)
    else:
        ax.set_yticks([])
    ax.tick_params(axis='y',length=0,pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    if label:
        ax.xaxis.set_major_locator(MaxNLocator(4,steps=[1,2,2.5,5,10]))
        ax.tick_params(axis='x',length=2,pad=2,labelsize=6.6)
    else:
        ax.set_xticks([])

def ceiling(maximum):
    unit=10**np.floor(np.log10(max(maximum,1)))
    return float(np.ceil(maximum/unit*5)*unit/5)

def draw_track(ax,t,column='fe_ratio',color=RED,top=None,compact=False):
    x=(t.start0.to_numpy()+t.end0.to_numpy())/2e6
    y=t[column].to_numpy()
    if top is None:
        top=ceiling(y.max())
    ax.set(xlim=span(t),ylim=(0,top*1.03))
    ax.fill_between(x,0,y,color=color,alpha=.30,lw=0)
    ax.plot(x,y,color=color,lw=.39 if compact else .48,solid_joinstyle='round')
    if column in ('fe_ratio','uniq_fe_ratio'):
        ax.axhline(1,lw=.45,ls=(0,(3,2)),color=MUTED,zorder=1)
    ax.set_xticks([])
    ticks=[0,top] if compact else [0,top/2,top]
    ax.set_yticks(ticks,[f'{v:g}' for v in ticks])
    ax.tick_params(axis='y',labelsize=6.4,length=2,width=.5,pad=2)
    ax.spines['left'].set_linewidth(.5)
    ax.spines['bottom'].set_visible(False)
    despine(ax)

def main_panel(fig,slot):
    g=slot.subgridspec(3,4,height_ratios=[.21,1,1],wspace=.34,hspace=.39)
    head=fig.add_subplot(g[0,:])
    head.axis('off')
    head.text(-.056,.48,'D',fontsize=10.5,weight='bold',color=INK,va='center')
    head.text(0,.48,'Experimental CENH3 ChIP-seq enrichment',fontsize=8.2,
              weight='bold',color=INK,va='center')
    head.legend(handles=[patches.Patch(color=RED,label='ChIP/Input (×, 10 kb)'),
                         patches.Patch(color=BLUE,label='CentGm-like SAT')],
                loc='center right',ncol=2,fontsize=6.8,handlelength=1.15,columnspacing=1.3,borderaxespad=0)
    for col,(ch,s1,s2) in enumerate(PANELS):
        pair=[window(s,ch,10) for s in (s1,s2)]
        top=ceiling(max(t.fe_ratio.max() for t in pair))
        for row,(s,t) in enumerate(zip((s1,s2),pair)):
            sub=g[row+1,col].subgridspec(2,1,height_ratios=[1,.15],hspace=.05)
            curve,bar=fig.add_subplot(sub[0]),fig.add_subplot(sub[1])
            draw_track(curve,t,top=top,compact=True)
            physical(bar,s,ch,span(t),label=bool(row))
            curve.set_title(s,loc='left',fontsize=7.0,color=INK,pad=3)
            if row==0:
                curve.set_title(ch,loc='right',fontsize=7.0,color=MUTED,pad=3)
            else:
                bar.set_xlabel('Position (Mb)',fontsize=6.6,labelpad=2)

def overview():
    configure_matplotlib()
    fig=plt.figure(figsize=(14.4,15.6))
    fig.text(.061,.975,'CENH3 occupancy and repeat architecture in soybean',fontsize=17,
             fontweight='bold',color=INK,va='top')
    fig.text(.061,.948,'A    Repositioning loci',fontsize=12,color=INK,fontweight='bold')
    fig.text(.965,.948,'5 kb bins   /   Position in Mb   /   Coordinates refer to each accession’s assembly',
             fontsize=9,ha='right',color=MUTED)
    grid=fig.add_gridspec(2,4,left=.066,right=.965,top=.909,bottom=.472,hspace=.31,wspace=.20)
    measures=[('chip_cpm','ChIP CPM',RED),('input_cpm','Input CPM',MUTED),
              ('fe_ratio','ChIP/Input',RED),('uniq_fe_ratio','MAPQ ≥10',TEAL)]
    for col,(ch,s1,s2) in enumerate(PANELS):
        for row,s in enumerate((s1,s2)):
            t=window(s,ch,5)
            g=grid[row,col].subgridspec(5,1,height_ratios=[1,1,1.35,1.35,.24],hspace=.20)
            for k,(field,name,color) in enumerate(measures):
                ax=fig.add_subplot(g[k])
                if k==0:
                    ax.set_title(f'{ch}   /   {s}',loc='left',fontsize=10.5,pad=8,color=INK)
                draw_track(ax,t,column=field,color=color,compact=True)
                if col==0:
                    ax.set_ylabel(name,fontsize=7.3,color=INK,labelpad=4)
                    ax.yaxis.set_label_coords(-.17,.5)
                ax.tick_params(axis='y',labelsize=7)
            ax=fig.add_subplot(g[4])
            physical(ax,s,ch,span(t))
            ax.tick_params(axis='x',labelsize=7.5)
    fig.text(.061,.434,'Blue strips mark CentGm-like SAT. Red and green ratios use all primary and MAPQ ≥10 read ends, respectively. Dashed lines mark 1×. Vertical scales vary by track.',
             color=MUTED,fontsize=8.6)
    fig.text(.061,.396,'B    Peak positions on 60 chromosomes',fontsize=12,fontweight='bold',color=INK)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([],[],lw=5,color=BLUE,label='CentAtom core'),
                        Line2D([],[],marker='o',ls='',ms=5,color=RED,label='CENH3 peak'),
                        Line2D([],[],marker='|',ls='',ms=9,mew=1.4,color=TEAL,label='MAPQ ≥10 peak')],
               ncol=3,frameon=False,loc='center right',bbox_to_anchor=(.971,.40),fontsize=8.5)
    calls=pd.read_table(DATA/'soybean_cenh3_empirical_domains.tsv')
    grid=fig.add_gridspec(1,3,left=.087,right=.938,top=.359,bottom=.084,wspace=.265)
    maxmb=np.ceil(calls.chrom_bp.max()/1e7)*10
    for col,s in enumerate(('Wm82','ZH13','SoyC01')):
        ax=fig.add_subplot(grid[col])
        df=calls[calls['sample']==s].sort_values('chrom')
        ax.set_title(s,loc='left',fontweight='bold',fontsize=11,color=INK,pad=8)
        ax.set_title('Peak (×)',loc='right',fontsize=8,color=MUTED,pad=8)
        ax.set_xlim(0,maxmb+4)
        ax.set_ylim(20.65,.35)
        for k,r in enumerate(df.itertuples(),1):
            if r.chrom in ('Chr08','Chr09','Chr13','Chr18'):
                ax.axhspan(k-.45,k+.45,color='#FDF1ED',lw=0)
            ax.hlines(k,0,r.chrom_bp/1e6,color=GREY,lw=4.8)
            ax.hlines(k,r.core_start0/1e6,r.core_end0/1e6,color=BLUE,lw=5.4)
            ax.plot(r.peak_mid0/1e6,k-.20,marker='o',ms=4.5,mec='white',mew=.45,color=RED)
            ax.plot(r.mapq10_peak_mid0/1e6,k+.21,marker='|',ms=5.2,mew=1.4,color=TEAL)
            ax.text(maxmb+3.5,k,f'{r.peak_fe:.1f}',ha='right',va='center',fontsize=8.1,color=INK)
        ax.set_yticks(range(1,21),df.chrom,fontsize=8.1)
        ax.tick_params(axis='y',length=0,pad=5)
        ax.set_xticks(np.arange(0,maxmb+1,10))
        ax.set_xlabel('Position (Mb)',fontsize=8.5)
        ax.tick_params(axis='x',length=2,labelsize=8)
        despine(ax)
        ax.spines['left'].set_visible(False)
    fig.text(.061,.033,'Peaks are maxima of 21-bin running medians of 10 kb ChIP/Input ratios. Numbers give all-primary fold enrichment. Shading marks the four chromosomes above.',
             fontsize=8.6,color=MUTED)
    LOCAL.mkdir(parents=True,exist_ok=True)
    save_pub_figure(fig,LOCAL/'Fig_Soybean_Real_CENH3_ChIPseq_Tracks')

if __name__=='__main__':
    overview()
