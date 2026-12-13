"""Read-end CPM for nuclear bins and a compact copy of figure windows."""
from pathlib import Path
import pandas as pd
import numpy as np

src = Path(__file__).parent
windows = pd.read_table(src/'windows.tsv')
runs = pd.read_table(src/'runs.tsv')
out = Path('tracks')
out.mkdir(exist_ok=True)
counts = ['chip_count','input_count','chip_uniq_count','input_uniq_count']
qc = pd.concat([pd.read_table(f'work/{run}.qc.tsv') for run in runs.run],ignore_index=True)
qc = pd.concat([runs[['sample','library','study','run']],qc],axis=1)
qc['mapped_pct'] = 100*(1-qc.unmapped/qc.total_reads)
qc['nuclear_mapped_pct'] = 100*qc.nuclear_mapped/qc.total_reads
qc['duplicate_pct'] = 100*qc.duplicates/qc.eligible_nuclear
qc['effective_nuclear_pct'] = 100*qc.all_primary/qc.total_reads
qc.to_csv('chipseq_alignment_qc.tsv',sep='\t',index=False,float_format='%.5f')

def signal(x, totals):
    x = x.copy()
    for name in counts:
        x[name.replace('count','cpm')] = x[name]*(1e6/totals[name])
    for suffix in ('','uniq_'):
        c, i = x['chip_'+suffix+'cpm'],x['input_'+suffix+'cpm']
        x[suffix+'fe_ratio'] = (c+0.25)/(i+0.25)
        x[suffix+'log2_fe'] = np.log2(x[suffix+'fe_ratio'])
        x[suffix+'sub_cpm'] = (c-i).clip(lower=0)
    return x

def write(df,path):
    df.to_csv(path,sep='\t',index=False,float_format='%.9g',compression={'method':'gzip','compresslevel':5})

plots=[]
for sample,records in qc.groupby('sample',sort=False):
    frames=[]
    for r in records.itertuples():
        x = pd.read_table(f'work/{r.run}.counts.tsv',index_col=['chrom','start0','end0'])
        assert x.all_primary.sum()==r.all_primary and x.unique_mapq10.sum()==r.unique_mapq10
        lib=r.library.lower()
        frames.append(x.rename(columns={'all_primary':lib+'_count','unique_mapq10':lib+'_uniq_count'}))
    assert frames[0].index.equals(frames[1].index)
    raw = pd.concat(frames,axis=1)[counts].reset_index()
    totals=raw[counts].sum()
    for w in windows.itertuples():
        # SoyC01 Chr13 also has a domain at 7.92–8.34 Mb beyond the paired display.
        end = 8_800_000 if (sample,w.chrom)==('SoyC01','Chr13') else w.end0
        x=raw[(raw.chrom==w.chrom) & (raw.start0>=w.start0) & (raw.start0<end)]
        write(signal(x,totals),out/f'{sample}_{w.chrom}_locus_1kb.tsv.gz')
    for kb in [5,10]:
        b=raw.groupby(['chrom',raw.start0//(kb*1000)],sort=False)
        x=b.agg({'start0':'first','end0':'last',**{c:'sum' for c in counts}}).reset_index(level=1,drop=True).reset_index()
        assert x[counts].sum().equals(totals)
        y=signal(x,totals)
        write(y,out/f'{sample}_CENH3_{kb}kb.tsv.gz')
        for w in windows.itertuples():
            if sample in (w.sample1,w.sample2):
                z=y.loc[(y.chrom==w.chrom)&(y.start0>=w.start0)&(y.end0<=w.end0),
                        ['chrom','start0','end0','chip_cpm','input_cpm','fe_ratio','uniq_fe_ratio']]
                plots.append(z.assign(sample=sample,kb=kb))
    print(sample,totals.to_dict(),flush=True)
write(pd.concat(plots),'window_tracks.tsv.gz')
