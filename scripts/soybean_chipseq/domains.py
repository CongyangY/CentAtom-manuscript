"""Chromosome-wide empirical peaks, then comparison to archived intervals."""
import numpy as np
import pandas as pd

cores = pd.read_table('../soybean_80chr_pangenome_summary.tsv').set_index(['sample','chrom'])
loci = pd.read_table('../soybean_loci.tsv')
atoms = pd.read_table('window_atoms.tsv.gz')
assemblies = dict(Wm82='GCA_030864155.1', ZH13='Zh13_IGA1005.gnm1', SoyC01='XuDouNo_1.gnm1')

def peak(values):
    # Full 210 kb running medians; break plateaus at the middle maximum.
    smooth=values.rolling(21,center=True).median().to_numpy()
    hits=np.flatnonzero(smooth==np.nanmax(smooth))
    i=hits[len(hits)//2]
    return i,smooth

def domain(i, smooth):
    if smooth[i]<2:
        return None, None
    bins=np.flatnonzero(smooth>=2)
    for block in np.split(bins,np.flatnonzero(np.diff(bins)>11)+1):
        if block[0]<=i<=block[-1]:
            return int(block[0]*10000),int((block[-1]+1)*10000)

def region_fe(x):
    return (x.chip_cpm.mean()+0.25)/(x.input_cpm.mean()+0.25)

def overlap(a,b,c,d):
    return max(0,min(b,d)-max(a,c))

def selected(t,a,b):
    return t[(t.start0>=a)&(t.end0<=b)]

peaks,contrasts=[],[]
for s,assembly in assemblies.items():
    track=pd.read_table(f'tracks/{s}_CENH3_10kb.tsv.gz')
    for ch,x in track.groupby('chrom',sort=True):
        t=x.reset_index(drop=True)
        i,smooth=peak(t.fe_ratio)
        j,unique=peak(t.uniq_fe_ratio)
        a,b=domain(i,smooth)
        mid=10000*i+5000
        p=cores.loc[(s,ch)]
        ps,pe=int(p.refined_start0),int(p.refined_end0)
        r=dict(sample=s,chrom=ch,assembly=assembly,chrom_bp=int(t.end0.iloc[-1]),
               peak_mid0=mid,peak_fe=smooth[i],mapq10_fe_at_peak=unique[i],
               mapq10_peak_mid0=j*10000+5000,mapq10_peak_fe=unique[j],
               domain_start0=a,domain_end0=b,core_start0=ps,core_end0=pe,
               peak_in_core=ps<=mid<pe,core_overlap_bp=overlap(a,b,ps,pe) if a is not None else None,
               chrom_median_fe=t.fe_ratio.median(),max_bin_fe=t.fe_ratio.max(),
               max_bin_start0=int(t.start0.iloc[t.fe_ratio.argmax()]))
        peaks.append(r)
        lo=loci[(loci.accession==s)&(loci.chrom==ch)]
        if lo.empty:
            continue
        old=lo[lo.locus_id.str.endswith('_CENH3')].iloc[0]
        arrays=lo[lo.locus_id.str.contains('retained')]
        if len(arrays):
            arr=arrays.iloc[0]
            left,right,kind=int(arr.start0),int(arr.end0),'retained interval'
        else:
            left,right,kind=ps,pe,'primary core'
        control=selected(t,left,right)
        fixed=selected(t,old.start0,old.end0)
        d=selected(t,a,b) if a is not None else t.iloc[:0]
        window=atoms[(atoms['sample']==s)&(atoms.chrom==ch)&atoms.track.str.startswith('CentGm')]
        gm_bp=(window.end0.clip(upper=b)-window.start0.clip(lower=a)).clip(lower=0).sum() if a is not None else np.nan
        # The original comparison windows can also contain enriched flanks.
        # Measure high-density satellite bins separately from the full interval.
        starts=control.start0.to_numpy()[:,None]
        sat=np.maximum(0,np.minimum(starts+10000,window.end0.to_numpy())-
                       np.maximum(starts,window.start0.to_numpy())).sum(axis=1)
        dense=control[sat>=5000]
        contrasts.append(dict(sample=s,chrom=ch,comparison=old.locus_id,old_start0=old.start0,old_end0=old.end0,
            domain_start0=a,domain_end0=b,start_change_bp=a-old.start0 if a is not None else None,
            end_change_bp=b-old.end0 if b is not None else None,
            peak_mid0=mid,peak_fe=smooth[i],mapq10_fe_at_peak=unique[i],
            reference=kind,ref_start0=left,ref_end0=right,overlap_bp=overlap(a,b,left,right) if a is not None else None,
            domain_CentGm_like_bp=gm_bp,old_interval_fe=region_fe(fixed),domain_fe=region_fe(d),ref_fe=region_fe(control),
            ref_peak_fe=control.fe_ratio.rolling(21).median().max(),domain_to_ref=region_fe(d)/region_fe(control),
            dense_sat_bins=len(dense),dense_sat_median_fe=dense.fe_ratio.median(),
            dense_sat_mapq10_median_fe=dense.uniq_fe_ratio.median(),domain_median_fe=d.fe_ratio.median(),
            domain_to_dense_median=d.fe_ratio.median()/dense.fe_ratio.median(),
            peak_to_chrom_median=smooth[i]/t.fe_ratio.median()))
for result,path in [(peaks,'soybean_cenh3_empirical_domains.tsv'),(contrasts,'soybean_cenh3_locus_contrasts.tsv')]:
    frame=pd.DataFrame(result).sort_values(['chrom','sample']).convert_dtypes()
    frame.to_csv(path,sep='\t',index=False,float_format='%.7g',na_rep='NA')
    print(path,len(frame))
