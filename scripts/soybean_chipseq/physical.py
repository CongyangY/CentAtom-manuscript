"""Decompose entire display windows with the original pan-soybean library.
The historic core/enc_atomize analyses remain unchanged.
"""
import os
from pathlib import Path
import sys
import subprocess
import tempfile
import pandas as pd

windows = pd.read_table(Path(__file__).with_name('windows.tsv'))
meta = pd.read_table('../build-lib/centatom_lib_meta.tsv')
periods = (91.5, 183, 273, 366, 413, 444, 549, 642, 732, 824, 915)
similar = meta.period_bp.apply(lambda p: any(abs(p-k)<=6 for k in periods))
gm = meta.loc[(meta.channel=='SAT') & (similar | meta.known_family.str.contains('CentGm',na=False)), 'cluster']
regions = []
for w in windows.itertuples():
    for s in (w.sample1,w.sample2):
        regions.append([s,w.chrom,str(Path(f'../chroms/{s}_{w.chrom}.fa').resolve()),w.chrom,w.start0,w.end0])
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    pd.DataFrame(regions,columns='sample chrom fasta_path record start0 end0'.split()).to_csv(path/'windows.tsv',sep='\t',index=False)
    subprocess.run([sys.executable,'-m','centatom','atomize','--manifest',str(path/'windows.tsv'),
        '--lib','../build-lib/centatom_lib.fa','--lib-meta','../build-lib/centatom_lib_meta.tsv',
        '--outdir',str(path/'calls'),'--threads','8','--minimap2',os.environ.get('MINIMAP2','minimap2')],check=True)
    rows = []
    for s,ch,*_ in regions:
        atoms = pd.read_table(path/'calls/atoms'/f'{s}_{ch}.atoms.tsv.gz')
        atoms['track'] = atoms.channel
        atoms.loc[atoms.cluster.isin(gm),'track'] = 'CentGm-like'
        atoms.loc[(atoms.channel=='SAT') & atoms.known_family.str.contains('CentGm',na=False),'track'] = 'CentGm'
        rows.append(atoms[['sample','chrom','start0','end0','track','cluster','known_family','div_jc']])
    pd.concat(rows).to_csv('window_atoms.tsv.gz',sep='\t',index=False)
