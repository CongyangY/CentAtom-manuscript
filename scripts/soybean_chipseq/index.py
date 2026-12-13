"""Build the three whole-assembly short-read indexes from soybean_pan20/chipseq."""
import gzip
from pathlib import Path
import shutil
import subprocess
import sys

work = Path('work')
work.mkdir(exist_ok=True)
organelles = work/'organelles.fa'
if not organelles.exists():
    subprocess.run(['curl','-fsSL','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007942.1,NC_020455.1&rettype=fasta&retmode=text','-o',str(organelles)],check=True)
assert [l.split()[0] for l in organelles.read_text().splitlines() if l.startswith('>')] == ['>NC_007942.1','>NC_020455.1']
for sample in sys.argv[1:] or ['Wm82','ZH13','SoyC01']:
    ref = work / f'{sample}_ref.fa'
    with ref.open('wb') as out:
        for i in range(1,21):
            name = f'Chr{i:02d}'
            with open(f'../chroms/{sample}_{name}.fa','rb') as f:
                assert f.readline().strip()==b'>'+name.encode()
                out.write(f'>{name}\n'.encode())
                shutil.copyfileobj(f,out)
        # These three source assemblies list the 20 chromosome records first.
        with gzip.open(f'../raw_genomes/{sample}.fna.gz','rb') as source:
            n = 0
            for line in source:
                if line.startswith(b'>'):
                    n += 1
                    if n <= 20:
                        suffix = f'chromosome {n}' if sample=='Wm82' else f'.chr{n:02d}'
                        assert line.rstrip().lower().endswith(suffix.encode()),line
                if n>20:
                    out.write(line)
        assert n>=20
        out.write(b'\n'+organelles.read_bytes())
    print(sample, n-20, 'unplaced + 2 organelles',flush=True)
    subprocess.run(['minimap2','-x','sr','-d',str(work / f'{sample}.sr.mmi'),str(ref)],check=True)
