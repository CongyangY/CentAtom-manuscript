"""Run from chipseq/. Verify compressed GSA files before alignment."""
import csv
import hashlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def download(item):
    row, mate = item
    run = row['run']
    name = f'{run}_{mate}.fq.gz'
    path = Path('fastq') / name
    url = f"ftp://download.big.ac.cn/gsa2/{row['study']}/{run}/{name}"
    size = int(row[mate+'_bytes'])
    if not path.exists() or path.stat().st_size < size:
        subprocess.run(['curl','-sS','--fail','-C','-','--retry','10','--connect-timeout','30',
                        '-o',str(path),url], check=True)
    with path.open('rb') as f:
        md5 = hashlib.file_digest(f, 'md5').hexdigest()
    ok = path.stat().st_size == size and md5 == row[mate+'_md5']
    print(name, path.stat().st_size, md5, ok, flush=True)
    return [row['sample'],row['library'],run,mate,url,size,path.stat().st_size,row[mate+'_md5'],md5,'PASS' if ok else 'FAIL']

if __name__ == '__main__':
    Path('fastq').mkdir(exist_ok=True)
    with Path(__file__).with_name('runs.tsv').open() as f:
        items = [(r,m) for r in csv.DictReader(f,delimiter='\t') for m in ('f1','r2')]
    with ThreadPoolExecutor(5) as pool:
        results = list(pool.map(download, items))
    with open('chipseq_download_receipts.tsv','w') as f:
        out = csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow('sample library run mate url expected_bytes bytes expected_md5 md5 status'.split())
        out.writerows(results)
    if any(r[-1]!='PASS' for r in results):
        sys.exit('GSA file verification failed')
