#!/usr/bin/env bash
set -eu -o pipefail
src=$(dirname "$0")
clang -O3 -Wall -Wextra "$src/sam_chip_pileup.c" -o work/sam_chip_pileup
while read -r sample lib study run rest; do
    if [[ "$sample" == "sample" ]]; then continue; fi
    if [[ $# -gt 0 && " $* " != *" $run "* ]]; then continue; fi
    echo "$(date) $sample $lib $run"
    minimap2 -ax sr -t 10 --secondary=no "work/$sample.sr.mmi" "fastq/${run}_f1.fq.gz" "fastq/${run}_r2.fq.gz" 2>"work/$run.log" |
        work/sam_chip_pileup "work/$run.qc.tsv" > "work/$run.counts.tsv"
    cat "work/$run.qc.tsv"
done < "$src/runs.tsv"
