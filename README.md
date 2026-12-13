# CentAtom-manuscript — Figure, Table & Benchmark Reproduction Scripts

[![Software Repository](https://img.shields.io/badge/Software_Repo-CongyangY%2FCentAtom-1d4ed8)](https://github.com/CongyangY/CentAtom)
[![Figshare Archive](https://img.shields.io/badge/DOI-10.6084%2Fm9.figshare.35187055-16a34a)](https://doi.org/10.6084/m9.figshare.35187055)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This repository contains the manuscript scripts, assembly receipts and benchmark ledgers, not the full analysis archive. Choose **A** to reconstruct the figures and tables from existing analyses or **B** to run CentAtom v1.2.0 on assemblies. Do not mix new calls or timings with the archived cohorts. The Figshare link identifies the existing deposit, not a guarantee that every input below or a v1.2.0 rerun is in that deposit.

## Environment

Run the commands from this repository with the same Python interpreter throughout. Use the CentAtom 1.2.0 source tree (or install it in the active environment), minimap2 and `curl` for downloads. The manuscript scripts use SciPy even though CentAtom itself supports a no-SciPy installation. Tested with Python 3.11.7, NumPy 1.26.4, pandas 2.1.4, SciPy 1.11.4, Matplotlib 3.8.0, openpyxl 3.0.10, Pillow 10.2.0 and minimap2 2.31. Make Arial (regular, bold, italic and bold italic) available to Matplotlib; use Times New Roman to display the documents.

```sh
export PYTHONPATH="/path/to/CentAtom_github${PYTHONPATH:+:$PYTHONPATH}"
export PATH="/path/to/tools/bin:$PATH"
export MINIMAP2="$(command -v minimap2)"
export MPLBACKEND=Agg
export CENTATOM_ROOT=/path/to/data/CentAtom
export CENTATOM_BENCHMARK_ROOT="$PWD/benchmarks"
export CENTATOM_COLCEN_SOURCE="$CENTATOM_ROOT/../benchmark/v1/p0/public_templates/source"
export CENTATOM_GENE_DIST="$CENTATOM_BENCHMARK_ROOT/localization_benchmark/gene_lineage_gold.npz"
python -m centatom --version
minimap2 --version
```

`CENTATOM_ROOT` is the **data** tree containing `examples/`, not the software checkout. `CENTATOM_MANUSCRIPT_ROOT` is the **writable assembly directory**, not `scripts/`. Use absolute paths. For archived FASTA paths, `style_utils.input_fasta` resolves `analyses/` under the assembly directory, `examples/` under the data tree, `benchmark/` beside that tree and `benchmarks/` under the ledger root. Preserve the remaining subpaths.

## A. Rebuild the paper from precomputed analyses and benchmark ledgers

Set `CENTATOM_MANUSCRIPT_ROOT` to a working copy of the manuscript assembly. The Git checkout alone and the final spreadsheets alone are insufficient. Supply the following inputs:

- `analyses/{arabidopsis_pan5,rice_pan12,soybean_pan20}/` with the archived run manifests, chromosome FASTAs, input manifests, published intervals, refinement summaries and window profiles, library FASTA and metadata, compressed atoms, atomization summaries and comparison matrices. Include `published_cen178_domains.tsv`, `nipponbare_12chr_references.tsv`, `rice_pan12/chr9_guided/`, and `soybean_pan20/{enc_atomize/,enc_vs_retained_summary.tsv}`. Supply the original `soybean_pan20/fish_panels/clean_anti_CENH3_IF.png` and `clean_ChIPed_DNA_FISH.png` for Fig. 6. These microscopy panels are not inferred from sequence.
- `analyses/download_receipts_expanded.tsv` (a copy is in this repository), the evidence files listed in B, and the existing `examples/{cross_species_synthesis,human_chm13_flanked,arabidopsis_colcen,arabidopsis_pangenome,rice_t2t,soybean_pangenome,wheat_12acc_all14,wheat_12acc_2A_6A}/` trees. Keep the referenced FASTAs, including `benchmark/v9_ot_relaunch/stage0_data/extended_fastas/`, the profiles, atom and comparison outputs, `all14_*.tsv`, `all14_pangenome_distances.npz`, `domestication_group_turnover.tsv`, `coverage_comparison.tsv` and the gene-distance NPZ described in B. Keep `centromere_metadata.tsv` beside this NPZ; both are included in `benchmarks/localization_benchmark/`.
- For the DOCX and **full package check** supply `Manuscript_CentAtom_NAR.md` and `Cover_Letter_CentAtom_NAR.md` in the assembly directory. These are separate author files, not part of this checkout. The NAR text is authoritative; the builder synchronizes the legacy Genome Research copy.

```sh
export CENTATOM_MANUSCRIPT_ROOT=/path/to/working-copy/manuscript_gr
python scripts/summarize_expanded_cohorts.py
python scripts/make_supp_tables.py
python scripts/make_main_figures.py
python scripts/make_supp_figures.py
python scripts/build_manuscript_docx.py
python scripts/verify_manuscript_package.py
```

Start at `make_supp_tables.py` only if the revised summaries (including template evidence, rice guided and domain comparisons, wheat `unit_l1_mantel.tsv`, `v120_*` and `soybean_loci.tsv`) already exist. The summarizer aligns individual library templates, re-atomizes published rice intervals in temporary storage and repeats the wheat comparison on archived atoms. It writes derived tables under `analyses/` without replacing the source libraries or atoms. Plots also read atom-level and sequence data. The tables are written to `tables/`, the graphical abstract and Figs. 1–6 to `figures/main/`, and Figs. S1–S14 to `figures/supplementary/`. Without the two author files, stop after figure generation.

Table S1 identifies run versions. The paper retains the recorded localization/peer benchmarks, the three eight-thread v0.7.0 cohorts, the v0.2.0 standard all-14 wheat analysis and the separate v0.5.0 sensitive 2A/6A panel. Table S8 separates the v1.2.0 comparison on the same archived atoms. Rerunning all stages with v1.2.0 is a new analysis, not a way to reproduce historical runtimes.

### A.1. Soybean CENH3 tracks and repeat segments

The plotting scripts in this checkout read `benchmarks/soybean_chipseq/` directly. The compressed window tracks contain CPM and ChIP/input ratios for eight accession–chromosome combinations at 5 and 10 kb. We normalized read ends independently for all deduplicated primary alignments and the subset with MAPQ ≥10, then added 0.25 CPM to each library before division. The repeat segments cover all eight windows using the archived soybean library with CentAtom v1.2.0. Table S9 uses the included receipts, alignment QC, 60 chromosome-wide peak measurements and eight locus contrasts. Path A needs no raw ChIP FASTQs or alignment indexes. It still uses the assemblies, CentAtom results and microscopy files listed above.

To render only Fig. 6, Fig. S14 and the independent overview after setting the environment for A, run the following from this checkout.

```sh
PYTHONPATH="$PWD/scripts:$PYTHONPATH" python - <<'PY'
from style_utils import configure_matplotlib
from make_main_figures import make_fig6
from make_supp_figures import make_figs14
from soybean_chipseq import overview
configure_matplotlib()
make_fig6()
make_figs14()
overview()
PY
```

The overview goes to `$CENTATOM_MANUSCRIPT_ROOT/analyses/soybean_pan20/chipseq/`. Positions refer to the indicated assembly. An empirical peak is the center of a 10 kb bin at the maximum 21-bin running median of ChIP/input. The domain joins bins at or above 2× across gaps ≤100 kb around that peak. The fixed windows in S9A retain their original coordinates. Differences from the ZH13 RefGen_V2 estimates include both reference and measurement differences.

### A.2. Optional reconstruction from the six GSA runs

Use the archived soybean_pan20 directory with `chroms/`, `raw_genomes/`, `build-lib/`, `soybean_loci.tsv` and `soybean_80chr_pangenome_summary.tsv`. This route additionally needs Python 3.11+, clang, minimap2 v2.31-r1302, curl with FTP support and the CentAtom environment. The GSA ChIP/input pairs are Wm82 CRR946851/CRR946852 ([CRA013491](https://ngdc.cncb.ac.cn/gsa/browse/CRA013491)), ZH13 CRR638210/CRR638243 and SoyC01 (C1) CRR638184/CRR638217 ([CRA009445](https://ngdc.cncb.ac.cn/gsa/browse/CRA009445), [Liu et al. 2023](https://doi.org/10.1073/pnas.2310177120)).

```sh
src="$PWD/scripts/soybean_chipseq"
mkdir -p "$CENTATOM_MANUSCRIPT_ROOT/analyses/soybean_pan20/chipseq"
(
  set -e
  cd "$CENTATOM_MANUSCRIPT_ROOT/analyses/soybean_pan20/chipseq"
  python "$src/download.py"
  python "$src/index.py"
  bash "$src/align.sh"
  python "$src/physical.py"
  python "$src/tracks.py"
  python "$src/domains.py"
)
```

The index uses the 20 matching chromosome FASTAs plus all remaining assembly records and [soybean plastid](https://www.ncbi.nlm.nih.gov/nuccore/NC_007942.1) and [mitochondrial](https://www.ncbi.nlm.nih.gov/nuccore/NC_020455.1) decoys. Alignments stream to C without a SAM file. The counter requires ≥50 aligned base pairs and NM ≤10% of alignment columns including indels. It collapses duplicate same-chromosome pairs by ordered aligned 5′ coordinates and strands, and singletons by chromosome, aligned 5′ coordinate and strand. Passing ends on different chromosomes are processed separately. The MAPQ subset is taken after deduplication. The full 5 and 10 kb nuclear tracks and local 1 kb tracks are in `tracks/`. To plot newly calculated results in this checkout, replace the six corresponding files under `benchmarks/soybean_chipseq/` with the outputs in `chipseq/` before A.1.

## B. Run CentAtom v1.2.0 on assembly FASTAs

Use a **fresh** working directory, not the archive in A. The downloader retrieves 7 Arabidopsis, 6 rice and 4 soybean assemblies from the URLs in `scripts/download_expanded_cohorts.py`; provide Col-CEN separately. `SoyC01` denotes `XuDouNo_1.gnm1`. Before running, supply:

- `$CENTATOM_COLCEN_SOURCE/Col-CEN_v1.2.fasta.gz` and `colcen_ColCEN_ATHILA.gff3.gz`; `examples/arabidopsis_colcen/truth_overlay.bed`; and `examples/arabidopsis_pangenome/evidence/{Wlodzimierz_MOESM5.xlsx,AF330825.1.fa,AF330884.1.fa,AF335777.1.fa,ColCEN_ATHILA.fa,ColCEN_ATHILA_families.tsv}`.
- `examples/rice_t2t/evidence/{CentO_GenBank.fa,CRR_GenBank.fa,Shang2023_supplement.xlsx}` and `examples/soybean_pangenome/evidence/{CentGm_monomers.fa,CentGm_FISH_probes.fa}`. Use the reference IDs and assembly versions in Tables S1, S6–S9. The rice template test uses the satellite reference AF058902.1, not mixed sequence from AY101510.1.

```sh
export CENTATOM_MANUSCRIPT_ROOT=/path/to/new-v120-run
python scripts/download_expanded_cohorts.py
python scripts/run_expanded_centatom.py
python scripts/summarize_expanded_cohorts.py --only arabidopsis,rice,soybean
```

The runner extracts chromosome records and executes the three pangenomes. It keeps the Chr9 guided rice analyses and soybean repositioned loci separate from primary whole-chromosome predictions. It will not replace an existing cohort run manifest. `python scripts/athila_annotations.py` can prepare the two ATHILA files from Col-CEN FASTA/GFF in a writable data tree. `python scripts/published_domains.py` is optional for the separate legacy Arabidopsis panel; it needs `chromosome_integrity.tsv`, its FASTAs, the Col-CEN BED and `evidence/{Wlodzimierz_MOESM4.xlsx,Wlodzimierz_MOESM5.xlsx,Ler-0_110x.ragtag.scaffold.CURATED.agp}`. Neither script requires `acquire.py`.

### Tetraploid wheat

The downloader does not fetch wheat. Obtain the 12 assemblies in S1. Use `core_start0` and `core_end0` in `benchmarks/localization_benchmark/centromere_metadata.tsv` (zero-based, half-open) for the genomic reference intervals in S8; `raw_start` and `raw_end` use different source conventions. Extract one candidate interval per chromosome (reference domain plus 5 Mb on each side), retain the genomic offsets, and provide tab-separated manifests with `sample`, `chrom`, `fasta_path`, `record` and local FASTA paths. Use 168 records for all 14 chromosomes and 24 for the 2A/6A panel. Coordinates in these records are window-relative. Supply CLARI-TE templates/classification and use the supplied gene-distance NPZ with `samples`, `chromosomes`, `D_gene_chr` and `D_gene_all` in matching order.

```sh
export WHEAT=/path/to/wheat-manifests
export CLARI_TE=/path/to/CLARI-TE
python -m centatom run --manifest "$WHEAT/all14.tsv" --window-bp 50000 \
  --fine-window-bp 10000 --min-core-bp 500000 --sensitivity standard \
  --library-records Zavitan/2A,Kronos/6A,Zavitan/1B,Kronos/4B,Zavitan/7A,Kronos/3B \
  --gene-dist "$CENTATOM_GENE_DIST" --compare-scope homologous \
  --annotate-lib "$CLARI_TE/clariTeRep.fna" --annotation-table "$CLARI_TE/clariTeRep_classification.txt" \
  --reference-samples Zavitan,NU01905,NU01954 --threads 6 --outdir "$CENTATOM_MANUSCRIPT_ROOT/wheat-all14"
python -m centatom run --manifest "$WHEAT/2A_6A.tsv" --window-bp 50000 \
  --refine-mode te --sensitivity sensitive --also-standard --library-records Zavitan/2A,Kronos/6A \
  --gene-dist "$CENTATOM_GENE_DIST" --compare-scope homologous \
  --annotate-lib "$CLARI_TE/clariTeRep.fna" --annotation-table "$CLARI_TE/clariTeRep_classification.txt" \
  --reference-samples Zavitan,NU01905,NU01954 --threads 4 --outdir "$CENTATOM_MANUSCRIPT_ROOT/wheat-2A-6A"
```

Use **uncropped** FASTAs for the separate 28-wheat-chromosome discovery benchmark (`centatom refine`), not the 168 candidate windows. New CLI outputs do not include the archived cross-tool ledgers, microscopy images or historical wheat aggregations required by A.

## 中文说明

路径 A 用已有分析和基准账本重建论文图表，需要保留原子、序列、参考区间和原始显微图；完整 Word 构建和校验另需两份作者 Markdown。大豆实测信号窗口、覆盖整段的物理重复轨道与 S9 所需统计表已随附，路径 A 无需下载 FASTQ。路径 B 在新目录中运行 v1.2.0，分别处理三个完整染色体队列和小麦候选区间。新结果不可直接替换历史消融、耗时或旧版小麦统计。
