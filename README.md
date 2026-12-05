# CentAtom-manuscript — Figure, Table & Benchmark Reproduction Scripts

[![Software Repository](https://img.shields.io/badge/Software_Repo-CongyangY%2FCentAtom-1d4ed8)](https://github.com/CongyangY/CentAtom)
[![Figshare Archive](https://img.shields.io/badge/DOI-10.6084%2Fm9.figshare.35187055-16a34a)](https://doi.org/10.6084/m9.figshare.35187055)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This companion repository hosts the exact figure-generation, supplementary-table, and multi-species pangenome benchmark scripts used in the **CentAtom** manuscript.

> **Why is this a separate repository?**
> Keeping manuscript-specific multi-cohort benchmark and composite figure assembly scripts in **`CentAtom-manuscript`** keeps the main software repository (**[CongyangY/CentAtom](https://github.com/CongyangY/CentAtom)**) lightweight and clean when users install or `git clone` the tool.
> Note that the core publication-grade plotting engines (`Fig. 1D–G` single-locus self-similarity portraits, `Fig. 3A–B` physical repeat barcodes, `Fig. 4A–C` / `Fig. 5A–C` pan-centromere synteny & unnormalized `dJC` spectra, and `Fig. S11–S12` turnover/distance diagnostics) are **already built directly into `centatom plot` / `centatom run` and `CentAtom Desktop Studio`**!

---

## Repository Contents

| Path | Purpose |
| :--- | :--- |
| `scripts/style_utils.py` | Shared *NAR* publication styling (editable Type-42 PDF & Arial `<text>` SVG export + font-size/vector validation) |
| `scripts/make_main_figures.py` | Reproduces **Main Figures 1–6** and **Graphical Abstract** (`PDF`, `SVG`, and `300-DPI PNG`) |
| `scripts/make_supp_figures.py` | Reproduces **Supplementary Figures S1–S14** across *Arabidopsis* (40 chrs), rice (72 chrs), tetraploid wheat (168 chrs), human CHM13, and soybean (80 chrs) |
| `scripts/make_supp_tables.py` | Generates **Supplementary Tables S1–S9** formatted in `.xlsx` workbooks |
| `scripts/download_expanded_cohorts.py` | Downloads public NCBI / SoyBase T2T & HiFi assemblies with SHA-256 verification (`download_receipts_expanded.tsv`) |
| `scripts/run_expanded_centatom.py` | Executes `centatom` end-to-end across expanded multi-accession cohorts |
| `scripts/summarize_expanded_cohorts.py` | Computes summary tables for recall, bipartition asymmetry, spillover, and spatial divergence |
| `scripts/athila_annotations.py` & `published_domains.py` | Extracts published *Arabidopsis* reference repeat and domain annotations |
| `scripts/verify_manuscript_package.py` | Validates vector text editability, DPI, and numerical consistency across all figures and tables |
| `benchmarks/` | Pre-computed 42-chromosome uncropped, 6-tool peer predictor, and 173-centromere ablation ledgers & reports |

---

## Quick Usage

1. Install **CentAtom** from the main software repository:
   ```bash
   git clone https://github.com/CongyangY/CentAtom.git
   pip install -e "./CentAtom[workflows]"
   ```
2. Download the archived intermediate benchmark & cohort tables from Figshare (`10.6084/m9.figshare.35187055`) or run `scripts/download_expanded_cohorts.py` + `scripts/run_expanded_centatom.py`, then point `CENTATOM_WORKSPACE` to your workspace root:
   ```bash
   export CENTATOM_WORKSPACE=/path/to/workspace
   python scripts/make_main_figures.py
   python scripts/make_supp_figures.py
   python scripts/make_supp_tables.py
   ```

---

## 中文说明（论文主图、附图与附表复现脚本仓库）

本仓库独立存放 **CentAtom** 论文中全部正文主图（**Fig. 1–6** 及图文摘要）、补充图（**Fig. S1–S14**）、补充表（**Table S1–S9**）及多物种泛基因组评测流水线脚本。

- **与主软件仓库完全解耦**：普通用户通过 `git clone https://github.com/CongyangY/CentAtom.git` 下载软件时**不会下载本仓库中的论文定制评测代码**，保持主软件仓库精简纯净。
- **主软件已原生内置同款发表级出图**：日常使用主软件命令行 `centatom run` / `centatom plot` 或桌面版 `CentAtom.exe` 时，软件本身即可直接输出与论文正文同款的单基因座 45° 三角形自相似肖像图（`Fig. 1D–G`）、物理结构条形码（`Fig. 3A–B`）、单体周期谱（`Fig. S1`）以及泛着丝粒进化树-共线性-散度三联主图（`Fig. 4A–C` / `Fig. 5A–C`）。
