"""Compute verified biological summary tables across expanded Arabidopsis (40), Rice (72), Wheat (168), and Soybean (80) cohorts."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import os
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

from centatom.atomize import atomize_sources
from centatom.io_utils import SequenceSource, read_fasta, write_fasta
from centatom.compare import _mantel, compare_atoms
from scipy.stats import false_discovery_control
from style_utils import ANALYSES_ROOT, CENTATOM_ROOT, GENE_DIST

MINIMAP2 = os.environ.get("MINIMAP2", "minimap2")


def _intersection(s1: int, e1: int, s2: int, e2: int) -> int:
    return max(0, min(e1, e2) - max(s1, s2))


def _union_intervals(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def _hits(target, query, kmer, window, chain, score, minimum, identity, coverage, reverse=False):
    options = [MINIMAP2, "-x", "asm20", "-k", str(kmer), "-w", str(window), "-m", str(chain),
               "-s", str(score), "-c", "-t", "4", *(["-P"] if reverse else ["-N", "20"])]
    result = subprocess.run([*options, target, query], stdout=subprocess.PIPE, text=True, check=True)
    hits = {}
    for line in result.stdout.splitlines():
        name, length, start, end, strand, ref, _, _, _, matches, block, *_ = line.split("\t")
        aligned = int(matches)
        fraction = (int(end) - int(start)) / int(length)
        observed = aligned / int(block)
        if aligned < minimum or observed < identity or fraction < coverage:
            continue
        template, evidence = (ref, name) if reverse else (name, ref)
        if template not in hits or aligned > hits[template]["matches"]:
            hits[template] = dict(reference=evidence, matches=aligned, identity=observed,
                                  query_coverage=fraction, strand=strand)
    return hits




# ==============================================================================
# 1. ARABIDOPSIS 8-ACCESSION x 5-CHROMOSOME (40 CENTROMERES)
# ==============================================================================
def summarize_arabidopsis() -> None:
    work = ANALYSES_ROOT / "arabidopsis_pan5"
    lib_fa = work / "build-lib/centatom_lib.fa"
    lib_meta_p = work / "build-lib/centatom_lib_meta.tsv"
    ev_src = CENTATOM_ROOT / "examples/arabidopsis_pangenome/evidence"
    with TemporaryDirectory() as scratch:
        scratch = Path(scratch)
        r5_fa = scratch / "5s.fa"
        write_fasta((record for accession in ("AF330825.1", "AF330884.1", "AF335777.1")
                     for record in read_fasta(ev_src / f"{accession}.fa")), r5_fa)
        ath_broad = _hits(ev_src / "ColCEN_ATHILA.fa", lib_fa, 11, 5, 30, 40, 150, 0.70, 0.50)
        r5_templates = _hits(lib_fa, r5_fa, 11, 4, 40, 60, 160, 0.80, 0.60, reverse=True)
    lib_df = pd.read_csv(lib_meta_p, sep="\t")
    sat = lib_df[lib_df.channel == "SAT"]
    r5_clusters = set(sat[sat.lib_id.isin(r5_templates)].cluster)
    periods = sat.period_bp
    cen_clusters = set(sat[periods.between(155, 200) | periods.between(335, 380) | periods.between(515, 565)].cluster)
    clean_fam = {}
    annotation = []
    for row in lib_df.itertuples():
        hit = (ath_broad if row.channel == "REP" else r5_templates).get(row.lib_id)
        family = "Other_" + row.channel
        if row.channel == "REP" and hit:
            family = "ATHILA"
        elif row.channel == "SAT" and row.cluster in r5_clusters:
            family = "5S_rDNA"
        elif row.channel == "SAT" and row.cluster in cen_clusters:
            family = "CEN178"
        clean_fam[row.lib_id] = family
        annotation.append(dict(lib_id=row.lib_id, channel=row.channel, cluster=row.cluster, period_bp=row.period_bp,
                               family=family, **(hit or {})))
    pd.DataFrame(annotation).to_csv(work / "template_evidence.tsv", sep="\t", index=False)

    # 1b. Summarize 40-chromosome recall, IoU, composition, Col-0 ATHILA overlap, and Chr4 bipartition
    from athila_annotations import features as col_athila_features
    col_athila_gff: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chrom, s0, e0, *_ in col_athila_features():
        col_athila_gff[chrom].append((s0, e0))
    for chrom in list(col_athila_gff.keys()):
        col_athila_gff[chrom] = _union_intervals(col_athila_gff[chrom])

    domains = pd.read_table(work / "published_cen178_domains.tsv")
    workbook = openpyxl.load_workbook(ev_src / "Wlodzimierz_MOESM5.xlsx", read_only=True, data_only=True)
    published = pd.DataFrame(workbook.active.values)
    workbook.close()
    published.columns = published.iloc[0]
    published = published.iloc[1:].rename(columns={"Accession": "sample", "chr": "chrom", "start": "start0", "end": "end0"})
    published = published[published["sample"].isin(set(domains["sample"]) - {"Col-0"})]
    assert (published.end0 - published.start0 == published.width).all()
    pub_df = pd.concat([domains[domains["sample"] == "Col-0"], published[domains.columns]], ignore_index=True)
    pub_df.to_csv(work / "domain_intervals.tsv", sep="\t", index=False)
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    atom_sum = pd.read_csv(work / "atomize/atomize_summary.tsv", sep="\t").set_index(["sample", "chrom"])

    metrics_rows = []
    chr4_rows = []
    spatial_rows = []

    for _, r in ref_df.iterrows():
        s, c = str(r["sample"]), str(r["chrom"])
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        width = re_ - rs
        sub_pub = pub_df[(pub_df["sample"] == s) & (pub_df["chrom"] == c)]
        ivs = _union_intervals([(int(pr["start0"]), int(pr["end0"])) for _, pr in sub_pub.iterrows()])
        pub_bp = sum(y - x for x, y in ivs)
        ov_bp = sum(_intersection(rs, re_, x, y) for x, y in ivs)
        hull_s, hull_e = ivs[0][0], ivs[-1][1]
        hull_inter = _intersection(rs, re_, hull_s, hull_e)
        hull_union = max(re_, hull_e) - min(rs, hull_s)

        adf = pd.read_csv(work / f"atomize/atoms/{s}_{c}.atoms.tsv.gz", sep="\t")
        adf["known_family"] = adf.lib_id.map(clean_fam)
        inside = sum((np.minimum(adf.end0, right) - np.maximum(adf.start0, left)).clip(lower=0) for left, right in ivs)
        sat_inside = int(inside[adf.channel == "SAT"].sum())
        cen_inside = int(inside[adf.known_family == "CEN178"].sum())
        cen178_bp = int(adf[adf["known_family"] == "CEN178"]["bp"].sum()) if len(adf) else 0
        r5_bp = int(adf[adf["known_family"] == "5S_rDNA"]["bp"].sum()) if len(adf) else 0
        ath_bp = int(adf[adf["known_family"] == "ATHILA"]["bp"].sum()) if len(adf) else 0
        sat_bp = int(atom_sum.loc[(s, c), "sat_bp"])
        rep_bp = int(atom_sum.loc[(s, c), "rep_bp"])

        # Col-0 curated ATHILA base-pair capture
        col_cur_bp, col_rep_ov = "", ""
        if s == "Col-0":
            c_ivs = col_athila_gff[c]
            tot_cur = sum(_intersection(rs, re_, x, y) for x, y in c_ivs)
            rep_ov = 0
            for _, arow in adf[adf["channel"] == "REP"].iterrows():
                rep_ov += sum(_intersection(int(arow["start0"]), int(arow["end0"]), x, y) for x, y in c_ivs)
            col_cur_bp = tot_cur
            col_rep_ov = round(100.0 * rep_ov / max(tot_cur, 1), 2)

        if len(adf):
            rel_pos = ((0.5 * (adf["start0"] + adf["end0"])) - rs) / max(width, 1)
            adf = adf.assign(rel_pos=rel_pos)
            for ch_name, family in (("SAT", "CEN178"), ("REP", "ATHILA")):
                sub_c = adf[adf.known_family == family]
                cen_m = sub_c[(sub_c["rel_pos"] >= 0.30) & (sub_c["rel_pos"] <= 0.70)]
                edg_m = sub_c[(sub_c["rel_pos"] < 0.30) | (sub_c["rel_pos"] > 0.70)]
                if len(cen_m) and len(edg_m) and cen_m["bp"].sum() >= 5_000 and edg_m["bp"].sum() >= 5_000:
                    c_mean = float(np.average(cen_m["div_jc"], weights=cen_m["bp"]))
                    e_mean = float(np.average(edg_m["div_jc"], weights=edg_m["bp"]))
                    spatial_rows.append({
                        "sample": s,
                        "chrom": c,
                        "channel": ch_name,
                        "center_dJC": round(c_mean, 5),
                        "edge_dJC": round(e_mean, 5),
                        "delta_center_minus_edge": round(c_mean - e_mean, 5),
                        "center_bp": int(cen_m["bp"].sum()),
                        "edge_bp": int(edg_m["bp"].sum()),
                    })

        # Chr4 left-vs-right sub-array bipartition across main CEN178 array(s) (excluding isolated <50 kb crumbs upstream of 5S rDNA)
        if c == "Chr4" and len(adf):
            sat_only = adf[adf["known_family"] == "CEN178"].sort_values("start0").reset_index(drop=True)
            if len(sat_only):
                blocks = []
                for _, arow in sat_only.iterrows():
                    a0, b0, bp_v = int(arow["start0"]), int(arow["end0"]), int(arow["bp"])
                    if blocks and a0 - blocks[-1][1] <= 250_000:
                        blocks[-1] = (blocks[-1][0], max(blocks[-1][1], b0), blocks[-1][2] + bp_v)
                    else:
                        blocks.append((a0, b0, bp_v))
                major = [blk for blk in blocks if blk[2] >= 50_000] or blocks
                s_min, s_max = major[0][0], major[-1][1]
                mid_sat = 0.5 * (s_min + s_max)
                left_c, right_c = Counter(), Counter()
                for _, arow in sat_only.iterrows():
                    a0, b0, cl = int(arow["start0"]), int(arow["end0"]), str(arow["cluster"])
                    if b0 <= s_min or a0 >= s_max:
                        continue
                    left_c[cl] += _intersection(a0, b0, s_min, int(mid_sat))
                    right_c[cl] += _intersection(a0, b0, int(mid_sat), s_max)
                lt, rt = sum(left_c.values()), sum(right_c.values())
                all_k = set(left_c) | set(right_c)
                tv = 0.5 * sum(abs(left_c[k] / max(lt, 1) - right_c[k] / max(rt, 1)) for k in all_k) if lt and rt else 0.0
                left_5s = adf[adf.known_family == "5S_rDNA"]
                upstream = int((np.minimum(left_5s.end0, hull_s) - left_5s.start0).clip(lower=0).sum())
                chr4_rows.append({
                    "sample": s,
                    "n_published_CEN178_arrays": len(ivs),
                    "fiveS_before_first_published_bp": upstream,
                    "published_split": len(ivs) > 1,
                    "left_CEN178_bp": lt,
                    "right_CEN178_bp": rt,
                    "fiveS_rDNA_bp": r5_bp,
                    "left_dominant_cluster": left_c.most_common(1)[0][0] if lt else "",
                    "right_dominant_cluster": right_c.most_common(1)[0][0] if rt else "",
                    "bipartition_TV_asymmetry": round(tv, 4),
                })

        metrics_rows.append({
            "sample": s,
            "chrom": c,
            "refined_start0": rs,
            "refined_end0": re_,
            "core_bp": width,
            "n_published_CEN178_domains": len(ivs),
            "published_CEN178_bp": pub_bp,
            "domain_covered_bp": ov_bp,
            "domain_SAT_bp": sat_inside,
            "domain_CEN178_like_bp": cen_inside,
            "domain_SAT_recall": sat_inside / pub_bp,
            "domain_CEN178_like_recall": cen_inside / pub_bp,
            "CEN178_recall": round(ov_bp / max(pub_bp, 1), 4),
            "hull_IoU": round(hull_inter / max(hull_union, 1), 4),
            "SAT_bp": sat_bp,
            "CEN178_bp": cen178_bp,
            "fiveS_rDNA_bp": r5_bp,
            "REP_bp": rep_bp,
            "ATHILA_bp": ath_bp,
            "col0_curated_ATHILA_bp": col_cur_bp,
            "col0_REP_ATHILA_capture_pct": col_rep_ov,
        })

    pd.DataFrame(metrics_rows).to_csv(work / "arabidopsis_40chr_summary.tsv", sep="\t", index=False)
    pd.DataFrame(chr4_rows).to_csv(work / "arabidopsis_chr4_bipartition.tsv", sep="\t", index=False)
    pd.DataFrame(spatial_rows).to_csv(work / "arabidopsis_spatial_divergence.tsv", sep="\t", index=False)
    print(f"[OK] Arabidopsis 40-chromosome summaries written -> {work}")


# ==============================================================================
# 2. RICE 6-ACCESSION x 12-CHROMOSOME GAPLESS T2T PANGENOME (72 CENTROMERES)
# ==============================================================================
def summarize_rice() -> None:
    work = ANALYSES_ROOT / "rice_pan12"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    nip_ref = pd.read_csv(work / "nipponbare_12chr_references.tsv", sep="\t").set_index("chrom")

    panel = CENTATOM_ROOT / "examples/rice_t2t/evidence"
    library = work / "build-lib/centatom_lib.fa"
    metadata = work / "build-lib/centatom_lib_meta.tsv"
    templates = pd.read_csv(metadata, sep="\t")
    references = [record for record in read_fasta(panel / "CentO_GenBank.fa") if record[0] == "AF058902.1"]
    references.extend(read_fasta(panel / "CRR_GenBank.fa"))
    with TemporaryDirectory() as scratch:
        target = Path(scratch) / "reference.fa"
        write_fasta(references, target)
        hits = _hits(target, library, 9, 4, 25, 40, 100, 0.75, 0)
    evidence = []
    for template in templates.itertuples():
        hit = hits.get(template.lib_id, {})
        family = "Other_" + template.channel
        if hit.get("reference") == "AF058902.1":
            if template.channel == "SAT":
                family = "CentO"
        elif hit.get("matches", 0) >= 300 and template.channel == "REP":
            family = "CRR"
        evidence.append(dict(lib_id=template.lib_id, channel=template.channel, cluster=template.cluster,
                             period_bp=template.period_bp, archived_label=template.known_family, family=family, **hit))
    evidence = pd.DataFrame(evidence)
    evidence.to_csv(work / "template_evidence.tsv", sep="\t", index=False)
    families = evidence.set_index("lib_id").family
    sources = [SequenceSource("Nipponbare", row.Index, work / f"chroms/Nipponbare_{row.Index}.fa", row.Index,
                              min(row.cenh3_start0, row.cento_start0) - 100000,
                              max(row.cenh3_end0, row.cento_end0) + 100000) for row in nip_ref.itertuples()]
    outside = {}
    with TemporaryDirectory() as scratch:
        atomize_sources(sources, library, metadata, Path(scratch), threads=4, minimap2=MINIMAP2)
        for row in nip_ref.itertuples():
            atoms = pd.read_csv(Path(scratch) / f"atoms/Nipponbare_{row.Index}.atoms.tsv.gz", sep="\t")
            clipped = np.minimum(atoms.end0, row.cenh3_end0) - np.maximum(atoms.start0, row.cenh3_start0)
            inside = np.minimum(atoms.end0, min(row.cenh3_end0, row.cento_end0)) - np.maximum(atoms.start0, max(row.cenh3_start0, row.cento_start0))
            outside[row.Index] = (clipped.clip(lower=0) - inside.clip(lower=0)).groupby(atoms.lib_id.map(families)).sum()

    subspecies_map = {
        "Nipponbare": "japonica",
        "T197": "japonica",
        "ZS97": "indica",
        "MH63": "indica",
        "ZH8015": "indica",
        "93-11": "indica",
    }

    # 2a. All 12 Nipponbare chromosomes: CentO IoU vs CENH3 IoU & epigenetic spillover
    nip_rows = []
    for cnum in range(1, 13):
        ch = f"Chr{cnum}"
        r = ref_df[(ref_df["sample"] == "Nipponbare") & (ref_df["chrom"] == ch)].iloc[0]
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        nr = nip_ref.loc[ch]
        cs, ce = int(nr["cenh3_start0"]), int(nr["cenh3_end0"])
        os_, oe = int(nr["cento_start0"]), int(nr["cento_end0"])

        cenh3_inter = _intersection(rs, re_, cs, ce)
        cenh3_union = max(re_, ce) - min(rs, cs)
        cento_inter = _intersection(rs, re_, os_, oe)
        cento_union = max(re_, oe) - min(rs, os_)

        spillover_bp = max(0, (ce - cs) - _intersection(cs, ce, os_, oe))
        nip_rows.append({
            "chrom": ch,
            "refined_start0": rs,
            "refined_end0": re_,
            "pred_bp": re_ - rs,
            "cento_start0": os_,
            "cento_end0": oe,
            "cento_array_bp": oe - os_,
            "cento_copies": float(nr["cento_copies"]),
            "cenh3_start0": cs,
            "cenh3_end0": ce,
            "cenh3_domain_bp": ce - cs,
            "cenh3_non_cento_spillover_bp": spillover_bp,
            "minimum_outside_bp_by_length": max(0, ce - cs - (oe - os_)),
            **{f"outside_{family}_bp": int(outside[ch].get(family, 0)) for family in families.unique()},
            "cenh3_spillover_pct": round(100.0 * spillover_bp / max(ce - cs, 1), 2),
            "CentO_IoU": round(cento_inter / max(cento_union, 1), 4),
            "CentO_Recall": round(cento_inter / max(oe - os_, 1), 4),
            "CENH3_IoU": round(cenh3_inter / max(cenh3_union, 1), 4),
        })
    pd.DataFrame(nip_rows).to_csv(work / "nipponbare_12chr_dual_truth.tsv", sep="\t", index=False)

    # 2b. All 72 rice centromeres summary
    pan_rows = []
    for mode, folder in [("primary", work), ("guided", work / "chr9_guided")]:
        summary = pd.read_csv(folder / "atomize/atomize_summary.tsv", sep="\t")
        for record in summary.itertuples():
            sample, chrom = record.sample, record.chrom
            atoms = pd.read_csv(folder / f"atomize/atoms/{sample}_{chrom}.atoms.tsv.gz", sep="\t")
            assigned_family = atoms.lib_id.map(families)
            by_family = atoms.bp.groupby(assigned_family).sum()
            other_sat = atoms[assigned_family == "Other_SAT"].groupby("lib_id").bp.sum()
            sat_bp, rep_bp = record.sat_bp, record.rep_bp
            pan_rows.append({
                "sample": sample, "subspecies": subspecies_map[sample], "chrom": chrom, "call": mode,
                "refined_start0": record.start0, "refined_end0": record.end0, "core_bp": record.core_bp,
                "SAT_bp": sat_bp, "REP_bp": rep_bp,
                **{f"{family}_bp": int(by_family.get(family, 0)) for family in families.unique()},
                "dominant_other_SAT_template": other_sat.idxmax() if not other_sat.empty else None,
                "dominant_other_SAT_bp": other_sat.max() if not other_sat.empty else 0,
                "archived_label_CentO_bp": atoms.loc[atoms.known_family == "CentO", "bp"].sum(),
                "SAT_pct": round(100 * sat_bp / record.core_bp, 2), "REP_pct": round(100 * rep_bp / record.core_bp, 2),
                "median_SAT_dJC": atoms.loc[atoms.channel == "SAT", "div_jc"].median(),
                "median_REP_dJC": atoms.loc[atoms.channel == "REP", "div_jc"].median(),
            })
    pan = pd.DataFrame(pan_rows)
    pan[pan.call == "guided"].to_csv(work / "guided_summary.tsv", sep="\t", index=False)
    pan[pan.call == "primary"].to_csv(work / "rice_72chr_pangenome_summary.tsv", sep="\t", index=False)
    print(f"[OK] Rice 72-chromosome summaries written -> {work}")


# ==============================================================================
# 3. WHEAT 12-ACCESSION x 14-CHROMOSOME PANGENOME (168 CENTROMERES)
# ==============================================================================
def summarize_wheat() -> None:
    src = CENTATOM_ROOT / "examples/wheat_12acc_all14"
    out = ANALYSES_ROOT / "wheat_pan14_summaries"
    out.mkdir(parents=True, exist_ok=True)

    method = "div_hist_unit_l1"
    archived = pd.read_csv(src / "all14_chromosome_summary.tsv", sep="\t").set_index("chrom")
    stats = archived.filter(like=method).rename(columns=lambda name: name.removeprefix(method + "_"))
    stats["mantel_q"] = false_discovery_control(stats.mantel_p)
    stats["spearman_q"] = false_discovery_control(stats.spearman_p)
    stats.to_csv(out / "unit_l1_mantel.tsv", sep="\t")
    genes = np.load(GENE_DIST)
    with TemporaryDirectory() as scratch:
        compare_atoms(src / "atomize", Path(scratch), reference_samples="Zavitan,NU01905,NU01954",
                      gene_dist=GENE_DIST, homologous_only=True)
        matrices = np.load(Path(scratch) / "distance_matrices.npz")
        indices = {(sample, chrom): index for index, (sample, chrom) in enumerate(zip(matrices["core_samples"], matrices["core_chromosomes"]))}
        distances = matrices[method]
        per_chrom = []
        for chrom in genes["chromosomes"]:
            order = [indices[sample, chrom] for sample in genes["samples"]]
            per_chrom.append(distances[np.ix_(order, order)])
        current = pd.read_csv(Path(scratch) / "mantel_vs_gene.tsv", sep="\t")
        current = current[(current.method == method) & (current.gold == "D_gene_chr")].reset_index(drop=True)
        current["mantel_q"] = false_discovery_control(current.mantel_p)
        current["spearman_q"] = false_discovery_control(current.spearman_p)
        current.loc[len(current), ["chrom", "method", "gold", "n_samples", "n_pairs", "mantel_r", "spearman_rho", "mantel_p", "spearman_p", "permutations"]] = ["All", method, "D_gene_all", len(order), len(order)*(len(order)-1)//2, *_mantel(np.mean(per_chrom, axis=0), genes["D_gene_all"])]
        current.to_csv(out / "v120_unit_l1_mantel.tsv", sep="\t", index=False)
        flows = pd.read_csv(Path(scratch) / "turnover_by_cluster.tsv", sep="\t")
    meta = pd.read_csv(src / "build-lib/centatom_lib_meta.tsv", sep="\t").fillna({"known_family": ""})
    cereba = meta.known_family.eq("RLG_famc8.3").groupby(meta.cluster).all()
    flows["class"] = np.where(flows.cluster.map(cereba).eq(True), "Cereba", np.where(flows.cluster.str.startswith("REP"), "Other_REP", "SAT"))
    grouped = flows.groupby(["sample", "chrom", "class"])[["Creation_Mb", "Destruction_Mb"]].sum()
    grouped["net_Mb"] = grouped.Creation_Mb - grouped.Destruction_Mb
    grouped.to_csv(out / "v120_flows.tsv", sep="\t")

    # Precompute unnormalized physical Mb divergence histograms (20 bins 0..0.10) stacked by biological family for ALL 168 centromeres!
    bins = np.linspace(0.0, 0.10, 21)
    hist_rows = []
    for gz_p in sorted((src / "atomize/atoms").glob("*.atoms.tsv.gz")):
        stem = gz_p.name.replace(".atoms.tsv.gz", "")
        s, ch = stem.rsplit("_", 1)
        adf = pd.read_csv(gz_p, sep="\t")
        if not len(adf):
            continue
        djc_clipped = np.clip(adf["div_jc"].to_numpy(dtype=float), 0.0, 0.099999)
        b_idx = np.digitize(djc_clipped, bins) - 1
        adf = adf.assign(bin_idx=b_idx)

        def _cat_row(cl: str, kf: str, chn: str) -> str:
            if chn == "SAT" or cl.startswith("SAT"):
                return "SAT"
            if "RLG_famc8.3" in kf:
                return "Cereba_I" if cl == "REP_C_136" else "Cereba_II"
            if "RLG_famc8.2" in kf:
                return "Quinta"
            return "Other_REP"

        adf["subfamily"] = [
            _cat_row(str(c), str(f), str(ch_))
            for c, f, ch_ in zip(adf["cluster"], adf["known_family"].fillna(""), adf["channel"])
        ]
        grp = adf.groupby(["bin_idx", "subfamily"])["bp"].sum().unstack(fill_value=0)
        for bi in range(20):
            row_vals = grp.loc[bi] if bi in grp.index else {}
            hist_rows.append({
                "sample": s,
                "chrom": ch,
                "bin_idx": bi,
                "djc_left": round(float(bins[bi]), 4),
                "djc_right": round(float(bins[bi + 1]), 4),
                "Cereba_I_Mb": round(float(row_vals.get("Cereba_I", 0)) / 1e6, 5),
                "Cereba_II_Mb": round(float(row_vals.get("Cereba_II", 0)) / 1e6, 5),
                "Quinta_Mb": round(float(row_vals.get("Quinta", 0)) / 1e6, 5),
                "Other_REP_Mb": round(float(row_vals.get("Other_REP", 0)) / 1e6, 5),
                "SAT_Mb": round(float(row_vals.get("SAT", 0)) / 1e6, 5),
            })
    pd.DataFrame(hist_rows).to_csv(out / "wheat_168_unnormalized_djc_histograms.tsv", sep="\t", index=False)
    print(f"[OK] Wheat 168-centromere unnormalized divergence histograms written -> {out}")


# ==============================================================================
# 4. SOYBEAN 4-ACCESSION x 20-CHROMOSOME PANGENOME (80 CENTROMERES + ENCs)
# ==============================================================================
def summarize_soybean() -> None:
    work = ANALYSES_ROOT / "soybean_pan20"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    atom_sum = pd.read_csv(work / "atomize/atomize_summary.tsv", sep="\t").set_index(["sample", "chrom"])

    meta = pd.read_csv(work / "build-lib/centatom_lib_meta.tsv", sep="\t")
    periods = (91.5, 183, 273, 366, 413, 444, 549, 642, 732, 824, 915)
    similar = meta.period_bp.apply(lambda period: any(abs(period - expected) <= 6 for expected in periods))
    gm_clusters = set(meta.loc[(meta.channel == "SAT") & (similar | meta.known_family.str.contains("CentGm", na=False)), "cluster"])
    loci = pd.read_csv(work / "enc_vs_retained_summary.tsv", sep="\t")
    loci["role"] = loci.role.str.replace(r" \([\d.]+ Mb shift\)$", "", regex=True)
    for index, locus in loci.iterrows():
        atoms = pd.read_csv(work / f"enc_atomize/atoms/{locus.locus_id}_{locus.chrom}.atoms.tsv.gz", sep="\t")
        gm_bp = atoms.loc[atoms.cluster.isin(gm_clusters), "bp"].sum()
        loci.loc[index, "CentGm_like_bp"] = gm_bp
        loci.loc[index, "CentGm_like_pct"] = 100 * gm_bp / locus.span_bp
        loci.loc[index, "Other_SAT_bp"] = locus.SAT_bp - gm_bp
        loci.loc[index, "median_SAT_dJC"] = atoms.loc[atoms.channel == "SAT", "div_jc"].median()
    loci.to_csv(work / "soybean_loci.tsv", sep="\t", index=False)

    rows = []
    for _, r in ref_df.iterrows():
        s, c = str(r["sample"]), str(r["chrom"])
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        adf = pd.read_csv(work / f"atomize/atoms/{s}_{c}.atoms.tsv.gz", sep="\t")
        sat_bp = int(atom_sum.loc[(s, c), "sat_bp"])
        rep_bp = int(atom_sum.loc[(s, c), "rep_bp"])
        gm91_bp = int(adf[adf["known_family"].astype(str).str.contains("CentGm91", na=False)]["bp"].sum()) if len(adf) else 0
        gm92_bp = int(adf[adf["known_family"].astype(str).str.contains("CentGm92", na=False)]["bp"].sum()) if len(adf) else 0
        med_sat_djc = float(adf[adf["channel"] == "SAT"]["div_jc"].median()) if sat_bp > 0 else np.nan
        med_rep_djc = float(adf[adf["channel"] == "REP"]["div_jc"].median()) if rep_bp > 0 else np.nan
        rows.append({
            "sample": s,
            "chrom": c,
            "refined_start0": rs,
            "refined_end0": re_,
            "core_bp": re_ - rs,
            "SAT_bp": sat_bp,
            "CentGm_like_bp": adf.loc[adf.cluster.isin(gm_clusters), "bp"].sum(),
            "label_CentGm91_bp": gm91_bp,
            "label_CentGm92_bp": gm92_bp,
            "REP_bp": rep_bp,
            "SAT_pct": round(100.0 * sat_bp / max(re_ - rs, 1), 2),
            "REP_pct": round(100.0 * rep_bp / max(re_ - rs, 1), 2),
            "median_SAT_dJC": round(med_sat_djc, 4) if not np.isnan(med_sat_djc) else "",
            "median_REP_dJC": round(med_rep_djc, 4) if not np.isnan(med_rep_djc) else "",
        })
    pd.DataFrame(rows).to_csv(work / "soybean_80chr_pangenome_summary.tsv", sep="\t", index=False)
    print(f"[OK] Soybean 80-chromosome summary written -> {work}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="arabidopsis,rice,wheat,soybean")
    args = ap.parse_args()
    targets = {x.strip() for x in args.only.split(",") if x.strip()}
    if "arabidopsis" in targets:
        summarize_arabidopsis()
    if "rice" in targets:
        summarize_rice()
    if "wheat" in targets:
        summarize_wheat()
    if "soybean" in targets:
        summarize_soybean()


if __name__ == "__main__":
    main()
