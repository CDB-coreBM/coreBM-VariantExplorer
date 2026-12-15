"""
Clinical Interpretation & Cohort QC Analytics Engine for coreBM Variant Explorer.
Strict Zero Simulation Policy: all metrics are derived authentically from SQLite
case records and EPI2ME wf-human-variation pipeline artifacts (mosdepth, LongPhase).
"""

import glob
import gzip
import os
import statistics
from typing import Dict, Any, List, Optional, Tuple
import sqlite3

from .gene_catalog import search_genes
from .phasing_engine import PhasingEngine


CANONICAL_CHROMS_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]

# Tavtigian et al. (2018/2020) Calibrated ACMG/AMP Bayesian Point System
ACMG_CRITERIA_POINTS: Dict[str, int] = {
    "PVS1": 8,
    "PS1": 4, "PS2": 4, "PS3": 4, "PS4": 4,
    "PM1": 2, "PM2": 2, "PM3": 2, "PM4": 2, "PM5": 2, "PM6": 2,
    "PP1": 1, "PP2": 1, "PP3": 1, "PP4": 1, "PP5": 1,
    "BA1": -8,
    "BS1": -4, "BS2": -4, "BS3": -4, "BS4": -4,
    "BP1": -1, "BP2": -1, "BP3": -1, "BP4": -1, "BP5": -1, "BP6": -1, "BP7": -1,
}

# Flagship Long-Read Challenging Medical Genes (CMRG) & Pharmacogenomics Loci
CMRG_PGX_LOCI: List[Dict[str, Any]] = [
    {"gene": "CYP2D6", "category": "Pharmacogenomics (CPIC 1A)", "chrom": "chr22", "start": 42125000, "end": 42145000, "clinical_focus": "Tamoxifen, Codeine, Tramadol, SSRIs, Metoprolol metabolism (paralog CYP2D7)"},
    {"gene": "SMN1", "category": "Challenging Medical Gene (SMA)", "chrom": "chr5", "start": 70924941, "end": 70953015, "clinical_focus": "Spinal Muscular Atrophy copy number & silent 2+0 carrier phasing (paralog SMN2)"},
    {"gene": "GBA1", "category": "Challenging Medical Gene (Gaucher/PD)", "chrom": "chr1", "start": 155234452, "end": 155244699, "clinical_focus": "Gaucher disease & Parkinson risk; resolves GBAP1 pseudogene conversions"},
    {"gene": "PKD1", "category": "Challenging Medical Gene (ADPKD)", "chrom": "chr16", "start": 2088708, "end": 2135898, "clinical_focus": "Autosomal Dominant Polycystic Kidney Disease (exons 1–33 duplicated region)"},
    {"gene": "HBA1", "category": "Challenging Medical Gene (Thalassemia)", "chrom": "chr16", "start": 176680, "end": 177522, "clinical_focus": "Alpha-thalassemia tandem deletions (-α3.7, -α4.2, --SEA) with HBA2"},
    {"gene": "HBA2", "category": "Challenging Medical Gene (Thalassemia)", "chrom": "chr16", "start": 172876, "end": 173710, "clinical_focus": "Alpha-thalassemia paralogous locus (long-read phasing & SV resolution)"},
    {"gene": "FMR1", "category": "Repeat Expansion & Methylation", "chrom": "chrX", "start": 147911919, "end": 147951125, "clinical_focus": "Fragile X Syndrome: CGG repeat sizing + 5mC promoter hypermethylation"},
]


def resolve_case_epi2me_dir(case_id: int, conn: sqlite3.Connection) -> Optional[str]:
    """Infers the local EPI2ME output directory for a case from its registered sample_files."""
    cur = conn.cursor()
    cur.execute("SELECT file_path FROM sample_files WHERE case_id = ?", (case_id,))
    for row in cur.fetchall():
        p = row["file_path"]
        if not p:
            continue
        if not os.path.isabs(p):
            base = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
            p = os.path.join(base, p)
        if os.path.isfile(p):
            d = os.path.dirname(p)
            # Verify it looks like an EPI2ME output dir or contains mosdepth/haploblocks
            if any(
                glob.glob(os.path.join(d, pat))
                for pat in ("*.mosdepth.summary.txt", "*.haploblocks.gtf", "*.regions.bed.gz", "*.stats.json")
            ):
                return d
    return None


def get_cohort_qc_distributions(case_id: int, conn: sqlite3.Connection) -> Dict[str, Any]:
    """
    Computes authentic cohort QC distributions across all cases in SQLite and locates
    the active case's exact position, rank, and percentile for each metric.
    """
    cur = conn.cursor()
    cur.execute("""
        SELECT id, case_id, sample_name, mean_depth, yield_gb, n50, q_score, ti_tv_ratio, mapped_reads_pct
        FROM cases
        ORDER BY id ASC
    """)
    all_cases = [dict(r) for r in cur.fetchall()]
    active = next((c for c in all_cases if c["id"] == case_id), None)

    metric_specs = [
        {"key": "mean_depth", "label": "Mean Coverage", "unit": "x", "threshold": 20.0, "threshold_label": "Clinical WGS Floor (20x)"},
        {"key": "yield_gb", "label": "Total Yield", "unit": "Gb", "threshold": 60.0, "threshold_label": "Target 20x Yield (60 Gb)"},
        {"key": "n50", "label": "Read Length N50", "unit": "bp", "threshold": 10000.0, "threshold_label": "Long-Read Target (10 kb)"},
        {"key": "q_score", "label": "Mean Q-Score", "unit": "Q", "threshold": 20.0, "threshold_label": "Q20+ Fidelity"},
    ]

    distributions: List[Dict[str, Any]] = []
    for spec in metric_specs:
        k = spec["key"]
        points = []
        for c in all_cases:
            val = c.get(k)
            if val is not None and float(val) > 0:
                points.append({
                    "id": c["id"],
                    "case_id": c["case_id"],
                    "sample_name": c["sample_name"] or c["case_id"],
                    "value": round(float(val), 2),
                    "is_active": c["id"] == case_id,
                })

        active_val = None
        if active and active.get(k) is not None and float(active.get(k) or 0) > 0:
            active_val = round(float(active[k]), 2)

        vals = sorted([p["value"] for p in points])
        median_val = round(statistics.median(vals), 2) if vals else None
        mean_val = round(statistics.mean(vals), 2) if vals else None

        percentile = None
        rank = None
        if active_val is not None and vals:
            leq = sum(1 for v in vals if v <= active_val)
            percentile = round((leq / len(vals)) * 100.0, 1)
            rank = sum(1 for v in vals if v > active_val) + 1

        distributions.append({
            "key": k,
            "label": spec["label"],
            "unit": spec["unit"],
            "threshold": spec["threshold"],
            "threshold_label": spec["threshold_label"],
            "cohort_size": len(points),
            "active_value": active_val,
            "cohort_median": median_val,
            "cohort_mean": mean_val,
            "percentile": percentile,
            "rank": rank,
            "points": points,
        })

    return {
        "total_cases_in_db": len(all_cases),
        "distributions": distributions,
    }


def parse_mosdepth_chrom_summary(sample_dir: Optional[str]) -> Dict[str, Any]:
    """Parses *.mosdepth.summary.txt for authentic per-chromosome depth & normalized ploidy ratios."""
    if not sample_dir:
        return {"available": False, "chromosomes": [], "autosomal_median": None}

    matches = sorted(glob.glob(os.path.join(sample_dir, "*.mosdepth.summary.txt")))
    if not matches:
        return {"available": False, "chromosomes": [], "autosomal_median": None}

    by_chrom: Dict[str, Dict[str, Any]] = {}
    with open(matches[0], "r", encoding="utf-8", errors="ignore") as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            chrom = parts[0]
            if chrom.endswith("_region") or chrom == "total":
                continue
            norm_c = chrom if chrom.startswith("chr") else f"chr{chrom}"
            if norm_c not in CANONICAL_CHROMS_ORDER:
                continue
            try:
                by_chrom[norm_c] = {
                    "chrom": norm_c,
                    "length": int(parts[1]),
                    "mean_depth": round(float(parts[3]), 2),
                    "min_depth": int(float(parts[4])),
                    "max_depth": int(float(parts[5])),
                }
            except ValueError:
                continue

    ordered = [by_chrom[c] for c in CANONICAL_CHROMS_ORDER if c in by_chrom]
    autosomal_depths = [
        x["mean_depth"] for x in ordered
        if x["chrom"] not in ("chrX", "chrY", "chrM") and x["mean_depth"] > 0
    ]
    auto_med = round(statistics.median(autosomal_depths), 2) if autosomal_depths else None

    for item in ordered:
        if auto_med and auto_med > 0:
            item["norm_ratio"] = round(item["mean_depth"] / auto_med, 2)
        else:
            item["norm_ratio"] = None

    return {
        "available": len(ordered) > 0,
        "source_file": os.path.basename(matches[0]),
        "autosomal_median": auto_med,
        "chromosomes": ordered,
    }


def parse_haploblocks_metrics(sample_dir: Optional[str], case_id: int, conn: sqlite3.Connection) -> Dict[str, Any]:
    """Computes authentic LongPhase haplotype block N50, max block, and % phased heterozygous SNVs."""
    cur = conn.cursor()
    cur.execute("""
        SELECT
            COUNT(*) as total_snv,
            SUM(CASE WHEN phase_set IS NOT NULL AND phase_set != '' THEN 1 ELSE 0 END) as phased_snv,
            SUM(CASE WHEN genotype IN ('0/1', '1/0', '0|1', '1|0') THEN 1 ELSE 0 END) as het_snv,
            SUM(CASE WHEN genotype IN ('0|1', '1|0') THEN 1 ELSE 0 END) as phased_het_snv
        FROM variants_snv
        WHERE case_id = ?
    """, (case_id,))
    row = dict(cur.fetchone())
    het_total = row.get("het_snv") or 0
    phased_het = row.get("phased_het_snv") or 0
    phased_het_pct = round((phased_het / het_total) * 100.0, 1) if het_total > 0 else None

    block_lengths: List[int] = []
    gtf_source = None
    if sample_dir:
        matches = sorted(glob.glob(os.path.join(sample_dir, "*.haploblocks.gtf")))
        if matches:
            gtf_source = os.path.basename(matches[0])
            with open(matches[0], "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split("\t")
                    if len(parts) < 5:
                        continue
                    try:
                        blen = int(parts[4]) - int(parts[3])
                        if blen > 0:
                            block_lengths.append(blen)
                    except ValueError:
                        continue

    n50_bp = None
    max_block_bp = None
    total_phased_bp = None
    if block_lengths:
        block_lengths.sort(reverse=True)
        total_phased_bp = sum(block_lengths)
        max_block_bp = block_lengths[0]
        half = total_phased_bp / 2.0
        running = 0
        for bl in block_lengths:
            running += bl
            if running >= half:
                n50_bp = bl
                break

    return {
        "available": bool(block_lengths) or phased_het_pct is not None,
        "source_file": gtf_source,
        "total_blocks": len(block_lengths),
        "phase_block_n50_bp": n50_bp,
        "phase_block_n50_kb": round(n50_bp / 1000.0, 1) if n50_bp else None,
        "max_block_mb": round(max_block_bp / 1e6, 2) if max_block_bp else None,
        "total_phased_gb": round(total_phased_bp / 1e9, 2) if total_phased_bp else None,
        "phased_het_pct": phased_het_pct,
        "phased_snv_count": row.get("phased_snv") or 0,
    }


def compute_panel_coverage_audit(
    case_id: int,
    panel_genes: List[str],
    conn: sqlite3.Connection,
) -> Dict[str, Any]:
    """
    Computes authentic ISO 15189 per-gene coverage & sensitivity audit (% >=15x, % >=20x, % >=30x)
    from mosdepth *.regions.bed.gz and *.thresholds.bed.gz in the case's EPI2ME directory.
    """
    sample_dir = resolve_case_epi2me_dir(case_id, conn)
    if not sample_dir:
        return {"available": False, "message": "No mosdepth coverage files registered for this case.", "genes": []}

    regions_files = sorted(glob.glob(os.path.join(sample_dir, "*.regions.bed.gz")))
    thresh_files = sorted(glob.glob(os.path.join(sample_dir, "*.thresholds.bed.gz")))
    if not regions_files and not thresh_files:
        return {"available": False, "message": "mosdepth regions/thresholds BED files not found in EPI2ME directory.", "genes": []}

    # Resolve GRCh38 coordinates for each gene in the panel
    gene_targets: List[Dict[str, Any]] = []
    targets_by_chrom: Dict[str, List[Dict[str, Any]]] = {}
    for g in panel_genes[:250]:
        sym = str(g).strip().upper()
        if not sym:
            continue
        matches = search_genes(sym, limit=5)
        exact = next((m for m in matches if m.get("symbol", "").upper() == sym), None)
        if exact:
            entry = {
                "gene_symbol": exact["symbol"],
                "chrom": exact["chrom"],
                "start": int(exact["start"]),
                "end": int(exact["end"]),
                "depths": [],
                "span_bp": 0,
                "bp_15x": 0,
                "bp_20x": 0,
                "bp_30x": 0,
            }
            gene_targets.append(entry)
            targets_by_chrom.setdefault(exact["chrom"], []).append(entry)

    if not gene_targets:
        return {"available": True, "genes": [], "summary": {"total": 0, "pass_20x": 0, "borderline": 0, "low": 0}}

    # 1. Stream *.regions.bed.gz once for mean/min depth per gene
    if regions_files:
        with gzip.open(regions_files[0], "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 4:
                    continue
                c = parts[0]
                cands = targets_by_chrom.get(c)
                if not cands:
                    continue
                try:
                    s = int(parts[1])
                    e = int(parts[2])
                    d = float(parts[3])
                except ValueError:
                    continue
                for t in cands:
                    if e >= t["start"] and s <= t["end"]:
                        t["depths"].append(d)

    # 2. Stream *.thresholds.bed.gz once for exact % >=15x, >=20x, >=30x
    if thresh_files:
        with gzip.open(thresh_files[0], "rt", encoding="utf-8", errors="ignore") as f:
            header_cols = []
            idx_15 = idx_20 = idx_30 = -1
            for line in f:
                if line.startswith("#"):
                    header_cols = [h.strip().upper() for h in line.lstrip("#").strip().split("\t")]
                    if "15X" in header_cols: idx_15 = header_cols.index("15X")
                    if "20X" in header_cols: idx_20 = header_cols.index("20X")
                    if "30X" in header_cols: idx_30 = header_cols.index("30X")
                    continue
                parts = line.split("\t")
                if len(parts) < 5:
                    continue
                c = parts[0]
                cands = targets_by_chrom.get(c)
                if not cands:
                    continue
                try:
                    s = int(parts[1])
                    e = int(parts[2])
                except ValueError:
                    continue
                bin_len = max(1, e - s)
                for t in cands:
                    if e >= t["start"] and s <= t["end"]:
                        t["span_bp"] += bin_len
                        if idx_15 >= 0 and idx_15 < len(parts):
                            t["bp_15x"] += int(parts[idx_15])
                        if idx_20 >= 0 and idx_20 < len(parts):
                            t["bp_20x"] += int(parts[idx_20])
                        if idx_30 >= 0 and idx_30 < len(parts):
                            t["bp_30x"] += int(parts[idx_30])

    results = []
    pass_cnt = borderline_cnt = low_cnt = 0
    for t in gene_targets:
        mean_d = round(sum(t["depths"]) / len(t["depths"]), 1) if t["depths"] else 0.0
        min_d = round(min(t["depths"]), 1) if t["depths"] else 0.0
        pct_15 = round(min(100.0, (t["bp_15x"] / t["span_bp"]) * 100.0), 1) if t["span_bp"] > 0 else None
        pct_20 = round(min(100.0, (t["bp_20x"] / t["span_bp"]) * 100.0), 1) if t["span_bp"] > 0 else None
        pct_30 = round(min(100.0, (t["bp_30x"] / t["span_bp"]) * 100.0), 1) if t["span_bp"] > 0 else None

        if mean_d >= 20.0 and (pct_20 is None or pct_20 >= 80.0):
            qc_status = "Pass (>=20x)"
            pass_cnt += 1
        elif mean_d >= 15.0:
            qc_status = "Borderline (15-20x)"
            borderline_cnt += 1
        else:
            qc_status = "Low Coverage (<15x)"
            low_cnt += 1

        results.append({
            "gene_symbol": t["gene_symbol"],
            "chrom": t["chrom"],
            "start": t["start"],
            "end": t["end"],
            "mean_depth": mean_d,
            "min_depth": min_d,
            "pct_15x": pct_15,
            "pct_20x": pct_20,
            "pct_30x": pct_30,
            "qc_status": qc_status,
        })

    # Sort lowest coverage first so clinical blind spots appear immediately at the top
    results.sort(key=lambda r: (r["mean_depth"], r["gene_symbol"]))
    return {
        "available": True,
        "summary": {
            "total": len(results),
            "pass_20x": pass_cnt,
            "borderline": borderline_cnt,
            "low": low_cnt,
        },
        "genes": results,
    }


def compute_multi_hit_genes(case_id: int, conn: sqlite3.Connection) -> Dict[str, Any]:
    """
    Integrated Multi-Hit & Compound Heterozygosity detector across SNV, SV, 5mC Methylation, and STR.
    Flags genes with >=2 hits (either phased in-trans SNVs or cross-modal second hits such as SNV + SV/5mC).
    """
    cur = conn.cursor()

    # 1. Clinically relevant SNVs (Pathogenic, Likely Pathogenic, VUS)
    cur.execute("""
        SELECT * FROM variants_snv
        WHERE case_id = ?
          AND gene_symbol IS NOT NULL AND gene_symbol != ''
          AND acmg_class IN ('Pathogenic', 'Likely Pathogenic', 'VUS')
    """, (case_id,))
    snvs = [dict(r) for r in cur.fetchall()]

    # Run authentic PhasingEngine for SNV-SNV compound heterozygosity
    phased_pairs = PhasingEngine.evaluate_compound_heterozygosity(snvs)

    gene_hits: Dict[str, Dict[str, Any]] = {}

    def _ensure(g: str, chrom: str, pos: int):
        g_up = g.strip().upper()
        if g_up not in gene_hits:
            gene_hits[g_up] = {
                "gene_symbol": g_up,
                "chrom": chrom,
                "pos": pos,
                "snvs": [],
                "svs": [],
                "methylation": [],
                "repeats": [],
                "phase_summary": None,
            }
        return gene_hits[g_up]

    for v in snvs:
        entry = _ensure(v["gene_symbol"], v["chrom"], v["pos"])
        entry["snvs"].append({
            "id": v["id"],
            "label": f"{v.get('hgvs_p') or v.get('hgvs_c') or (v['ref'] + '>' + v['alt'])} ({v['acmg_class']})",
            "acmg_class": v["acmg_class"],
            "genotype": v.get("genotype"),
            "haplotype": v.get("haplotype"),
            "phase_set": v.get("phase_set"),
        })

    # 2. Clinically significant SVs
    cur.execute("""
        SELECT * FROM variants_sv
        WHERE case_id = ?
          AND acmg_sv_class IN ('Pathogenic', 'Likely Pathogenic')
          AND genes_affected IS NOT NULL AND genes_affected != '' AND genes_affected != 'Intergenic'
    """, (case_id,))
    for sv in [dict(r) for r in cur.fetchall()]:
        genes = [g.strip() for g in str(sv["genes_affected"]).split(",") if g.strip()]
        if len(genes) > 15:
            continue  # Skip megabase multi-gene CNVs from noisy per-gene second-hit pairing
        for g in genes:
            entry = _ensure(g, sv["chrom"], sv["start"])
            entry["svs"].append({
                "id": sv["id"],
                "label": f"{sv['sv_type']} ({abs(int(sv.get('sv_len') or 0)):,} bp, {sv['acmg_sv_class']})",
                "sv_type": sv["sv_type"],
                "acmg_sv_class": sv["acmg_sv_class"],
            })

    # 3. Altered Methylation (Hypermethylated or Loss of Imprinting)
    cur.execute("""
        SELECT * FROM methylation_regions
        WHERE case_id = ?
          AND gene_symbol IS NOT NULL AND gene_symbol != ''
          AND (status LIKE '%Hypermethylated%' OR status LIKE '%Loss of Imprinting%')
    """, (case_id,))
    for m in [dict(r) for r in cur.fetchall()]:
        entry = _ensure(m["gene_symbol"], m["chrom"], m["start"])
        entry["methylation"].append({
            "id": m["id"],
            "label": f"5mC {m.get('percent_modified', 0):.1f}% ({m.get('status')})",
            "percent_modified": m.get("percent_modified"),
        })

    # 4. Expanded Tandem Repeats (Pathogenic / Premutation / Carrier)
    cur.execute("""
        SELECT * FROM tandem_repeats
        WHERE case_id = ?
          AND (status LIKE '%Pathogenic%' OR status LIKE '%Premutation%' OR status LIKE '%Carrier%' OR status LIKE '%Full%')
    """, (case_id,))
    for r in [dict(row) for row in cur.fetchall()]:
        entry = _ensure(r["gene_symbol"], r.get("chrom") or "", r.get("start") or 0)
        entry["repeats"].append({
            "id": r["id"],
            "label": f"STR {r.get('motif')} ({r.get('allele_1_count')}/{r.get('allele_2_count')} copies, {r.get('status')})",
        })

    # Attach phased compound-het diagnosis if present
    phased_by_gene = {str(p.get("gene_symbol", "")).upper(): p for p in phased_pairs}

    multi_hits = []
    for g_up, info in gene_hits.items():
        modalities = []
        if info["snvs"]: modalities.append("SNV")
        if info["svs"]: modalities.append("SV")
        if info["methylation"]: modalities.append("5mC")
        if info["repeats"]: modalities.append("STR")
        total_events = len(info["snvs"]) + len(info["svs"]) + len(info["methylation"]) + len(info["repeats"])

        if total_events < 2:
            continue

        ph = phased_by_gene.get(g_up)
        has_path = any(x["acmg_class"] in ("Pathogenic", "Likely Pathogenic") for x in info["snvs"]) or bool(info["svs"]) or bool(info["methylation"]) or bool(info["repeats"])
        if len(modalities) >= 2:
            hit_type = f"Cross-Modal Second Hit ({' + '.join(modalities)})"
            priority = 1 if has_path else 2
        elif ph:
            hit_type = ph.get("phase_configuration") or "Phased Compound Het"
            info["phase_summary"] = ph.get("clinical_interpretation")
            priority = 1 if "Trans" in hit_type else 2
        else:
            hit_type = f"Multiple SNVs ({len(info['snvs'])} variants)"
            priority = 2 if has_path else 3

        multi_hits.append({
            "gene_symbol": info["gene_symbol"],
            "chrom": info["chrom"],
            "pos": info["pos"],
            "modalities": modalities,
            "hit_type": hit_type,
            "priority": priority,
            "total_events": total_events,
            "snvs": info["snvs"][:5],
            "svs": info["svs"][:5],
            "methylation": info["methylation"][:3],
            "repeats": info["repeats"][:3],
            "phase_summary": info["phase_summary"],
        })

    multi_hits.sort(key=lambda x: (x["priority"], -len(x["modalities"]), -x["total_events"], x["gene_symbol"]))
    return {
        "total_multi_hit_genes": len(multi_hits),
        "phased_compound_het_count": len(phased_pairs),
        "genes": multi_hits[:40],
    }


def compute_cmrg_pgx_summary(case_id: int, conn: sqlite3.Connection) -> List[Dict[str, Any]]:
    """Summarizes authentic SNV, SV/CNV, Phasing, and 5mC status across flagship CMRG & PGx loci."""
    cur = conn.cursor()
    summary = []
    for locus in CMRG_PGX_LOCI:
        g = locus["gene"]
        cur.execute("""
            SELECT COUNT(*) as cnt,
                   SUM(CASE WHEN acmg_class IN ('Pathogenic', 'Likely Pathogenic') THEN 1 ELSE 0 END) as path_cnt,
                   SUM(CASE WHEN phase_set IS NOT NULL AND phase_set != '' THEN 1 ELSE 0 END) as phased_cnt
            FROM variants_snv WHERE case_id = ? AND UPPER(gene_symbol) = ?
        """, (case_id, g))
        s_row = dict(cur.fetchone())

        cur.execute("""
            SELECT COUNT(*) as cnt,
                   GROUP_CONCAT(DISTINCT sv_type) as types
            FROM variants_sv WHERE case_id = ? AND genes_affected LIKE ?
        """, (case_id, f"%{g}%"))
        sv_row = dict(cur.fetchone())

        cur.execute("""
            SELECT percent_modified, status FROM methylation_regions
            WHERE case_id = ? AND UPPER(gene_symbol) = ? LIMIT 1
        """, (case_id, g))
        m_row = cur.fetchone()

        cur.execute("""
            SELECT allele_1_count, allele_2_count, status FROM tandem_repeats
            WHERE case_id = ? AND UPPER(gene_symbol) = ? LIMIT 1
        """, (case_id, g))
        r_row = cur.fetchone()

        summary.append({
            "gene": g,
            "category": locus["category"],
            "chrom": locus["chrom"],
            "start": locus["start"],
            "end": locus["end"],
            "clinical_focus": locus["clinical_focus"],
            "snv_count": s_row.get("cnt") or 0,
            "pathogenic_snv_count": s_row.get("path_cnt") or 0,
            "phased_snv_count": s_row.get("phased_cnt") or 0,
            "sv_count": sv_row.get("cnt") or 0,
            "sv_types": sv_row.get("types") or "",
            "methylation_pct": m_row["percent_modified"] if m_row else None,
            "methylation_status": m_row["status"] if m_row else None,
            "repeat_summary": f"{r_row['allele_1_count']}/{r_row['allele_2_count']} ({r_row['status']})" if r_row else None,
        })
    return summary


def calculate_acmg_bayesian_points(criteria_codes: List[str]) -> Tuple[int, str, List[str]]:
    """
    Computes Tavtigian (2018/2020) Bayesian ACMG/AMP points from selected criteria codes
    and maps to the 5-tier clinical classification.
    """
    valid = []
    seen = set()
    points = 0
    for raw in criteria_codes:
        code = str(raw).strip().upper()
        if code in ACMG_CRITERIA_POINTS and code not in seen:
            seen.add(code)
            valid.append(code)
            points += ACMG_CRITERIA_POINTS[code]

    if "BA1" in seen or points <= -7:
        acmg_class = "Benign"
    elif points <= -1:
        acmg_class = "Likely Benign"
    elif points >= 10:
        acmg_class = "Pathogenic"
    elif points >= 6:
        acmg_class = "Likely Pathogenic"
    else:
        acmg_class = "VUS"

    return points, acmg_class, valid


_MANE_CACHE_MEM: Dict[str, Any] = {}
_MANE_LOCAL_CATALOG: Optional[Dict[str, Any]] = None


def _load_mane_local_catalog() -> Dict[str, Any]:
    """Lazily loads the bundled NCBI MANE GRCh38 v1.5 exon catalog (19,229 genes, 203k exons)."""
    global _MANE_LOCAL_CATALOG
    if _MANE_LOCAL_CATALOG is not None:
        return _MANE_LOCAL_CATALOG
    import json as _json
    cat_path = os.path.join(os.path.dirname(__file__), "data", "mane_grch38_exons.json.gz")
    if not os.path.isfile(cat_path):
        _MANE_LOCAL_CATALOG = {}
        return _MANE_LOCAL_CATALOG
    try:
        with gzip.open(cat_path, "rt", encoding="utf-8") as f:
            raw = _json.load(f)
        _MANE_LOCAL_CATALOG = raw.get("genes") or {}
    except Exception:
        _MANE_LOCAL_CATALOG = {}
    return _MANE_LOCAL_CATALOG


def _mane_cache_path() -> str:
    return os.path.join(os.path.dirname(__file__), "data", "mane_exon_cache.json")


def fetch_mane_transcript_exons(gene_symbol: str) -> Optional[Dict[str, Any]]:
    """
    Retrieves MANE Select (and MANE Plus Clinical if present) transcript exon coordinates
    for a human GRCh38 gene symbol. Uses the bundled NCBI MANE v1.5 catalog (instant, offline)
    first, falling back to Ensembl REST API and CANONICAL_GENE_MODELS for non-MANE genes.
    """
    import json as _json
    import urllib.request
    import urllib.error

    sym = (gene_symbol or "").strip().upper()
    if not sym:
        return None

    if sym in _MANE_CACHE_MEM:
        return _MANE_CACHE_MEM[sym]

    # 0. Instant local lookup in bundled NCBI MANE GRCh38 v1.5 catalog (19,229 genes)
    local_cat = _load_mane_local_catalog()
    entry = local_cat.get(sym)
    if entry:
        chrom, strand, tx_entries = entry[0], int(entry[1]), entry[2]
        selected = []
        all_starts, all_ends = [], []
        for refseq_id, ens_id, mane_code, ex_coords in tx_entries:
            exons = [
                {
                    "exon_number": idx + 1,
                    "exon_id": f"{refseq_id}_ex{idx + 1}",
                    "start": int(s),
                    "end": int(e),
                    "length": max(1, int(e) - int(s) + 1),
                }
                for idx, (s, e) in enumerate(ex_coords)
            ]
            t_start = min(e["start"] for e in exons)
            t_end = max(e["end"] for e in exons)
            all_starts.append(t_start)
            all_ends.append(t_end)
            selected.append({
                "transcript_id": ens_id or refseq_id,
                "refseq_id": refseq_id,
                "mane_type": "MANE Plus Clinical" if mane_code == 1 else "MANE Select",
                "start": t_start,
                "end": t_end,
                "exon_count": len(exons),
                "exons": exons,
            })
        if selected:
            res_local = {
                "gene_symbol": sym,
                "chrom": chrom,
                "strand": strand,
                "start": min(all_starts),
                "end": max(all_ends),
                "source": "NCBI MANE GRCh38 v1.5 (Local)",
                "transcripts": selected,
            }
            _MANE_CACHE_MEM[sym] = res_local
            return res_local

    cpath = _mane_cache_path()
    disk_cache: Dict[str, Any] = {}
    if os.path.isfile(cpath):
        try:
            with open(cpath, "r", encoding="utf-8") as f:
                disk_cache = _json.load(f)
            if sym in disk_cache:
                _MANE_CACHE_MEM[sym] = disk_cache[sym]
                return disk_cache[sym]
        except Exception:
            disk_cache = {}

    # 1. Try Ensembl GRCh38 REST API for authoritative MANE Select / MANE Plus Clinical
    result: Optional[Dict[str, Any]] = None
    try:
        url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{sym}?expand=1;mane=1"
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "coreBM-VariantExplorer/1.6"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            payload = _json.loads(resp.read().decode("utf-8"))

        raw_chrom = str(payload.get("seq_region_name") or "")
        chrom = raw_chrom if raw_chrom.startswith("chr") else f"chr{raw_chrom}"
        strand = int(payload.get("strand") or 1)
        transcripts_raw = payload.get("Transcript") or []

        def _build_tx(tr_obj, mane_lbl, refseq_val):
            raw_exons = tr_obj.get("Exon") or []
            raw_exons.sort(key=lambda e: int(e["start"]), reverse=(strand == -1))
            exons_list = [
                {
                    "exon_number": idx + 1,
                    "exon_id": e.get("id", f"Exon_{idx + 1}"),
                    "start": int(e["start"]),
                    "end": int(e["end"]),
                    "length": max(1, int(e["end"]) - int(e["start"]) + 1),
                }
                for idx, e in enumerate(raw_exons)
            ]
            return {
                "transcript_id": tr_obj.get("id", ""),
                "refseq_id": refseq_val,
                "mane_type": mane_lbl,
                "start": int(tr_obj.get("start") or payload.get("start") or 0),
                "end": int(tr_obj.get("end") or payload.get("end") or 0),
                "exon_count": len(exons_list),
                "exons": exons_list,
            }

        selected = []
        for tr in transcripts_raw:
            mane_list = tr.get("MANE") or []
            mane_type = None
            refseq_id = None
            if isinstance(mane_list, list) and mane_list:
                for m in mane_list:
                    m_type = str(m.get("type") or "")
                    if "MANE_Select" in m_type or "Select" in m_type:
                        mane_type = "MANE Select"
                        refseq_id = m.get("refseq_match") or m.get("id")
                    elif "Plus_Clinical" in m_type:
                        mane_type = "MANE Plus Clinical"
                        refseq_id = m.get("refseq_match") or m.get("id")
            if not mane_type and tr.get("is_canonical"):
                mane_type = "Canonical (Ensembl)"

            if mane_type:
                selected.append(_build_tx(tr, mane_type, refseq_id))

        # Fallback to longest transcript with exons if neither MANE nor is_canonical was flagged
        if not selected and transcripts_raw:
            with_exons = [t for t in transcripts_raw if t.get("Exon")]
            if with_exons:
                longest = max(with_exons, key=lambda t: len(t.get("Exon") or []))
                selected.append(_build_tx(longest, "Primary Transcript (Ensembl)", None))

        # Sort so MANE Select is first, MANE Plus Clinical second
        priority_map = {"MANE Select": 0, "MANE Plus Clinical": 1, "Canonical (Ensembl)": 2}
        selected.sort(key=lambda x: priority_map.get(x["mane_type"], 3))
        if any(t["mane_type"] == "MANE Select" for t in selected):
            selected = [t for t in selected if t["mane_type"] in ("MANE Select", "MANE Plus Clinical")]

        if selected:
            result = {
                "gene_symbol": payload.get("display_name") or sym,
                "chrom": chrom,
                "strand": strand,
                "start": int(payload.get("start") or 0),
                "end": int(payload.get("end") or 0),
                "source": "Ensembl GRCh38 (MANE)",
                "transcripts": selected,
            }
    except Exception:
        result = None

    # 2. Fallback to built-in CANONICAL_GENE_MODELS if offline
    if not result:
        try:
            from .igv_manager import CANONICAL_GENE_MODELS
            g_mod = CANONICAL_GENE_MODELS.get(sym)
            if g_mod and g_mod.get("exons"):
                ex_list = [
                    {
                        "exon_number": idx + 1,
                        "exon_id": f"{sym}_ex{idx + 1}",
                        "start": int(s),
                        "end": int(e),
                        "length": max(1, int(e) - int(s) + 1),
                    }
                    for idx, (s, e) in enumerate(g_mod["exons"])
                ]
                result = {
                    "gene_symbol": sym,
                    "chrom": g_mod["chrom"],
                    "strand": 1 if g_mod.get("strand", "+") == "+" else -1,
                    "start": int(g_mod["start"]),
                    "end": int(g_mod["end"]),
                    "source": "Local Canonical RefSeq Model",
                    "transcripts": [{
                        "transcript_id": g_mod.get("transcript", "RefSeq Canonical"),
                        "refseq_id": g_mod.get("transcript"),
                        "mane_type": "MANE Select (Local)",
                        "start": int(g_mod["start"]),
                        "end": int(g_mod["end"]),
                        "exon_count": len(ex_list),
                        "exons": ex_list,
                    }],
                }
        except Exception:
            result = None

    if result:
        _MANE_CACHE_MEM[sym] = result
        try:
            disk_cache[sym] = result
            os.makedirs(os.path.dirname(cpath), exist_ok=True)
            with open(cpath, "w", encoding="utf-8") as f:
                _json.dump(disk_cache, f)
        except Exception:
            pass

    return result


def _compute_exons_depth_fast_blocks(
    aln_file: Any,
    chrom: str,
    exons: List[Dict[str, Any]],
) -> List[Tuple[float, float, float, float, float]]:
    """
    Ultra-fast exact 1-bp exon coverage using merged-cluster CRAM fetches + read alignment
    blocks (r.get_blocks()) + numpy difference arrays. Merging exons within 50 kb reduces
    large multi-exon genes (e.g. TTN 363 exons, RYR2 105 exons) from hundreds of random
    CRAM seeks down to 1-4 fast sequential reads.
    """
    import numpy as np
    if not exons:
        return []

    # Group exons into coordinate-sorted fetch clusters (merge gap <= 50 kb)
    indexed_exons = sorted(enumerate(exons), key=lambda x: x[1]["start"])
    clusters: List[Tuple[int, int, List[Tuple[int, Dict[str, Any]]]]] = []
    for orig_idx, ex in indexed_exons:
        s0 = max(0, ex["start"] - 1)
        e0 = ex["end"]
        if clusters and s0 - clusters[-1][1] <= 50_000:
            c_start, c_end, c_items = clusters[-1]
            clusters[-1] = (c_start, max(c_end, e0), c_items + [(orig_idx, ex)])
        else:
            clusters.append((s0, e0, [(orig_idx, ex)]))

    results: List[Optional[Tuple[float, float, float, float, float]]] = [None] * len(exons)

    for c_start, c_end, c_items in clusters:
        blocks: List[Tuple[int, int]] = []
        for r in aln_file.fetch(chrom, c_start, c_end):
            if r.is_unmapped or r.is_secondary or r.is_duplicate or r.is_qcfail:
                continue
            for bs, be in r.get_blocks():
                if be > c_start and bs < c_end:
                    blocks.append((bs, be))

        for orig_idx, ex in c_items:
            s0 = max(0, ex["start"] - 1)
            e0 = ex["end"]
            L = max(1, e0 - s0)
            diff = np.zeros(L + 1, dtype=np.int32)
            for bs, be in blocks:
                if be <= s0 or bs >= e0:
                    continue
                diff[max(0, bs - s0)] += 1
                diff[min(L, be - s0)] -= 1
            cov = np.cumsum(diff[:L])
            results[orig_idx] = (
                round(float(cov.mean()), 1),
                round(float(cov.min()), 1),
                round(float((cov >= 15).mean() * 100.0), 1),
                round(float((cov >= 20).mean() * 100.0), 1),
                round(float((cov >= 30).mean() * 100.0), 1),
            )

    return [r if r is not None else (0.0, 0.0, 0.0, 0.0, 0.0) for r in results]


def _resolve_case_alignment_paths(case_id: int, conn: sqlite3.Connection) -> Tuple[Optional[str], Optional[str]]:
    cur = conn.cursor()
    cur.execute("SELECT file_type, file_path FROM sample_files WHERE case_id = ?", (case_id,))
    fmap = {r["file_type"]: r["file_path"] for r in cur.fetchall() if r["file_path"]}
    aln_path = fmap.get("cram") or fmap.get("bam")
    ref_path = fmap.get("reference_fasta")
    if aln_path and aln_path.endswith(".cram") and (not ref_path or not os.path.isfile(ref_path)):
        cur.execute("SELECT file_path FROM sample_files WHERE file_type = 'reference_fasta' LIMIT 1")
        rr = cur.fetchone()
        if rr and rr["file_path"] and os.path.isfile(rr["file_path"]):
            ref_path = rr["file_path"]
    return aln_path, ref_path


def compute_gene_exon_coverage(
    case_id: int,
    gene_symbol: str,
    conn: sqlite3.Connection,
    preopened_aln: Any = None,
) -> Dict[str, Any]:
    """
    Computes exact 1-bp exon-level coverage metrics (Mean Depth, Min Depth, % >=15x, >=20x, >=30x)
    for MANE Select and MANE Plus Clinical transcripts directly from the case's indexed CRAM/BAM
    via pysam (falling back to mosdepth BED tracks if no alignment file is registered).
    """
    sym = (gene_symbol or "").strip().upper()
    gene_model = fetch_mane_transcript_exons(sym)
    if not gene_model or not gene_model.get("transcripts"):
        return {
            "available": False,
            "gene_symbol": sym,
            "message": f"Could not resolve MANE Select transcript exon coordinates for '{sym}'.",
        }

    chrom = gene_model["chrom"]
    g_start = int(gene_model["start"])
    g_end = int(gene_model["end"])

    # 1. Try exact 1-bp alignment depth directly from indexed CRAM or BAM (pysam)
    use_pysam = preopened_aln is not None
    aln_file = preopened_aln
    owns_aln = False

    if not use_pysam:
        aln_path, ref_path = _resolve_case_alignment_paths(case_id, conn)
        if aln_path and os.path.isfile(aln_path):
            try:
                import pysam
                if aln_path.endswith(".cram") and ref_path and os.path.isfile(ref_path):
                    aln_file = pysam.AlignmentFile(aln_path, "rc", reference_filename=ref_path)
                    use_pysam = True
                    owns_aln = True
                elif aln_path.endswith(".bam"):
                    aln_file = pysam.AlignmentFile(aln_path, "rb")
                    use_pysam = True
                    owns_aln = True
            except Exception:
                use_pysam = False
                aln_file = None

    region_bins: List[Tuple[int, int, float]] = []
    thresh_bins: List[Tuple[int, int, int, int, int]] = []
    coverage_source = "Exact 1-bp Alignment Depth (CRAM/BAM)"

    if not use_pysam:
        coverage_source = "mosdepth Window Estimate (no CRAM/BAM registered)"
        sample_dir = resolve_case_epi2me_dir(case_id, conn)
        if not sample_dir:
            return {
                "available": False,
                "gene_symbol": sym,
                "message": "No CRAM/BAM or mosdepth coverage files registered for this case.",
            }
        regions_files = sorted(glob.glob(os.path.join(sample_dir, "*.regions.bed.gz")))
        thresh_files = sorted(glob.glob(os.path.join(sample_dir, "*.thresholds.bed.gz")))
        if not regions_files and not thresh_files:
            return {
                "available": False,
                "gene_symbol": sym,
                "message": "No CRAM/BAM or mosdepth regions/thresholds BED files found for this case.",
            }
        if regions_files:
            with gzip.open(regions_files[0], "rt", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split("\t")
                    if len(parts) < 4 or parts[0] != chrom:
                        continue
                    try:
                        s, e, d = int(parts[1]), int(parts[2]), float(parts[3])
                    except ValueError:
                        continue
                    if e >= g_start and s <= g_end:
                        region_bins.append((s, e, d))
        if thresh_files:
            with gzip.open(thresh_files[0], "rt", encoding="utf-8", errors="ignore") as f:
                idx_15 = idx_20 = idx_30 = -1
                for line in f:
                    if line.startswith("#"):
                        hdr = [h.strip().upper() for h in line.lstrip("#").strip().split("\t")]
                        if "15X" in hdr: idx_15 = hdr.index("15X")
                        if "20X" in hdr: idx_20 = hdr.index("20X")
                        if "30X" in hdr: idx_30 = hdr.index("30X")
                        continue
                    parts = line.split("\t")
                    if len(parts) < 5 or parts[0] != chrom:
                        continue
                    try:
                        s, e = int(parts[1]), int(parts[2])
                    except ValueError:
                        continue
                    if e >= g_start and s <= g_end:
                        b15 = int(parts[idx_15]) if 0 <= idx_15 < len(parts) else 0
                        b20 = int(parts[idx_20]) if 0 <= idx_20 < len(parts) else 0
                        b30 = int(parts[idx_30]) if 0 <= idx_30 < len(parts) else 0
                        thresh_bins.append((s, e, b15, b20, b30))

    enriched_transcripts = []
    try:
        for tr in gene_model["transcripts"]:
            ex_rows = []
            pass_c = border_c = low_c = 0
            low_exon_labels = []

            pysam_metrics = None
            if use_pysam and aln_file is not None:
                pysam_metrics = _compute_exons_depth_fast_blocks(aln_file, chrom, tr["exons"])

            for idx, ex in enumerate(tr["exons"]):
                es, ee = ex["start"], ex["end"]
                if pysam_metrics is not None:
                    mean_d, min_d, pct_15, pct_20, pct_30 = pysam_metrics[idx]
                else:
                    depths = [d for (bs, be, d) in region_bins if be >= es and bs <= ee]
                    mean_d = round(sum(depths) / len(depths), 1) if depths else 0.0
                    min_d = round(min(depths), 1) if depths else 0.0

                    span = b15_tot = b20_tot = b30_tot = 0
                    for (bs, be, b15, b20, b30) in thresh_bins:
                        if be >= es and bs <= ee:
                            span += max(1, be - bs)
                            b15_tot += b15
                            b20_tot += b20
                            b30_tot += b30

                    pct_15 = round(min(100.0, (b15_tot / span) * 100.0), 1) if span > 0 else None
                    pct_20 = round(min(100.0, (b20_tot / span) * 100.0), 1) if span > 0 else None
                    pct_30 = round(min(100.0, (b30_tot / span) * 100.0), 1) if span > 0 else None

                if mean_d >= 20.0 and (pct_20 is None or pct_20 >= 80.0):
                    status = "Pass (>=20x)"
                    pass_c += 1
                elif mean_d >= 15.0:
                    status = "Borderline (15-20x)"
                    border_c += 1
                    low_exon_labels.append(f"Exon {ex['exon_number']} ({mean_d:.1f}x, {pct_20 if pct_20 is not None else '-'}% >=20x)")
                else:
                    status = "Low Coverage (<15x)"
                    low_c += 1
                    low_exon_labels.append(f"Exon {ex['exon_number']} ({mean_d:.1f}x, {pct_20 if pct_20 is not None else '-'}% >=20x)")

                ex_rows.append({
                    "exon_number": ex["exon_number"],
                    "exon_id": ex.get("exon_id"),
                    "start": es,
                    "end": ee,
                    "length": ex["length"],
                    "mean_depth": mean_d,
                    "min_depth": min_d,
                    "pct_15x": pct_15,
                    "pct_20x": pct_20,
                    "pct_30x": pct_30,
                    "qc_status": status,
                })

            tx_label = f"{tr['transcript_id']}" + (f" / {tr['refseq_id']}" if tr.get("refseq_id") else "")
            if low_exon_labels:
                lim_text = (
                    f"Coverage Limitation — {gene_model['gene_symbol']} ({tr['mane_type']}: {tx_label}, {chrom}): "
                    f"Suboptimal sequencing depth (<20x ISO 15189 target) detected in {len(low_exon_labels)}/{len(ex_rows)} exons: "
                    f"{'; '.join(low_exon_labels)}. Sensitivity for heterozygous SNVs/small indels in these exons may be reduced."
                )
            else:
                lim_text = (
                    f"Coverage Audit — {gene_model['gene_symbol']} ({tr['mane_type']}: {tx_label}, {chrom}): "
                    f"All {len(ex_rows)} exons achieved >=20x clinical sequencing depth."
                )

            enriched_transcripts.append({
                "transcript_id": tr["transcript_id"],
                "refseq_id": tr.get("refseq_id"),
                "mane_type": tr["mane_type"],
                "start": tr["start"],
                "end": tr["end"],
                "summary": {"total_exons": len(ex_rows), "pass_20x": pass_c, "borderline": border_c, "low": low_c},
                "limitation_text": lim_text,
                "exons": ex_rows,
            })
    finally:
        if owns_aln and aln_file is not None:
            try:
                aln_file.close()
            except Exception:
                pass

    return {
        "available": True,
        "gene_symbol": gene_model["gene_symbol"],
        "chrom": chrom,
        "strand": gene_model["strand"],
        "start": g_start,
        "end": g_end,
        "source": gene_model["source"],
        "coverage_source": coverage_source,
        "transcripts": enriched_transcripts,
    }


def compute_panel_exon_limitations(
    case_id: int,
    panel_genes: List[str],
    panel_name: str,
    panel_version: str,
    conn: sqlite3.Connection,
) -> Dict[str, Any]:
    """
    Computes an ISO 15189 panel-wide coverage limitation report listing all Low (<15x)
    and Borderline (15-20x) genes along with their exact Low-coverage MANE Select exons.
    """
    audit = compute_panel_coverage_audit(case_id, panel_genes, conn)
    if not audit.get("available"):
        return {
            "available": False,
            "message": audit.get("message", "Coverage audit unavailable for this case."),
            "limitation_text": "",
            "affected_genes": [],
        }

    genes = audit.get("genes") or []
    low_genes = [g for g in genes if g["qc_status"].startswith("Low")]
    border_genes = [g for g in genes if g["qc_status"].startswith("Borderline")]

    # Inspect exact MANE Select exons for all Low and Borderline genes in parallel
    # (reusing 1 CRAM handle per worker thread -> ~10-20x faster!)
    target_genes = low_genes + border_genes
    aln_path, ref_path = _resolve_case_alignment_paths(case_id, conn)
    can_parallel_cram = bool(
        aln_path
        and os.path.isfile(aln_path)
        and (aln_path.endswith(".bam") or (aln_path.endswith(".cram") and ref_path and os.path.isfile(ref_path)))
    )

    ex_results_by_sym: Dict[str, Dict[str, Any]] = {}
    if target_genes and can_parallel_cram:
        from concurrent.futures import ThreadPoolExecutor
        import pysam

        # Pre-warm local MANE catalog once in main thread
        _load_mane_local_catalog()
        n_workers = min(8, max(1, len(target_genes)))
        chunks = [target_genes[i::n_workers] for i in range(n_workers)]

        def _worker(gene_chunk):
            local_out = {}
            af = (
                pysam.AlignmentFile(aln_path, "rc", reference_filename=ref_path)
                if aln_path.endswith(".cram")
                else pysam.AlignmentFile(aln_path, "rb")
            )
            try:
                for g_item in gene_chunk:
                    s = g_item["gene_symbol"]
                    local_out[s] = compute_gene_exon_coverage(case_id, s, conn, preopened_aln=af)
            finally:
                af.close()
            return local_out

        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            for part in pool.map(_worker, chunks):
                ex_results_by_sym.update(part)
    else:
        for g in target_genes:
            sym = g["gene_symbol"]
            ex_results_by_sym[sym] = compute_gene_exon_coverage(case_id, sym, conn)

    affected_details: List[Dict[str, Any]] = []
    exon_lines: List[str] = []

    for g in target_genes:
        sym = g["gene_symbol"]
        ex_cov = ex_results_by_sym.get(sym) or {}
        tx = (ex_cov.get("transcripts") or [None])[0] if ex_cov.get("available") else None
        low_exons = []
        border_exons = []
        tx_id = ""
        if tx:
            tx_id = tx.get("refseq_id") or tx.get("transcript_id") or ""
            for ex in tx.get("exons") or []:
                if ex["qc_status"].startswith("Low"):
                    low_exons.append(ex)
                elif ex["qc_status"].startswith("Borderline"):
                    border_exons.append(ex)

        affected_details.append({
            "gene_symbol": sym,
            "chrom": g["chrom"],
            "mean_depth": g["mean_depth"],
            "pct_20x": g["pct_20x"],
            "qc_status": g["qc_status"],
            "transcript": tx_id,
            "low_exons": [
                {
                    "exon_number": e["exon_number"],
                    "mean_depth": e["mean_depth"],
                    "min_depth": e["min_depth"],
                    "pct_20x": e["pct_20x"],
                }
                for e in low_exons
            ],
            "borderline_exons": [
                {
                    "exon_number": e["exon_number"],
                    "mean_depth": e["mean_depth"],
                    "min_depth": e["min_depth"],
                    "pct_20x": e["pct_20x"],
                }
                for e in border_exons
            ],
        })

        if low_exons:
            ex_str = ", ".join(
                f"Exon {e['exon_number']} ({e['mean_depth']:.1f}x, min {e['min_depth']:.0f}x, {e['pct_20x'] if e['pct_20x'] is not None else '-'}% >=20x)"
                for e in low_exons
            )
            tx_tag = f" ({tx_id})" if tx_id else ""
            exon_lines.append(f"{sym}{tx_tag} [Low exons <15x: {len(low_exons)}]: {ex_str}")

    header = f"ISO 15189 Coverage Limitation — {panel_name} ({panel_version or 'active'}, {len(genes)} genes evaluated):"
    sections = []
    if low_genes:
        sections.append(
            f"Genes with Low Coverage (<15x, n={len(low_genes)}): "
            + ", ".join(f"{g['gene_symbol']} ({g['mean_depth']:.1f}x)" for g in low_genes)
        )
    if border_genes:
        sections.append(
            f"Genes with Borderline Coverage (15-20x, n={len(border_genes)}): "
            + ", ".join(f"{g['gene_symbol']} ({g['mean_depth']:.1f}x)" for g in border_genes)
        )
    if exon_lines:
        sections.append("Specific Low-Coverage Exons (<15x, MANE Select): " + " | ".join(exon_lines))

    if sections:
        limitation_text = (
            f"{header} " + " || ".join(sections)
            + ". Analytical sensitivity for heterozygous SNVs and small indels in these genes/exons may be reduced."
        )
    else:
        limitation_text = (
            f"{header} All {len(genes)} evaluated panel genes achieved >=20x clinical sequencing depth with no low-coverage exons detected."
        )

    return {
        "available": True,
        "panel_name": panel_name,
        "panel_version": panel_version,
        "summary": audit.get("summary", {}),
        "low_gene_count": len(low_genes),
        "borderline_gene_count": len(border_genes),
        "affected_genes": affected_details,
        "limitation_text": limitation_text,
    }
