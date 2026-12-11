"""
EPI2ME wf-human-variation Pipeline Ingestion Module.
Natively ingests Oxford Nanopore PromethION/MinION outputs from wf-human-variation:
- Dynamic sample-prefix discovery (supports any --sample_name, not just bam_pass)
- Small variants (SNV/Indel) + SnpEff ANN + ClinVar
- Structural variants (Sniffles2) + SnpEff ANN
- Copy number variations (Spectre CNV)
- Short tandem repeats (Straglr STR)
- Phased DNA modifications (modkit 5mC bedMethyl & BigWig tracks, strictly filtering 5mC 'm' vs 5hmC 'h')
- Sequencing & phasing QC metrics (*.stats.json) with Zero Simulation Policy
- Reference FASTA registration from params.json for local CRAM decoding in IGV.js
"""

import glob
import gzip
import json
import os
import shutil
import subprocess
from typing import Dict, Any, List, Optional, Tuple
import pysam

from .models import get_db_connection, init_db, add_sample_file
from .snv_parser import parse_vcf_snv_content
from .sv_parser import parse_vcf_sv_content
from .tandem_repeats import TandemRepeatEngine
from .clinical_annotations import CLINICAL_METHYLATION_TARGETS


def _find_first_match(sample_dir: str, patterns: List[str]) -> Optional[str]:
    """Returns the first existing file matching any of the glob patterns in sample_dir."""
    for pat in patterns:
        matches = sorted(glob.glob(os.path.join(sample_dir, pat)))
        for m in matches:
            if os.path.isfile(m):
                return m
    return None


def discover_epi2me_files(sample_dir: str) -> Dict[str, Any]:
    """
    Scans an EPI2ME wf-human-variation output directory and discovers all standard
    pipeline artifacts regardless of the sample prefix (--sample_name).
    """
    sample_dir = os.path.abspath(sample_dir)
    if not os.path.isdir(sample_dir):
        raise FileNotFoundError(f"EPI2ME output directory does not exist: {sample_dir}")

    stats_file = _find_first_match(sample_dir, ["*.stats.json", "stats.json"])
    params_file = _find_first_match(sample_dir, ["params.json"])

    full_snv_vcf = _find_first_match(sample_dir, ["*.wf_snp.vcf.gz", "*.wf_snp.vcf"])
    clinvar_snv_vcf = _find_first_match(sample_dir, ["*.wf_snp_clinvar.vcf.gz", "*.wf_snp_clinvar.vcf"])
    sv_vcf = _find_first_match(sample_dir, ["*.wf_sv.vcf.gz", "*.wf_sv.vcf"])
    cnv_vcf = _find_first_match(sample_dir, ["*.wf_cnv.vcf.gz", "*.wf_cnv.vcf"])
    str_vcf = _find_first_match(sample_dir, ["*.wf_str.vcf.gz", "*.wf_str.vcf"])

    # Modkit bedMethyl files (aggregate + phased haplotypes)
    # Exclude .1.bedmethyl.gz / .2.bedmethyl.gz / .ungrouped.bedmethyl.gz when locating aggregate file
    mod_bed = None
    for cand in sorted(glob.glob(os.path.join(sample_dir, "*.wf_mods*.bedmethyl.gz"))):
        base = os.path.basename(cand)
        if not any(tag in base for tag in (".1.", ".2.", ".ungrouped.")):
            mod_bed = cand
            break
    if not mod_bed:
        mod_bed = _find_first_match(sample_dir, ["*.bedmethyl.gz", "*.bedmethyl"])

    mod_h1_bed = _find_first_match(sample_dir, ["*.wf_mods.1.bedmethyl.gz", "*.wf_mods.1.bed.gz"])
    mod_h2_bed = _find_first_match(sample_dir, ["*.wf_mods.2.bedmethyl.gz", "*.wf_mods.2.bed.gz"])

    # Modkit BigWig tracks (aggregate + phased haplotypes)
    mod_bw = _find_first_match(sample_dir, ["*.wf_mods.5mC.bw", "*.wf_mods.bw"])
    mod_h1_bw = _find_first_match(sample_dir, ["*.wf_mods.1-5mC.bw", "*.wf_mods.1.bw"])
    mod_h2_bw = _find_first_match(sample_dir, ["*.wf_mods.2-5mC.bw", "*.wf_mods.2.bw"])

    # Alignments (CRAM or BAM) & Depth Coverage (mosdepth regions bedGraph)
    cram_path = _find_first_match(sample_dir, ["*.haplotagged.cram", "*.cram"])
    bam_path = _find_first_match(sample_dir, ["*.haplotagged.bam", "*.bam"])
    coverage_bedgraph = _find_first_match(sample_dir, ["*.regions.bed.gz", "*.coverage.bedgraph.gz", "*.bedgraph.gz"])

    # Reference FASTA from params.json (for local CRAM decoding)
    ref_fasta = None
    params: Dict[str, Any] = {}
    if params_file:
        try:
            with open(params_file, "r", encoding="utf-8") as f:
                params = json.load(f)
            ref_cand = params.get("ref")
            if ref_cand and os.path.isfile(ref_cand):
                ref_fasta = ref_cand
        except Exception:
            pass

    # Infer sample prefix / suggested case code
    suggested_code = os.path.basename(os.path.normpath(sample_dir))
    if params.get("sample_name"):
        suggested_code = str(params["sample_name"])

    return {
        "sample_dir": sample_dir,
        "suggested_case_code": suggested_code,
        "stats_file": stats_file,
        "params_file": params_file,
        "snv_vcf": full_snv_vcf,
        "snv_clinvar_vcf": clinvar_snv_vcf,
        "sv_vcf": sv_vcf,
        "cnv_vcf": cnv_vcf,
        "str_vcf": str_vcf,
        "methylation_bed": mod_bed,
        "methylation_h1_bed": mod_h1_bed,
        "methylation_h2_bed": mod_h2_bed,
        "methylation_bw": mod_bw,
        "methylation_h1_bw": mod_h1_bw,
        "methylation_h2_bw": mod_h2_bw,
        "cram": cram_path,
        "bam": bam_path,
        "coverage_bedgraph": coverage_bedgraph,
        "reference_fasta": ref_fasta,
    }


def _parse_stats_json(stats: Dict[str, Any]) -> Dict[str, Any]:
    """
    Extracts authentic QC metrics from EPI2ME wf-human-variation *.stats.json.
    Supports both official wf-human-variation capitalized keys and legacy lowercase keys.
    Strict Zero Simulation Policy: never fabricates defaults from another sample.
    """
    yield_raw = stats.get("Yield") or stats.get("yield") or 0
    yield_gb = round(float(yield_raw) / 1e9, 2) if yield_raw else 0.0

    n50 = int(stats.get("N50") or stats.get("n50") or 0)
    median_read_len = int(stats.get("Median read length") or stats.get("median") or 0)

    depth_raw = (
        stats.get("Total depth (mean)")
        or stats.get("Chromosomal depth (mean)")
        or stats.get("coverage")
        or 0.0
    )
    mean_depth = round(float(depth_raw), 2) if depth_raw else 0.0

    q_raw = (
        stats.get("Mean read quality")
        or stats.get("Median read quality")
        or stats.get("mean_q")
        or 0.0
    )
    q_score = round(float(q_raw), 2) if q_raw else 0.0

    reads_total = int(stats.get("Read number") or stats.get("reads") or 0)
    mapped_reads = int(stats.get("Reads mapped") or stats.get("mapped_reads") or 0)

    if stats.get("Reads mapped (%)") is not None:
        mapped_pct = round(float(stats["Reads mapped (%)"]), 2)
    elif reads_total > 0 and mapped_reads > 0:
        mapped_pct = round((mapped_reads / reads_total) * 100.0, 2)
    else:
        mapped_pct = 0.0

    titv_raw = stats.get("Transition/Transversion rate") or stats.get("titv") or 0.0
    titv = round(float(titv_raw), 2) if titv_raw else 0.0

    karyotype = str(
        stats.get("Predicted sex chromosome karyotype")
        or stats.get("karyotype")
        or "Unknown"
    )
    if karyotype == "XY" or "Y" in karyotype.upper():
        gender = "Male"
    elif karyotype.upper() == "XX":
        gender = "Female"
    else:
        gender = "Unknown"

    return {
        "yield_gb": yield_gb,
        "n50": n50,
        "median_read_len": median_read_len,
        "mean_depth": mean_depth,
        "q_score": q_score,
        "reads_total": reads_total,
        "mapped_pct": mapped_pct,
        "titv": titv,
        "karyotype": karyotype,
        "gender": gender,
    }


def _open_vcf_text(path: str):
    """Opens either a plain .vcf or gzipped .vcf.gz file for text iteration."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="ignore")
    return open(path, "r", encoding="utf-8", errors="ignore")


def _tabix_fetch_5mc(tb: pysam.TabixFile, chrom: str, start: int, end: int) -> List[Tuple[int, int, float]]:
    """
    Fetches 5mC ('m') CpG calls from a modkit bedMethyl TabixFile.
    Handles chr/non-chr contig naming and strictly filters out 5hmC ('h') rows
    when 'm' rows are present so 5mC % is never diluted by 5hmC.
    Returns list of (pos, valid_cov, percent_modified).
    """
    query_chrom = chrom
    contigs = set(tb.contigs)
    if query_chrom not in contigs:
        if query_chrom.startswith("chr") and query_chrom[3:] in contigs:
            query_chrom = query_chrom[3:]
        elif not query_chrom.startswith("chr") and f"chr{query_chrom}" in contigs:
            query_chrom = f"chr{query_chrom}"
        else:
            return []

    raw_rows = list(tb.fetch(query_chrom, start, end))
    if not raw_rows:
        return []

    m_calls: List[Tuple[int, int, float]] = []
    other_calls: List[Tuple[int, int, float]] = []

    for r in raw_rows:
        cols = r.split("\t")
        if len(cols) <= 10:
            continue
        mod_code = cols[3].strip().lower()
        try:
            pos = int(cols[1])
            cov = int(cols[9])
            pct = float(cols[10])
        except (ValueError, IndexError):
            continue
        if cov <= 0:
            continue
        if mod_code in ("m", "5mc"):
            m_calls.append((pos, cov, pct))
        elif mod_code not in ("h", "5hmc"):
            other_calls.append((pos, cov, pct))

    return m_calls if m_calls else other_calls


def compute_genome_methylation_summary(
    bedmethyl_path: str,
    case_id: int,
    db_conn=None,
    asm_count_override: Optional[int] = None,
) -> Optional[Dict[str, Any]]:
    """
    Computes an authentic genome-wide 5mC summary across all valid CpG sites ('m' code)
    in a modkit bedMethyl (.bedmethyl.gz or .bedmethyl) file and persists it to
    `methylation_genome_summary`.
    """
    if not bedmethyl_path or not os.path.isfile(bedmethyl_path):
        return None

    total_loci = 0
    hyper_count = 0
    intermediate_count = 0
    low_count = 0
    global_mean = 0.0

    # Fast streaming via pigz/gzip + awk when available (handles 600MB+ WGS bedMethyl rapidly)
    awk_bin = shutil.which("awk")
    decomp_bin = shutil.which("pigz") or shutil.which("gzip")
    used_fast_path = False

    if awk_bin and (not bedmethyl_path.endswith(".gz") or decomp_bin):
        try:
            awk_prog = (
                '$4=="m" && $10>0 {n++; s+=$11; if($11>=60) hi++; else if($11>=20) mid++; else lo++} '
                'END {printf "%d\\t%.2f\\t%d\\t%d\\t%d\\n", n, (n>0?s/n:0), hi, mid, lo}'
            )
            if bedmethyl_path.endswith(".gz"):
                p1 = subprocess.Popen([decomp_bin, "-dc", bedmethyl_path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
                p2 = subprocess.Popen([awk_bin, "-F", "\t", awk_prog], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
                if p1.stdout:
                    p1.stdout.close()
                out, _ = p2.communicate(timeout=180)
                p1.wait(timeout=10)
            else:
                out = subprocess.check_output([awk_bin, "-F", "\t", awk_prog, bedmethyl_path], text=True, timeout=180)
            parts = out.strip().split("\t")
            if len(parts) == 5 and int(parts[0]) > 0:
                total_loci = int(parts[0])
                global_mean = round(float(parts[1]), 1)
                hyper_count = int(parts[2])
                intermediate_count = int(parts[3])
                low_count = int(parts[4])
                used_fast_path = True
        except Exception:
            used_fast_path = False

    if not used_fast_path:
        pct_sum = 0.0
        opener = gzip.open if bedmethyl_path.endswith(".gz") else open
        with opener(bedmethyl_path, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line.startswith("#") or line.startswith("track"):
                    continue
                cols = line.split("\t")
                if len(cols) <= 10:
                    continue
                mod_code = cols[3].strip().lower()
                if mod_code not in ("m", "5mc"):
                    continue
                try:
                    cov = int(cols[9])
                    pct = float(cols[10])
                except ValueError:
                    continue
                if cov <= 0:
                    continue
                total_loci += 1
                pct_sum += pct
                if pct >= 60.0:
                    hyper_count += 1
                elif pct >= 20.0:
                    intermediate_count += 1
                else:
                    low_count += 1
        global_mean = round(pct_sum / total_loci, 1) if total_loci > 0 else 0.0

    if total_loci == 0:
        return None

    close_conn = False
    if db_conn is None:
        db_conn = get_db_connection()
        close_conn = True

    cursor = db_conn.cursor()
    if asm_count_override is not None:
        asm_count = int(asm_count_override)
    else:
        cursor.execute("SELECT COUNT(*) FROM methylation_regions WHERE case_id = ? AND is_asm = 1", (case_id,))
        row = cursor.fetchone()
        asm_count = int(row[0]) if row else 0

    cursor.execute("""
        INSERT INTO methylation_genome_summary (
            case_id, total_loci, hyper_count, intermediate_count, low_count,
            asm_count, global_mean_5mc, summary_scope, updated_at
        ) VALUES (?, ?, ?, ?, ?, ?, ?, 'genome_wide_cpg', CURRENT_TIMESTAMP)
        ON CONFLICT(case_id) DO UPDATE SET
            total_loci = excluded.total_loci,
            hyper_count = excluded.hyper_count,
            intermediate_count = excluded.intermediate_count,
            low_count = excluded.low_count,
            asm_count = excluded.asm_count,
            global_mean_5mc = excluded.global_mean_5mc,
            summary_scope = excluded.summary_scope,
            updated_at = CURRENT_TIMESTAMP
    """, (case_id, total_loci, hyper_count, intermediate_count, low_count, asm_count, global_mean))
    db_conn.commit()
    if close_conn:
        db_conn.close()

    return {
        "case_id": case_id,
        "total_loci": total_loci,
        "hyper_count": hyper_count,
        "intermediate_count": intermediate_count,
        "low_count": low_count,
        "asm_count": asm_count,
        "global_mean_5mc": global_mean,
        "summary_scope": "genome_wide_cpg",
    }


def import_epi2me_directory(
    sample_dir: str,
    case_code: Optional[str] = None,
    patient_name: Optional[str] = None,
    indication: str = "Comprehensive Long-Read Whole Genome Sequencing (wf-human-variation)",
    db_path: Optional[str] = None,
    progress_callback: Optional[Any] = None,
) -> int:
    """
    Ingests an entire wf-human-variation output directory into SQLite.
    Returns the database primary key ID of the created case.
    """
    def _emit(pct: int, stage: str):
        if callable(progress_callback):
            try:
                progress_callback(int(pct), str(stage))
            except Exception:
                pass

    _emit(5, "Scanning EPI2ME wf-human-variation directory...")
    discovered = discover_epi2me_files(sample_dir)
    if not case_code:
        case_code = discovered["suggested_case_code"]
    if not patient_name:
        patient_name = f"Patient {case_code}"

    # Initialize / migrate database schema
    init_db(db_path)
    conn = get_db_connection(db_path)
    cursor = conn.cursor()

    # 1. Parse Sequencing QC & Pipeline Stats
    _emit(12, "Parsing sequencing QC & pipeline stats...")
    stats: Dict[str, Any] = {}
    if discovered["stats_file"]:
        with open(discovered["stats_file"], "r", encoding="utf-8") as f:
            stats = json.load(f)

    qc = _parse_stats_json(stats)

    # 2. Check if case already exists; clear or create
    cursor.execute("SELECT id FROM cases WHERE case_id = ?", (case_code,))
    existing = cursor.fetchone()
    if existing:
        case_id = existing["id"]
        # Clear child tables for idempotency
        cursor.execute("DELETE FROM variants_snv WHERE case_id = ?", (case_id,))
        cursor.execute("DELETE FROM variants_sv WHERE case_id = ?", (case_id,))
        cursor.execute("DELETE FROM tandem_repeats WHERE case_id = ?", (case_id,))
        cursor.execute("DELETE FROM methylation_regions WHERE case_id = ?", (case_id,))
        cursor.execute("DELETE FROM sample_files WHERE case_id = ?", (case_id,))
        cursor.execute("""
            UPDATE cases SET
                patient_name = ?, indication = ?, sample_name = ?, gender = ?,
                platform = 'Oxford Nanopore PromethION', flowcell_type = 'R10.4.1',
                basecaller = 'Dorado / wf-human-variation',
                mean_depth = ?, q_score = ?, n50 = ?, yield_gb = ?,
                mapped_reads_pct = ?, median_read_length = ?, ti_tv_ratio = ?,
                karyotype = ?, total_reads = ?,
                notes = 'Analyzed with EPI2ME wf-human-variation pipeline. Phased with LongPhase; CNV called with Spectre; SV with Sniffles2; STR with Straglr; 5mC with modkit.',
                status = 'Ready'
            WHERE id = ?
        """, (
            patient_name, indication, case_code, qc["gender"],
            qc["mean_depth"], qc["q_score"], qc["n50"], qc["yield_gb"],
            qc["mapped_pct"], qc["median_read_len"], qc["titv"], qc["karyotype"],
            qc["reads_total"], case_id
        ))
    else:
        cursor.execute("""
            INSERT INTO cases (
                case_id, patient_id, patient_name, sample_name, indication, gender,
                platform, flowcell_type, basecaller, mean_depth, q_score, n50,
                yield_gb, mapped_reads_pct, median_read_length, ti_tv_ratio,
                karyotype, total_reads, notes, status
            ) VALUES (
                ?, ?, ?, ?, ?, ?,
                'Oxford Nanopore PromethION', 'R10.4.1', 'Dorado / wf-human-variation',
                ?, ?, ?, ?, ?, ?, ?, ?, ?,
                'Analyzed with EPI2ME wf-human-variation pipeline. Phased with LongPhase; CNV called with Spectre; SV with Sniffles2; STR with Straglr; 5mC with modkit.',
                'Ready'
            )
        """, (
            case_code, f"HCB-{case_code}", patient_name, case_code, indication, qc["gender"],
            qc["mean_depth"], qc["q_score"], qc["n50"], qc["yield_gb"], qc["mapped_pct"],
            qc["median_read_len"], qc["titv"], qc["karyotype"], qc["reads_total"]
        ))
        case_id = cursor.lastrowid

    conn.commit()

    # 3. Ingest Small Variants (SNVs/Indels)
    full_snv_vcf = discovered["snv_vcf"]
    clinvar_snv_vcf = discovered["snv_clinvar_vcf"]
    snv_vcf_path = full_snv_vcf or clinvar_snv_vcf
    is_full_vcf = (snv_vcf_path is not None and snv_vcf_path == full_snv_vcf)

    # Gather active panel genes for targeted retention
    cursor.execute("SELECT gene_list_json FROM gene_panel_versions WHERE is_active = 1")
    panel_genes_set = set()
    for row in cursor.fetchall():
        if row["gene_list_json"]:
            try:
                glist = json.loads(row["gene_list_json"])
                for g in glist:
                    sym = g.upper() if isinstance(g, str) else g.get("symbol", "").upper()
                    if sym:
                        panel_genes_set.add(sym)
            except Exception:
                pass

    if snv_vcf_path:
        _emit(20, f"Parsing phased SNVs/indels ({os.path.basename(snv_vcf_path)})...")
        print(f"Ingesting SNVs from {os.path.basename(snv_vcf_path)} (clinical_filter={is_full_vcf})...")
        with _open_vcf_text(snv_vcf_path) as f:
            variants = parse_vcf_snv_content(
                f,
                case_id,
                filter_clinical=is_full_vcf,
                panel_genes=panel_genes_set
            )

        _emit(42, f"Writing {len(variants):,} SNVs/indels to database...")
        batch_size = 5000
        total_snvs = max(1, len(variants))
        for i in range(0, len(variants), batch_size):
            chunk = variants[i:i + batch_size]
            cursor.executemany("""
                INSERT INTO variants_snv (
                    case_id, chrom, pos, ref, alt, qual, filter, genotype,
                    depth, alt_depth, vaf, phase_set, haplotype, gene_symbol,
                    transcript_id, hgvs_c, hgvs_p, consequence, exon,
                    clinvar_sig, clinvar_id, gnomad_af, cadd_phred, revel,
                    spliceai_ds_max, acmg_class, acmg_criteria, acmg_score,
                    somatic_tier, is_actionable, review_status, tags, notes,
                    disease_name, rsid
                ) VALUES (
                    :case_id, :chrom, :pos, :ref, :alt, :qual, :filter, :genotype,
                    :depth, :alt_depth, :vaf, :phase_set, :haplotype, :gene_symbol,
                    :transcript_id, :hgvs_c, :hgvs_p, :consequence, :exon,
                    :clinvar_sig, :clinvar_id, :gnomad_af, :cadd_phred, :revel,
                    :spliceai_ds_max, :acmg_class, :acmg_criteria, :acmg_score,
                    :somatic_tier, :is_actionable, :review_status, :tags, :notes,
                    :disease_name, :rsid
                )
            """, chunk)
            conn.commit()
            _emit(42 + int(13 * min(1.0, (i + len(chunk)) / total_snvs)), f"Inserted {min(len(variants), i + len(chunk)):,}/{len(variants):,} SNVs...")
        print(f"Ingested {len(variants)} SNVs/indels.")

    # 4. Ingest Structural Variants (Sniffles2) and Copy Number Variants (Spectre)
    _emit(58, "Parsing Structural Variants (Sniffles2) & CNVs (Spectre)...")
    sv_vcf_path = discovered["sv_vcf"]
    cnv_vcf_path = discovered["cnv_vcf"]

    sv_records: List[Dict[str, Any]] = []
    if sv_vcf_path:
        print(f"Ingesting SVs from {os.path.basename(sv_vcf_path)}...")
        with _open_vcf_text(sv_vcf_path) as f:
            sv_records.extend(parse_vcf_sv_content(f, case_id))

    if cnv_vcf_path:
        print(f"Ingesting CNVs from {os.path.basename(cnv_vcf_path)}...")
        with _open_vcf_text(cnv_vcf_path) as f:
            sv_records.extend(parse_vcf_sv_content(f, case_id))

    if sv_records:
        batch_size = 5000
        for i in range(0, len(sv_records), batch_size):
            chunk = sv_records[i:i + batch_size]
            cursor.executemany("""
                INSERT INTO variants_sv (
                    case_id, chrom, start, end, sv_type, sv_len, qual, filter,
                    genotype, support_reads, total_depth, vaf, tandem_repeat,
                    tr_bed_hit, chr2, pos2, strands, genes_affected, exon_overlap,
                    cytoband, acmg_sv_class, clinical_impact, review_status, notes
                ) VALUES (
                    :case_id, :chrom, :start, :end, :sv_type, :sv_len, :qual, :filter,
                    :genotype, :support_reads, :total_depth, :vaf, :tandem_repeat,
                    :tr_bed_hit, :chr2, :pos2, :strands, :genes_affected, :exon_overlap,
                    :cytoband, :acmg_sv_class, :clinical_impact, :review_status, :notes
                )
            """, chunk)
            conn.commit()
        print(f"Ingested {len(sv_records)} SV and CNV records.")

    # 5. Ingest Short Tandem Repeats (Straglr)
    _emit(72, "Ingesting Short Tandem Repeats (Straglr)...")
    str_vcf_path = discovered["str_vcf"]
    if str_vcf_path:
        print(f"Ingesting STRs from {os.path.basename(str_vcf_path)}...")
        str_records = TandemRepeatEngine.parse_str_vcf(str_vcf_path, case_id)
        if str_records:
            cursor.executemany("""
                INSERT INTO tandem_repeats (
                    case_id, gene_symbol, disease, motif, chrom, start, end,
                    allele_1_count, allele_2_count, status, clinical_significance, acmg_class
                ) VALUES (
                    :case_id, :gene_symbol, :disease, :motif, :chrom, :start, :end,
                    :allele_1_count, :allele_2_count, :status, :clinical_significance, :acmg_class
                )
            """, str_records)
            conn.commit()
            print(f"Ingested {len(str_records)} tandem repeat loci.")

    # 6. Ingest Targeted Clinical Methylation Regions (modkit 5mC bedMethyl)
    mod_bed_path = discovered["methylation_bed"]
    mod_h1_path = discovered["methylation_h1_bed"]
    mod_h2_path = discovered["methylation_h2_bed"]

    if mod_bed_path and os.path.isfile(f"{mod_bed_path}.tbi"):
        _emit(78, "Evaluating clinical 5mC methylation targets (Tabix)...")
        print(f"Querying clinical 5mC methylation targets from {os.path.basename(mod_bed_path)}...")
        try:
            tb = pysam.TabixFile(mod_bed_path)
            tb1 = pysam.TabixFile(mod_h1_path) if (mod_h1_path and os.path.isfile(f"{mod_h1_path}.tbi")) else None
            tb2 = pysam.TabixFile(mod_h2_path) if (mod_h2_path and os.path.isfile(f"{mod_h2_path}.tbi")) else None

            meth_records: List[Dict[str, Any]] = []

            for gene, t in CLINICAL_METHYLATION_TARGETS.items():
                chrom, start, end = t["chrom"], t["start"], t["end"]
                try:
                    calls = _tabix_fetch_5mc(tb, chrom, start, end)
                    if not calls:
                        continue  # Zero Simulation Policy: skip loci with no sequenced CpG calls

                    calls1 = _tabix_fetch_5mc(tb1, chrom, start, end) if tb1 else []
                    calls2 = _tabix_fetch_5mc(tb2, chrom, start, end) if tb2 else []

                    pcts = [c[2] for c in calls]
                    covs = [c[1] for c in calls]
                    mean_pct = round(sum(pcts) / len(pcts), 1)
                    mean_cov = int(round(sum(covs) / len(covs)))

                    mean_h1 = round(sum(c[2] for c in calls1) / len(calls1), 1) if calls1 else None
                    mean_h2 = round(sum(c[2] for c in calls2) / len(calls2), 1) if calls2 else None

                    is_asm = (
                        1
                        if (mean_h1 is not None and mean_h2 is not None and abs(mean_h1 - mean_h2) >= 35.0)
                        else 0
                    )

                    if t.get("is_imprinted"):
                        if is_asm:
                            status = "Normal (Biallelic Epigenetic Imprint / ASM)"
                        elif mean_pct >= t.get("threshold_hyper", 75.0):
                            status = "Loss of Imprinting (Hypermethylated)"
                        elif mean_pct <= t.get("threshold_hypo", 25.0):
                            status = "Loss of Imprinting (Hypomethylated)"
                        else:
                            status = "Normal (Imprinting Locus)"
                    else:
                        if mean_pct >= t.get("threshold_hyper", 20.0):
                            status = "Hypermethylated"
                        elif mean_pct <= t.get("threshold_normal", 10.0):
                            status = "Unmethylated (Normal)"
                        else:
                            status = "Intermediate / Normal"

                    meth_records.append({
                        "case_id": case_id,
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "name": f"{gene} {t.get('region_type', 'Promoter')}",
                        "region_type": t.get("region_type", "Promoter CpG Island"),
                        "gene_symbol": gene,
                        "n_valid_cov": mean_cov,
                        "percent_modified": mean_pct,
                        "n_mod": int(round(mean_pct * mean_cov / 100.0)),
                        "n_canonical": int(round((100.0 - mean_pct) * mean_cov / 100.0)),
                        "status": status,
                        "hp1_percent": mean_h1,
                        "hp2_percent": mean_h2,
                        "is_asm": is_asm,
                        "clinical_significance": t.get("significance", "Clinical promoter methylation."),
                        "notes": f"modkit 5mC callset across {len(calls)} CpGs"
                    })
                except Exception as ex:
                    print(f"Warning: Failed to fetch methylation for {gene}: {ex}")

            tb.close()
            if tb1:
                tb1.close()
            if tb2:
                tb2.close()

            if meth_records:
                cursor.executemany("""
                    INSERT INTO methylation_regions (
                        case_id, chrom, start, end, name, region_type, gene_symbol,
                        n_valid_cov, percent_modified, n_mod, n_canonical, status,
                        hp1_percent, hp2_percent, is_asm, clinical_significance, notes
                    ) VALUES (
                        :case_id, :chrom, :start, :end, :name, :region_type, :gene_symbol,
                        :n_valid_cov, :percent_modified, :n_mod, :n_canonical, :status,
                        :hp1_percent, :hp2_percent, :is_asm, :clinical_significance, :notes
                    )
                """, meth_records)
                conn.commit()
                print(f"Ingested {len(meth_records)} targeted clinical 5mC methylation loci.")
        except Exception as e:
            print(f"Warning: Tabix methylation processing error: {e}")

    if mod_bed_path and os.path.isfile(mod_bed_path):
        _emit(84, "Computing genome-wide 5mC CpG methylation summary...")
        print(f"Computing genome-wide 5mC summary from {os.path.basename(mod_bed_path)}...")
        compute_genome_methylation_summary(mod_bed_path, case_id, db_conn=conn)

    # 7. Register Available Sample Files in File Registry
    _emit(96, "Registering CRAM/VCF/BigWig/bedMethyl tracks for IGV...")
    def _reg(ftype: str, fpath: Optional[str], desc: str, idx_exts: Tuple[str, ...] = (".tbi",)):
        if not fpath or not os.path.isfile(fpath):
            return
        idx_path = None
        for ext in idx_exts:
            cand = f"{fpath}{ext}"
            if os.path.isfile(cand):
                idx_path = cand
                break
        add_sample_file(
            case_id=case_id,
            sample_name=case_code,
            analysis_type=desc,
            assembly="GRCh38",
            file_type=ftype,
            file_path=fpath,
            index_path=idx_path,
            db_conn=conn
        )

    _reg("cram", discovered["cram"], "WGS Phased Alignments (CRAM)", (".crai",))
    _reg("bam", discovered["bam"], "WGS Phased Alignments (BAM)", (".bai", ".csi"))
    _reg("coverage_bedgraph", discovered.get("coverage_bedgraph"), "ONT Depth Coverage (mosdepth regions)", (".tbi", ".csi"))
    _reg("reference_fasta", discovered["reference_fasta"], "GRCh38 Reference FASTA (CRAM Decoding)", (".fai",))
    _reg("snv_vcf", snv_vcf_path, "SNV/Indel Whole Genome Callset (Clair3 + SnpEff)", (".tbi", ".csi"))
    if clinvar_snv_vcf and clinvar_snv_vcf != snv_vcf_path:
        _reg("snv_clinvar_vcf", clinvar_snv_vcf, "ClinVar Filtered Callset (SnpSift)", (".tbi", ".csi"))
    _reg("sv_vcf", sv_vcf_path, "Structural Variants (Sniffles2)", (".tbi", ".csi"))
    _reg("cnv_vcf", cnv_vcf_path, "Copy Number Variations (Spectre)", (".tbi", ".csi"))
    _reg("str_vcf", str_vcf_path, "Short Tandem Repeats (Straglr)", (".tbi", ".csi"))
    _reg("methylation_bed", mod_bed_path, "5mC Methylation (modkit bedMethyl)", (".tbi", ".csi"))
    _reg("methylation_h1_bed", mod_h1_path, "5mC Methylation H1 (modkit bedMethyl)", (".tbi", ".csi"))
    _reg("methylation_h2_bed", mod_h2_path, "5mC Methylation H2 (modkit bedMethyl)", (".tbi", ".csi"))
    _reg("methylation_bw", discovered["methylation_bw"], "5mC Methylation % Track (modkit BigWig)", ())
    _reg("methylation_h1_bw", discovered["methylation_h1_bw"], "5mC Methylation H1 (modkit BigWig)", ())
    _reg("methylation_h2_bw", discovered["methylation_h2_bw"], "5mC Methylation H2 (modkit BigWig)", ())

    # 8. Update case counts in cases table
    cursor.execute("""
        UPDATE cases SET
            snv_count = (SELECT COUNT(*) FROM variants_snv WHERE case_id = ?),
            sv_count = (SELECT COUNT(*) FROM variants_sv WHERE case_id = ?)
        WHERE id = ?
    """, (case_id, case_id, case_id))
    conn.commit()
    conn.close()

    _emit(100, f"Completed ingestion for '{case_code}'.")
    print(f"Successfully imported EPI2ME case '{case_code}' with DB ID {case_id}.")
    return case_id
