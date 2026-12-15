"""Unit and integration tests for v1.5.0 Clinical Interpretation & Case QC Upgrades."""

import gzip
import json
import os
import pytest

from variant_explorer.app import create_app
from variant_explorer.models import get_db_connection
from variant_explorer.clinical_analytics import calculate_acmg_bayesian_points


@pytest.fixture
def v15_env(tmp_path):
    db_file = str(tmp_path / "test_v15.db")
    sample_dir = tmp_path / "epi2me_sample"
    sample_dir.mkdir()

    # Create authentic mosdepth.summary.txt
    mosdepth_summary = sample_dir / "bam_pass.mosdepth.summary.txt"
    mosdepth_summary.write_text(
        "chrom\tlength\tbases\tmean\tmin\tmax\n"
        "chr1\t248956422\t7468692660\t30.0\t0\t120\n"
        "chr2\t242193529\t7508000000\t31.0\t0\t110\n"
        "chr17\t83257441\t2497723230\t30.0\t0\t95\n"
        "chrX\t156040895\t2340613425\t15.0\t0\t60\n"
        "chrY\t57227415\t858411225\t15.0\t0\t55\n"
        "chrM\t16569\t8284500\t500.0\t100\t900\n"
        "total\t3000000000\t90000000000\t30.0\t0\t900\n",
        encoding="utf-8",
    )

    # Create authentic haploblocks.gtf
    haplo_gtf = sample_dir / "bam_pass.wf_snp.haploblocks.gtf"
    haplo_gtf.write_text(
        "chr1\tPhasing\texon\t1000\t501000\t.\t+\t.\tgene_id \"ps1\";\n"
        "chr1\tPhasing\texon\t600000\t2600000\t.\t+\t.\tgene_id \"ps2\";\n"
        "chr17\tPhasing\texon\t7660000\t7960000\t.\t+\t.\tgene_id \"ps3\";\n",
        encoding="utf-8",
    )

    # Create authentic mosdepth regions.bed.gz & thresholds.bed.gz covering TP53 & BRCA1
    regions_gz = sample_dir / "bam_pass.regions.bed.gz"
    with gzip.open(regions_gz, "wt", encoding="utf-8") as f:
        f.write("chr17\t7660000\t7690000\t28.5\n")     # TP53 (Pass >=20x)
        f.write("chr17\t43040000\t43130000\t12.0\n")   # BRCA1 (Low <15x)

    thresh_gz = sample_dir / "bam_pass.thresholds.bed.gz"
    with gzip.open(thresh_gz, "wt", encoding="utf-8") as f:
        f.write("#chrom\tstart\tend\tregion\t1X\t10X\t15X\t20X\t30X\n")
        f.write("chr17\t7660000\t7690000\tTP53_bin\t30000\t30000\t29700\t28500\t15000\n")
        f.write("chr17\t43040000\t43130000\tBRCA1_bin\t90000\t60000\t27000\t9000\t0\n")

    app = create_app(db_path=db_file)
    app.config["TESTING"] = True

    conn = get_db_connection(db_file)
    cur = conn.cursor()

    # Insert 3 cohort cases for authentic distribution benchmarking
    cur.execute(
        "INSERT INTO cases (case_id, patient_id, patient_name, sample_name, mean_depth, yield_gb, n50, q_score) "
        "VALUES ('CASE_A', 'P1', 'Patient A', 'S_A', 18.5, 55.0, 9500, 19.2)"
    )
    cur.execute(
        "INSERT INTO cases (case_id, patient_id, patient_name, sample_name, mean_depth, yield_gb, n50, q_score) "
        "VALUES ('CASE_B', 'P2', 'Patient B', 'S_B', 30.2, 92.4, 15200, 22.8)"
    )
    case_b_id = cur.lastrowid
    cur.execute(
        "INSERT INTO cases (case_id, patient_id, patient_name, sample_name, mean_depth, yield_gb, n50, q_score) "
        "VALUES ('CASE_C', 'P3', 'Patient C', 'S_C', 42.0, 128.0, 21000, 24.5)"
    )

    # Register a file in sample_dir so resolve_case_epi2me_dir finds it
    cur.execute(
        "INSERT INTO sample_files (case_id, file_type, file_path) VALUES (?, 'mosdepth', ?)",
        (case_b_id, str(mosdepth_summary)),
    )

    # Insert phased SNVs (including multi-hit TP53 SNV + SV and CYP2D6 SNV)
    cur.execute(
        "INSERT INTO variants_snv (case_id, chrom, pos, ref, alt, gene_symbol, hgvs_p, consequence, genotype, phase_set, haplotype, acmg_class, acmg_criteria, acmg_score, depth, vaf) "
        "VALUES (?, 'chr17', 7674220, 'G', 'A', 'TP53', 'p.Arg248Gln', 'missense_variant', '0|1', '7660000', 'HP1', 'Likely Pathogenic', 'PM2,PP3', 3, 30, 0.5)",
        (case_b_id,),
    )
    snv_id = cur.lastrowid

    cur.execute(
        "INSERT INTO variants_snv (case_id, chrom, pos, ref, alt, gene_symbol, hgvs_p, consequence, genotype, phase_set, haplotype, acmg_class, depth, vaf) "
        "VALUES (?, 'chr22', 42128945, 'C', 'T', 'CYP2D6', 'p.Pro34Ser', 'missense_variant', '1|0', '42120000', 'HP2', 'VUS', 28, 0.48)",
        (case_b_id,),
    )

    # Insert second-hit SV in TP53
    cur.execute(
        "INSERT INTO variants_sv (case_id, chrom, start, end, sv_type, sv_len, genes_affected, acmg_sv_class, genotype) "
        "VALUES (?, 'chr17', 7670000, 7676000, 'DEL', -6000, 'TP53', 'Pathogenic', '0/1')",
        (case_b_id,),
    )

    # Create a virtual panel with TP53 & BRCA1
    cur.execute(
        "INSERT INTO gene_panels (name, code, category, description) VALUES ('Hereditary Cancer', 'HC_TEST', 'Oncology', 'Test panel')"
    )
    panel_id = cur.lastrowid
    cur.execute(
        "INSERT INTO gene_panel_versions (panel_id, version_str, gene_list_json, gene_count, is_active) VALUES (?, 'v1.0', ?, 2, 1)",
        (panel_id, json.dumps(["TP53", "BRCA1"])),
    )

    conn.commit()
    conn.close()

    return {
        "client": app.test_client(),
        "case_id": case_b_id,
        "snv_id": snv_id,
        "panel_id": panel_id,
    }


def test_acmg_bayesian_points_calculator():
    pts, cls, codes = calculate_acmg_bayesian_points(["PVS1", "PM2"])
    assert pts == 10
    assert cls == "Pathogenic"
    assert codes == ["PVS1", "PM2"]

    pts2, cls2, _ = calculate_acmg_bayesian_points(["BA1"])
    assert pts2 == -8
    assert cls2 == "Benign"

    pts3, cls3, _ = calculate_acmg_bayesian_points(["PM2", "PP3"])
    assert pts3 == 3
    assert cls3 == "VUS"


def test_qc_analytics_endpoint(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]
    res = client.get(f"/api/cases/{cid}/qc_analytics")
    assert res.status_code == 200
    data = res.get_json()
    assert data["status"] == "success"

    # 1. Cohort distributions
    cohort = data["cohort_qc"]
    assert cohort["total_cases_in_db"] == 3
    depth_dist = next(d for d in cohort["distributions"] if d["key"] == "mean_depth")
    assert depth_dist["active_value"] == 30.2
    assert depth_dist["rank"] == 2
    assert depth_dist["percentile"] == pytest.approx(66.7, abs=0.2)

    # 2. Per-chromosome depth
    chrom = data["chrom_depth"]
    assert chrom["available"] is True
    assert chrom["autosomal_median"] == 30.0
    chrx = next(c for c in chrom["chromosomes"] if c["chrom"] == "chrX")
    assert chrx["norm_ratio"] == 0.5

    # 3. Authentic LongPhase haploblocks N50
    phasing = data["phasing"]
    assert phasing["available"] is True
    assert phasing["total_blocks"] == 3
    assert phasing["max_block_mb"] == 2.0
    assert phasing["phase_block_n50_bp"] == 2000000
    assert phasing["phased_het_pct"] == 100.0

    # 4. Integrated Multi-Hit Gene detection (TP53 SNV + SV)
    mh = data["multi_hit"]
    assert mh["total_multi_hit_genes"] >= 1
    tp53 = next(g for g in mh["genes"] if g["gene_symbol"] == "TP53")
    assert "SNV" in tp53["modalities"] and "SV" in tp53["modalities"]
    assert "Cross-Modal" in tp53["hit_type"]

    # 5. CMRG & PGx summary
    cyp = next(l for l in data["cmrg_pgx"] if l["gene"] == "CYP2D6")
    assert cyp["snv_count"] == 1
    assert cyp["phased_snv_count"] == 1


def test_panel_coverage_audit_endpoint(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]
    pid = v15_env["panel_id"]

    res = client.get(f"/api/cases/{cid}/panel_coverage?panel_id={pid}")
    assert res.status_code == 200
    data = res.get_json()
    assert data["available"] is True
    assert data["summary"]["total"] == 2
    assert data["summary"]["pass_20x"] == 1
    assert data["summary"]["low"] == 1
    # Lowest coverage sorted first (BRCA1 12.0x before TP53 28.5x)
    assert data["genes"][0]["gene_symbol"] == "BRCA1"
    assert data["genes"][0]["qc_status"].startswith("Low")
    assert data["genes"][1]["gene_symbol"] == "TP53"
    assert data["genes"][1]["pct_20x"] == 95.0


def test_acmg_override_and_audit_trail(v15_env):
    client = v15_env["client"]
    snv_id = v15_env["snv_id"]

    res = client.post(
        f"/api/variants/snv/{snv_id}/acmg_override",
        json={
            "criteria": ["PVS1", "PM2", "PP3"],
            "reviewer": "Dr. CoreBM",
            "rationale": "Confirmed LoF in canonical transcript",
        },
    )
    assert res.status_code == 200
    data = res.get_json()
    assert data["acmg_class"] == "Pathogenic"
    assert data["bayesian_points"] == 11
    assert len(data["audit_log"]) == 1
    assert data["audit_log"][0]["reviewer"] == "Dr. CoreBM"

    # Verify audit endpoint reflects persisted state
    res2 = client.get(f"/api/variants/snv/{snv_id}/acmg_audit")
    assert res2.status_code == 200
    a_data = res2.get_json()
    assert a_data["current"]["acmg_class"] == "Pathogenic"
    assert a_data["current"]["acmg_score"] == 11
    assert len(a_data["audit_log"]) == 1


def test_header_logo_2a_and_qc_analytics_script_rendered(v15_env):
    client = v15_env["client"]
    res = client.get("/")
    assert res.status_code == 200
    html = res.get_data(as_text=True)
    assert "corebm_variant_explorer_logo.png" in html
    assert "qc_analytics.js" in html
    assert "qcYieldDepthDensityBox" in html
    assert "selectYieldDepthMetric" in html
    assert "deleteCaseBtn" in html
    assert "epi2meProgressBox" in html
    assert "qcPanelCoverageSelect" in html
    # Verify Clínic logo pill is positioned after the New Case / Ingest button (right side of header)
    assert html.index("openUploadModalBtn") < html.index("clinic-logo-pill")


def test_delete_case_endpoint(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]
    res = client.delete(f"/api/cases/{cid}")
    assert res.status_code == 200
    data = res.get_json()
    assert data["status"] == "success"
    assert data["deleted_case_id"] == cid

    res_check = client.get(f"/api/cases/{cid}")
    assert res_check.status_code == 404

    res_404 = client.delete(f"/api/cases/{cid}")
    assert res_404.status_code == 404


def test_async_import_job_validation(v15_env):
    client = v15_env["client"]
    res = client.post("/api/cases/import_epi2me_async", json={"sample_dir": "/nonexistent/path/xyz"})
    assert res.status_code == 404
    res2 = client.get("/api/cases/import_jobs/doesnotexist")
    assert res2.status_code == 404


def test_igv_ont_depth_coverage_auto_discovery(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]
    res = client.get(f"/api/igv/config?case_id={cid}")
    assert res.status_code == 200
    data = res.get_json()
    cov_tracks = [t for t in data.get("tracks", []) if t.get("category") == "coverage"]
    assert len(cov_tracks) == 1
    assert "regions.bed.gz" in cov_tracks[0]["url"]
    assert cov_tracks[0]["format"] == "bedgraph"


def test_gene_exon_coverage_endpoint(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]
    res = client.get(f"/api/cases/{cid}/gene_exon_coverage?gene=TP53")
    assert res.status_code == 200
    data = res.get_json()
    assert data["available"] is True
    assert data["gene_symbol"] == "TP53"
    assert len(data["transcripts"]) >= 1
    tx0 = data["transcripts"][0]
    assert len(tx0["exons"]) >= 5
    assert "limitation_text" in tx0


def test_hpo_dictionary_and_variant_filtering(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]

    # 1. HPO stats & search
    st = client.get("/api/hpo/stats").get_json()
    assert st["term_count"] > 10000
    assert st["unique_gene_count"] > 4000

    sr = client.get("/api/hpo/search?q=TP53&limit=10").get_json()
    assert sr["total"] > 0
    first_id = sr["terms"][0]["id"]

    # 2. HPO term detail
    td = client.get(f"/api/hpo/terms/{first_id}").get_json()
    assert "TP53" in td["term"]["genes"]

    # 3. Filter SNVs and SVs by that HPO term -> should return TP53 hits
    snv_r = client.get(f"/api/variants/snv?case_id={cid}&hpo_ids={first_id}").get_json()
    assert any(v["gene_symbol"] == "TP53" for v in snv_r["variants"])

    sv_r = client.get(f"/api/variants/sv?case_id={cid}&hpo_ids={first_id}").get_json()
    assert any("TP53" in (v.get("genes_affected") or "") for v in sv_r["structural_variants"])

    # 4. Verify HPO UI & Clinical Dictionaries tab rendered
    html = client.get("/").get_data(as_text=True)
    assert "hpo-view" in html
    assert "snvHpoInput" in html
    assert "svHpoInput" in html
    assert "methHpoInput" in html
    assert "hpo_dictionary.js" in html
    assert "sidebar-divider" in html
    assert "fa-book-open" in html


def test_panel_coverage_limitations_includes_low_exons(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]
    pid = v15_env["panel_id"]
    res = client.get(f"/api/cases/{cid}/panel_coverage_limitations?panel_id={pid}")
    assert res.status_code == 200
    data = res.get_json()
    assert data["available"] is True
    assert data["low_gene_count"] == 1
    assert "BRCA1" in data["limitation_text"]
    assert "Low-Coverage Exons" in data["limitation_text"]
    brca1 = next(g for g in data["affected_genes"] if g["gene_symbol"] == "BRCA1")
    assert len(brca1["low_exons"]) > 0


def test_clinical_report_curated_only_and_authentic_metrics(v15_env):
    client = v15_env["client"]
    cid = v15_env["case_id"]

    # Add a coverage limitation finding explicitly to the clinical report
    lim_payload = {
        "id": "cov-lim-test-1",
        "type": "COVERAGE_LIMITATION",
        "gene_symbol": "Hereditary Cancer (v1.0)",
        "acmg_class": "ISO 15189 Coverage Limitation",
        "notes": "ISO 15189 Coverage Limitation — Hereditary Cancer || Genes with Low Coverage (<15x, n=1): BRCA1 (12.0x) || Specific Low-Coverage Exons (<15x, MANE Select): BRCA1 (NM_007294.4) [Low exons <15x: 1]: Exon 1 (12.0x, min 12x, 10.0% >=20x)",
    }
    post_res = client.post(f"/api/cases/{cid}/report_findings", json=lim_payload)
    assert post_res.status_code == 200

    # Fetch JSON report
    rep = client.get(f"/api/reports/{cid}/download?format=json").get_json()
    # 1. Authentic Assay Metrics (never 'Not Measured' when case has depth, n50, haploblocks)
    specs = rep["assay_specifications"]
    assert specs["mean_target_coverage"] == "30.20x"
    assert "15.2 kb" in specs["read_n50"]
    assert "2.00 Mb" in specs["phase_block_n50"]

    # 2. Coverage limitation is separated from SNVs and placed in coverage_limitations
    findings = rep["actionable_findings"]
    assert len(findings["snvs_indels"]) == 0
    assert len(findings["coverage_limitations"]) == 1

    # 3. Strict Curated-Only: no uncurated phasing pairs or STRs leak into the report
    assert len(findings["phased_compound_heterozygous"]) == 0
    assert len(findings["repeat_expansions"]) == 0

    # 4. HTML report renders Section 6 with the Low gene & Low exon details
    html_rep = client.get(f"/api/reports/{cid}/download?format=html").get_data(as_text=True)
    assert "6. Sequencing Coverage Limitations (ISO 15189)" in html_rep
    assert "BRCA1" in html_rep
    assert "Exon 1" in html_rep

    # 5. Main page has dedicated panels-view tab under Reference & no openGenePanelModalBtn in SNV/SV/Meth
    main_html = client.get("/").get_data(as_text=True)
    assert 'id="panels-view"' in main_html
    assert 'data-view="panels-view"' in main_html
    assert "openGenePanelModalBtn" not in main_html
