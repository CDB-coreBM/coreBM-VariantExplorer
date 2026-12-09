"""
Regression & verification tests for v1.4 audit fixes:
- Dynamic EPI2ME wf-human-variation directory discovery (any sample prefix)
- Authentic stats.json parsing with Zero Simulation Policy
- Modkit 5mC ('m') vs 5hmC ('h') filtering & live Tabix Methylartist per-CpG + HP1/HP2 plotting
- Sniffles2 DR/DV/VAF/STRAND + Spectre FORMAT/CN + chr2 normalization
- Prioritized Circos SV API & type filtering for WGS callsets
- IGV track category tagging, phased methylation BigWigs, local reference FASTA, and streaming security
- Clinical report download endpoint fix
"""

import gzip
import json
import os
import tempfile
import unittest

from variant_explorer.app import create_app
from variant_explorer.epi2me_importer import (
    discover_epi2me_files,
    _parse_stats_json,
    import_epi2me_directory,
)
from variant_explorer.sv_parser import parse_vcf_sv_content


class TestV14Epi2meSvMethIgv(unittest.TestCase):
    def setUp(self):
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.db_path = os.path.join(self.tmp_dir.name, "test_v14.db")
        self.app = create_app(db_path=self.db_path)
        self.app.config["TESTING"] = True
        self.client = self.app.test_client()

    def tearDown(self):
        self.tmp_dir.cleanup()

    def test_sv_parser_sniffles2_real_format_and_spectre_cnv(self):
        """Sniffles2 DR/DV/VAF/STRAND, uppercase CHR2 BND, intergenic filtering, and Spectre FORMAT/CN."""
        vcf_lines = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1",
            # Sniffles2 DEL with DR=9, DV=5, VAF=0.357, STRAND=+-, intergenic ANN
            "chr1\t10616\tSniffles2.DEL.1\t" + ("A" * 109) + "\tA\t55.0\tPASS\t"
            "PRECISE;SVTYPE=DEL;SVLEN=-108;END=10723;SUPPORT=5;STRAND=+-;VAF=0.357;"
            "ANN=A|intergenic_region|MODIFIER|CHR_START-DDX11L1|CHR_START-DDX11L1|intergenic_region|CHR_START-DDX11L1|||n.1del||||||\t"
            "GT:GQ:DR:DV:PS\t0|1:24:9:5:10234",
            # Sniffles2 BND with uppercase CHR11 in ALT
            "chr1\t180088\tSniffles2.BND.1\tN\tN[CHR11:175279[\t40.0\tPASS\t"
            "SVTYPE=BND;SUPPORT=8;VAF=0.32\tGT:GQ:DR:DV\t0/1:30:17:8",
            # Spectre CNV with CN in FORMAT and no SVLEN (derived from END - POS)
            "chr3\t71118000\tSpectre.DEL.1\tN\t<DEL>\t.\tPASS\t"
            "END=71214000;SVTYPE=DEL;ANN=<DEL>|exon_loss_variant|HIGH|FOXP1|FOXP1|transcript|NM_001\t"
            "GT:HO:GQ:CN\t0/1:0.0:60:1",
        ]
        recs = parse_vcf_sv_content(vcf_lines, case_id=1)
        self.assertEqual(len(recs), 3)

        # 1. Sniffles2 DEL
        d = recs[0]
        self.assertEqual(d["support_reads"], 5)
        self.assertEqual(d["total_depth"], 14)  # DR(9) + DV(5), NOT fabricated 2*support
        self.assertAlmostEqual(d["vaf"], 0.357, places=3)
        self.assertEqual(d["genes_affected"], "Intergenic")  # intergenic_region excluded

        # 2. BND chr2 normalized from CHR11 -> chr11
        b = recs[1]
        self.assertEqual(b["sv_type"], "BND")
        self.assertEqual(b["chr2"], "chr11")
        self.assertEqual(b["pos2"], 175279)
        self.assertEqual(b["total_depth"], 25)
        self.assertAlmostEqual(b["vaf"], 0.32, places=2)

        # 3. Spectre CNV with FORMAT/CN and END-derived length
        c = recs[2]
        self.assertEqual(c["sv_len"], 96000)
        self.assertIn("CN=1", c["notes"])
        self.assertIn("Copy Number: 1", c["clinical_impact"])

    def test_epi2me_dynamic_discovery_and_stats_parsing(self):
        """EPI2ME discovery works for arbitrary sample prefixes (not just bam_pass) and parses real stats.json."""
        epi_dir = os.path.join(self.tmp_dir.name, "PATIENT_XYZ")
        os.makedirs(epi_dir)

        stats_payload = {
            "Yield": 72500000000,
            "N50": 18400,
            "Median read length": 6120,
            "Total depth (mean)": 24.5,
            "Mean read quality": 25.1,
            "Read number": 11000000,
            "Reads mapped": 10890000,
            "Reads mapped (%)": 99.0,
            "Transition/Transversion rate": 2.01,
            "Predicted sex chromosome karyotype": "XX",
        }
        with open(os.path.join(epi_dir, "PATIENT_XYZ.stats.json"), "w") as f:
            json.dump(stats_payload, f)
        with open(os.path.join(epi_dir, "params.json"), "w") as f:
            json.dump({"sample_name": "PATIENT_XYZ"}, f)

        # Minimal SV VCF with custom prefix
        sv_vcf_path = os.path.join(epi_dir, "PATIENT_XYZ.wf_sv.vcf.gz")
        with gzip.open(sv_vcf_path, "wt") as f:
            f.write("##fileformat=VCFv4.2\n")
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPATIENT_XYZ\n")
            f.write("chr9\t130854000\tBND1\tN\tN[chr22:23290413[\t60\tPASS\tSVTYPE=BND;SUPPORT=18;VAF=0.45;GENES=ABL1,BCR\tGT:DR:DV\t0/1:22:18\n")
            f.write("chr2\t47410000\tDEL1\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;SVLEN=-14000;END=47424000;SUPPORT=20;VAF=0.50;GENES=MSH2\tGT:DR:DV\t0/1:20:20\n")

        # Dummy BigWig tracks
        for fn in ("PATIENT_XYZ.wf_mods.5mC.bw", "PATIENT_XYZ.wf_mods.1-5mC.bw", "PATIENT_XYZ.wf_mods.2-5mC.bw"):
            with open(os.path.join(epi_dir, fn), "wb") as f:
                f.write(b"BW")

        discovered = discover_epi2me_files(epi_dir)
        self.assertEqual(discovered["suggested_case_code"], "PATIENT_XYZ")
        self.assertTrue(discovered["sv_vcf"].endswith("PATIENT_XYZ.wf_sv.vcf.gz"))
        self.assertTrue(discovered["methylation_bw"].endswith("PATIENT_XYZ.wf_mods.5mC.bw"))
        self.assertTrue(discovered["methylation_h1_bw"].endswith("PATIENT_XYZ.wf_mods.1-5mC.bw"))
        self.assertTrue(discovered["methylation_h2_bw"].endswith("PATIENT_XYZ.wf_mods.2-5mC.bw"))

        # Zero-simulation empty stats check
        empty_qc = _parse_stats_json({})
        self.assertEqual(empty_qc["yield_gb"], 0.0)
        self.assertEqual(empty_qc["n50"], 0)
        self.assertEqual(empty_qc["mean_depth"], 0.0)
        self.assertEqual(empty_qc["karyotype"], "Unknown")

        # Import via REST API (scan + import)
        scan_resp = self.client.post("/api/cases/scan_epi2me", json={"sample_dir": epi_dir})
        self.assertEqual(scan_resp.status_code, 200)
        self.assertEqual(scan_resp.get_json()["suggested_case_code"], "PATIENT_XYZ")

        imp_resp = self.client.post("/api/cases/import_epi2me", json={"sample_dir": epi_dir})
        self.assertEqual(imp_resp.status_code, 200)
        cid = imp_resp.get_json()["case_id"]

        # Verify authentic QC metrics stored
        case_resp = self.client.get(f"/api/cases/{cid}")
        self.assertEqual(case_resp.status_code, 200)
        c_data = case_resp.get_json()["data"]["case"]
        self.assertEqual(c_data["n50"], 18400)
        self.assertEqual(c_data["median_read_length"], 6120)
        self.assertAlmostEqual(c_data["mean_depth"], 24.5, places=1)
        self.assertEqual(c_data["karyotype"], "XX")
        self.assertEqual(c_data["gender"], "Female")

        # Verify Circos endpoint supports type filtering and returns total_sv_count
        circos_all = self.client.get(f"/api/variants/sv/circos?case_id={cid}&limit=10").get_json()
        self.assertEqual(circos_all["total_sv_count"], 2)
        self.assertEqual(circos_all["count"], 2)
        circos_bnd = self.client.get(f"/api/variants/sv/circos?case_id={cid}&sv_type=BND").get_json()
        self.assertEqual(circos_bnd["count"], 1)
        self.assertEqual(circos_bnd["structural_variants"][0]["sv_type"], "BND")

        # Verify IGV config includes explicit categories & phased H1/H2 methylation BigWigs
        igv_resp = self.client.get(f"/api/igv/config?case_id={cid}").get_json()
        tracks = igv_resp["config"]["tracks"]
        categories = {t.get("category") for t in tracks}
        self.assertIn("genes", categories)
        self.assertIn("sv", categories)
        self.assertIn("methylation", categories)
        meth_tracks = [t for t in tracks if t.get("category") == "methylation"]
        self.assertEqual(len(meth_tracks), 3)  # aggregate + HP1 + HP2

        # Verify report download works without NameError/TypeError
        dl_resp = self.client.get(f"/api/reports/{cid}/download?format=html")
        self.assertEqual(dl_resp.status_code, 200)
        self.assertIn(b"PATIENT_XYZ", dl_resp.data)

    def test_methylation_min_percent_filter_and_streaming_security(self):
        """GET /api/methylation honors min_percent, and /api/stream/files rejects unregistered files with same basename."""
        res = self.client.post("/api/cases", json={"case_id": "METH-TEST-1", "patient_name": "Meth Patient"})
        cid = res.get_json()["case_id"]

        bed_content = (
            "chr3\t36993100\t36993600\tMLH1_Promoter\t50\t+\t36993100\t36993600\t0,0,0\t40\t82.5\t33\t7\n"
            "chr10\t129467200\t129467500\tMGMT_Promoter\t50\t+\t129467200\t129467500\t0,0,0\t40\t5.0\t2\t38\n"
        )
        up = self.client.post(f"/api/cases/{cid}/upload", data={"file_type": "bedmethyl", "content": bed_content})
        self.assertEqual(up.status_code, 200)

        all_m = self.client.get(f"/api/methylation?case_id={cid}").get_json()
        self.assertEqual(all_m["total"], 2)

        high_m = self.client.get(f"/api/methylation?case_id={cid}&min_percent=50").get_json()
        self.assertEqual(high_m["total"], 1)
        self.assertEqual(high_m["regions"][0]["gene_symbol"], "MLH1")

        bad_m = self.client.get(f"/api/methylation?case_id={cid}&min_percent=150")
        self.assertEqual(bad_m.status_code, 400)

        # Streaming security: arbitrary file in /tmp with allowed extension must return 403
        unreg_file = os.path.join(self.tmp_dir.name, "secret.txt")
        with open(unreg_file, "w") as f:
            f.write("secret")
        sec_resp = self.client.get(f"/api/stream/files/{unreg_file.lstrip('/')}")
        self.assertEqual(sec_resp.status_code, 403)


if __name__ == "__main__":
    unittest.main()
