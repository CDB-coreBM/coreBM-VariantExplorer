"""
Unit tests for STR Clinical Rules and Tandem Repeat Diagnostic Engine.
Validates loading of 56 clinical loci, allele dosage (num_allele_pathogenic),
abnormal insertion cutoffs (max_normal_n == 0), and patient-only distribution plotting.
"""

import json
import unittest
from variant_explorer.app import create_app
from variant_explorer.tandem_repeats import TandemRepeatEngine, compute_revcomp


class TestSTRClinicalRules(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = create_app()
        cls.client = cls.app.test_client()

    def test_rules_file_loading_56_genes(self):
        """Verify that all 56 clinical loci are loaded from str_clinical_rules.tsv."""
        catalog = TandemRepeatEngine.get_catalog(reload_if_changed=True)
        self.assertGreaterEqual(len(catalog), 56)

        # Core clinical loci must be present with accurate metadata
        self.assertIn("RFC1", catalog)
        self.assertIn("FXN", catalog)
        self.assertIn("HTT", catalog)
        self.assertIn("C9ORF72", catalog)
        self.assertIn("FMR1", catalog)
        self.assertIn("DAB1", catalog)
        self.assertIn("SAMD12", catalog)
        self.assertIn("CSTB", catalog)

        rfc1 = catalog["RFC1"]
        self.assertEqual(rfc1["num_allele_pathogenic"], 2)
        self.assertEqual(rfc1["max_normal_n"], 15)
        self.assertEqual(rfc1["min_pathogenic_n"], 250)
        self.assertEqual(rfc1["motif"], "AAGGG")
        self.assertEqual(rfc1["clinical_motifs_revcomp"], "CCCTT")
        self.assertIn("CANVAS", rfc1["pathology"])

        fxn = catalog["FXN"]
        self.assertEqual(fxn["num_allele_pathogenic"], 2)
        self.assertEqual(fxn["max_normal_n"], 43)
        self.assertEqual(fxn["min_pathogenic_n"], 66)
        self.assertIn("Friedreich", fxn["pathology"])

        htt = catalog["HTT"]
        self.assertEqual(htt["num_allele_pathogenic"], 1)
        self.assertEqual(htt["max_normal_n"], 35)
        self.assertEqual(htt["min_pathogenic_n"], 40)
        self.assertIn("Huntington", htt["pathology"])

    def test_motif_reverse_complement_computation(self):
        """Verify reverse complement computation for single and slashed motifs."""
        self.assertEqual(compute_revcomp("AAGGG"), "CCCTT")
        self.assertEqual(compute_revcomp("GAA"), "TTC")
        self.assertEqual(compute_revcomp("CAG/CTG"), "CTG/CAG")
        self.assertEqual(compute_revcomp("ATTCT/ATTGT"), "AGAAT/ACAAT")
        self.assertEqual(compute_revcomp("NA"), "NA")

    def test_recessive_dosage_evaluation_rfc1_fxn(self):
        """Verify autosomal recessive loci distinguish carrier from affected."""
        # RFC1: normal cutoff = 15, path cutoff = 250, num_allele_pathogenic = 2
        norm = TandemRepeatEngine.evaluate_repeat_allele("RFC1", 10, 10, "AAGGG")
        self.assertEqual(norm["status"], "Normal Range")

        carrier = TandemRepeatEngine.evaluate_repeat_allele("RFC1", 260, 10, "AAGGG")
        self.assertEqual(carrier["status"], "Premutation (Recessive Carrier)")
        self.assertEqual(carrier["acmg_class"], "Carrier / VUS")
        self.assertIn("Autosomal Recessive", carrier["clinical_significance"])

        affected = TandemRepeatEngine.evaluate_repeat_allele("RFC1", 300, 280, "AAGGG")
        self.assertEqual(affected["status"], "Pathogenic Biallelic Expansion")
        self.assertEqual(affected["acmg_class"], "Pathogenic")

        # FXN: normal <= 43, path >= 66
        fxn_norm = TandemRepeatEngine.evaluate_repeat_allele("FXN", 9, 9, "GAA")
        self.assertEqual(fxn_norm["status"], "Normal Range")

        fxn_carrier = TandemRepeatEngine.evaluate_repeat_allele("FXN", 80, 14, "GAA")
        self.assertEqual(fxn_carrier["status"], "Premutation (Recessive Carrier)")

        fxn_affected = TandemRepeatEngine.evaluate_repeat_allele("FXN", 85, 120, "GAA")
        self.assertEqual(fxn_affected["status"], "Pathogenic Biallelic Expansion")

    def test_dominant_dosage_evaluation_htt(self):
        """Verify autosomal dominant loci require only 1 expanded allele."""
        # HTT: normal <= 35, path >= 40
        norm = TandemRepeatEngine.evaluate_repeat_allele("HTT", 17, 21, "CAG")
        self.assertEqual(norm["status"], "Normal Range")

        inter = TandemRepeatEngine.evaluate_repeat_allele("HTT", 18, 37, "CAG")
        self.assertIn("Intermediate", inter["status"])

        path = TandemRepeatEngine.evaluate_repeat_allele("HTT", 17, 45, "CAG")
        self.assertEqual(path["status"], "Pathogenic Full Expansion")
        self.assertEqual(path["acmg_class"], "Pathogenic")

    def test_abnormal_insertion_loci_dab1_samd12(self):
        """Verify loci where max_normal_n == 0 treat any insertion as abnormal."""
        # DAB1: max_normal = 0, path = 31
        dab1_zero = TandemRepeatEngine.evaluate_repeat_allele("DAB1", 0, 0, "ATTTC")
        self.assertEqual(dab1_zero["status"], "Normal Range")

        dab1_path = TandemRepeatEngine.evaluate_repeat_allele("DAB1", 35, 0, "ATTTC")
        self.assertEqual(dab1_path["status"], "Pathogenic Full Expansion")

    def test_api_repeats_no_simulated_cohort_dots(self):
        """Verify /api/repeats returns empty reference_distribution to prevent demo dots."""
        res = self.client.get("/api/repeats?case_id=3")
        self.assertEqual(res.status_code, 200)
        data = res.get_json()
        self.assertEqual(data.get("status"), "success")
        self.assertEqual(data.get("reference_distribution"), {})
        self.assertGreater(len(data.get("repeats", [])), 0)

        # Confirm each repeat record has pathology and allele sizing
        rep = data["repeats"][0]
        self.assertIn("pathology", rep)
        self.assertIn("allele1_copies", rep)
        self.assertIn("allele2_copies", rep)
        self.assertIn("num_allele_pathogenic", rep)

    def test_api_repeats_full_clinical_panel_and_uncalled_loci(self):
        """Verify evaluated loci (29) are returned in repeats, while uncalled loci are in non_evaluated."""
        res = self.client.get("/api/repeats?case_id=3")
        self.assertEqual(res.status_code, 200)
        data = res.get_json()
        self.assertEqual(data.get("status"), "success")
        self.assertEqual(data.get("count"), 29)
        self.assertEqual(data.get("evaluated_count"), 29)
        self.assertGreaterEqual(data.get("non_evaluated_count"), 27)

        repeats = data.get("repeats", [])
        self.assertEqual(len(repeats), 29)
        gene_map = {r["gene_symbol"]: r for r in repeats}

        # Evaluated locus RFC1 and HTT
        self.assertIn("RFC1", gene_map)
        rfc1 = gene_map["RFC1"]
        self.assertTrue(rfc1.get("is_evaluated"))
        self.assertEqual(rfc1.get("status"), "Intermediate (Mutable Normal)")
        self.assertIsNotNone(rfc1.get("allele_1_count"))

        self.assertIn("HTT", gene_map)
        htt = gene_map["HTT"]
        self.assertTrue(htt.get("is_evaluated"))
        self.assertEqual(htt.get("status"), "Normal Range")
        self.assertIsNotNone(htt.get("allele_1_count"))

        # Non-evaluated loci from rules (e.g. DAB1, GIPC1, ABCD3)
        non_eval_list = data.get("non_evaluated", [])
        self.assertGreaterEqual(len(non_eval_list), 27)
        non_eval_map = {r["gene_symbol"]: r for r in non_eval_list}

        for uncalled_gene in ("DAB1", "GIPC1", "ABCD3", "FGF14"):
            self.assertIn(uncalled_gene, non_eval_map)
            rec = non_eval_map[uncalled_gene]
            self.assertFalse(rec.get("is_evaluated"))
            self.assertEqual(rec.get("status"), "Not Evaluated in Assay")
            self.assertIsNone(rec.get("allele_1_count"))
            self.assertIsNone(rec.get("allele_2_count"))
            self.assertTrue(len(rec.get("clinical_motifs_str", "")) > 0)
            self.assertIn("not targeted", rec.get("clinical_significance", "").lower())

    def test_case_summary_includes_repeats_metrics(self):
        """Verify /api/cases/<id> returns repeats_metrics so sidebar badge updates immediately on load."""
        res = self.client.get("/api/cases/3")
        self.assertEqual(res.status_code, 200)
        data = res.get_json()
        case_data = data.get("data", {})
        self.assertIn("repeats_metrics", case_data)
        rep_m = case_data["repeats_metrics"]
        self.assertEqual(rep_m.get("total_repeats"), 29)


if __name__ == "__main__":
    unittest.main()
