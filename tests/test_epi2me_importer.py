import unittest
import os
import json
import sqlite3
from variant_explorer.app import create_app
from variant_explorer.models import init_db, get_db_connection
from variant_explorer.tandem_repeats import TandemRepeatEngine
from variant_explorer.snv_parser import parse_vcf_snv_content
from variant_explorer.sv_parser import parse_vcf_sv_content


class TestEPI2MEPipelineStructure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = create_app()
        cls.app.config['TESTING'] = True
        cls.client = cls.app.test_client()

    def test_str_vcf_parser(self):
        """Test Straglr/TRGT STR VCF parsing with real EPI2ME repeat format."""
        vcf_sample = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbam_pass",
            "chr4\t3074876\t.\tA\t<STR20>,<STR17>\t.\tPASS\tSVTYPE=DUP;END=3074933;REF=19;RU=CAG;REPID=HTT;VARID=HTT;STR_STATUS=normal,normal;STR_NORMAL_MAX=35;STR_PATHOLOGIC_MIN=40;Disease=Huntington\tGT:REPCN\t1/2:20/17",
            "chr4\t39348424\t.\tT\t<STR110>,<STR10>\t.\tPASS\tSVTYPE=DUP;END=39348480;REF=11;RU=AARRG;REPID=RFC1;VARID=RFC1;STR_STATUS=full_mutation,normal;STR_NORMAL_MAX=25;STR_PATHOLOGIC_MIN=100;InheritanceMode=AR;Disease=CANVAS\tGT:REPCN\t1/2:110/10"
        ]
        records = TandemRepeatEngine.parse_str_vcf(vcf_sample, case_id=999)
        self.assertEqual(len(records), 2)
        
        htt = next(r for r in records if r["gene_symbol"] == "HTT")
        self.assertEqual(htt["allele_1_count"], 20)
        self.assertEqual(htt["allele_2_count"], 17)
        self.assertEqual(htt["status"], "Normal Range")
        self.assertEqual(htt["acmg_class"], "Benign")

        rfc1 = next(r for r in records if r["gene_symbol"] == "RFC1")
        self.assertEqual(rfc1["allele_1_count"], 110)
        self.assertEqual(rfc1["allele_2_count"], 10)
        self.assertIn("Carrier", rfc1["status"])

    def test_sv_parser_ann_and_cnv(self):
        """Test SnpEff ANN parsing and Spectre copy number handling on SVs."""
        vcf_sample = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbam_pass",
            "chr3\t71118000\tSpectre.DEL.1\tN\t<DEL>\t.\tPASS\tEND=71214000;SVLEN=96000;SVTYPE=DEL;CN=1;ANN=<DEL>|exon_loss_variant|HIGH|FOXP1|FOXP1|transcript|NM_001244810.2\tGT\t0/1",
            "chr1\t1000\tSniffles.INS.1\tA\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=80;CLNSIG=Pathogenic;CLNDN=Cardiomyopathy\tGT:DP:AF\t0/1:30:0.5"
        ]
        records = parse_vcf_sv_content(vcf_sample, case_id=999)
        self.assertEqual(len(records), 2)

        foxp1 = records[0]
        self.assertEqual(foxp1["genes_affected"], "FOXP1")
        self.assertEqual(foxp1["acmg_sv_class"], "Likely Pathogenic")
        self.assertIn("CN=1", foxp1["notes"])

        clinvar_sv = records[1]
        self.assertEqual(clinvar_sv["acmg_sv_class"], "Pathogenic")
        self.assertIn("Cardiomyopathy", clinvar_sv["clinical_impact"])

    def test_snv_parser_ann_and_clinvar(self):
        """Test SnpEff ANN parsing and ClinVar annotations on SNVs."""
        vcf_sample = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbam_pass",
            "chr17\t7673802\t.\tC\tT\t60\tPASS\tANN=T|missense_variant|MODERATE|TP53|TP53|transcript|NM_000546.6|Coding|4/11|c.743G>A|p.Arg248Gln|||||;CLNSIG=Pathogenic;CLNDN=Li-Fraumeni_syndrome;RS=28934578\tGT:DP:AD:AF:PS\t0/1:40:20,20:0.5:7670000"
        ]
        records = parse_vcf_snv_content(vcf_sample, case_id=999)
        self.assertEqual(len(records), 1)
        tp53 = records[0]
        self.assertEqual(tp53["gene_symbol"], "TP53")
        self.assertEqual(tp53["hgvs_c"], "c.743G>A")
        self.assertEqual(tp53["hgvs_p"], "p.Arg248Gln")
        self.assertEqual(tp53["clinvar_sig"], "Pathogenic")
        self.assertEqual(tp53["disease_name"], "Li-Fraumeni syndrome")
        self.assertEqual(tp53["rsid"], "rs28934578")


if __name__ == "__main__":
    unittest.main()
