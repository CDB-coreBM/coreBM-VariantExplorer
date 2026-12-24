"""
Tandem Repeat & Short Tandem Repeat (STR) Clinical Engine.
Consumes TRGT (Tandem Repeat Genotyping Tool) and Straglr outputs.

Loads clinical definitions, pathogenic thresholds, and motif definitions dynamically
from an external rules file (variant_explorer/data/str_clinical_rules.tsv or user override
in data_store/str_clinical_rules.tsv).

Only clinical calls and alleles from the active patient sample are evaluated and visualized.
"""

import csv
import gzip
import json
import os
from pathlib import Path
from typing import Dict, Any, List, Optional, Union

# Watson-Crick DNA translation table
_DNA_TRANS = str.maketrans("ATCGatcgNn", "TAGCtagcNn")


def compute_revcomp(motif: str) -> str:
    """Compute reverse complement of a DNA motif (or '/' separated motifs)."""
    if not motif or motif == "NA":
        return "NA"
    parts = motif.split("/")
    rc_parts = [p[::-1].translate(_DNA_TRANS) for p in parts]
    return "/".join(rc_parts)


class _DynamicLociProxy(dict):
    """
    Transparent dictionary proxy for TandemRepeatEngine.PATHOGENIC_REPEAT_LOCI
    that always accesses the dynamically loaded external catalog.
    """
    def __getitem__(self, key):
        return TandemRepeatEngine.get_catalog().__getitem__(key)

    def get(self, key, default=None):
        return TandemRepeatEngine.get_catalog().get(key, default)

    def __contains__(self, key):
        return TandemRepeatEngine.get_catalog().__contains__(key)

    def __iter__(self):
        return iter(TandemRepeatEngine.get_catalog())

    def __len__(self):
        return len(TandemRepeatEngine.get_catalog())

    def items(self):
        return TandemRepeatEngine.get_catalog().items()

    def keys(self):
        return TandemRepeatEngine.get_catalog().keys()

    def values(self):
        return TandemRepeatEngine.get_catalog().values()


class TandemRepeatEngine:
    """
    Evaluates tandem repeat expansion loci for neurological, neuromuscular, and developmental disorders.
    Loads definitions and thresholds dynamically from an external rules file (TSV or JSON).
    """

    _catalog_cache: Optional[Dict[str, Dict[str, Any]]] = None
    _catalog_mtime: float = 0.0
    _catalog_file_path: Optional[str] = None

    # Backward-compatible proxy to external catalog
    PATHOGENIC_REPEAT_LOCI = _DynamicLociProxy()

    @classmethod
    def get_catalog_path(cls) -> str:
        """
        Resolves the external tandem repeat rules file path in priority order:
        1. STR_CLINICAL_RULES_PATH or REPEAT_CATALOG_PATH environment variable
        2. data_store/str_clinical_rules.tsv (user workspace override)
        3. data_store/tandem_repeat_catalog.json (user workspace legacy override)
        4. variant_explorer/data/str_clinical_rules.tsv (standard clinical rules TSV)
        5. variant_explorer/data/tandem_repeat_catalog.json (bundled catalog fallback)
        """
        for env_var in ("STR_CLINICAL_RULES_PATH", "REPEAT_CATALOG_PATH"):
            env_path = os.environ.get(env_var)
            if env_path and os.path.exists(env_path):
                return env_path

        base_dir = Path(__file__).resolve().parent
        project_root = base_dir.parent
        from .models import get_data_store_dir
        external_store = Path(get_data_store_dir())

        for store_dir in (external_store, project_root / "data_store"):
            user_tsv = store_dir / "str_clinical_rules.tsv"
            if user_tsv.exists():
                return str(user_tsv)

            user_json = store_dir / "tandem_repeat_catalog.json"
            if user_json.exists():
                return str(user_json)

        default_tsv = base_dir / "data" / "str_clinical_rules.tsv"
        if default_tsv.exists():
            return str(default_tsv)

        default_json = base_dir / "data" / "tandem_repeat_catalog.json"
        return str(default_json)

    @classmethod
    def load_rules_from_tsv(cls, file_path: str) -> Dict[str, Dict[str, Any]]:
        """
        Parses a clinical STR rules TSV file into a dictionary keyed by uppercase gene symbol.
        Expected columns:
        gene, pathology, clinical_motifs, num_allele_pathogenic, max_normal_n, min_pathogenic_n
        """
        catalog: Dict[str, Dict[str, Any]] = {}
        with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for idx, row in enumerate(reader):
                gene = (row.get("gene") or row.get("gene_symbol") or "").strip().lstrip("\ufeff")
                if not gene:
                    continue

                pathology = (row.get("pathology") or row.get("disease") or f"{gene}-associated disorder").strip()
                motifs_raw = (row.get("clinical_motifs") or row.get("motif") or "CAG").strip()
                motifs_list = [m.strip() for m in motifs_raw.split("/") if m.strip()]
                primary_motif = motifs_list[0] if motifs_list and motifs_list[0] != "NA" else "CAG"
                motif_len = len(primary_motif)

                # Number of pathogenic alleles needed
                num_allele_str = (row.get("num_allele_pathogenic") or "1").strip()
                num_allele = int(num_allele_str) if num_allele_str.isdigit() else 1

                # Normal and Pathogenic cutoffs
                max_norm_str = (row.get("max_normal_n") or row.get("normal_max") or "NA").strip()
                min_path_str = (row.get("min_pathogenic_n") or row.get("pathogenic_min") or "NA").strip()

                max_normal = int(max_norm_str) if max_norm_str.isdigit() else (0 if max_norm_str == "0" else None)
                min_path = int(min_path_str) if min_path_str.isdigit() else None

                # Intermediate / reduced penetrance calculation
                if max_normal is not None and min_path is not None:
                    inter_max = max(max_normal, int((max_normal + min_path) / 2))
                    path_min_val = min_path
                    norm_max_val = max_normal
                elif max_normal is not None:
                    inter_max = max_normal + 5
                    path_min_val = max_normal + 10
                    norm_max_val = max_normal
                elif min_path is not None:
                    inter_max = max(0, min_path - 5)
                    path_min_val = min_path
                    norm_max_val = max(0, min_path - 10)
                else:
                    inter_max = 30
                    path_min_val = 40
                    norm_max_val = 25

                revcomp_str = row.get("clinical_motifs_revcomp") or compute_revcomp(motifs_raw)

                inheritance = "Autosomal Recessive" if num_allele == 2 else "Autosomal Dominant / X-linked"

                record = {
                    "gene": gene,
                    "gene_symbol": gene,
                    "id": gene,
                    "pathology": pathology,
                    "disease": pathology,
                    "clinical_motifs": motifs_list,
                    "clinical_motifs_str": motifs_raw,
                    "motif": primary_motif,
                    "motif_len": motif_len,
                    "clinical_motifs_revcomp": revcomp_str,
                    "num_allele_pathogenic": num_allele,
                    "inheritance": inheritance,
                    "max_normal_n": max_normal,
                    "min_pathogenic_n": min_path,
                    "normal_max": norm_max_val,
                    "intermediate_max": inter_max,
                    "reduced_penetrance_max": inter_max,
                    "pathogenic_min": path_min_val,
                    "display_order": idx + 1
                }
                catalog[gene.upper()] = record

        return catalog

    @classmethod
    def get_catalog(cls, reload_if_changed: bool = True) -> Dict[str, Dict[str, Any]]:
        """
        Loads the catalog from the external file (TSV or JSON).
        Reloads automatically if file mtime has changed.
        """
        path = cls.get_catalog_path()
        if not os.path.exists(path):
            return {}

        try:
            mtime = os.path.getmtime(path)
            if (
                reload_if_changed
                and cls._catalog_cache is not None
                and cls._catalog_file_path == path
                and mtime == cls._catalog_mtime
            ):
                return cls._catalog_cache

            if path.endswith(".tsv") or path.endswith(".txt") or path.endswith(".csv"):
                catalog = cls.load_rules_from_tsv(path)
            else:
                with open(path, "r", encoding="utf-8") as f:
                    data = json.load(f)
                loci_list = data.get("loci", [])
                catalog: Dict[str, Dict[str, Any]] = {}
                for idx, item in enumerate(loci_list):
                    gene_key = item.get("gene_symbol") or item.get("id") or item.get("gene")
                    if gene_key:
                        item.setdefault("disease", item.get("disease", f"{gene_key}-associated disorder"))
                        item.setdefault("pathology", item.get("disease"))
                        item.setdefault("display_order", idx + 1)
                        catalog[gene_key.upper()] = item

            cls._catalog_cache = catalog
            cls._catalog_mtime = mtime
            cls._catalog_file_path = path
            return catalog
        except Exception as e:
            print(f"Warning: Failed to load tandem repeat rules from {path}: {e}")
            return cls._catalog_cache or {}

    @classmethod
    def save_catalog(cls, catalog_path: Optional[str] = None) -> bool:
        """
        Saves the current catalog in memory back to the external TSV file.
        """
        target = catalog_path or cls.get_catalog_path()
        if not target.endswith(".tsv"):
            target = target.rsplit(".", 1)[0] + ".tsv"
        try:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            loci = list(cls.get_catalog().values())
            loci.sort(key=lambda x: x.get("display_order", 999))

            fieldnames = [
                "gene", "pathology", "clinical_motifs", "num_allele_pathogenic",
                "max_normal_n", "min_pathogenic_n", "clinical_motifs_revcomp", "clinical_motifs_len"
            ]
            with open(target, "w", encoding="utf-8", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
                writer.writeheader()
                for locus in loci:
                    motifs_raw = locus.get("clinical_motifs_str") or "/".join(locus.get("clinical_motifs", [locus.get("motif", "CAG")]))
                    writer.writerow({
                        "gene": locus.get("gene_symbol") or locus.get("gene"),
                        "pathology": locus.get("pathology") or locus.get("disease", ""),
                        "clinical_motifs": motifs_raw,
                        "num_allele_pathogenic": locus.get("num_allele_pathogenic", 1),
                        "max_normal_n": locus.get("max_normal_n") if locus.get("max_normal_n") is not None else "NA",
                        "min_pathogenic_n": locus.get("min_pathogenic_n") if locus.get("min_pathogenic_n") is not None else "NA",
                        "clinical_motifs_revcomp": locus.get("clinical_motifs_revcomp") or compute_revcomp(motifs_raw),
                        "clinical_motifs_len": str(locus.get("motif_len", len(locus.get("motif", "CAG"))))
                    })
            cls._catalog_mtime = os.path.getmtime(target)
            return True
        except Exception as e:
            print(f"Error saving tandem repeat rules to {target}: {e}")
            return False

    @classmethod
    def add_or_update_locus(cls, locus_data: Dict[str, Any], persist: bool = True) -> Dict[str, Any]:
        """
        Programmatically add a new repeat locus or update an existing one.
        """
        catalog = cls.get_catalog()
        gene_symbol = (locus_data.get("gene_symbol") or locus_data.get("id") or locus_data.get("gene") or "UNKNOWN").strip().upper()
        locus_data["gene_symbol"] = gene_symbol
        locus_data["gene"] = gene_symbol
        locus_data["id"] = gene_symbol

        motif = locus_data.get("motif", "CAG")
        locus_data.setdefault("motif", motif)
        locus_data.setdefault("motif_len", len(motif))
        locus_data.setdefault("clinical_motifs", [motif])
        locus_data.setdefault("clinical_motifs_str", motif)
        locus_data.setdefault("clinical_motifs_revcomp", compute_revcomp(motif))
        locus_data.setdefault("num_allele_pathogenic", 1)
        locus_data.setdefault("max_normal_n", locus_data.get("normal_max", 30))
        locus_data.setdefault("min_pathogenic_n", locus_data.get("pathogenic_min", 50))
        locus_data.setdefault("normal_max", locus_data["max_normal_n"])
        locus_data.setdefault("pathogenic_min", locus_data["min_pathogenic_n"])
        locus_data.setdefault("intermediate_max", int((locus_data["normal_max"] + locus_data["pathogenic_min"]) / 2))
        locus_data.setdefault("inheritance", "Autosomal Recessive" if locus_data["num_allele_pathogenic"] == 2 else "Autosomal Dominant / X-linked")
        locus_data.setdefault("display_order", len(catalog) + 1)

        catalog[gene_symbol] = locus_data
        cls._catalog_cache = catalog

        if persist:
            cls.save_catalog()

        return locus_data

    @classmethod
    def evaluate_repeat_allele(
        cls, gene: str, allele_1_count: int, allele_2_count: int, motif: Optional[str] = None
    ) -> Dict[str, Any]:
        """
        Evaluates repeat counts on both alleles against clinical disease cutoffs
        loaded from the external clinical rules file.
        Supports:
        - num_allele_pathogenic = 1 (Autosomal Dominant / X-linked)
        - num_allele_pathogenic = 2 (Autosomal Recessive: distinguishes carrier from biallelic affected)
        - max_normal_n = 0 (abnormal insertion loci like DAB1, SAMD12, RFC1)
        """
        catalog = cls.get_catalog()
        gene_upper = (gene or "").strip().upper()
        ref = catalog.get(gene_upper)

        gene_name = ref.get("gene_symbol", gene) if ref else gene
        pathology = ref.get("pathology", ref.get("disease", "Unspecified Repeat Locus")) if ref else "Unspecified Repeat Locus"

        motif_str = motif or (ref.get("motif", "CAG") if ref else "CAG")
        motif_len = max(1, len(motif_str))
        num_allele_pathogenic = ref.get("num_allele_pathogenic", 1) if ref else 1
        inheritance = ref.get("inheritance", "Autosomal Dominant / X-linked") if ref else "Autosomal Dominant / X-linked"

        max_normal = ref.get("max_normal_n") if ref else 30
        min_path = ref.get("min_pathogenic_n") if ref else 50
        normal_max = ref.get("normal_max", max_normal if max_normal is not None else 30) if ref else 30
        pathogenic_min = ref.get("pathogenic_min", min_path if min_path is not None else 50) if ref else 50
        intermediate_max = ref.get("intermediate_max", int((normal_max + pathogenic_min) / 2)) if ref else 40

        max_count = max(allele_1_count, allele_2_count)
        min_count = min(allele_1_count, allele_2_count)

        res: Dict[str, Any] = {
            "gene": gene_name,
            "gene_symbol": gene_name,
            "disease": pathology,
            "pathology": pathology,
            "motif": motif_str,
            "motif_len": motif_len,
            "clinical_motifs": ref.get("clinical_motifs", [motif_str]) if ref else [motif_str],
            "clinical_motifs_str": ref.get("clinical_motifs_str", motif_str) if ref else motif_str,
            "num_allele_pathogenic": num_allele_pathogenic,
            "inheritance": inheritance,
            "chrom": ref.get("chrom", "chr1") if ref else "chr1",
            "start": ref.get("start", 0) if ref else 0,
            "end": ref.get("end", 0) if ref else 0,
            "allele_1_count": allele_1_count,
            "allele_2_count": allele_2_count,
            "allele1_copies": allele_1_count,
            "allele2_copies": allele_2_count,
            "max_repeat_count": max_count,
            "allele_1_bp": allele_1_count * motif_len,
            "allele_2_bp": allele_2_count * motif_len,
            "long_allele_bp": max_count * motif_len,
            "short_allele_bp": min_count * motif_len,
            "max_normal_n": max_normal,
            "min_pathogenic_n": min_path,
            "normal_max": normal_max,
            "intermediate_max": intermediate_max,
            "reduced_penetrance_max": intermediate_max,
            "pathogenic_min": pathogenic_min,
            "normal_max_bp": normal_max * motif_len,
            "intermediate_max_bp": intermediate_max * motif_len,
            "reduced_penetrance_max_bp": intermediate_max * motif_len,
            "pathogenic_min_bp": pathogenic_min * motif_len,
            "status": "Normal Range",
            "expansion_status": "Normal Range",
            "clinical_significance": "Negative for Repeat Expansion",
            "acmg_class": "Benign",
            "locus_id": f"{gene_name}_REPEAT"
        }

        # -----------------------------------------------------------------
        # Clinical Evaluation Decision Tree
        # -----------------------------------------------------------------
        # Handle cases with NA cutoffs
        if min_path is None and max_normal is None:
            res["status"] = "Normal / Undetermined Cutoff"
            res["clinical_significance"] = f"Alleles {allele_1_count}, {allele_2_count} observed; clinical threshold pending international consensus for {pathology}."
            res["acmg_class"] = "VUS"
            res["expansion_status"] = res["status"]
            return res

        # Case 1: Autosomal Recessive (e.g. RFC1, FXN) where 2 pathogenic alleles are required
        if num_allele_pathogenic == 2:
            if min_path is not None and min_count >= min_path:
                # Both alleles meet or exceed the pathogenic threshold
                res["status"] = "Pathogenic Biallelic Expansion"
                res["clinical_significance"] = (
                    f"Positive (Biallelic): Pathogenic repeat expansion on both alleles in {gene_name} "
                    f"({allele_1_count} / {allele_2_count} repeats >= {min_path}). Confirms molecular diagnosis for {pathology}."
                )
                res["acmg_class"] = "Pathogenic"
            elif min_path is not None and max_count >= min_path:
                # Exactly one allele is expanded to pathogenic range -> Heterozygous carrier
                res["status"] = "Premutation (Recessive Carrier)"
                res["clinical_significance"] = (
                    f"Carrier: Heterozygous pathogenic expansion in {gene_name} ({max_count} repeats >= {min_path}, "
                    f"short allele: {min_count} repeats). Autosomal Recessive inheritance; non-diagnostic for {pathology} "
                    f"unless paired with an in-trans deleterious loss-of-function variant."
                )
                res["acmg_class"] = "Carrier / VUS"
            elif max_normal is not None and max_count > max_normal:
                # Intermediate / Risk range below full pathogenic threshold
                res["status"] = "Intermediate (Mutable Normal)"
                res["clinical_significance"] = (
                    f"Intermediate allele in {gene_name} ({max_count} repeats > normal cutoff {max_normal}). "
                    f"Potential meiotic instability; non-diagnostic."
                )
                res["acmg_class"] = "Likely Benign"
            else:
                res["status"] = "Normal Range"
                res["clinical_significance"] = (
                    f"Normal allele sizes ({allele_1_count}, {allele_2_count} repeats <= {max_normal if max_normal is not None else normal_max})."
                )
                res["acmg_class"] = "Benign"

        # Case 2: Autosomal Dominant or X-linked (1 pathogenic allele required)
        else:
            if min_path is not None and max_count >= min_path:
                res["status"] = "Pathogenic Full Expansion"
                res["clinical_significance"] = (
                    f"Positive: Pathogenic repeat expansion identified in {gene_name} ({max_count} repeats >= {min_path}, "
                    f"{max_count * motif_len} bp). Diagnostic for {pathology}."
                )
                res["acmg_class"] = "Pathogenic"
            elif max_normal is not None and max_count > max_normal:
                if intermediate_max and max_count > intermediate_max:
                    res["status"] = "Reduced Penetrance / Premutation"
                    res["clinical_significance"] = (
                        f"Premutation / Reduced penetrance allele in {gene_name} ({max_count} repeats > {intermediate_max}). "
                        f"Associated with variable clinical expression or expansion risk in offspring for {pathology}."
                    )
                    res["acmg_class"] = "Uncertain Significance (VUS)"
                else:
                    res["status"] = "Intermediate (Mutable Normal)"
                    res["clinical_significance"] = (
                        f"Intermediate allele in {gene_name} ({max_count} repeats > normal cutoff {max_normal}). "
                        f"Individual unlikely to be affected; potential meiotic instability."
                    )
                    res["acmg_class"] = "Likely Benign"
            else:
                res["status"] = "Normal Range"
                res["clinical_significance"] = (
                    f"Normal allele sizes ({allele_1_count}, {allele_2_count} repeats <= {max_normal if max_normal is not None else normal_max})."
                )
                res["acmg_class"] = "Benign"

        res["expansion_status"] = res["status"]
        return res

    @classmethod
    def create_uncalled_locus_record(cls, gene: str, locus_def: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        """
        Builds a structured repeat record for a clinical panel locus that was not targeted or called
        in the current sample sequencing run.
        """
        catalog = cls.get_catalog()
        ref = locus_def or catalog.get((gene or "").upper(), {})
        gene_name = ref.get("gene_symbol") or ref.get("gene") or gene
        pathology = ref.get("pathology") or ref.get("disease", "Unspecified Disorder")
        motifs = ref.get("clinical_motifs", [])
        motifs_str = ref.get("clinical_motifs_str") or ("/".join(motifs) if isinstance(motifs, list) and motifs else (ref.get("motif") or "CAG"))
        primary_motif = motifs[0] if (isinstance(motifs, list) and motifs and motifs[0] != "NA") else (ref.get("motif") or "CAG")
        motif_len = ref.get("clinical_motifs_len") or len(primary_motif)
        num_alleles = ref.get("num_allele_pathogenic", 1)
        norm_max = ref.get("max_normal_n")
        path_min = ref.get("min_pathogenic_n")
        norm_max_val = ref.get("normal_max", norm_max if norm_max is not None else 30)
        path_min_val = ref.get("pathogenic_min", path_min if path_min is not None else 50)
        inter_max = ref.get("intermediate_max", int((norm_max_val + path_min_val) / 2) if norm_max_val is not None and path_min_val is not None else 40)

        return {
            "id": f"uncalled_{gene_name.upper()}",
            "locus_id": f"{gene_name}_REPEAT",
            "gene": gene_name,
            "gene_symbol": gene_name,
            "disease": pathology,
            "pathology": pathology,
            "motif": primary_motif,
            "motif_len": motif_len,
            "clinical_motifs": motifs if isinstance(motifs, list) else [primary_motif],
            "clinical_motifs_str": motifs_str,
            "num_allele_pathogenic": num_alleles,
            "inheritance": ref.get("inheritance", "Autosomal Recessive" if num_alleles == 2 else "Autosomal Dominant / X-linked"),
            "chrom": ref.get("chrom", "chr1"),
            "start": ref.get("start", 0),
            "end": ref.get("end", 0),
            "allele_1_count": None,
            "allele_2_count": None,
            "allele1_copies": None,
            "allele2_copies": None,
            "max_repeat_count": None,
            "allele_1_bp": None,
            "allele_2_bp": None,
            "long_allele_bp": None,
            "short_allele_bp": None,
            "max_normal_n": norm_max,
            "min_pathogenic_n": path_min,
            "normal_max": norm_max_val,
            "intermediate_max": inter_max,
            "reduced_penetrance_max": inter_max,
            "pathogenic_min": path_min_val,
            "normal_max_bp": (norm_max_val * motif_len) if norm_max_val is not None else None,
            "intermediate_max_bp": (inter_max * motif_len) if inter_max is not None else None,
            "reduced_penetrance_max_bp": (inter_max * motif_len) if inter_max is not None else None,
            "pathogenic_min_bp": (path_min_val * motif_len) if path_min_val is not None else None,
            "status": "Not Evaluated in Assay",
            "expansion_status": "Not Evaluated in Assay",
            "is_pathogenic": False,
            "is_risk": False,
            "clinical_significance": "Locus not targeted in upstream Straglr/TRGT BED catalog for this sample.",
            "acmg_class": "Uncertain",
            "is_evaluated": False
        }

    @classmethod
    def get_reference_distribution(cls) -> Dict[str, List[Dict[str, Any]]]:
        """
        Returns reference distribution map.
        Per clinical requirement, simulated swarms of 1000G test/demo dots have been removed
        so that visualization strictly displays active patient sample alleles.
        Returns empty dictionary.
        """
        return {}

    @classmethod
    def parse_str_vcf(cls, vcf_input: Union[str, Path, List[str]], case_id: int) -> List[Dict[str, Any]]:
        """
        Parses a Straglr, TRGT, or ExpansionHunter STR VCF file and generates
        standardized tandem repeat expansion records ready for database storage.
        """
        lines: List[str] = []
        if isinstance(vcf_input, (str, Path)) and os.path.exists(str(vcf_input)):
            path_str = str(vcf_input)
            if path_str.endswith(".gz") or path_str.endswith(".bgz"):
                with gzip.open(path_str, "rt", encoding="utf-8", errors="ignore") as f:
                    lines = f.readlines()
            else:
                with open(path_str, "r", encoding="utf-8", errors="ignore") as f:
                    lines = f.readlines()
        elif isinstance(vcf_input, str):
            lines = vcf_input.splitlines()
        elif isinstance(vcf_input, list):
            lines = vcf_input

        records: List[Dict[str, Any]] = []

        for line in lines:
            if isinstance(line, bytes):
                line = line.decode("utf-8", errors="ignore")
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 8:
                continue

            chrom = parts[0]
            start_pos = int(parts[1])
            info_str = parts[7]

            info: Dict[str, str] = {}
            for item in info_str.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    info[k] = v
                else:
                    info[item] = "true"

            gene = info.get("REPID", info.get("VARID", ""))
            if not gene:
                continue

            end_pos = int(info.get("END", start_pos))
            motif = info.get("DisplayRU", info.get("RU", "CAG"))
            disease = info.get("Disease", "").replace("_", " ")

            # Parse FORMAT REPCN
            repcn_str = "0/0"
            if len(parts) >= 10:
                fmt_keys = parts[8].split(":")
                fmt_vals = parts[9].split(":")
                fmt_dict = dict(zip(fmt_keys, fmt_vals))
                repcn_str = fmt_dict.get("REPCN", "0/0")

            allele1 = 0
            allele2 = 0
            if "/" in repcn_str:
                rep_parts = repcn_str.split("/")
                try: allele1 = int(round(float(rep_parts[0])))
                except ValueError: pass
                try: allele2 = int(round(float(rep_parts[1])))
                except ValueError: pass
            else:
                try:
                    allele1 = int(round(float(repcn_str)))
                    allele2 = allele1
                except ValueError: pass

            # Evaluate repeat expansion status using clinical rules
            eval_res = cls.evaluate_repeat_allele(gene, allele1, allele2, motif)

            # Check if VCF has explicit STR_STATUS override from caller (e.g. Straglr / TRGT)
            vcf_status = info.get("STR_STATUS", "")
            if "full_mutation" in vcf_status:
                if eval_res.get("num_allele_pathogenic") == 2 and min(allele1, allele2) < eval_res.get("pathogenic_min", 50):
                    eval_res["status"] = "Premutation (Recessive Carrier)"
                    eval_res["acmg_class"] = "Carrier / VUS"
                    eval_res["clinical_significance"] = (
                        f"Carrier: Heterozygous pathogenic expansion in {gene} ({max(allele1, allele2)} repeats, "
                        f"short allele: {min(allele1, allele2)} repeats). Autosomal Recessive inheritance; non-diagnostic for {eval_res.get('disease')} "
                        f"unless paired with an in-trans deleterious loss-of-function variant."
                    )
                else:
                    eval_res["status"] = "Pathogenic Biallelic Expansion" if eval_res.get("num_allele_pathogenic") == 2 else "Pathogenic Full Expansion"
                    eval_res["acmg_class"] = "Pathogenic"
            elif "pre_mutation" in vcf_status and eval_res["status"] == "Normal Range":
                eval_res["status"] = "Intermediate (Mutable Normal)"
                eval_res["acmg_class"] = "Likely Benign"

            # Check if this gene was already seen with shorter alleles (dedup multi-hits)
            existing = [r for r in records if r["gene_symbol"] == gene]
            if existing:
                if max(allele1, allele2) <= max(existing[0]["allele_1_count"], existing[0]["allele_2_count"]):
                    continue
                else:
                    records.remove(existing[0])

            records.append({
                "case_id": case_id,
                "gene_symbol": gene,
                "disease": eval_res.get("disease", disease),
                "motif": motif,
                "chrom": chrom,
                "start": start_pos,
                "end": end_pos,
                "allele_1_count": allele1,
                "allele_2_count": allele2,
                "status": eval_res.get("status", "Normal Range"),
                "clinical_significance": eval_res.get("clinical_significance", "Negative for Repeat Expansion"),
                "acmg_class": eval_res.get("acmg_class", "Benign")
            })

        return records
