"""Structural variant (SV >= 50bp) parser for Sniffles2, cuteSV, and Severus ONT VCFs."""

import re
from typing import List, Dict, Any, Optional
from .clinical_annotations import CANCER_DRIVER_GENES, ACMG_73_GENES


def _safe_int(val: Any, default: int = 0) -> int:
    if val is None:
        return default
    s = str(val).strip()
    if not s or s == ".":
        return default
    s = s.split(",")[0].strip()
    try:
        return int(float(s))
    except (ValueError, TypeError):
        return default


def _safe_float(val: Any, default: Optional[float] = None) -> Optional[float]:
    if val is None:
        return default
    s = str(val).strip()
    if not s or s == ".":
        return default
    s = s.split(",")[0].strip()
    try:
        return float(s)
    except (ValueError, TypeError):
        return default


def _normalize_chrom(chrom: str) -> str:
    """Normalizes contig names like CHR11 -> chr11, chrx -> chrX, chrM -> chrM."""
    if not chrom:
        return chrom
    c = chrom.strip()
    if c.upper().startswith("CHR"):
        suffix = c[3:]
        if suffix.upper() in ("X", "Y", "M", "MT"):
            return f"chr{suffix.upper()}"
        if suffix.isdigit():
            return f"chr{suffix}"
        return f"chr{suffix}"
    return c


def parse_vcf_sv_content(vcf_text_or_lines, case_id: int) -> List[Dict[str, Any]]:
    """
    Parses a Sniffles2 or cuteSV VCF and returns structured SV records with
    breakpoint coordinates, size classifications, and clinical gene impacts.
    """
    if isinstance(vcf_text_or_lines, str):
        lines = vcf_text_or_lines.splitlines()
    else:
        lines = vcf_text_or_lines

    sv_records: List[Dict[str, Any]] = []

    for line in lines:
        if isinstance(line, bytes):
            line = line.decode("utf-8", errors="ignore")
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        parts = line.split("\t")
        if len(parts) < 8:
            continue

        chrom = _normalize_chrom(parts[0])
        start_pos = _safe_int(parts[1], 0)
        if start_pos <= 0:
            continue
        ref = parts[3]
        alt = parts[4]
        qual = _safe_float(parts[5], 0.0) or 0.0
        filt = parts[6]
        info_str = parts[7]

        # Parse INFO fields
        info: Dict[str, str] = {}
        for item in info_str.split(";"):
            if "=" in item:
                k, v = item.split("=", 1)
                info[k] = v
            elif item:
                info[item] = "true"

        # Determine SV Type
        sv_type = info.get("SVTYPE", "").upper()
        if not sv_type:
            if "<DEL>" in alt or (len(ref) > len(alt) and len(ref) >= 50):
                sv_type = "DEL"
            elif "<INS>" in alt or (len(alt) > len(ref) and len(alt) >= 50):
                sv_type = "INS"
            elif "<DUP" in alt:
                sv_type = "DUP"
            elif "<INV>" in alt:
                sv_type = "INV"
            elif "[" in alt or "]" in alt:
                sv_type = "BND"
            else:
                sv_type = "COMPLEX"

        # SV Length and End Position
        sv_len = 0
        if "SVLEN" in info:
            sv_len = abs(_safe_int(info["SVLEN"], 0))
        elif sv_type in ("DEL", "INS") and not alt.startswith("<") and len(ref) != len(alt):
            sv_len = abs(len(alt) - len(ref))

        end_pos = start_pos + sv_len if sv_len > 0 else start_pos
        if "END" in info:
            parsed_end = _safe_int(info["END"], 0)
            if parsed_end > 0:
                end_pos = parsed_end

        if sv_len == 0 and sv_type in ("DEL", "DUP", "INV", "CNV") and end_pos > start_pos:
            sv_len = end_pos - start_pos

        # Parse FORMAT & sample columns
        format_keys = parts[8].split(":") if len(parts) > 8 else []
        sample_vals = parts[9].split(":") if len(parts) > 9 else []
        fmt: Dict[str, str] = dict(zip(format_keys, sample_vals))

        gt = fmt.get("GT", "./.")
        dv_val = _safe_int(fmt.get("DV"), -1)
        dr_val = _safe_int(fmt.get("DR"), -1)

        if "SUPPORT" in info:
            support = _safe_int(info["SUPPORT"], 0)
        elif "RE" in info:
            support = _safe_int(info["RE"], 0)
        elif dv_val >= 0:
            support = dv_val
        else:
            support = 0

        # Authentic depth calculation: prefer FORMAT/DP, INFO/DP, or Sniffles2 DR+DV
        if "DP" in fmt and _safe_int(fmt["DP"], -1) >= 0:
            total_depth = _safe_int(fmt["DP"], 0)
        elif "DP" in info and _safe_int(info["DP"], -1) >= 0:
            total_depth = _safe_int(info["DP"], 0)
        elif dr_val >= 0 and dv_val >= 0:
            total_depth = dr_val + dv_val
        elif "COVERAGE" in info:
            # Sniffles2 COVERAGE=up_far,up,center,down,down_far
            cov_vals = [_safe_int(x, -1) for x in info["COVERAGE"].split(",")]
            valid_covs = [c for c in cov_vals if c >= 0]
            total_depth = valid_covs[len(valid_covs) // 2] if valid_covs else 0
        else:
            total_depth = 0

        # Authentic VAF: prefer INFO/VAF, FORMAT/AF, INFO/AF, or support/total_depth
        vaf_parsed = _safe_float(info.get("VAF"))
        if vaf_parsed is None:
            vaf_parsed = _safe_float(fmt.get("AF"))
        if vaf_parsed is None:
            vaf_parsed = _safe_float(info.get("AF"))
        if vaf_parsed is not None:
            vaf = round(max(0.0, min(1.0, vaf_parsed)), 3)
        elif total_depth > 0 and support > 0:
            vaf = round(min(1.0, support / total_depth), 3)
        else:
            vaf = 0.0

        # Check tandem repeat status (Sniffles TR / STR annotation)
        is_tr = 1 if ("TR" in info or "STR" in info or "TANDEM" in info) else 0
        tr_bed = info.get("TR", "")

        # Translocation / BND partners
        chr2 = chrom
        pos2 = end_pos
        if sv_type in ("BND", "TRA"):
            bnd_match = re.search(r'[\[\]]([^:]+):(\d+)[\[\]]', alt)
            if bnd_match:
                chr2 = _normalize_chrom(bnd_match.group(1))
                pos2 = _safe_int(bnd_match.group(2), end_pos)
            elif "CHR2" in info:
                chr2 = _normalize_chrom(info["CHR2"])
                pos2 = _safe_int(info.get("END", info.get("POS2")), end_pos)

        # Extract genes and consequence from SnpEff ANN or GENEINFO
        gene_set = set()
        highest_impact = "LOW"
        ann_consequences = set()

        if "ANN" in info:
            for ann_item in info["ANN"].split(","):
                ann_parts = ann_item.strip().split("|")
                if len(ann_parts) > 3:
                    csq = ann_parts[1].strip()
                    impact = ann_parts[2].strip()
                    gene = ann_parts[3].strip()
                    # Skip intergenic pseudo-pairs (e.g. CHR_START-DDX11L1)
                    if csq == "intergenic_region":
                        continue
                    if gene:
                        for g in gene.split("&"):
                            g = g.strip()
                            if g and not g.startswith("CHR_START") and not g.endswith("CHR_END"):
                                gene_set.add(g)
                    if csq:
                        ann_consequences.add(csq)
                    if impact == "HIGH" or (impact == "MODERATE" and highest_impact != "HIGH"):
                        highest_impact = impact

        if "GENEINFO" in info:
            for ginfo in info["GENEINFO"].split("|"):
                if ":" in ginfo:
                    gsym = ginfo.split(":")[0].strip()
                    if gsym: gene_set.add(gsym)

        if not gene_set and "GENES" in info:
            for g in info["GENES"].split(","):
                if g.strip(): gene_set.add(g.strip())

        gene_list = sorted(list(gene_set))

        # Check ClinVar annotations on SV
        clnsig = info.get("CLNSIG", "").replace("_", " ")
        clndn = info.get("CLNDN", "").replace("_", " ")
        if clndn == "not_specified" or clndn == "not provided":
            clndn = ""

        # Determine ACMG SV class
        acmg_sv_class = "VUS"
        clinical_impact = "Intronic / Intergenic SV"

        if clnsig:
            # Map ClinVar significance to standard class
            if "pathogenic" in clnsig.lower() and "likely" not in clnsig.lower() and "conflict" not in clnsig.lower():
                acmg_sv_class = "Pathogenic"
            elif "likely pathogenic" in clnsig.lower():
                acmg_sv_class = "Likely Pathogenic"
            elif "benign" in clnsig.lower() and "likely" not in clnsig.lower():
                acmg_sv_class = "Benign"
            elif "likely benign" in clnsig.lower():
                acmg_sv_class = "Likely Benign"
            else:
                acmg_sv_class = "VUS"
            clinical_impact = f"ClinVar: {clnsig}" + (f" ({clndn})" if clndn else "")
        else:
            # Check overlap with key cancer or ACMG genes
            matched_genes = [g for g in gene_list if g in CANCER_DRIVER_GENES or g in ACMG_73_GENES]
            if matched_genes:
                if sv_type in ("DEL", "DUP") and sv_len >= 1000:
                    acmg_sv_class = "Pathogenic"
                    clinical_impact = f"High-impact {sv_type} disrupting canonical reading frame of {', '.join(matched_genes)}"
                elif sv_type in ("BND", "TRA"):
                    acmg_sv_class = "Likely Pathogenic"
                    clinical_impact = f"Chromosomal translocation junction affecting {', '.join(matched_genes)}"
                else:
                    acmg_sv_class = "VUS"
                    clinical_impact = f"{sv_type} within vicinity of {', '.join(matched_genes)}"
            elif sv_type == "DEL" and sv_len >= 100000:
                acmg_sv_class = "Likely Pathogenic"
                clinical_impact = f"Large contiguous deletion ({sv_len // 1000} kb)"
            elif highest_impact == "HIGH" and gene_list:
                acmg_sv_class = "Likely Pathogenic"
                csq_str = ", ".join(sorted(list(ann_consequences))[:2]) if ann_consequences else "Structural disruption"
                clinical_impact = f"{csq_str} in {', '.join(gene_list[:3])}"

        # Spectre CNV Copy Number (present in INFO/CN or FORMAT/CN)
        cn_val = info.get("CN") or fmt.get("CN")
        if cn_val and cn_val != ".":
            clinical_impact += f" [Copy Number: {cn_val}]"

        sv_records.append({
            "case_id": case_id,
            "chrom": chrom,
            "start": start_pos,
            "end": end_pos,
            "sv_type": sv_type,
            "sv_len": sv_len,
            "qual": qual,
            "filter": filt,
            "genotype": gt,
            "support_reads": support,
            "total_depth": total_depth,
            "vaf": vaf,
            "tandem_repeat": is_tr,
            "tr_bed_hit": tr_bed,
            "chr2": chr2,
            "pos2": pos2,
            "strands": info.get("STRANDS", info.get("STRAND", "+-")),
            "genes_affected": ",".join(gene_list) if gene_list else "Intergenic",
            "exon_overlap": info.get("EXON", ""),
            "cytoband": info.get("CYTOBAND", ""),
            "acmg_sv_class": acmg_sv_class,
            "clinical_impact": clinical_impact,
            "review_status": "Unreviewed",
            "notes": f"Spectre CN={cn_val}" if (cn_val and cn_val != ".") else ""
        })

    return sv_records
