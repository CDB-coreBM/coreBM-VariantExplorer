"""
Human Phenotype Ontology (HPO) Phenotype-to-Gene Engine for coreBM Variant Explorer.
Backed by the official JAX HPO phenotype_to_genes dictionary (12,000+ terms).
"""

import gzip
import json
import os
from typing import Dict, Any, List, Optional, Set


_HPO_CACHE: Optional[Dict[str, Any]] = None


def _load_hpo_data() -> Dict[str, Any]:
    global _HPO_CACHE
    if _HPO_CACHE is not None:
        return _HPO_CACHE

    data_path = os.path.join(os.path.dirname(__file__), "data", "hpo_dictionary.json.gz")
    if not os.path.isfile(data_path):
        _HPO_CACHE = {
            "version": "unavailable",
            "terms": [],
            "by_id": {},
            "by_gene": {},
            "unique_genes": 0,
        }
        return _HPO_CACHE

    with gzip.open(data_path, "rt", encoding="utf-8") as f:
        raw = json.load(f)

    terms_list: List[Dict[str, Any]] = raw.get("terms", [])
    by_id: Dict[str, Dict[str, Any]] = {}
    by_gene: Dict[str, List[str]] = {}
    all_genes: Set[str] = set()

    for t in terms_list:
        hid = t["id"]
        t["id_upper"] = hid.upper()
        t["name_lower"] = t["name"].lower()
        t["gene_count"] = len(t["genes"])
        by_id[t["id_upper"]] = t
        for g in t["genes"]:
            all_genes.add(g)
            by_gene.setdefault(g, []).append(hid)

    _HPO_CACHE = {
        "version": raw.get("version", "JAX-HPO"),
        "terms": terms_list,
        "by_id": by_id,
        "by_gene": by_gene,
        "unique_genes": len(all_genes),
    }
    return _HPO_CACHE


def get_hpo_stats() -> Dict[str, Any]:
    data = _load_hpo_data()
    return {
        "version": data["version"],
        "term_count": len(data["terms"]),
        "unique_gene_count": data["unique_genes"],
    }


def search_hpo_terms(query: str = "", limit: int = 25, offset: int = 0) -> Dict[str, Any]:
    """
    Searches HPO terms by HPO ID (e.g. HP:0001250), phenotype name (e.g. Seizure),
    or gene symbol (e.g. SCN1A). Returns ranked matches with gene counts and preview genes.
    """
    data = _load_hpo_data()
    q = (query or "").strip()
    q_low = q.lower()
    q_up = q.upper()

    if not q:
        # Return top clinically broad/well-annotated terms sorted by gene_count descending
        ranked = sorted(data["terms"], key=lambda t: (-t["gene_count"], t["name"]))
        total = len(ranked)
        page = ranked[offset:offset + limit]
        return {
            "total": total,
            "terms": [
                {
                    "id": t["id"],
                    "name": t["name"],
                    "gene_count": t["gene_count"],
                    "sample_genes": t["genes"][:10],
                }
                for t in page
            ],
        }

    scored = []
    # Check if query matches an exact gene symbol
    gene_matched_ids = set(data["by_gene"].get(q_up, []))

    for t in data["terms"]:
        score = None
        if t["id_upper"] == q_up:
            score = 0
        elif t["name_lower"] == q_low:
            score = 1
        elif t["id_upper"].startswith(q_up):
            score = 2
        elif t["name_lower"].startswith(q_low):
            score = 3
        elif q_low in t["name_lower"]:
            score = 4
        elif t["id"] in gene_matched_ids:
            score = 5

        if score is not None:
            scored.append((score, -t["gene_count"], t["name"], t))

    scored.sort(key=lambda x: (x[0], x[1], x[2]))
    total = len(scored)
    page = [x[3] for x in scored[offset:offset + limit]]
    return {
        "total": total,
        "matched_by_gene": q_up if gene_matched_ids else None,
        "terms": [
            {
                "id": t["id"],
                "name": t["name"],
                "gene_count": t["gene_count"],
                "sample_genes": t["genes"][:10],
            }
            for t in page
        ],
    }


def get_hpo_term(hpo_id: str) -> Optional[Dict[str, Any]]:
    data = _load_hpo_data()
    t = data["by_id"].get((hpo_id or "").strip().upper())
    if not t:
        return None
    return {
        "id": t["id"],
        "name": t["name"],
        "gene_count": t["gene_count"],
        "genes": t["genes"],
    }


def resolve_genes_for_hpo_ids(hpo_ids: List[str]) -> Dict[str, Any]:
    """Resolves the union of gene symbols associated with one or more HPO IDs."""
    data = _load_hpo_data()
    resolved_terms = []
    genes_union: Set[str] = set()
    for raw in hpo_ids:
        hid = str(raw).strip().upper()
        t = data["by_id"].get(hid)
        if t:
            resolved_terms.append({"id": t["id"], "name": t["name"], "gene_count": t["gene_count"]})
            genes_union.update(t["genes"])
    return {
        "terms": resolved_terms,
        "gene_count": len(genes_union),
        "genes": sorted(genes_union),
    }
