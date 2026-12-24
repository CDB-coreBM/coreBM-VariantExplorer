"""Flask web application factory and REST API for coreBM Variant Explorer."""

import os
import re
import json
import sqlite3
import threading
import time
import uuid
from typing import Dict, Any, Optional
from flask import Flask, request, jsonify, render_template, Response, abort
from .models import init_db, get_db_connection, get_data_store_dir
from .sample_manager import (
    create_case, ingest_snv_vcf, ingest_sv_vcf,
    ingest_methylation_bed, get_case_summary
)
from .locus_visualizer import generate_locus_svg
from .clinical_annotations import CLINICAL_METHYLATION_TARGETS


def create_app(db_path: Optional[str] = None) -> Flask:
    """Application factory for coreBM Variant Explorer."""
    app = Flask(__name__)
    app.config["DB_PATH"] = db_path

    # Ensure database schema exists
    init_db(db_path)

    try:
        from corebm_kit import register_corebm_kit
        register_corebm_kit(app, title="coreBM Variant Explorer", version="1.5")
    except ImportError:
        pass

    _snv_case_stats_cache = {}
    _import_jobs: Dict[str, Dict[str, Any]] = {}
    _import_jobs_lock = threading.Lock()

    @app.after_request
    def add_cors_and_range_headers(response):
        response.headers["Access-Control-Allow-Origin"] = "*"
        response.headers["Access-Control-Allow-Methods"] = "GET, POST, PUT, DELETE, OPTIONS, HEAD"
        response.headers["Access-Control-Allow-Headers"] = "Range, Origin, Content-Type, Accept, Authorization, X-Requested-With"
        response.headers["Access-Control-Expose-Headers"] = "Content-Range, Content-Length, Accept-Ranges"
        return response

    def resolve_case_id(conn, case_id_str):
        if not case_id_str:
            return None
        case_id_str = str(case_id_str).strip()
        cursor = conn.cursor()
        if case_id_str.isdigit():
            cursor.execute("SELECT id FROM cases WHERE id = ? OR case_id = ?", (int(case_id_str), case_id_str))
        else:
            cursor.execute("SELECT id FROM cases WHERE case_id = ?", (case_id_str,))
        row = cursor.fetchone()
        return row["id"] if row else None

    # -------------------------------------------------------------
    # Page Route
    # -------------------------------------------------------------
    @app.route("/")
    def index():
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT id, case_id, patient_name, sample_name, indication, status FROM cases ORDER BY id DESC")
        cases = [dict(r) for r in cursor.fetchall()]
        conn.close()
        return render_template("index.html", cases=cases)

    # -------------------------------------------------------------
    # Case Management REST APIs
    # -------------------------------------------------------------
    @app.route("/api/cases", methods=["GET"])
    def list_cases():
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT * FROM cases ORDER BY id DESC")
        cases = [dict(r) for r in cursor.fetchall()]
        conn.close()
        return jsonify({"status": "success", "cases": cases})

    @app.route("/api/cases/<int:case_id>", methods=["GET"])
    def get_case_details(case_id: int):
        conn = get_db_connection(app.config.get("DB_PATH"))
        summary = get_case_summary(case_id, db_conn=conn)
        conn.close()
        if not summary:
            return jsonify({"status": "error", "message": "Case not found"}), 404
        return jsonify({"status": "success", "data": summary})

    @app.route("/api/cases/<int:case_id>", methods=["DELETE"])
    def delete_case_api(case_id: int):
        """Permanently eliminates a case and all its associated records from the platform DB."""
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT id, case_id, sample_name FROM cases WHERE id = ?", (case_id,))
        row = cursor.fetchone()
        if not row:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404

        label = row["sample_name"] or row["case_id"]
        for tbl in (
            "variants_snv",
            "variants_sv",
            "methylation_regions",
            "methylation_genome_summary",
            "tandem_repeats",
            "sample_files",
            "clinical_reports",
            "snv_acmg_audit",
        ):
            try:
                cursor.execute(f"DELETE FROM {tbl} WHERE case_id = ?", (case_id,))
            except sqlite3.OperationalError:
                pass
        cursor.execute("DELETE FROM cases WHERE id = ?", (case_id,))
        conn.commit()
        conn.close()
        _snv_case_stats_cache.pop(case_id, None)

        return jsonify({
            "status": "success",
            "deleted_case_id": case_id,
            "message": f"Case '{label}' permanently deleted from platform.",
        })

    @app.route("/api/cases", methods=["POST"])
    def api_create_case():
        data = request.get_json() or {}
        if not data.get("case_id") or not data.get("patient_name"):
            return jsonify({"status": "error", "message": "case_id and patient_name are required."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        try:
            new_id = create_case(
                case_id=data["case_id"].strip(),
                patient_id=data.get("patient_id", "").strip() or data["case_id"].strip(),
                patient_name=data["patient_name"].strip(),
                indication=data.get("indication", "").strip(),
                sample_name=data.get("sample_name", "").strip(),
                dob=data.get("dob", "").strip(),
                gender=data.get("gender", "Unknown").strip(),
                notes=data.get("notes", "").strip(),
                db_conn=conn
            )
            conn.close()
            return jsonify({"status": "success", "case_id": new_id, "message": "Case created successfully."})
        except sqlite3.IntegrityError:
            conn.close()
            return jsonify({"status": "error", "message": f"Case ID '{data.get('case_id')}' already exists."}), 409
        except Exception as e:
            conn.close()
            return jsonify({"status": "error", "message": str(e)}), 400

    @app.route("/api/cases/<int:case_id>/upload", methods=["POST"])
    def upload_case_files(case_id: int):
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT id FROM cases WHERE id = ?", (case_id,))
        if not cursor.fetchone():
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404

        file_type = request.form.get("file_type")  # 'snv_vcf', 'sv_vcf', 'bedmethyl'
        file_obj = request.files.get("file")
        content = ""
        if file_obj and file_obj.filename:
            raw_bytes = file_obj.read()
            if raw_bytes.startswith(b"\x1f\x8b") or file_obj.filename.endswith(".gz"):
                import gzip
                try:
                    content = gzip.decompress(raw_bytes).decode("utf-8", errors="replace")
                except Exception as gz_err:
                    conn.close()
                    return jsonify({"status": "error", "message": f"Failed to decompress gzip file: {gz_err}"}), 400
            else:
                content = raw_bytes.decode("utf-8", errors="replace")
        elif "content" in request.form and request.form["content"].strip():
            content = request.form["content"].strip()
        else:
            conn.close()
            return jsonify({"status": "error", "message": "No file or text content provided."}), 400

        try:
            if file_type == "snv_vcf":
                count = ingest_snv_vcf(case_id, content, db_conn=conn)
                msg = f"Successfully ingested {count} small variants (SNVs/indels)."
            elif file_type == "sv_vcf":
                count = ingest_sv_vcf(case_id, content, db_conn=conn)
                msg = f"Successfully ingested {count} structural variants (SVs)."
            elif file_type == "bedmethyl":
                count = ingest_methylation_bed(case_id, content, db_conn=conn)
                msg = f"Successfully ingested {count} methylation regions."
            else:
                conn.close()
                return jsonify({"status": "error", "message": f"Unknown file_type '{file_type}'."}), 400

            _snv_case_stats_cache.pop(case_id, None)
            conn.close()
            return jsonify({"status": "success", "count": count, "message": msg})
        except Exception as e:
            conn.close()
            return jsonify({"status": "error", "message": str(e)}), 400

    @app.route("/api/cases/scan_epi2me", methods=["POST"])
    def scan_epi2me_directory_api():
        """Scans a local EPI2ME wf-human-variation output directory and lists discovered pipeline artifacts."""
        data = request.get_json() or {}
        sample_dir = (data.get("sample_dir") or "").strip()
        if not sample_dir:
            return jsonify({"status": "error", "message": "sample_dir is required."}), 400
        try:
            from .epi2me_importer import discover_epi2me_files
            discovered = discover_epi2me_files(sample_dir)
            summary_files = {
                k: os.path.basename(v) if isinstance(v, str) and v else None
                for k, v in discovered.items()
                if k not in ("sample_dir", "suggested_case_code")
            }
            return jsonify({
                "status": "success",
                "sample_dir": discovered["sample_dir"],
                "suggested_case_code": discovered["suggested_case_code"],
                "files": summary_files
            })
        except FileNotFoundError as fnf:
            return jsonify({"status": "error", "message": str(fnf)}), 404
        except Exception as e:
            return jsonify({"status": "error", "message": str(e)}), 400

    @app.route("/api/cases/import_epi2me", methods=["POST"])
    def import_epi2me_directory_api():
        """Imports a complete EPI2ME wf-human-variation output directory into the platform."""
        data = request.get_json() or {}
        sample_dir = (data.get("sample_dir") or "").strip()
        if not sample_dir:
            return jsonify({"status": "error", "message": "sample_dir is required."}), 400

        case_code = (data.get("case_code") or "").strip() or None
        patient_name = (data.get("patient_name") or "").strip() or None
        indication = (data.get("indication") or "").strip() or "Comprehensive Long-Read Whole Genome Sequencing (wf-human-variation)"

        try:
            from .epi2me_importer import import_epi2me_directory
            new_case_id = import_epi2me_directory(
                sample_dir=sample_dir,
                case_code=case_code,
                patient_name=patient_name,
                indication=indication,
                db_path=app.config.get("DB_PATH")
            )
            _snv_case_stats_cache.pop(new_case_id, None)
            return jsonify({
                "status": "success",
                "case_id": new_case_id,
                "message": f"Successfully imported EPI2ME directory '{os.path.basename(os.path.normpath(sample_dir))}'."
            })
        except FileNotFoundError as fnf:
            return jsonify({"status": "error", "message": str(fnf)}), 404
        except Exception as e:
            return jsonify({"status": "error", "message": str(e)}), 400

    @app.route("/api/cases/import_epi2me_async", methods=["POST"])
    def import_epi2me_async_api():
        """Launches EPI2ME ingestion in a background thread with live progress tracking."""
        data = request.get_json() or {}
        sample_dir = (data.get("sample_dir") or "").strip()
        if not sample_dir:
            return jsonify({"status": "error", "message": "sample_dir is required."}), 400
        if not os.path.isdir(sample_dir):
            return jsonify({"status": "error", "message": f"Directory not found: {sample_dir}"}), 404

        case_code = (data.get("case_code") or "").strip() or None
        patient_name = (data.get("patient_name") or "").strip() or None
        indication = (data.get("indication") or "").strip() or "Comprehensive Long-Read Whole Genome Sequencing (wf-human-variation)"
        db_path = app.config.get("DB_PATH")

        job_id = uuid.uuid4().hex[:12]
        t_start = time.time()
        with _import_jobs_lock:
            _import_jobs[job_id] = {
                "job_id": job_id,
                "status": "running",
                "percent": 2,
                "stage": "Initializing EPI2ME ingestion...",
                "started_at": t_start,
                "elapsed_seconds": 0.0,
                "case_id": None,
                "error": None,
            }

        def _worker():
            def _cb(pct: int, stage: str):
                with _import_jobs_lock:
                    j = _import_jobs.get(job_id)
                    if j:
                        j["percent"] = max(0, min(100, int(pct)))
                        j["stage"] = stage
                        j["elapsed_seconds"] = round(time.time() - t_start, 1)

            try:
                from .epi2me_importer import import_epi2me_directory
                new_cid = import_epi2me_directory(
                    sample_dir=sample_dir,
                    case_code=case_code,
                    patient_name=patient_name,
                    indication=indication,
                    db_path=db_path,
                    progress_callback=_cb,
                )
                _snv_case_stats_cache.pop(new_cid, None)
                with _import_jobs_lock:
                    j = _import_jobs.get(job_id)
                    if j:
                        j["status"] = "completed"
                        j["percent"] = 100
                        j["stage"] = f"Successfully imported '{os.path.basename(os.path.normpath(sample_dir))}'."
                        j["case_id"] = new_cid
                        j["elapsed_seconds"] = round(time.time() - t_start, 1)
            except Exception as ex:
                with _import_jobs_lock:
                    j = _import_jobs.get(job_id)
                    if j:
                        j["status"] = "error"
                        j["error"] = str(ex)
                        j["stage"] = f"Ingestion failed: {ex}"
                        j["elapsed_seconds"] = round(time.time() - t_start, 1)

        th = threading.Thread(target=_worker, daemon=True)
        th.start()
        return jsonify({"status": "success", "job_id": job_id}), 202

    @app.route("/api/cases/import_jobs/<job_id>", methods=["GET"])
    def get_import_job_status(job_id: str):
        with _import_jobs_lock:
            job = _import_jobs.get(job_id)
            if not job:
                return jsonify({"status": "error", "message": "Import job not found."}), 404
            snap = dict(job)
            if snap["status"] == "running":
                snap["elapsed_seconds"] = round(time.time() - snap["started_at"], 1)
        return jsonify({"status": "success", "job": snap})

    # -------------------------------------------------------------
    # Small Variants (SNVs/Indels) REST API
    # -------------------------------------------------------------
    @app.route("/api/variants/snv", methods=["GET"])
    def get_snv_variants():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        gene = request.args.get("gene", "").strip()
        panel_id = request.args.get("panel_id", "").strip()
        hpo_ids_raw = request.args.get("hpo_ids", "").strip()
        acmg_class = request.args.get("acmg_class", "").strip()
        consequence = request.args.get("consequence", "").strip()
        search = request.args.get("search", "").strip()
        actionable_only = request.args.get("actionable", "0") in ("1", "true")
        max_gnomad = request.args.get("max_gnomad_af", "").strip()
        min_vaf = request.args.get("min_vaf", "").strip()

        # Pagination & Query Parameter Validation (H36)
        page_raw = request.args.get("page", 1)
        try:
            page = int(page_raw)
            if page < 1:
                conn.close()
                return jsonify({"status": "error", "message": "page must be an integer >= 1."}), 400
        except (ValueError, TypeError):
            conn.close()
            return jsonify({"status": "error", "message": "Invalid page parameter; must be an integer >= 1."}), 400

        limit_raw = request.args.get("limit", 50)
        try:
            limit = int(limit_raw)
            if limit < 1 or limit > 500:
                conn.close()
                return jsonify({"status": "error", "message": "limit must be an integer between 1 and 500."}), 400
        except (ValueError, TypeError):
            conn.close()
            return jsonify({"status": "error", "message": "Invalid limit parameter; must be an integer between 1 and 500."}), 400

        offset = (page - 1) * limit

        cursor = conn.cursor()

        where_clauses = ["case_id = ?"]
        params = [case_id]

        if panel_id:
            try:
                cursor.execute("SELECT gene_list_json FROM gene_panel_versions WHERE panel_id = ? AND is_active = 1", (int(panel_id),))
                p_row = cursor.fetchone()
                if p_row and p_row["gene_list_json"]:
                    panel_genes = json.loads(p_row["gene_list_json"])
                    if panel_genes:
                        placeholders = ",".join(["?"] * len(panel_genes))
                        where_clauses.append(f"gene_symbol IN ({placeholders}) COLLATE NOCASE")
                        params.extend(panel_genes)
            except Exception as e:
                app.logger.warning(f"Error filtering by panel_id {panel_id}: {e}")

        if hpo_ids_raw:
            from .hpo_engine import resolve_genes_for_hpo_ids
            hpo_list = [h.strip() for h in hpo_ids_raw.split(",") if h.strip()]
            hpo_res = resolve_genes_for_hpo_ids(hpo_list)
            hpo_genes = hpo_res.get("genes") or []
            if hpo_genes:
                # SQLite supports up to ~999 bind params per query; chunk safely if >800
                if len(hpo_genes) <= 800:
                    placeholders = ",".join(["?"] * len(hpo_genes))
                    where_clauses.append(f"gene_symbol IN ({placeholders}) COLLATE NOCASE")
                    params.extend(hpo_genes)
                else:
                    or_chunks = []
                    for i in range(0, len(hpo_genes), 500):
                        ch = hpo_genes[i:i + 500]
                        ph = ",".join(["?"] * len(ch))
                        or_chunks.append(f"gene_symbol IN ({ph}) COLLATE NOCASE")
                        params.extend(ch)
                    where_clauses.append("(" + " OR ".join(or_chunks) + ")")
            else:
                where_clauses.append("1 = 0")

        if gene:
            locus_match = re.match(r'^(chr[0-9a-zA-Z]+|[0-9a-zA-Z]+):(\d+)$', gene)
            if locus_match:
                s_chrom = locus_match.group(1)
                s_pos = int(locus_match.group(2))
                alt_chrom = s_chrom[3:] if s_chrom.startswith("chr") else f"chr{s_chrom}"
                where_clauses.append("((chrom = ? OR chrom = ?) AND pos = ?)")
                params.extend([s_chrom, alt_chrom, s_pos])
            elif gene.isdigit():
                where_clauses.append("pos = ?")
                params.append(int(gene))
            else:
                where_clauses.append("gene_symbol = ? COLLATE NOCASE")
                params.append(gene)
        if acmg_class:
            where_clauses.append("acmg_class = ?")
            params.append(acmg_class)
        if consequence:
            where_clauses.append("consequence LIKE ?")
            params.append(f"%{consequence}%")
        if actionable_only:
            where_clauses.append("is_actionable = 1")
        if max_gnomad:
            try:
                max_gnomad_val = float(max_gnomad)
                if not (0.0 <= max_gnomad_val <= 1.0):
                    conn.close()
                    return jsonify({"status": "error", "message": "max_gnomad_af must be a float between 0.0 and 1.0."}), 400
                where_clauses.append("gnomad_af <= ?")
                params.append(max_gnomad_val)
            except (ValueError, TypeError):
                conn.close()
                return jsonify({"status": "error", "message": "Invalid max_gnomad_af parameter; must be a valid float between 0.0 and 1.0."}), 400
        if min_vaf:
            try:
                min_vaf_val = float(min_vaf)
                if not (0.0 <= min_vaf_val <= 1.0):
                    conn.close()
                    return jsonify({"status": "error", "message": "min_vaf must be a float between 0.0 and 1.0."}), 400
                where_clauses.append("vaf >= ?")
                params.append(min_vaf_val)
            except (ValueError, TypeError):
                conn.close()
                return jsonify({"status": "error", "message": "Invalid min_vaf parameter; must be a valid float between 0.0 and 1.0."}), 400
        if search:
            locus_match = re.match(r'^(chr[0-9a-zA-Z]+|[0-9a-zA-Z]+):(\d+)$', search)
            if locus_match:
                s_chrom = locus_match.group(1)
                s_pos = int(locus_match.group(2))
                alt_chrom = s_chrom[3:] if s_chrom.startswith("chr") else f"chr{s_chrom}"
                where_clauses.append("((chrom = ? OR chrom = ?) AND pos = ?)")
                params.extend([s_chrom, alt_chrom, s_pos])
            elif search.isdigit():
                where_clauses.append("(pos = ? OR rsid LIKE ?)")
                params.extend([int(search), f"%{search}%"])
            else:
                p = f"%{search}%"
                where_clauses.append("(gene_symbol LIKE ? OR hgvs_p LIKE ? OR hgvs_c LIKE ? OR clinvar_sig LIKE ? OR rsid LIKE ? OR disease_name LIKE ?)")
                params.extend([p, p, p, p, p, p])

        where_sql = " AND ".join(where_clauses)

        # Count total and aggregate clinical metrics across entire filtered dataset
        # Fast-path: Reuse cached baseline metrics when browsing unfiltered case rows
        if len(where_clauses) == 1 and case_id in _snv_case_stats_cache:
            metrics = _snv_case_stats_cache[case_id]
            total_records = metrics["total"]
        else:
            cursor.execute(f"""
                SELECT 
                    COUNT(*) as total,
                    SUM(CASE WHEN acmg_class IN ('Pathogenic', 'Likely Pathogenic') THEN 1 ELSE 0 END) as pathogenic_count,
                    SUM(CASE WHEN acmg_class = 'VUS' THEN 1 ELSE 0 END) as vus_count,
                    SUM(CASE WHEN phase_set IS NOT NULL AND phase_set != '' THEN 1 ELSE 0 END) as phased_count
                FROM variants_snv WHERE {where_sql}
            """, params)
            stats_row = cursor.fetchone()
            total_records = stats_row["total"] if stats_row and stats_row["total"] else 0
            metrics = {
                "total": total_records,
                "pathogenic_count": stats_row["pathogenic_count"] if stats_row and stats_row["pathogenic_count"] else 0,
                "vus_count": stats_row["vus_count"] if stats_row and stats_row["vus_count"] else 0,
                "phased_count": stats_row["phased_count"] if stats_row and stats_row["phased_count"] else 0
            }
            if len(where_clauses) == 1:
                _snv_case_stats_cache[case_id] = metrics

        # Fetch page rows
        query = f"""
            SELECT * FROM variants_snv
            WHERE {where_sql}
            ORDER BY 
                CASE acmg_class 
                    WHEN 'Pathogenic' THEN 1 
                    WHEN 'Likely Pathogenic' THEN 2 
                    WHEN 'VUS' THEN 3 
                    WHEN 'Likely Benign' THEN 4 
                    ELSE 5 
                END ASC,
                qual DESC
            LIMIT ? OFFSET ?
        """
        cursor.execute(query, params + [limit, offset])
        rows = [dict(r) for r in cursor.fetchall()]
        conn.close()

        return jsonify({
            "status": "success",
            "page": page,
            "limit": limit,
            "total_records": total_records,
            "total_pages": max(1, (total_records + limit - 1) // limit),
            "metrics": metrics,
            "variants": rows
        })

    @app.route("/api/variants/snv/<int:snv_id>/review", methods=["POST"])
    def update_snv_review(snv_id: int):
        data = request.get_json() or {}
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("""
            UPDATE variants_snv
            SET review_status = ?, tags = ?, notes = ?
            WHERE id = ?
        """, (
            data.get("review_status", "Unreviewed"),
            data.get("tags", ""),
            data.get("notes", ""),
            snv_id
        ))
        conn.commit()
        conn.close()
        _snv_case_stats_cache.clear()
        return jsonify({"status": "success", "message": "Variant review updated."})

    # -------------------------------------------------------------
    # Structural Variants (SVs) REST API
    # -------------------------------------------------------------
    @app.route("/api/variants/sv", methods=["GET"])
    def get_sv_variants():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        sv_type = request.args.get("sv_type", "").strip()
        panel_id = request.args.get("panel_id", "").strip()
        hpo_ids_raw = request.args.get("hpo_ids", "").strip()
        min_len = (request.args.get("min_len") or request.args.get("min_length") or "").strip()
        max_len = (request.args.get("max_len") or request.args.get("max_length") or "").strip()
        gene = request.args.get("gene", "").strip()
        min_support = request.args.get("min_support", "").strip()
        tr_only = request.args.get("tandem_repeat", "0") in ("1", "true")

        page_raw = request.args.get("page", 1)
        try:
            page = int(page_raw)
            if page < 1:
                conn.close()
                return jsonify({"status": "error", "message": "page must be an integer >= 1."}), 400
        except (ValueError, TypeError):
            conn.close()
            return jsonify({"status": "error", "message": "Invalid page parameter; must be an integer >= 1."}), 400

        limit_raw = request.args.get("limit", 50)
        try:
            limit = int(limit_raw)
            if limit < 1 or limit > 500:
                conn.close()
                return jsonify({"status": "error", "message": "limit must be an integer between 1 and 500."}), 400
        except (ValueError, TypeError):
            conn.close()
            return jsonify({"status": "error", "message": "Invalid limit parameter; must be an integer between 1 and 500."}), 400

        offset = (page - 1) * limit

        cursor = conn.cursor()

        where_clauses = ["case_id = ?"]
        params = [case_id]

        if panel_id:
            try:
                cursor.execute("SELECT gene_list_json FROM gene_panel_versions WHERE panel_id = ? AND is_active = 1", (int(panel_id),))
                p_row = cursor.fetchone()
                if p_row and p_row["gene_list_json"]:
                    panel_genes = json.loads(p_row["gene_list_json"])
                    if panel_genes:
                        subclauses = []
                        for g in panel_genes:
                            subclauses.append("genes_affected LIKE ?")
                            params.append(f"%{g}%")
                        where_clauses.append("(" + " OR ".join(subclauses) + ")")
            except Exception as e:
                app.logger.warning(f"Error filtering SVs by panel_id {panel_id}: {e}")

        if hpo_ids_raw:
            from .hpo_engine import resolve_genes_for_hpo_ids
            hpo_list = [h.strip() for h in hpo_ids_raw.split(",") if h.strip()]
            hpo_gene_set = set(resolve_genes_for_hpo_ids(hpo_list).get("genes") or [])
            if hpo_gene_set:
                # Match against actual SV genes present in this case (zero truncation even for 3000+ gene HPO terms)
                cursor.execute(
                    "SELECT id, genes_affected FROM variants_sv WHERE case_id = ? AND genes_affected IS NOT NULL AND genes_affected != ''",
                    (case_id,),
                )
                matched_sv_ids = []
                for sv_r in cursor.fetchall():
                    g_tokens = [tok.strip().upper() for tok in str(sv_r["genes_affected"]).split(",") if tok.strip()]
                    if any(tok in hpo_gene_set for tok in g_tokens):
                        matched_sv_ids.append(sv_r["id"])
                if matched_sv_ids:
                    if len(matched_sv_ids) <= 800:
                        ph = ",".join(["?"] * len(matched_sv_ids))
                        where_clauses.append(f"id IN ({ph})")
                        params.extend(matched_sv_ids)
                    else:
                        or_chunks = []
                        for i in range(0, len(matched_sv_ids), 500):
                            ch = matched_sv_ids[i:i + 500]
                            ph = ",".join(["?"] * len(ch))
                            or_chunks.append(f"id IN ({ph})")
                            params.extend(ch)
                        where_clauses.append("(" + " OR ".join(or_chunks) + ")")
                else:
                    where_clauses.append("1 = 0")
            else:
                where_clauses.append("1 = 0")

        if sv_type:
            where_clauses.append("sv_type = ?")
            params.append(sv_type)
        if min_len:
            try:
                val = int(min_len)
                if val < 0:
                    conn.close()
                    return jsonify({"status": "error", "message": "min_len must be a non-negative integer."}), 400
                where_clauses.append("sv_len >= ?")
                params.append(val)
            except (ValueError, TypeError):
                conn.close()
                return jsonify({"status": "error", "message": "Invalid min_len parameter; must be an integer."}), 400
        if max_len:
            try:
                val = int(max_len)
                if val < 0:
                    conn.close()
                    return jsonify({"status": "error", "message": "max_len must be a non-negative integer."}), 400
                where_clauses.append("sv_len <= ?")
                params.append(val)
            except (ValueError, TypeError):
                conn.close()
                return jsonify({"status": "error", "message": "Invalid max_len parameter; must be an integer."}), 400
        if gene:
            where_clauses.append("genes_affected LIKE ?")
            params.append(f"%{gene}%")
        if min_support:
            try:
                val = int(min_support)
                if val < 0:
                    conn.close()
                    return jsonify({"status": "error", "message": "min_support must be a non-negative integer."}), 400
                where_clauses.append("support_reads >= ?")
                params.append(val)
            except (ValueError, TypeError):
                conn.close()
                return jsonify({"status": "error", "message": "Invalid min_support parameter; must be an integer."}), 400
        if tr_only:
            where_clauses.append("tandem_repeat = 1")

        where_sql = " AND ".join(where_clauses)

        # Aggregate SV type statistics across entire filtered dataset
        cursor.execute(f"""
            SELECT 
                COUNT(*) as total,
                SUM(CASE WHEN UPPER(sv_type) = 'DEL' THEN 1 ELSE 0 END) as del_count,
                SUM(CASE WHEN UPPER(sv_type) = 'DUP' THEN 1 ELSE 0 END) as dup_count,
                SUM(CASE WHEN UPPER(sv_type) = 'INS' THEN 1 ELSE 0 END) as ins_count,
                SUM(CASE WHEN UPPER(sv_type) IN ('BND', 'TRA') THEN 1 ELSE 0 END) as bnd_count
            FROM variants_sv WHERE {where_sql}
        """, params)
        stats_row = cursor.fetchone()
        total_records = stats_row["total"] if stats_row and stats_row["total"] else 0
        metrics = {
            "total": total_records,
            "del_count": stats_row["del_count"] if stats_row and stats_row["del_count"] else 0,
            "dup_count": stats_row["dup_count"] if stats_row and stats_row["dup_count"] else 0,
            "ins_count": stats_row["ins_count"] if stats_row and stats_row["ins_count"] else 0,
            "bnd_count": stats_row["bnd_count"] if stats_row and stats_row["bnd_count"] else 0
        }

        query = f"""
            SELECT * FROM variants_sv
            WHERE {where_sql}
            ORDER BY 
                CASE acmg_sv_class
                    WHEN 'Pathogenic' THEN 1
                    WHEN 'Likely Pathogenic' THEN 2
                    ELSE 3
                END ASC,
                support_reads DESC
            LIMIT ? OFFSET ?
        """
        cursor.execute(query, params + [limit, offset])
        rows = [dict(r) for r in cursor.fetchall()]
        conn.close()

        return jsonify({
            "status": "success",
            "page": page,
            "limit": limit,
            "total_records": total_records,
            "total_pages": max(1, (total_records + limit - 1) // limit),
            "metrics": metrics,
            "structural_variants": rows
        })

    # -------------------------------------------------------------
    # Live Whole-Genome VCF Tabix Query REST API (3.9M SNVs & 74k SVs)
    # -------------------------------------------------------------
    @app.route("/api/variants/wgs/query", methods=["GET"])
    def query_wgs_vcf():
        """
        Queries whole-genome benchmark VCFs directly on-the-fly via tabix / pysam.
        Instantly serves any locus across 3.9M SNVs and 74k SVs without loading files into RAM.
        """
        import pysam

        vcf_type = request.args.get("vcf_type", "wgs_snv")  # wgs_snv, wgs_sv, cmrg_snv, cmrg_sv
        chrom = request.args.get("chrom", "chr17").strip()
        start_str = request.args.get("start", "7668000").strip()
        end_str = request.args.get("end", "7688000").strip()
        limit = min(500, max(1, int(request.args.get("limit", 100))))

        try:
            start = int(start_str)
            end = int(end_str)
        except ValueError:
            return jsonify({"status": "error", "message": "start and end must be integers"}), 400

        data_store_dir = get_data_store_dir()
        file_map = {
            "wgs_snv": os.path.join(data_store_dir, "samples", "HG002", "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"),
            "wgs_sv": os.path.join(data_store_dir, "samples", "HG002", "HG002_SVs_Tier1_v0.6.vcf.gz"),
            "cmrg_snv": os.path.join(data_store_dir, "samples", "HG002", "HG002_CMRG_smallvar.vcf.gz"),
            "cmrg_sv": os.path.join(data_store_dir, "samples", "HG002", "HG002_CMRG_SV.vcf.gz"),
        }

        vcf_rel_path = file_map.get(vcf_type)
        if not vcf_rel_path or not os.path.exists(vcf_rel_path):
            return jsonify({"status": "error", "message": f"VCF file for {vcf_type} not found"}), 404

        try:
            vf = pysam.VariantFile(vcf_rel_path)
            query_chrom = chrom
            if query_chrom not in vf.header.contigs:
                if query_chrom.startswith("chr"):
                    alt_c = query_chrom[3:]
                    if alt_c in vf.header.contigs:
                        query_chrom = alt_c
                else:
                    alt_c = f"chr{query_chrom}"
                    if alt_c in vf.header.contigs:
                        query_chrom = alt_c

            if query_chrom not in vf.header.contigs:
                return jsonify({"status": "success", "count": 0, "variants": [], "message": f"Contig {chrom} not found in VCF"})

            records = []
            for rec in vf.fetch(query_chrom, start, end):
                if len(records) >= limit:
                    break
                alts = list(rec.alts) if rec.alts else []
                filt = list(rec.filter.keys())
                gt = "."
                dp = 0
                af = 0.0
                try:
                    if len(rec.samples) > 0:
                        s = rec.samples[0]
                        gt_tuple = s.get("GT", (None,))
                        gt = "/".join(str(a) if a is not None else "." for a in gt_tuple)
                        ad = s.get("AD", None)
                        if ad:
                            dp = sum(ad)
                            if len(ad) > 1 and dp > 0:
                                af = round(ad[1] / dp, 3)
                        elif s.get("DP"):
                            dp = s.get("DP")
                except Exception:
                    pass

                sv_type = ""
                sv_len = None
                try:
                    if "SVTYPE" in vf.header.info and "SVTYPE" in rec.info:
                        sv_type = str(rec.info["SVTYPE"])
                    elif len(rec.ref) > 1 or (rec.alts and len(rec.alts[0]) > 1):
                        alt0 = rec.alts[0] if rec.alts else ""
                        if len(rec.ref) > len(alt0) and len(rec.ref) >= 50:
                            sv_type = "DEL"
                            sv_len = len(rec.ref) - len(alt0)
                        elif len(alt0) > len(rec.ref) and len(alt0) >= 50:
                            sv_type = "INS"
                            sv_len = len(alt0) - len(rec.ref)
                    if "SVLEN" in vf.header.info and "SVLEN" in rec.info:
                        raw_len = rec.info["SVLEN"]
                        if isinstance(raw_len, (tuple, list)):
                            raw_len = raw_len[0]
                        sv_len = abs(int(raw_len))
                except Exception:
                    pass

                records.append({
                    "chrom": rec.chrom,
                    "pos": rec.pos,
                    "id": rec.id or ".",
                    "ref": rec.ref,
                    "alts": alts,
                    "qual": round(rec.qual, 1) if rec.qual else None,
                    "filter": filt,
                    "genotype": gt,
                    "depth": dp,
                    "vaf": af,
                    "sv_type": sv_type,
                    "sv_len": sv_len
                })

            return jsonify({
                "status": "success",
                "count": len(records),
                "vcf_type": vcf_type,
                "region": f"{query_chrom}:{start}-{end}",
                "variants": records
            })
        except Exception as e:
            return jsonify({"status": "error", "message": str(e)}), 500

    # -------------------------------------------------------------
    # Methylation & Epigenetics REST API
    # -------------------------------------------------------------
    @app.route("/api/methylation", methods=["GET"])
    def get_methylation():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        status = request.args.get("status", "").strip()
        gene = request.args.get("gene", "").strip()
        panel_id = request.args.get("panel_id", "").strip()
        hpo_ids_raw = request.args.get("hpo_ids", "").strip()
        region_str = request.args.get("region", "").strip()
        min_percent = request.args.get("min_percent", "").strip()
        asm_only = request.args.get("asm_only", "0") in ("1", "true")

        min_pct_val = None
        if min_percent:
            try:
                min_pct_val = float(min_percent)
                if not (0.0 <= min_pct_val <= 100.0):
                    conn.close()
                    return jsonify({"status": "error", "message": "min_percent must be between 0 and 100."}), 400
            except (ValueError, TypeError):
                conn.close()
                return jsonify({"status": "error", "message": "Invalid min_percent parameter; must be a number between 0 and 100."}), 400

        cursor = conn.cursor()
        from .models import get_sample_files
        sample_file_map = {f["file_type"]: f for f in get_sample_files(case_id, db_conn=conn)}

        # Helper to open tabix-indexed bedMethyl files for live on-the-fly evaluation
        def _resolve_bed_paths():
            bed_f = sample_file_map.get("methylation_bed")
            bed_p = bed_f.get("file_path") if bed_f else None
            if bed_p and not os.path.isabs(bed_p):
                bed_p = os.path.join(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")), bed_p)
            if not (bed_p and os.path.isfile(bed_p) and os.path.isfile(f"{bed_p}.tbi")):
                return None, None, None
            h1_p = sample_file_map.get("methylation_h1_bed", {}).get("file_path")
            h2_p = sample_file_map.get("methylation_h2_bed", {}).get("file_path")
            if not h1_p and bed_p.endswith(".bedmethyl.gz"):
                c1 = bed_p.replace(".bedmethyl.gz", ".1.bedmethyl.gz")
                if os.path.isfile(c1) and os.path.isfile(f"{c1}.tbi"):
                    h1_p = c1
            if not h2_p and bed_p.endswith(".bedmethyl.gz"):
                c2 = bed_p.replace(".bedmethyl.gz", ".2.bedmethyl.gz")
                if os.path.isfile(c2) and os.path.isfile(f"{c2}.tbi"):
                    h2_p = c2
            return bed_p, h1_p, h2_p

        def _eval_live_locus(tb, tb1, tb2, label, chrom, start_p, end_p, region_type="Gene Locus (Live 5mC)", sig="Live modkit 5mC evaluation across genomic interval"):
            from .epi2me_importer import _tabix_fetch_5mc
            calls = _tabix_fetch_5mc(tb, chrom, start_p, min(end_p, start_p + 2_000_000))
            if not calls:
                return None
            mean_pct = round(sum(c[2] for c in calls) / len(calls), 1)
            mean_cov = int(round(sum(c[1] for c in calls) / len(calls)))
            c1 = _tabix_fetch_5mc(tb1, chrom, start_p, min(end_p, start_p + 2_000_000)) if tb1 else []
            c2 = _tabix_fetch_5mc(tb2, chrom, start_p, min(end_p, start_p + 2_000_000)) if tb2 else []
            hp1 = round(sum(x[2] for x in c1) / len(c1), 1) if c1 else None
            hp2 = round(sum(x[2] for x in c2) / len(c2), 1) if c2 else None
            is_asm_val = 1 if (hp1 is not None and hp2 is not None and abs(hp1 - hp2) >= 35.0) else 0
            st = "Allele-Specific Imprinting" if is_asm_val else ("Hypermethylated" if mean_pct >= 60.0 else ("Intermediate / Normal" if mean_pct >= 20.0 else "Unmethylated (Normal)"))
            return {
                "id": f"live-{label}-{chrom}-{start_p}-{end_p}",
                "case_id": case_id,
                "chrom": chrom,
                "start": start_p,
                "end": end_p,
                "name": f"{label} ({region_type})",
                "region_type": region_type,
                "gene_symbol": label,
                "n_valid_cov": mean_cov,
                "percent_modified": mean_pct,
                "n_mod": int(round(mean_pct * mean_cov / 100.0)),
                "n_canonical": int(round((100.0 - mean_pct) * mean_cov / 100.0)),
                "status": st,
                "hp1_percent": hp1,
                "hp2_percent": hp2,
                "is_asm": is_asm_val,
                "clinical_significance": sig,
                "notes": f"modkit 5mC live query across {len(calls)} CpGs"
            }

        # Support single or comma/semicolon/space-separated list of genes and/or chr:start-end regions
        raw_query = region_str or gene
        query_tokens = [tok.strip() for tok in re.split(r"[\s,;]+", raw_query) if tok.strip()] if raw_query else []
        if hpo_ids_raw:
            from .hpo_engine import resolve_genes_for_hpo_ids
            hpo_list = [h.strip() for h in hpo_ids_raw.split(",") if h.strip()]
            hpo_genes = resolve_genes_for_hpo_ids(hpo_list).get("genes") or []
            if query_tokens:
                hpo_set = set(hpo_genes)
                query_tokens = [t for t in query_tokens if t.upper() in hpo_set or ":" in t]
            else:
                query_tokens = hpo_genes[:200]
        coord_re = re.compile(r'^(chr[0-9a-zA-Z]+|[0-9a-zA-Z]+):([\d,]+)-([\d,]+)$')

        rows = []
        evaluation_mode = "curated_targets"

        if query_tokens and (len(query_tokens) > 1 or coord_re.match(query_tokens[0])):
            evaluation_mode = "live_multi_query"
            cursor.execute("SELECT * FROM methylation_regions WHERE case_id = ?", (case_id,))
            stored_by_gene = {str(r["gene_symbol"]).upper(): dict(r) for r in cursor.fetchall() if r["gene_symbol"]}

            bed_p, h1_p, h2_p = _resolve_bed_paths()
            from .gene_catalog import search_genes
            import pysam
            tb = pysam.TabixFile(bed_p) if bed_p else None
            tb1 = pysam.TabixFile(h1_p) if (tb and h1_p and os.path.isfile(h1_p) and os.path.isfile(f"{h1_p}.tbi")) else None
            tb2 = pysam.TabixFile(h2_p) if (tb and h2_p and os.path.isfile(h2_p) and os.path.isfile(f"{h2_p}.tbi")) else None
            seen_keys = set()
            try:
                for tok in query_tokens[:200]:
                    cm = coord_re.match(tok)
                    if cm:
                        q_chrom = cm.group(1) if cm.group(1).startswith("chr") else f"chr{cm.group(1)}"
                        q_start = int(cm.group(2).replace(",", ""))
                        q_end = int(cm.group(3).replace(",", ""))
                        if q_end <= q_start:
                            continue
                        key = f"{q_chrom}:{q_start}-{q_end}"
                        if key in seen_keys:
                            continue
                        seen_keys.add(key)
                        if tb:
                            rec = _eval_live_locus(tb, tb1, tb2, f"{q_chrom}:{q_start:,}-{q_end:,}", q_chrom, q_start, q_end, "Custom Genomic Region")
                            if rec:
                                rows.append(rec)
                        else:
                            cursor.execute(
                                "SELECT * FROM methylation_regions WHERE case_id = ? AND chrom = ? AND NOT (end < ? OR start > ?) ORDER BY percent_modified DESC",
                                (case_id, q_chrom, q_start, q_end)
                            )
                            rows.extend([dict(r) for r in cursor.fetchall()])
                    else:
                        g_up = tok.upper()
                        if g_up in seen_keys:
                            continue
                        seen_keys.add(g_up)
                        if g_up in stored_by_gene:
                            rows.append(stored_by_gene[g_up])
                        elif tb:
                            matches = search_genes(g_up, limit=5)
                            exact = next((m for m in matches if m.get("symbol", "").upper() == g_up), None)
                            if exact:
                                rec = _eval_live_locus(
                                    tb, tb1, tb2, exact["symbol"], exact["chrom"], int(exact["start"]), int(exact["end"]),
                                    "Gene Locus (Live 5mC)",
                                    exact.get("description") or f"Live modkit 5mC evaluation for {exact['symbol']}"
                                )
                                if rec:
                                    rows.append(rec)
            finally:
                if tb: tb.close()
                if tb1: tb1.close()
                if tb2: tb2.close()
        elif panel_id:
            evaluation_mode = "virtual_panel"
            cursor.execute("SELECT gene_list_json FROM gene_panel_versions WHERE panel_id = ? AND is_active = 1", (int(panel_id),))
            p_row = cursor.fetchone()
            panel_genes = json.loads(p_row["gene_list_json"]) if (p_row and p_row["gene_list_json"]) else []
            if gene:
                panel_genes = [g for g in panel_genes if gene.upper() in str(g).upper()]

            # Fetch already-stored regions for this case keyed by uppercase gene_symbol
            cursor.execute("SELECT * FROM methylation_regions WHERE case_id = ?", (case_id,))
            stored_by_gene = {str(r["gene_symbol"]).upper(): dict(r) for r in cursor.fetchall() if r["gene_symbol"]}

            bed_p, h1_p, h2_p = _resolve_bed_paths()
            from .gene_catalog import search_genes
            import pysam
            tb = pysam.TabixFile(bed_p) if bed_p else None
            tb1 = pysam.TabixFile(h1_p) if (tb and h1_p and os.path.isfile(h1_p) and os.path.isfile(f"{h1_p}.tbi")) else None
            tb2 = pysam.TabixFile(h2_p) if (tb and h2_p and os.path.isfile(h2_p) and os.path.isfile(f"{h2_p}.tbi")) else None
            try:
                for g_sym in panel_genes[:200]:
                    g_up = str(g_sym).strip().upper()
                    if not g_up:
                        continue
                    if g_up in stored_by_gene:
                        rows.append(stored_by_gene[g_up])
                    elif tb:
                        matches = search_genes(g_up, limit=5)
                        exact = next((m for m in matches if m.get("symbol", "").upper() == g_up), None)
                        if exact:
                            rec = _eval_live_locus(
                                tb, tb1, tb2, g_up, exact["chrom"], int(exact["start"]), int(exact["end"]),
                                "Panel Gene Locus (Live 5mC)",
                                exact.get("description") or f"Virtual panel gene {g_up} (live modkit 5mC)"
                            )
                            if rec:
                                rows.append(rec)
            finally:
                if tb: tb.close()
                if tb1: tb1.close()
                if tb2: tb2.close()
        else:
            where_clauses = ["case_id = ?"]
            params = [case_id]
            if status:
                where_clauses.append("status LIKE ?")
                params.append(f"%{status}%")
            if gene:
                where_clauses.append("gene_symbol LIKE ?")
                params.append(f"%{gene}%")
            if min_pct_val is not None:
                where_clauses.append("percent_modified >= ?")
                params.append(min_pct_val)
            if asm_only:
                where_clauses.append("is_asm = 1")

            where_sql = " AND ".join(where_clauses)
            cursor.execute(f"SELECT * FROM methylation_regions WHERE {where_sql} ORDER BY percent_modified DESC", params)
            rows = [dict(r) for r in cursor.fetchall()]

            # If user searched an arbitrary gene symbol not in the 16 curated DB targets, evaluate live via Tabix!
            if not rows and gene:
                bed_p, h1_p, h2_p = _resolve_bed_paths()
                if bed_p:
                    from .gene_catalog import search_genes
                    matches = search_genes(gene, limit=5)
                    exact = next((m for m in matches if m.get("symbol", "").upper() == gene.upper()), matches[0] if matches else None)
                    if exact:
                        import pysam
                        with pysam.TabixFile(bed_p) as tb:
                            tb1 = pysam.TabixFile(h1_p) if (h1_p and os.path.isfile(h1_p) and os.path.isfile(f"{h1_p}.tbi")) else None
                            tb2 = pysam.TabixFile(h2_p) if (h2_p and os.path.isfile(h2_p) and os.path.isfile(f"{h2_p}.tbi")) else None
                            try:
                                rec = _eval_live_locus(
                                    tb, tb1, tb2, exact["symbol"], exact["chrom"], int(exact["start"]), int(exact["end"]),
                                    "Gene Locus (Live 5mC)",
                                    exact.get("description") or f"Live modkit 5mC evaluation for {exact['symbol']}"
                                )
                                if rec:
                                    rows.append(rec)
                                    evaluation_mode = "live_gene"
                            finally:
                                if tb1: tb1.close()
                                if tb2: tb2.close()

        # Apply post-filters uniformly (covers live/panel evaluated rows)
        if status:
            rows = [r for r in rows if status.lower() in str(r.get("status", "")).lower()]
        if min_pct_val is not None:
            rows = [r for r in rows if float(r.get("percent_modified") or 0.0) >= min_pct_val]
        if asm_only:
            rows = [r for r in rows if int(r.get("is_asm") or 0) == 1]

        rows.sort(key=lambda r: float(r.get("percent_modified") or 0.0), reverse=True)
        has_live_bedmethyl = _resolve_bed_paths()[0] is not None

        genome_summary = None
        try:
            cursor.execute("SELECT * FROM methylation_genome_summary WHERE case_id = ?", (case_id,))
            gw_row = cursor.fetchone()
            if gw_row and gw_row["total_loci"]:
                genome_summary = dict(gw_row)
        except Exception:
            genome_summary = None

        conn.close()

        return jsonify({
            "status": "success",
            "total": len(rows),
            "total_records": len(rows),
            "evaluation_mode": evaluation_mode,
            "has_live_bedmethyl": has_live_bedmethyl,
            "genome_summary": genome_summary,
            "regions": rows
        })

    # -------------------------------------------------------------
    # Methylartist Epigenetic Visualization Module REST API
    # -------------------------------------------------------------
    # Gene Search & Genomic Coordinate Resolver REST API
    # -------------------------------------------------------------
    @app.route("/api/genes/search", methods=["GET"])
    def api_search_genes():
        q = request.args.get("q", "").strip()
        limit_str = request.args.get("limit", "15")
        limit = int(limit_str) if limit_str.isdigit() else 15
        from .gene_catalog import search_genes
        results = search_genes(q, limit)
        return jsonify({
            "status": "success",
            "query": q,
            "count": len(results),
            "genes": results
        })

    @app.route("/api/genes/validate", methods=["POST"])
    def api_validate_genes():
        data = request.get_json() or {}
        raw_genes = data.get("genes", [])
        if isinstance(raw_genes, str):
            import re
            symbols = [g.strip().upper() for g in re.split(r"[\s,;]+", raw_genes) if g.strip()]
        elif isinstance(raw_genes, list):
            symbols = [str(g).strip().upper() for g in raw_genes if str(g).strip()]
        else:
            symbols = []
        from .gene_catalog import validate_genes
        res = validate_genes(symbols)
        return jsonify(res)

    # -------------------------------------------------------------
    # Methylartist Epigenetic Visualization REST API
    # -------------------------------------------------------------
    VALID_HUMAN_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}

    @app.route("/api/methylation/methylartist", methods=["GET"])
    def get_methylartist_svg():
        case_id_str = request.args.get("case_id")
        gene = request.args.get("gene", "").strip().upper()
        chrom = request.args.get("chrom", "").strip()
        req_start = request.args.get("start")
        req_end = request.args.get("end")

        # Normalize and validate chromosome contig
        if chrom:
            if not chrom.startswith("chr") and f"chr{chrom}" in VALID_HUMAN_CHROMS:
                chrom = f"chr{chrom}"
            if chrom not in VALID_HUMAN_CHROMS:
                return jsonify({
                    "status": "error",
                    "message": f"Contig '{chrom}' is invalid. Human chromosomes must be chr1-chr22, chrX, chrY, or chrM. Zero Simulation Policy enforced."
                }), 400

        found_record = False
        mean_pct = 0.0
        hp1_pct = None
        hp2_pct = None
        is_asm = False
        cov = 0.0
        region_type = "Promoter CpG Island"
        cpg_sites = None
        hp1_sites = None
        hp2_sites = None
        exons = None
        start = 0
        end = 0

        # Try to parse requested coordinates
        if req_start and req_end:
            try:
                start = int(req_start)
                end = int(req_end)
            except ValueError:
                pass

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str) if case_id_str else None
        sample_file_map: Dict[str, Dict[str, Any]] = {}

        if case_id:
            try:
                from .models import get_sample_files
                sample_file_map = {f["file_type"]: f for f in get_sample_files(case_id, db_conn=conn)}
                cursor = conn.cursor()
                row = None
                
                # Priority 1: Match by exact gene symbol
                if gene:
                    cursor.execute("""
                        SELECT * FROM methylation_regions
                        WHERE case_id = ? AND UPPER(gene_symbol) = ?
                        LIMIT 1
                    """, (case_id, gene))
                    row = cursor.fetchone()

                # Priority 2: Coordinate overlap within valid chromosome
                if not row and chrom and start > 0 and end > start:
                    cursor.execute("""
                        SELECT * FROM methylation_regions
                        WHERE case_id = ? AND chrom = ? AND NOT (end < ? OR start > ?)
                        ORDER BY ABS((start + end) / 2 - ?) ASC
                        LIMIT 1
                    """, (case_id, chrom, start, end, (start + end) // 2))
                    row = cursor.fetchone()

                # Priority 3: Prefix match only if gene symbol has at least 3 letters
                if not row and gene and len(gene) >= 3:
                    cursor.execute("""
                        SELECT * FROM methylation_regions
                        WHERE case_id = ? AND UPPER(gene_symbol) LIKE ?
                        LIMIT 1
                    """, (case_id, f"{gene}%"))
                    row = cursor.fetchone()

                if row:
                    row_dict = dict(row)
                    found_record = True
                    gene = row_dict.get("gene_symbol") or gene
                    mean_pct = float(row_dict.get("percent_modified") or row_dict.get("mean_methylated_pct") or 0.0)
                    hp1_pct = row_dict.get("hp1_percent")
                    hp2_pct = row_dict.get("hp2_percent")
                    is_asm = bool(row_dict.get("is_asm", 0))
                    cov = float(row_dict.get("n_valid_cov") or 0.0)
                    region_type = row_dict.get("region_type", region_type)
                    # Preserve user-requested zoom window if on the same chrom; otherwise use DB region bounds
                    db_chrom = row_dict.get("chrom") or chrom
                    if not (chrom and start > 0 and end > start and db_chrom.lower() == chrom.lower()):
                        chrom = db_chrom
                        start = int(row_dict.get("start") or start)
                        end = int(row_dict.get("end") or end)
            except Exception as e:
                app.logger.warning(f"Error querying methylation record: {e}")
            finally:
                conn.close()
        else:
            conn.close()

        # Resolve gene coordinates via gene_catalog if only gene symbol was given and not yet found in DB
        if (not chrom or start <= 0 or end <= start) and gene:
            from .gene_catalog import search_genes
            matches = search_genes(gene, limit=5)
            exact = next((m for m in matches if m.get("symbol", "").upper() == gene.upper()), None)
            if exact:
                chrom = exact["chrom"]
                start = int(exact["start"])
                end = int(exact["end"])
                region_type = "Gene Body / Promoter Locus"

        # Query authentic per-CpG 5mC sites from tabix-indexed modkit bedMethyl (if registered for this case)
        if chrom and start > 0 and end > start and "methylation_bed" in sample_file_map:
            bed_f = sample_file_map["methylation_bed"]
            bed_path = bed_f.get("file_path")
            if bed_path and not os.path.isabs(bed_path):
                bed_path = os.path.join(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")), bed_path)
            if bed_path and os.path.isfile(bed_path) and os.path.isfile(f"{bed_path}.tbi"):
                try:
                    import pysam
                    from .epi2me_importer import _tabix_fetch_5mc
                    # Cap live Tabix window to 2 Mb to protect server latency
                    query_end = min(end, start + 2_000_000)
                    with pysam.TabixFile(bed_path) as tb:
                        calls = _tabix_fetch_5mc(tb, chrom, start, query_end)
                    if calls:
                        cpg_sites = [{"pos": pos, "cov": c, "pct": pct} for pos, c, pct in calls]
                        mean_pct = round(sum(c["pct"] for c in cpg_sites) / len(cpg_sites), 1)
                        cov = round(sum(c["cov"] for c in cpg_sites) / len(cpg_sites), 1)
                        found_record = True
                        if not gene:
                            gene = f"{chrom}:{start:,}-{end:,}"

                        # Also fetch phased H1/H2 CpG sites when available
                        h1_path = sample_file_map.get("methylation_h1_bed", {}).get("file_path")
                        h2_path = sample_file_map.get("methylation_h2_bed", {}).get("file_path")
                        # Fallback: check sibling .1.bedmethyl.gz / .2.bedmethyl.gz beside aggregate bedMethyl
                        if not h1_path and bed_path.endswith(".bedmethyl.gz"):
                            cand1 = bed_path.replace(".bedmethyl.gz", ".1.bedmethyl.gz")
                            if os.path.isfile(cand1) and os.path.isfile(f"{cand1}.tbi"):
                                h1_path = cand1
                        if not h2_path and bed_path.endswith(".bedmethyl.gz"):
                            cand2 = bed_path.replace(".bedmethyl.gz", ".2.bedmethyl.gz")
                            if os.path.isfile(cand2) and os.path.isfile(f"{cand2}.tbi"):
                                h2_path = cand2

                        if h1_path and os.path.isfile(h1_path) and os.path.isfile(f"{h1_path}.tbi"):
                            with pysam.TabixFile(h1_path) as tb1:
                                c1 = _tabix_fetch_5mc(tb1, chrom, start, query_end)
                            if c1:
                                hp1_sites = [{"pos": p, "cov": c, "pct": pct} for p, c, pct in c1]
                                hp1_pct = round(sum(x["pct"] for x in hp1_sites) / len(hp1_sites), 1)
                        if h2_path and os.path.isfile(h2_path) and os.path.isfile(f"{h2_path}.tbi"):
                            with pysam.TabixFile(h2_path) as tb2:
                                c2 = _tabix_fetch_5mc(tb2, chrom, start, query_end)
                            if c2:
                                hp2_sites = [{"pos": p, "cov": c, "pct": pct} for p, c, pct in c2]
                                hp2_pct = round(sum(x["pct"] for x in hp2_sites) / len(hp2_sites), 1)
                        if hp1_pct is not None and hp2_pct is not None:
                            is_asm = abs(hp1_pct - hp2_pct) >= 35.0
                except Exception as tabix_err:
                    app.logger.warning(f"Tabix methylation fetch notice: {tabix_err}")

        # Strict Zero-Simulation Policy: If no authentic record exists in the sequenced database or bedMethyl, return HTTP 404
        if not found_record:
            locus_display = f"{chrom}:{start:,}-{end:,}" if chrom and start and end else (chrom or "unspecified locus")
            return jsonify({
                "status": "error",
                "message": f"No authentic methylation data found for '{gene or locus_display}' in sequenced case {case_id_str or case_id}. Zero Simulation Policy enforced."
            }), 404

        # Attach canonical RefSeq exons if available for this gene
        if gene:
            from .igv_manager import CANONICAL_GENE_MODELS
            g_model = CANONICAL_GENE_MODELS.get(gene.upper())
            if g_model and g_model.get("exons"):
                exons = [
                    {"start": ex_s, "end": ex_e, "name": f"Ex {i + 1}"}
                    for i, (ex_s, ex_e) in enumerate(g_model["exons"])
                    if ex_e >= start and ex_s <= end
                ] or None

        from .methylartist_visualizer import generate_methylartist_svg
        svg_code = generate_methylartist_svg(
            chrom=chrom,
            start=start,
            end=end,
            gene_symbol=gene,
            region_type=region_type,
            mean_percent=mean_pct,
            hp1_percent=hp1_pct,
            hp2_percent=hp2_pct,
            is_asm=is_asm,
            coverage=cov,
            cpg_sites=cpg_sites,
            hp1_sites=hp1_sites,
            hp2_sites=hp2_sites,
            exons=exons
        )
        return Response(svg_code, mimetype="image/svg+xml")

    # -------------------------------------------------------------
    # Complex Structural Variants Circos REST API
    # -------------------------------------------------------------
    @app.route("/api/variants/sv/circos", methods=["GET"])
    def get_sv_circos():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400

        sv_type = request.args.get("sv_type", "").strip().upper()
        try:
            limit = int(request.args.get("limit", 300))
            limit = max(1, min(1000, limit))
        except (ValueError, TypeError):
            return jsonify({"status": "error", "message": "limit must be an integer between 1 and 1000."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        cursor = conn.cursor()
        cursor.execute("SELECT COUNT(*) as total FROM variants_sv WHERE case_id = ?", (case_id,))
        total_sv_count = cursor.fetchone()["total"]

        where_clauses = ["case_id = ?"]
        params = [case_id]
        if sv_type and sv_type != "ALL":
            if sv_type in ("BND", "FUSION"):
                where_clauses.append("(UPPER(sv_type) IN ('BND', 'TRA') OR (chr2 IS NOT NULL AND chr2 != '' AND LOWER(chr2) != LOWER(chrom)))")
            else:
                where_clauses.append("UPPER(sv_type) = ?")
                params.append(sv_type)

        where_sql = " AND ".join(where_clauses)
        # Prioritize clinically significant, inter-chromosomal, inversions, and largest SVs so WGS callsets render crisply
        cursor.execute(f"""
            SELECT * FROM variants_sv
            WHERE {where_sql}
            ORDER BY
                CASE acmg_sv_class
                    WHEN 'Pathogenic' THEN 1
                    WHEN 'Likely Pathogenic' THEN 2
                    ELSE 3
                END ASC,
                CASE UPPER(sv_type)
                    WHEN 'BND' THEN 1
                    WHEN 'TRA' THEN 1
                    WHEN 'INV' THEN 2
                    WHEN 'DUP' THEN 3
                    WHEN 'DEL' THEN 4
                    ELSE 5
                END ASC,
                ABS(sv_len) DESC,
                support_reads DESC
            LIMIT ?
        """, params + [limit])
        rows = [dict(r) for r in cursor.fetchall()]
        conn.close()
        return jsonify({
            "status": "success",
            "count": len(rows),
            "total_sv_count": total_sv_count,
            "limit": limit,
            "structural_variants": rows
        })

    # -------------------------------------------------------------
    # Truly Interactive IGV Multi-Track REST APIs
    # -------------------------------------------------------------
    @app.route("/api/igv/tracks/genes", methods=["GET"])
    def get_igv_genes():
        chrom = request.args.get("chrom", "chr17")
        try:
            start = int(request.args.get("start", 7660000))
            end = int(request.args.get("end", 7690000))
        except ValueError:
            start, end = 7660000, 7690000
        from .igv_manager import get_igv_gene_features
        features = get_igv_gene_features(chrom, start, end)
        return jsonify({"status": "success", "count": len(features), "features": features})

    @app.route("/api/igv/tracks/coverage", methods=["GET"])
    def get_igv_coverage():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        conn.close()
        if not case_id:
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        chrom = request.args.get("chrom", "chr17")
        try:
            start = int(request.args.get("start", 7668000))
            end = int(request.args.get("end", 7685000))
        except ValueError:
            start, end = 7668000, 7685000
        from .igv_manager import calculate_dynamic_coverage
        coverage_bins = calculate_dynamic_coverage(case_id, chrom, start, end)
        return jsonify({"status": "success", "bins": coverage_bins})

    @app.route("/api/igv/tracks/snv", methods=["GET"])
    def get_igv_snv():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        conn.close()
        if not case_id:
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        chrom = request.args.get("chrom", "chr17")
        try:
            start = int(request.args.get("start", 1))
            end = int(request.args.get("end", 300000000))
        except ValueError:
            start, end = 1, 300000000
        from .igv_manager import get_igv_snv_features
        features = get_igv_snv_features(case_id, chrom, start, end)
        return jsonify({"status": "success", "count": len(features), "features": features})

    @app.route("/api/igv/tracks/sv", methods=["GET"])
    def get_igv_sv():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        conn.close()
        if not case_id:
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        chrom = request.args.get("chrom", "chr17")
        try:
            start = int(request.args.get("start", 1))
            end = int(request.args.get("end", 300000000))
        except ValueError:
            start, end = 1, 300000000
        from .igv_manager import get_igv_sv_features
        features = get_igv_sv_features(case_id, chrom, start, end)
        return jsonify({"status": "success", "count": len(features), "features": features})

    @app.route("/api/igv/tracks/methylation", methods=["GET"])
    def get_igv_methylation():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        conn.close()
        if not case_id:
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        chrom = request.args.get("chrom", "chr17")
        try:
            start = int(request.args.get("start", 1))
            end = int(request.args.get("end", 300000000))
        except ValueError:
            start, end = 1, 300000000
        from .igv_manager import get_igv_methylation_features
        features = get_igv_methylation_features(case_id, chrom, start, end)
        return jsonify({"status": "success", "count": len(features), "features": features})

    # -------------------------------------------------------------
    # Gene Panel Management & Versioning REST API
    # -------------------------------------------------------------
    @app.route("/api/panels", methods=["GET"])
    def get_gene_panels():
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("""
            SELECT 
                p.id, p.code, p.name, p.category, p.description, p.created_at, p.updated_at,
                v.id as active_version_id, v.version_str, v.gene_count, v.changelog, v.author,
                v.created_at as version_created_at
            FROM gene_panels p
            LEFT JOIN gene_panel_versions v ON p.id = v.panel_id AND v.is_active = 1
            ORDER BY p.id ASC
        """)
        rows = [dict(r) for r in cursor.fetchall()]
        conn.close()
        return jsonify({"status": "success", "count": len(rows), "panels": rows})

    @app.route("/api/panels/<int:panel_id>", methods=["GET"])
    def get_gene_panel_details(panel_id: int):
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT * FROM gene_panels WHERE id = ?", (panel_id,))
        p = cursor.fetchone()
        if not p:
            conn.close()
            return jsonify({"status": "error", "message": "Panel not found."}), 404

        panel = dict(p)
        cursor.execute("""
            SELECT id, version_str, gene_list_json, gene_count, changelog, author, is_active, created_at
            FROM gene_panel_versions
            WHERE panel_id = ?
            ORDER BY id DESC
        """, (panel_id,))
        versions = []
        active_genes = []
        for r in cursor.fetchall():
            v = dict(r)
            try:
                genes = json.loads(v["gene_list_json"]) if v["gene_list_json"] else []
            except Exception:
                genes = []
            v["genes"] = genes
            if v["is_active"]:
                active_genes = genes
            versions.append(v)

        panel["versions"] = versions
        panel["active_genes"] = active_genes
        conn.close()
        return jsonify({"status": "success", "panel": panel})

    @app.route("/api/panels", methods=["POST"])
    def create_gene_panel():
        data = request.get_json() or {}
        name = (data.get("name") or "").strip()
        code = (data.get("code") or "").strip().upper().replace(" ", "_")
        category = (data.get("category") or "Clinical Genetics").strip()
        description = (data.get("description") or "").strip()
        raw_genes = data.get("genes", [])
        version_str = (data.get("version") or "v1.0").strip()
        changelog = (data.get("changelog") or "Initial panel creation.").strip()
        author = (data.get("author") or "Hospital Clinic Geneticist").strip()

        if not name or not code:
            return jsonify({"status": "error", "message": "Panel name and code are required."}), 400

        # Parse genes list (array or comma/space separated text)
        if isinstance(raw_genes, str):
            gene_list = [g.strip().upper() for g in raw_genes.replace(",", " ").replace(";", " ").split() if g.strip()]
        else:
            gene_list = [str(g).strip().upper() for g in raw_genes if str(g).strip()]
        gene_list = sorted(list(set(gene_list)))

        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        try:
            cursor.execute("""
                INSERT INTO gene_panels (code, name, category, description)
                VALUES (?, ?, ?, ?)
            """, (code, name, category, description))
            panel_id = cursor.lastrowid

            cursor.execute("""
                INSERT INTO gene_panel_versions (panel_id, version_str, gene_list_json, gene_count, changelog, author, is_active)
                VALUES (?, ?, ?, ?, ?, ?, 1)
            """, (panel_id, version_str, json.dumps(gene_list), len(gene_list), changelog, author))

            conn.commit()
            conn.close()
            return jsonify({
                "status": "success",
                "message": f"Gene panel '{name}' created successfully.",
                "panel_id": panel_id
            }), 201
        except sqlite3.IntegrityError:
            conn.close()
            return jsonify({"status": "error", "message": f"Panel with code '{code}' already exists."}), 409
        except Exception as e:
            conn.close()
            return jsonify({"status": "error", "message": str(e)}), 500

    @app.route("/api/panels/<int:panel_id>/versions", methods=["POST"])
    def create_gene_panel_version(panel_id: int):
        data = request.get_json() or {}
        version_str = (data.get("version") or "").strip()
        changelog = (data.get("changelog") or "Updated gene content.").strip()
        author = (data.get("author") or "Hospital Clinic Geneticist").strip()
        raw_genes = data.get("genes", [])

        if not version_str:
            return jsonify({"status": "error", "message": "Version string (e.g. v1.1) is required."}), 400

        if isinstance(raw_genes, str):
            gene_list = [g.strip().upper() for g in raw_genes.replace(",", " ").replace(";", " ").split() if g.strip()]
        else:
            gene_list = [str(g).strip().upper() for g in raw_genes if str(g).strip()]
        gene_list = sorted(list(set(gene_list)))

        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()

        cursor.execute("SELECT id FROM gene_panels WHERE id = ?", (panel_id,))
        if not cursor.fetchone():
            conn.close()
            return jsonify({"status": "error", "message": "Panel not found."}), 404

        # Archive prior versions by setting is_active = 0
        cursor.execute("UPDATE gene_panel_versions SET is_active = 0 WHERE panel_id = ?", (panel_id,))

        cursor.execute("""
            INSERT INTO gene_panel_versions (panel_id, version_str, gene_list_json, gene_count, changelog, author, is_active)
            VALUES (?, ?, ?, ?, ?, ?, 1)
        """, (panel_id, version_str, json.dumps(gene_list), len(gene_list), changelog, author))
        new_version_id = cursor.lastrowid

        cursor.execute("UPDATE gene_panels SET updated_at = CURRENT_TIMESTAMP WHERE id = ?", (panel_id,))
        conn.commit()
        conn.close()

        return jsonify({
            "status": "success",
            "message": f"New panel version {version_str} published with {len(gene_list)} genes.",
            "version_id": new_version_id,
            "gene_count": len(gene_list)
        })

    @app.route("/api/panels/<int:panel_id>", methods=["DELETE"])
    def delete_gene_panel(panel_id: int):
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT id, name FROM gene_panels WHERE id = ?", (panel_id,))
        panel = cursor.fetchone()
        if not panel:
            conn.close()
            return jsonify({"status": "error", "message": f"Panel with ID {panel_id} not found."}), 404
        cursor.execute("DELETE FROM gene_panel_versions WHERE panel_id = ?", (panel_id,))
        cursor.execute("DELETE FROM gene_panels WHERE id = ?", (panel_id,))
        conn.commit()
        conn.close()
        return jsonify({"status": "success", "message": f"Gene panel '{panel['name']}' removed successfully."})

    # -------------------------------------------------------------
    # IGV Local Genome Definition & Configuration REST API
    # -------------------------------------------------------------
    @app.route("/api/igv/genomes.json", methods=["GET"])
    def get_igv_genomes_json():
        """Serves a localized, proxy-safe genome registry for Broad IGV.js."""
        return jsonify([
            {
                "id": "hg38",
                "name": "Human (GRCh38 / hg38)",
                "fastaURL": "https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa",
                "indexURL": "https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa.fai",
                "cytobandURL": "/static/vendor/cytoBand.txt",
                "aliasURL": "/static/vendor/hg38_alias.tab",
                "tracks": [
                    {
                        "name": "RefSeq Genes (MANE Select)",
                        "format": "refgene",
                        "url": "https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz",
                        "indexURL": "https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz.tbi",
                        "visibilityWindow": -1,
                        "displayMode": "COLLAPSED"
                    }
                ]
            }
        ])

    @app.route("/api/igv/config", methods=["GET"])
    def get_igv_config():
        case_id_str = request.args.get("case_id")
        conn = get_db_connection(app.config.get("DB_PATH"))
        if case_id_str:
            case_id = resolve_case_id(conn, case_id_str)
        else:
            cursor = conn.cursor()
            cursor.execute("SELECT id FROM cases WHERE case_id = 'HG002-GIAB-ONT-R10'")
            r = cursor.fetchone()
            if not r:
                cursor.execute("SELECT id FROM cases ORDER BY id ASC LIMIT 1")
                r = cursor.fetchone()
            case_id = r[0] if r else 1

        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        cursor = conn.cursor()
        cursor.execute("SELECT case_id, sample_name FROM cases WHERE id = ?", (case_id,))
        case_row = cursor.fetchone()
        case_code = case_row["case_id"] if case_row else f"CASE-{case_id}"
        sample_label = case_row["sample_name"] if case_row else case_code

        from .models import get_sample_files
        sample_files = get_sample_files(case_id, db_conn=conn)
        conn.close()

        file_map = {f["file_type"]: f for f in sample_files}
        has_cram = "cram" in file_map
        has_bam = "bam" in file_map or has_cram
        has_coverage = "coverage_bedgraph" in file_map

        locus = request.args.get("locus", "chr17:7,668,000-7,688,000")
        
        tracks = [
            {
                "name": "NCBI RefSeq Genes",
                "category": "genes",
                "type": "annotation",
                "format": "refgene",
                "url": "https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz",
                "indexURL": "https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz.tbi",
                "order": 1,
                "visibilityWindow": -1,
                "displayMode": "EXPANDED",
                "color": "#0284c7",
                "height": 70
            },
            {
                "name": "CMRG Challenging Medical Genes (Benchmark)",
                "category": "genes",
                "type": "annotation",
                "format": "bed",
                "url": "/api/stream/files/variant_explorer/static/vendor/clinical_genes.bed.gz",
                "indexURL": "/api/stream/files/variant_explorer/static/vendor/clinical_genes.bed.gz.tbi",
                "order": 2,
                "visibilityWindow": -1,
                "displayMode": "EXPANDED",
                "color": "#38bdf8",
                "height": 45
            }
        ]

        def to_stream_url(path_str):
            if not path_str:
                return None
            return f"/api/stream/files/{path_str.lstrip('/')}"

        # Add coverage track if available for THIS case (or auto-discover mosdepth *.regions.bed.gz)
        cov_f = file_map.get("coverage_bedgraph")
        if not cov_f:
            import glob as _glob
            from .clinical_analytics import resolve_case_epi2me_dir
            _conn2 = get_db_connection(app.config.get("DB_PATH"))
            _sdir = resolve_case_epi2me_dir(case_id, _conn2)
            _conn2.close()
            if _sdir:
                _regs = sorted(_glob.glob(os.path.join(_sdir, "*.regions.bed.gz")))
                if _regs:
                    _idx = f"{_regs[0]}.tbi" if os.path.isfile(f"{_regs[0]}.tbi") else (f"{_regs[0]}.csi" if os.path.isfile(f"{_regs[0]}.csi") else None)
                    cov_f = {"file_path": _regs[0], "index_path": _idx}

        if cov_f:
            cov_track = {
                "name": f"{sample_label} ONT Depth Coverage",
                "category": "coverage",
                "type": "wig",
                "format": "bedgraph",
                "url": to_stream_url(cov_f["file_path"]),
                "order": 2,
                "height": 55,
                "color": "#00a896",
                "autoscale": True,
                "min": 0,
            }
            if cov_f.get("index_path"):
                cov_track["indexURL"] = to_stream_url(cov_f["index_path"])
            else:
                cov_track["indexed"] = False
            tracks.append(cov_track)

        # Add Alignments track (CRAM or BAM)
        if has_cram:
            cram_f = file_map["cram"]
            tracks.append({
                "name": f"{sample_label} Phased Alignments (ONT CRAM)",
                "category": "alignment",
                "type": "alignment",
                "format": "cram",
                "url": to_stream_url(cram_f['file_path']),
                "indexURL": to_stream_url(cram_f.get("index_path")),
                "order": 3,
                "height": 220,
                "colorBy": "tag",
                "colorByTag": "HP",
                "displayMode": "EXPANDED",
                "samplingDepth": 30,
                "visibilityWindow": 30000,
                "maxRows": 50
            })
        elif "bam" in file_map:
            bam_f = file_map["bam"]
            tracks.append({
                "name": f"{sample_label} Phased Alignments (ONT BAM)",
                "category": "alignment",
                "type": "alignment",
                "format": "bam",
                "url": to_stream_url(bam_f['file_path']),
                "indexURL": to_stream_url(bam_f.get("index_path")),
                "order": 3,
                "height": 220,
                "colorBy": "tag",
                "colorByTag": "HP",
                "displayMode": "EXPANDED",
                "samplingDepth": 30,
                "visibilityWindow": 30000,
                "maxRows": 50
            })

        # Add SV track if available
        if "sv_vcf" in file_map:
            sv_f = file_map["sv_vcf"]
            is_bm = "cmrg" in sv_f.get("file_path", "").lower() or "benchmark" in sv_f.get("file_path", "").lower()
            sv_title = f"{sample_label} Medical Genes SV Benchmark (CMRG SV v1.00)" if is_bm else f"{sample_label} Structural Variants (Sniffles2)"
            tracks.append({
                "name": sv_title,
                "category": "sv",
                "type": "variant",
                "format": "vcf",
                "url": to_stream_url(sv_f['file_path']),
                "indexURL": to_stream_url(sv_f.get("index_path")),
                "order": 4,
                "height": 55,
                "displayMode": "EXPANDED",
                "visibilityWindow": 10000000,
                "color": "#a855f7"
            })

        # Add CNV track if available (Spectre)
        if "cnv_vcf" in file_map:
            cnv_f = file_map["cnv_vcf"]
            tracks.append({
                "name": f"{sample_label} Copy Number Variations (Spectre CNV)",
                "category": "sv",
                "type": "variant",
                "format": "vcf",
                "url": to_stream_url(cnv_f['file_path']),
                "indexURL": to_stream_url(cnv_f.get("index_path")),
                "order": 4,
                "height": 50,
                "displayMode": "EXPANDED",
                "visibilityWindow": -1,
                "color": "#ef4444"
            })

        # Add Small Variants track if available (capped visibilityWindow for 5M+ WGS VCFs)
        if "snv_vcf" in file_map:
            snv_f = file_map["snv_vcf"]
            tracks.append({
                "name": f"{sample_label} Phased SNVs/Indels (Clair3 + ClinVar)",
                "category": "snv",
                "type": "variant",
                "format": "vcf",
                "url": to_stream_url(snv_f['file_path']),
                "indexURL": to_stream_url(snv_f.get("index_path")),
                "order": 5,
                "height": 55,
                "displayMode": "EXPANDED",
                "visibilityWindow": 500000,
                "color": "#10b981"
            })

        # Add STR track if available (Straglr)
        if "str_vcf" in file_map:
            str_f = file_map["str_vcf"]
            tracks.append({
                "name": f"{sample_label} Short Tandem Repeats (Straglr STR)",
                "category": "snv",
                "type": "variant",
                "format": "vcf",
                "url": to_stream_url(str_f['file_path']),
                "indexURL": to_stream_url(str_f.get("index_path")),
                "order": 5,
                "height": 50,
                "displayMode": "EXPANDED",
                "visibilityWindow": -1,
                "color": "#f59e0b"
            })

        # Add Methylation tracks if available (BigWig aggregate + phased HP1/HP2, or indexed bedMethyl)
        meth_guidelines = [
            {"color": "#94a3b8", "dotted": True, "y": 50},
            {"color": "#ef4444", "dotted": True, "y": 60}
        ]
        if "methylation_bw" in file_map:
            mbw_f = file_map["methylation_bw"]
            tracks.append({
                "name": f"{sample_label} 5mC DNA Methylation % (Aggregate)",
                "category": "methylation",
                "type": "wig",
                "format": "bigwig",
                "url": to_stream_url(mbw_f['file_path']),
                "order": 6,
                "height": 60,
                "color": "#00a896",
                "autoscale": False,
                "min": 0,
                "max": 100,
                "guideLines": meth_guidelines
            })
            if "methylation_h1_bw" in file_map:
                h1_f = file_map["methylation_h1_bw"]
                tracks.append({
                    "name": f"{sample_label} 5mC Methylation HP1 (Haplotype 1)",
                    "category": "methylation",
                    "type": "wig",
                    "format": "bigwig",
                    "url": to_stream_url(h1_f['file_path']),
                    "order": 7,
                    "height": 55,
                    "color": "#0284c7",
                    "autoscale": False,
                    "min": 0,
                    "max": 100,
                    "guideLines": meth_guidelines
                })
            if "methylation_h2_bw" in file_map:
                h2_f = file_map["methylation_h2_bw"]
                tracks.append({
                    "name": f"{sample_label} 5mC Methylation HP2 (Haplotype 2)",
                    "category": "methylation",
                    "type": "wig",
                    "format": "bigwig",
                    "url": to_stream_url(h2_f['file_path']),
                    "order": 8,
                    "height": 55,
                    "color": "#ea580c",
                    "autoscale": False,
                    "min": 0,
                    "max": 100,
                    "guideLines": meth_guidelines
                })
        elif "methylation_bed" in file_map:
            m_f = file_map["methylation_bed"]
            tracks.append({
                "name": f"{sample_label} DNA Methylation (modkit 5mC)",
                "category": "methylation",
                "type": "annotation",
                "format": "bed",
                "url": to_stream_url(m_f['file_path']),
                "indexURL": to_stream_url(m_f.get("index_path")),
                "order": 6,
                "displayMode": "EXPANDED",
                "visibilityWindow": 50000,
                "color": "#00a896",
                "height": 50
            })

        # Prefer local reference FASTA (if registered for CRAM decoding) over remote S3
        local_ref = False
        ref_fasta_url = "https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa"
        ref_index_url = "https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa.fai"
        if "reference_fasta" in file_map:
            rf = file_map["reference_fasta"]
            rf_path = rf.get("file_path")
            rf_idx = rf.get("index_path")
            if rf_path and os.path.isfile(rf_path) and rf_idx and os.path.isfile(rf_idx):
                ref_fasta_url = to_stream_url(rf_path)
                ref_index_url = to_stream_url(rf_idx)
                local_ref = True

        config = {
            "genome": "hg38",
            "loadDefaultGenomes": False,
            "locus": locus,
            "case_id": case_id,
            "case_code": case_code,
            "sample_name": sample_label,
            "has_bam": has_bam,
            "local_reference": local_ref,
            "bam_status": "Available" if has_bam else "Not Available",
            "showChromosomeWidget": True,
            "showIdeogram": True,
            "showNavigation": True,
            "showRuler": True,
            "reference": {
                "id": "hg38",
                "name": "Human (GRCh38 / hg38)",
                "cytobandURL": "/static/vendor/cytoBand.txt",
                "aliasURL": "/static/vendor/hg38_alias.tab",
                "fastaURL": ref_fasta_url,
                "indexURL": ref_index_url,
                "chromsizesURL": "/static/vendor/hg38_chromsizes.txt"
            },
            "tracks": tracks
        }
        return jsonify({"status": "success", "config": config, **config})

    # Legacy SVG route for backward compatibility
    @app.route("/api/locus/svg", methods=["GET"])
    def get_locus_svg():
        chrom = request.args.get("chrom", "chr17")
        try:
            start = int(request.args.get("start", 7670000))
            end = int(request.args.get("end", 7678000))
        except ValueError:
            return jsonify({"status": "error", "message": "start and end must be integers."}), 400

        gene = request.args.get("gene", "")
        snv_pos = int(request.args.get("snv_pos")) if request.args.get("snv_pos") else None
        sv_type = request.args.get("sv_type") or None
        sv_start = int(request.args.get("sv_start")) if request.args.get("sv_start") else None
        sv_end = int(request.args.get("sv_end")) if request.args.get("sv_end") else None

        mean_depth = None
        case_id_str = request.args.get("case_id")
        if case_id_str:
            conn = get_db_connection(app.config.get("DB_PATH"))
            cid = resolve_case_id(conn, case_id_str)
            if cid:
                c_cur = conn.cursor()
                c_cur.execute("SELECT mean_depth FROM cases WHERE id = ?", (cid,))
                c_row = c_cur.fetchone()
                if c_row and c_row["mean_depth"]:
                    mean_depth = float(c_row["mean_depth"])
            conn.close()

        svg_content = generate_locus_svg(
            chrom=chrom,
            start=start,
            end=end,
            gene_symbol=gene,
            snv_pos=snv_pos,
            sv_type=sv_type,
            sv_start=sv_start,
            sv_end=sv_end,
            mean_depth=mean_depth
        )
        return Response(svg_content, mimetype="image/svg+xml")

    # -------------------------------------------------------------
    # Clinical Diagnostic Report REST API
    # -------------------------------------------------------------
    @app.route("/api/reports/<int:case_id>", methods=["GET"])
    def get_report(case_id: int):
        conn = get_db_connection(app.config.get("DB_PATH"))
        summary = get_case_summary(case_id, db_conn=conn)
        if not summary:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404

        cursor = conn.cursor()
        # Find pathogenic and actionable findings
        cursor.execute("""
            SELECT gene_symbol, hgvs_c, hgvs_p, consequence, vaf, acmg_class, somatic_tier, clinvar_sig
            FROM variants_snv
            WHERE case_id = ? AND (acmg_class IN ('Pathogenic', 'Likely Pathogenic') OR is_actionable = 1)
            ORDER BY acmg_class ASC
        """, (case_id,))
        primary_snvs = [dict(r) for r in cursor.fetchall()]

        cursor.execute("""
            SELECT sv_type, sv_len, genes_affected, clinical_impact, acmg_sv_class, support_reads
            FROM variants_sv
            WHERE case_id = ? AND acmg_sv_class IN ('Pathogenic', 'Likely Pathogenic')
        """, (case_id,))
        primary_svs = [dict(r) for r in cursor.fetchall()]

        cursor.execute("""
            SELECT gene_symbol, region_type, percent_modified, status, clinical_significance
            FROM methylation_regions
            WHERE case_id = ? AND (status LIKE '%Hypermethylated%' OR is_asm = 1)
        """, (case_id,))
        primary_meth = [dict(r) for r in cursor.fetchall()]
        conn.close()

        report_data = {
            "case": summary["case"],
            "qc_metrics": {
                "mean_depth": summary["case"]["mean_depth"],
                "ti_tv_ratio": summary["case"]["ti_tv_ratio"],
                "n50": summary["case"]["n50"],
                "q_score": summary["case"]["q_score"]
            },
            "findings": {
                "actionable_snvs": primary_snvs,
                "structural_variants": primary_svs,
                "epigenetic_markers": primary_meth
            },
            "hospital_clinic_header": {
                "institution": "Hospital Clínic de Barcelona",
                "department": "Servei de Genòmica & Anatomia Patològica",
                "laboratory": "CoreBM - Plataforma de Biologia Molecular",
                "director": "Dr. J.L. Villanueva-Cañas",
                "accreditation": "ISO 15189 Clinical NGS Testing"
            }
        }
        return jsonify({"status": "success", "data": report_data})

    # -------------------------------------------------------------
    # Persistent Clinical Report Findings REST API
    # -------------------------------------------------------------
    @app.route("/api/cases/<case_id_str>/report_findings", methods=["GET"])
    def get_case_report_findings_route(case_id_str: str):
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404
        from .models import get_case_report_findings
        findings = get_case_report_findings(conn, case_id)
        conn.close()
        return jsonify({"status": "success", "case_id": case_id, "count": len(findings), "findings": findings})

    @app.route("/api/cases/<case_id_str>/report_findings", methods=["POST"])
    def save_case_report_finding_route(case_id_str: str):
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404
        data = request.get_json() or {}
        if not data:
            conn.close()
            return jsonify({"status": "error", "message": "No finding data provided."}), 400
        from .models import save_case_report_finding
        try:
            finding_id = save_case_report_finding(conn, case_id, data)
            conn.close()
            return jsonify({"status": "success", "message": "Finding saved to clinical report.", "finding_id": finding_id})
        except Exception as e:
            conn.close()
            return jsonify({"status": "error", "message": str(e)}), 500

    @app.route("/api/cases/<case_id_str>/report_findings/<finding_id>", methods=["DELETE"])
    def delete_case_report_finding_route(case_id_str: str, finding_id: str):
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404
        from .models import delete_case_report_finding
        success = delete_case_report_finding(conn, case_id, finding_id)
        conn.close()
        if success:
            return jsonify({"status": "success", "message": "Finding removed from report."})
        return jsonify({"status": "error", "message": "Finding not found."}), 404

    @app.route("/api/cases/<case_id_str>/report_findings/<finding_id>", methods=["PUT", "PATCH"])
    def update_case_report_finding_route(case_id_str: str, finding_id: str):
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404
        data = request.get_json() or {}
        notes = data.get("clinical_notes", "")
        acmg_class = data.get("acmg_class")
        from .models import update_case_report_finding_notes
        success = update_case_report_finding_notes(conn, case_id, finding_id, notes, acmg_class)
        conn.close()
        if success:
            return jsonify({"status": "success", "message": "Finding curation updated."})
        return jsonify({"status": "error", "message": "Finding not found."}), 404

    # -------------------------------------------------------------
    # Zero-Copy HTTP 206 Partial Content Genomic Streaming API
    # -------------------------------------------------------------
    ALLOWED_STREAM_EXTENSIONS = {
        ".bam", ".bai", ".csi", ".cram", ".crai", ".vcf", ".vcf.gz",
        ".tbi", ".bed", ".bed.gz", ".bedmethyl", ".bedmethyl.gz", ".bigwig", ".bw",
        ".bedgraph", ".bedgraph.gz", ".json", ".txt", ".tab", ".tsv",
        ".fa", ".fna", ".fasta", ".fai"
    }

    @app.route("/api/stream/files/<path:file_path>", methods=["GET"])
    def stream_file(file_path: str):
        safe_base = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
        data_store_dir = os.path.abspath(get_data_store_dir())

        # Support external data_store, absolute system paths (e.g. /playground/...), and workspace relative paths
        candidates = []
        rel_norm = file_path.lstrip("/").replace("\\", "/")
        if rel_norm.startswith("data_store/"):
            candidates.append(os.path.abspath(os.path.join(data_store_dir, rel_norm[len("data_store/"):])))
        if file_path.startswith("/"):
            candidates.append(os.path.abspath(file_path))
        else:
            # Check root filesystem (e.g. /playground/...)
            candidates.append(os.path.abspath(f"/{file_path}"))
            # Check relative to workspace base
            candidates.append(os.path.abspath(os.path.join(safe_base, file_path)))

        requested_path = None
        for cand in candidates:
            if os.path.isfile(cand):
                requested_path = cand
                break

        if not requested_path:
            requested_path = candidates[0]

        # Whitelist permitted genomic extensions (prevent leaking .db, .py, .md, .git)
        lower_name = requested_path.lower()
        if lower_name.endswith(".vcf.gz"):
            ext = ".vcf.gz"
        elif lower_name.endswith(".bed.gz"):
            ext = ".bed.gz"
        elif lower_name.endswith(".bedgraph.gz"):
            ext = ".bedgraph.gz"
        elif lower_name.endswith(".bedmethyl.gz"):
            ext = ".bedmethyl.gz"
        else:
            _, ext = os.path.splitext(lower_name)

        if ext not in ALLOWED_STREAM_EXTENSIONS:
            abort(403, description=f"File format '{ext}' is not authorized for streaming.")

        # Check authorization:
        # 1. Within external data_store_dir or workspace allowed directories
        is_authorized = False
        try:
            if os.path.commonpath([data_store_dir, requested_path]) == data_store_dir:
                is_authorized = True
        except ValueError:
            pass
        if not is_authorized:
            try:
                common = os.path.commonpath([safe_base, requested_path])
                if common == safe_base:
                    rel_path = os.path.relpath(requested_path, safe_base).replace("\\", "/")
                    allowed_dirs = ("data_store/", "example_data/", "variant_explorer/static/vendor/")
                    if any(rel_path.startswith(d) for d in allowed_dirs):
                        is_authorized = True
            except ValueError:
                pass

        # 2. Or registered in sample_files table (exact normalized path match only)
        if not is_authorized:
            conn = get_db_connection(app.config.get("DB_PATH"))
            cur = conn.cursor()
            cur.execute("SELECT file_path, index_path FROM sample_files")
            norm_req = os.path.realpath(requested_path)
            for row in cur.fetchall():
                for reg_p in (row["file_path"], row["index_path"]):
                    if not reg_p:
                        continue
                    reg_candidates = [reg_p if os.path.isabs(reg_p) else os.path.join(safe_base, reg_p)]
                    reg_norm = reg_p.lstrip("/").replace("\\", "/")
                    if not os.path.isabs(reg_p) and reg_norm.startswith("data_store/"):
                        reg_candidates.append(os.path.join(data_store_dir, reg_norm[len("data_store/"):]))
                    for abs_reg in reg_candidates:
                        if os.path.abspath(abs_reg) == os.path.abspath(requested_path) or os.path.realpath(abs_reg) == norm_req:
                            is_authorized = True
                            break
                    if is_authorized:
                        break
                if is_authorized:
                    break
            conn.close()

        if not is_authorized:
            abort(403, description="Access restricted to authorized genomic data stores or registered sample files.")

        if not os.path.isfile(requested_path):
            abort(404, description="Requested genomic file not found.")

        from .streamer import stream_genomic_file
        return stream_genomic_file(requested_path)

    # -------------------------------------------------------------
    # Calibrated ACMG Bayesian Evidence Breakdown API
    # -------------------------------------------------------------
    @app.route("/api/variants/snv/<int:snv_id>/acmg_evidence", methods=["GET"])
    def get_snv_acmg_evidence(snv_id: int):
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT * FROM variants_snv WHERE id = ?", (snv_id,))
        row = cursor.fetchone()
        conn.close()
        if not row:
            return jsonify({"status": "error", "message": "Variant not found"}), 404
        from .acmg_engine import ACMGEngine
        classification_result = ACMGEngine.classify(dict(row))
        return jsonify({"status": "success", "variant": dict(row), "acmg_details": classification_result})

    # -------------------------------------------------------------
    # Interactive ACMG/AMP Criteria Override & Clinician Audit Trail
    # -------------------------------------------------------------
    @app.route("/api/variants/snv/<int:snv_id>/acmg_override", methods=["POST"])
    def override_snv_acmg(snv_id: int):
        data = request.get_json() or {}
        criteria = data.get("criteria")
        if not isinstance(criteria, list):
            return jsonify({"status": "error", "message": "criteria must be a list of ACMG criterion codes."}), 400
        reviewer = str(data.get("reviewer") or "Clinical Geneticist").strip() or "Clinical Geneticist"
        rationale = str(data.get("rationale") or "").strip()

        from .clinical_analytics import calculate_acmg_bayesian_points
        points, new_class, valid_codes = calculate_acmg_bayesian_points(criteria)

        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT * FROM variants_snv WHERE id = ?", (snv_id,))
        row = cursor.fetchone()
        if not row:
            conn.close()
            return jsonify({"status": "error", "message": "Variant not found."}), 404

        prev_class = row["acmg_class"] or "VUS"
        new_criteria_str = ",".join(valid_codes)

        cursor.execute("""
            UPDATE variants_snv
            SET acmg_class = ?, acmg_criteria = ?, acmg_score = ?
            WHERE id = ?
        """, (new_class, new_criteria_str, points, snv_id))

        cursor.execute("""
            INSERT INTO snv_acmg_audit (
                snv_id, case_id, previous_class, new_class,
                criteria_json, bayesian_points,
                reviewer, rationale
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            snv_id, row["case_id"], prev_class, new_class,
            json.dumps(valid_codes), points,
            reviewer, rationale
        ))
        conn.commit()
        _snv_case_stats_cache.pop(row["case_id"], None)

        cursor.execute("SELECT * FROM snv_acmg_audit WHERE snv_id = ? ORDER BY id DESC", (snv_id,))
        audit_rows = []
        for r in cursor.fetchall():
            d = dict(r)
            try:
                d["new_criteria"] = ",".join(json.loads(d.get("criteria_json") or "[]"))
            except Exception:
                d["new_criteria"] = d.get("criteria_json") or ""
            audit_rows.append(d)
        conn.close()

        return jsonify({
            "status": "success",
            "snv_id": snv_id,
            "acmg_class": new_class,
            "acmg_criteria": new_criteria_str,
            "criteria_list": valid_codes,
            "bayesian_points": points,
            "audit_log": audit_rows,
        })

    @app.route("/api/variants/snv/<int:snv_id>/acmg_audit", methods=["GET"])
    def get_snv_acmg_audit(snv_id: int):
        from .clinical_analytics import ACMG_CRITERIA_POINTS
        conn = get_db_connection(app.config.get("DB_PATH"))
        cursor = conn.cursor()
        cursor.execute("SELECT id, acmg_class, acmg_criteria, acmg_score FROM variants_snv WHERE id = ?", (snv_id,))
        v_row = cursor.fetchone()
        if not v_row:
            conn.close()
            return jsonify({"status": "error", "message": "Variant not found."}), 404
        cursor.execute("SELECT * FROM snv_acmg_audit WHERE snv_id = ? ORDER BY id DESC", (snv_id,))
        audit_rows = []
        for r in cursor.fetchall():
            d = dict(r)
            try:
                d["new_criteria"] = ",".join(json.loads(d.get("criteria_json") or "[]"))
            except Exception:
                d["new_criteria"] = d.get("criteria_json") or ""
            audit_rows.append(d)
        conn.close()
        return jsonify({
            "status": "success",
            "snv_id": snv_id,
            "current": dict(v_row),
            "criteria_points": ACMG_CRITERIA_POINTS,
            "audit_log": audit_rows,
        })

    # -------------------------------------------------------------
    # Clinical Interpretation & Cohort QC Analytics APIs (v1.5.0)
    # -------------------------------------------------------------
    @app.route("/api/cases/<case_id_str>/qc_analytics", methods=["GET"])
    def get_case_qc_analytics(case_id_str: str):
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        from .clinical_analytics import (
            resolve_case_epi2me_dir,
            get_cohort_qc_distributions,
            parse_mosdepth_chrom_summary,
            parse_haploblocks_metrics,
            compute_multi_hit_genes,
            compute_cmrg_pgx_summary,
        )

        sample_dir = resolve_case_epi2me_dir(case_id, conn)
        cohort_qc = get_cohort_qc_distributions(case_id, conn)
        chrom_depth = parse_mosdepth_chrom_summary(sample_dir)
        phasing = parse_haploblocks_metrics(sample_dir, case_id, conn)
        multi_hit = compute_multi_hit_genes(case_id, conn)
        cmrg_pgx = compute_cmrg_pgx_summary(case_id, conn)
        conn.close()

        return jsonify({
            "status": "success",
            "case_id": case_id,
            "cohort_qc": cohort_qc,
            "chrom_depth": chrom_depth,
            "phasing": phasing,
            "multi_hit": multi_hit,
            "cmrg_pgx": cmrg_pgx,
        })

    @app.route("/api/cases/<case_id_str>/panel_coverage", methods=["GET"])
    def get_case_panel_coverage(case_id_str: str):
        panel_id = request.args.get("panel_id", "").strip()
        if not panel_id:
            return jsonify({"status": "error", "message": "panel_id query parameter is required."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        cursor = conn.cursor()
        cursor.execute("""
            SELECT gp.name, gpv.version_str, gpv.gene_list_json
            FROM gene_panels gp
            JOIN gene_panel_versions gpv ON gpv.panel_id = gp.id AND gpv.is_active = 1
            WHERE gp.id = ?
        """, (panel_id,))
        p_row = cursor.fetchone()
        if not p_row:
            conn.close()
            return jsonify({"status": "error", "message": f"Gene panel '{panel_id}' not found."}), 404

        panel_genes = json.loads(p_row["gene_list_json"] or "[]")
        from .clinical_analytics import compute_panel_coverage_audit
        audit = compute_panel_coverage_audit(case_id, panel_genes, conn)
        conn.close()

        return jsonify({
            "status": "success",
            "case_id": case_id,
            "panel_name": p_row["name"],
            "panel_version": p_row["version_str"],
            **audit,
        })

    @app.route("/api/cases/<case_id_str>/panel_coverage_limitations", methods=["GET"])
    def get_case_panel_coverage_limitations(case_id_str: str):
        panel_id = request.args.get("panel_id", "").strip()
        if not panel_id:
            return jsonify({"status": "error", "message": "panel_id query parameter is required."}), 400

        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404

        cursor = conn.cursor()
        cursor.execute("""
            SELECT gp.name, gpv.version_str, gpv.gene_list_json
            FROM gene_panels gp
            JOIN gene_panel_versions gpv ON gpv.panel_id = gp.id AND gpv.is_active = 1
            WHERE gp.id = ?
        """, (panel_id,))
        p_row = cursor.fetchone()
        if not p_row:
            conn.close()
            return jsonify({"status": "error", "message": f"Gene panel '{panel_id}' not found."}), 404

        panel_genes = json.loads(p_row["gene_list_json"] or "[]")
        from .clinical_analytics import compute_panel_exon_limitations
        res = compute_panel_exon_limitations(case_id, panel_genes, p_row["name"], p_row["version_str"], conn)
        conn.close()
        return jsonify({"status": "success", "case_id": case_id, **res})

    @app.route("/api/cases/<case_id_str>/gene_exon_coverage", methods=["GET"])
    def get_case_gene_exon_coverage(case_id_str: str):
        gene = request.args.get("gene", "").strip()
        if not gene:
            return jsonify({"status": "error", "message": "gene query parameter is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        from .clinical_analytics import compute_gene_exon_coverage
        res = compute_gene_exon_coverage(case_id, gene, conn)
        conn.close()
        return jsonify({"status": "success", "case_id": case_id, **res})

    # -------------------------------------------------------------
    # Human Phenotype Ontology (HPO) Clinical Dictionary APIs
    # -------------------------------------------------------------
    @app.route("/api/hpo/stats", methods=["GET"])
    def api_hpo_stats():
        from .hpo_engine import get_hpo_stats
        return jsonify({"status": "success", **get_hpo_stats()})

    @app.route("/api/hpo/search", methods=["GET"])
    def api_hpo_search():
        from .hpo_engine import search_hpo_terms
        q = request.args.get("q", "").strip()
        try:
            limit = max(1, min(100, int(request.args.get("limit", 25))))
            offset = max(0, int(request.args.get("offset", 0)))
        except ValueError:
            limit, offset = 25, 0
        res = search_hpo_terms(q, limit=limit, offset=offset)
        return jsonify({"status": "success", **res})

    @app.route("/api/hpo/terms/<hpo_id>", methods=["GET"])
    def api_hpo_term_detail(hpo_id: str):
        from .hpo_engine import get_hpo_term
        term = get_hpo_term(hpo_id)
        if not term:
            return jsonify({"status": "error", "message": f"HPO term '{hpo_id}' not found."}), 404
        return jsonify({"status": "success", "term": term})

    @app.route("/api/hpo/resolve_genes", methods=["GET"])
    def api_hpo_resolve_genes():
        from .hpo_engine import resolve_genes_for_hpo_ids
        raw = request.args.get("hpo_ids", "").strip()
        ids = [x.strip() for x in raw.split(",") if x.strip()]
        res = resolve_genes_for_hpo_ids(ids)
        return jsonify({"status": "success", **res})

    # -------------------------------------------------------------
    # Long-Read Phasing & Compound Heterozygosity API
    # -------------------------------------------------------------
    @app.route("/api/phasing/compound_het", methods=["GET"])
    def get_compound_het():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        cursor = conn.cursor()
        cursor.execute("SELECT * FROM variants_snv WHERE case_id = ?", (case_id,))
        variants = [dict(r) for r in cursor.fetchall()]
        conn.close()
        from .phasing_engine import PhasingEngine
        results = PhasingEngine.evaluate_compound_heterozygosity(variants)
        return jsonify({"status": "success", "case_id": case_id, "count": len(results), "compound_heterozygous_pairs": results})

    # -------------------------------------------------------------
    # Tandem Repeat Expansion API (TRGT / Straglr) - Strictly Read-Only
    # -------------------------------------------------------------
    @app.route("/api/repeats", methods=["GET"])
    def get_tandem_repeats():
        case_id_str = request.args.get("case_id")
        if not case_id_str:
            return jsonify({"status": "error", "message": "case_id is required."}), 400
        conn = get_db_connection(app.config.get("DB_PATH"))
        case_id = resolve_case_id(conn, case_id_str)
        if not case_id:
            conn.close()
            return jsonify({"status": "error", "message": f"Case '{case_id_str}' not found."}), 404
        
        from .tandem_repeats import TandemRepeatEngine
        catalog = TandemRepeatEngine.get_catalog()
        sorted_catalog_items = sorted(catalog.values(), key=lambda x: x.get("display_order", 999))

        cursor = conn.cursor()
        cursor.execute("SELECT case_id, sample_name, patient_name FROM cases WHERE id = ?", (case_id,))
        case_row = cursor.fetchone()
        case_info = dict(case_row) if case_row else {}
        sample_name = case_info.get("sample_name") or case_info.get("case_id") or str(case_id)
        patient_name = case_info.get("patient_name") or ""
        case_code = case_info.get("case_id") or str(case_id)

        cursor.execute("SELECT * FROM tandem_repeats WHERE case_id = ? ORDER BY id ASC", (case_id,))
        rows = [dict(r) for r in cursor.fetchall()]
        conn.close()

        # If no repeats recorded for this case, return panel loci as unevaluated (strictly read-only)
        catalog = TandemRepeatEngine.get_catalog()
        ref_dist = TandemRepeatEngine.get_reference_distribution()

        if not rows:
            all_non_eval = [
                TandemRepeatEngine.create_uncalled_locus_record(gene_key, locus_def)
                for gene_key, locus_def in catalog.items()
            ]
            all_non_eval.sort(key=lambda r: (r.get("gene_symbol") or r.get("gene") or "").upper())
            return jsonify({
                "status": "success",
                "case_id": case_id,
                "case_code": case_code,
                "sample_name": sample_name,
                "patient_name": patient_name,
                "evaluated": False,
                "count": 0,
                "evaluated_count": 0,
                "non_evaluated_count": len(all_non_eval),
                "total_panel_count": len(all_non_eval),
                "repeats": [],
                "repeat_expansions": [],
                "non_evaluated": all_non_eval,
                "reference_distribution": ref_dist,
                "clinical_loci_definitions": catalog,
                "catalog_path": TandemRepeatEngine.get_catalog_path(),
                "message": "Tandem repeat expansions not evaluated for this case."
            })

        repeats = []
        evaluated_genes = set()
        for r in rows:
            gene = (r.get("gene_symbol") or "").strip()
            if gene:
                evaluated_genes.add(gene.upper())
            eval_res = TandemRepeatEngine.evaluate_repeat_allele(
                r["gene_symbol"], r["allele_1_count"], r["allele_2_count"], r["motif"]
            )
            eval_res["id"] = r["id"]
            eval_res["chrom"] = r.get("chrom")
            eval_res["start"] = r.get("start")
            eval_res["end"] = r.get("end")
            eval_res["is_evaluated"] = True
            repeats.append(eval_res)

        # Sort evaluated loci alphabetically by gene symbol
        repeats.sort(key=lambda r: (r.get("gene_symbol") or r.get("gene") or "").upper())

        # Collect non-evaluated panel loci
        non_evaluated = []
        for gene_key, locus_def in catalog.items():
            if gene_key.upper() not in evaluated_genes:
                non_evaluated.append(TandemRepeatEngine.create_uncalled_locus_record(gene_key, locus_def))
        non_evaluated.sort(key=lambda r: (r.get("gene_symbol") or r.get("gene") or "").upper())

        return jsonify({
            "status": "success",
            "case_id": case_id,
            "case_code": case_code,
            "sample_name": sample_name,
            "patient_name": patient_name,
            "evaluated": True,
            "count": len(repeats),
            "evaluated_count": len(repeats),
            "non_evaluated_count": len(non_evaluated),
            "total_panel_count": len(repeats) + len(non_evaluated),
            "repeats": repeats,
            "repeat_expansions": repeats,
            "non_evaluated": non_evaluated,
            "reference_distribution": ref_dist,
            "clinical_loci_definitions": catalog,
            "catalog_path": TandemRepeatEngine.get_catalog_path()
        })

    @app.route("/api/repeats/catalog", methods=["GET", "POST"])
    def manage_repeats_catalog():
        """
        External Tandem Repeat Catalog API:
        GET: retrieve all loci definitions
        POST: dynamically create or update a repeat locus in the external file
        """
        from .tandem_repeats import TandemRepeatEngine
        if request.method == "POST":
            payload = request.get_json() or {}
            if not payload.get("gene_symbol") and not payload.get("id"):
                return jsonify({"status": "error", "message": "gene_symbol or id is required"}), 400
            locus = TandemRepeatEngine.add_or_update_locus(payload, persist=True)
            return jsonify({
                "status": "success",
                "message": f"Locus {locus.get('gene_symbol')} updated in external catalog",
                "locus": locus,
                "catalog_path": TandemRepeatEngine.get_catalog_path()
            })
        
        catalog = TandemRepeatEngine.get_catalog()
        return jsonify({
            "status": "success",
            "catalog_path": TandemRepeatEngine.get_catalog_path(),
            "count": len(catalog),
            "loci": list(catalog.values())
        })

    # -------------------------------------------------------------
    # Clinical Diagnostic Report HTML/JSON Download API
    # -------------------------------------------------------------
    @app.route("/api/reports/<int:case_id>/download", methods=["GET"])
    def download_report(case_id: int):
        fmt = request.args.get("format", "html").lower()
        conn = get_db_connection(app.config.get("DB_PATH"))
        summary = get_case_summary(case_id, db_conn=conn)
        if not summary:
            conn.close()
            return jsonify({"status": "error", "message": "Case not found."}), 404

        cursor = conn.cursor()
        cursor.execute("SELECT * FROM variants_snv WHERE case_id = ?", (case_id,))
        snvs = [dict(r) for r in cursor.fetchall()]
        cursor.execute("SELECT * FROM variants_sv WHERE case_id = ?", (case_id,))
        svs = [dict(r) for r in cursor.fetchall()]
        cursor.execute("SELECT * FROM methylation_regions WHERE case_id = ?", (case_id,))
        meth = [dict(r) for r in cursor.fetchall()]
        cursor.execute("SELECT * FROM tandem_repeats WHERE case_id = ?", (case_id,))
        repeats = [dict(r) for r in cursor.fetchall()]
        from .models import get_case_report_findings
        curated_findings = get_case_report_findings(conn, case_id)

        # Compute authentic LongPhase Haplotype Block N50 for Assay Metrics
        from .clinical_analytics import resolve_case_epi2me_dir, parse_haploblocks_metrics
        sample_dir = resolve_case_epi2me_dir(case_id, conn)
        phasing_metrics = parse_haploblocks_metrics(sample_dir, case_id, conn)
        conn.close()

        case_meta = dict(summary["case"])
        if phasing_metrics.get("phase_block_n50_bp"):
            case_meta["phase_block_n50"] = phasing_metrics["phase_block_n50_bp"]

        from .phasing_engine import PhasingEngine
        from .report_generator import ClinicalReportGenerator

        # Strict Curated-Only Policy: only evaluate compound-het phasing on SNVs explicitly added to the report
        curated_snvs = [
            f for f in curated_findings
            if (f.get("finding_type") or "").upper() == "SNV"
            and "coverage limitation" not in str(f.get("acmg_class") or "").lower()
            and (f.get("type") or "").upper() != "COVERAGE_LIMITATION"
        ]
        phased_pairs = PhasingEngine.evaluate_compound_heterozygosity(curated_snvs) if len(curated_snvs) >= 2 else []

        report_data = ClinicalReportGenerator.compile_report_data(
            case=case_meta,
            snvs=snvs,
            svs=svs,
            meth=meth,
            phased_pairs=phased_pairs,
            repeats=[],  # Strict Curated-Only: only STRs explicitly added to the report appear
            curated_findings=curated_findings
        )

        if fmt == "json":
            return jsonify(report_data)
        else:
            html = ClinicalReportGenerator.render_html_report(report_data)
            return Response(html, mimetype="text/html")

    return app


def main():
    """CLI launcher for local development."""
    port = int(os.environ.get("PORT", 5050))
    host = os.environ.get("HOST", "0.0.0.0")
    app = create_app()
    print("=" * 68)
    print("  🧬 coreBM VARIANT EXPLORER: Long-Read (ONT) Clinical Platform")
    print("=" * 68)
    print(f"\n🚀 Server starting at: http://localhost:{port}")
    print("   Press CTRL+C to stop.\n")
    app.run(host=host, port=port, debug=False)


if __name__ == "__main__":
    main()
