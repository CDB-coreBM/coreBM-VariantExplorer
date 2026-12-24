# Changelog

All notable changes to the **coreBM Variant Explorer** platform will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [Unreleased] - 2026-12-24

### Changed
- **External Data Directory Resolution (`variant_explorer/models.py`):** Added `get_data_dir()`, `get_data_store_dir()` (`VARIANT_EXPLORER_DATA_DIR`), and `get_default_db_path()` (`VARIANT_EXPLORER_DB`), defaulting to `/data/palantir_apps/variant_explorer` when present.
- **External `data_store/` Path Support (`variant_explorer/app.py`, `igv_manager.py`, `sample_manager.py`, `tandem_repeats.py`, `gene_catalog.py`, `tests/test_hg002_and_visualizers.py`):** Resolved `data_store/` assets, `/api/stream/files/`, `/api/variants/wgs/query`, and IGV coverage tracks from `get_data_store_dir()`.
- **Git Hygiene (`.gitignore`):** Untracked runtime `variant_explorer.db` and `data_store/` binaries from Git and added `*.db`, `*.db-wal`, `*.db-shm`, and `data_store/` to `.gitignore`.

---

## [1.6.5] - 2026-12-15

### Fixed
- **Virtual Gene Panel Symbol Validation (`validateGenesApi`)**: Fixed response unwrapping bug (`json.data || json`) in `panel_manager.js` that caused **Validate Symbols** to silently return `null` on invalid symbols (e.g. `BRACA5`). Augmented `gene_catalog.validate_genes()` with the bundled 19,229 NCBI MANE v1.5 human gene catalog so all official HGNC/MANE symbols validate accurately while typos display one-click fuzzy suggestions (`Use BRCA2`, `Use BRCA1`).

### Changed
- **Full-Page Light Clinical Theme for Virtual Gene Panels (`panels-view`)**: Converted the **Virtual Gene Panels** workspace (`panels_manager.html` and `panel_manager.js`) from the legacy dark modal theme to the crisp light clinical theme matching all other central views, and removed cramped inner scroll containers so the page expands naturally across the full viewport.

---

## [1.6.4] - 2026-12-15

### Performance
- **Bundled Official NCBI MANE GRCh38 v1.5 Exon Catalog (`mane_grch38_exons.json.gz`, 19,229 genes / 203,838 exons)**: Eliminated slow sequential Ensembl REST API calls (`1–15s`/gene) in favor of instant local offline lookup (`<0.01 ms`/gene) for all MANE Select & MANE Plus Clinical transcripts.
- **Fast Difference-Array `get_blocks()` CRAM Depth + 8-Thread Parallel Execution**: Replaced `count_coverage()` with single-seek read-block difference arrays (~4–5× faster on CRAM with identical exact 1-bp depth) and parallelized `compute_panel_exon_limitations()` across 8 worker threads reusing one CRAM handle per thread.

---

## [1.6.3] - 2026-12-15

### Added
- **Dedicated Clinical Report Coverage Limitations Section (ISO 15189)**: Both the in-app Clinical Report (Section 5) and exported HTML/PDF report (Section 6) now render `COVERAGE_LIMITATION` entries in a dedicated formatted section displaying all Low/Borderline genes and exact Low-coverage MANE Select exons (no longer grouped under SNVs).
- **Dedicated Full-Page Virtual Gene Panels Tab under `REFERENCE` (`panels-view`)**: Moved Virtual Gene Panel creation, editing, versioning, and deletion out of the popup modal into its own full-page workspace under **Reference** in the left sidebar.

### Changed
- **Read-Only Panel Selection in Analysis Views**: Removed panel edit/modify buttons from **SNVs & Indels**, **Structural Variants**, and **DNA Methylation** so Virtual Gene Panels can only be selected there.
- **Strict Curated-Only Policy for Clinical Report Phasing & STRs**: Section 3 (*Physical Haplotype Phasing & Compound Heterozygosity*) now evaluates compound heterozygosity **only** on SNVs explicitly added to the Clinical Report, and Section 5 (*Short Tandem Repeats*) includes **only** STRs explicitly added to the report.

### Fixed
- **Authentic Assay Metrics in Clinical Reports**: Populated **Mean Target Depth** (`mean_depth`), **Read N50** (`n50`), and **Haplotype Block N50** (`parse_haploblocks_metrics()`) in both the in-app and exported HTML/PDF reports, replacing `"Not Measured"` placeholders.

---

## [1.6.2] - 2026-12-15

### Added
- **Exon-Level ISO 15189 Panel Limitation Export (`GET /api/cases/<id>/panel_coverage_limitations`)**: Clicking **Export Panel Limitations to Report** now computes exact 1-bp MANE Select exon coverage for all suboptimal genes in the panel and exports a structured clinical limitation statement listing both affected genes (`Low <15x` and `Borderline 15–20x`) and the specific exons marked as **Low (`<15x`)** (with transcript ID, exon number, mean depth, min depth, and `% ≥20x`).

### Changed
- **Distinct Icon & Physical Separation for Clinical Dictionaries**: Updated the **Clinical Dictionaries** sidebar icon from `fa-book-medical` to `fa-book-open` (clearly distinct from `Clinical Report`'s `fa-file-medical`) and added a physical **Reference** divider separating case-specific analysis tabs from global reference consultation tools.

---

## [1.6.1] - 2026-12-11

### Fixed
- **Exact 1-bp Exon-Level Coverage from Indexed CRAM/BAM (`pysam`)**: Replaced coarse `mosdepth` 25 kb window estimation with direct on-demand 1-bp alignment depth (`pysam.AlignmentFile.count_coverage`) on the case's indexed CRAM/BAM, eliminating identical per-exon depth artifacts with zero extra ingestion time or disk overhead. Increased Ensembl REST timeout (`15s`) with canonical/longest-transcript fallback so genes such as `NUDT15` resolve reliably.
- **Duplicate IGV Instance Bug on Exon Click**: Routed `jumpToIgvLocus()` directly through `window.jumpToLocusRange()`, preventing concurrent `igv.createBrowser()` calls that stacked two IGV browsers on the same page.
- **ONT Depth Coverage Track Registration in IGV**: Fixed malformed `coverage_bedgraph` backfill entries in `sample_files` for all 8 EPI2ME cases so `*.regions.bed.gz` streams cleanly into IGV.js.

### Changed
- **Upgraded Clinical Dictionaries & Virtual Gene Panels Hub (`hpo-view`)**:
  - Added a **Virtual Gene Panels** consultation & management sub-tab directly inside **Clinical Dictionaries**.
  - Added an **Additive Phenotype & Gene Builder** supporting multiple HPO terms and/or individual gene symbols with a **Sum / Union (`OR`, default)** vs **Overlap / Intersection (`AND`)** toggle.
  - Added live **gene substring filtering** and **sorting** (`A → Z`, `Z → A`, or `Overlap Count`) on the resulting gene set, and removed the unused `Filter SNVs / SVs / 5mC` buttons from the dictionary detail panel.

---

## [1.6.0] - 2026-12-11

### Added
- **Human Phenotype Ontology (HPO) Multi-Select Filter & Clinical Dictionaries Tab**:
  - Bundled the complete official JAX HPO phenotype-to-gene catalog (`12,013` HPO terms, `variant_explorer/data/hpo_dictionary.json.gz`) and built `variant_explorer/hpo_engine.py` with REST endpoints (`GET /api/hpo/stats`, `GET /api/hpo/search`, `GET /api/hpo/terms/<id>`, `GET /api/hpo/resolve_genes`).
  - Added multi-select HPO autocomplete filter fields (with removable HPO chips) to **SNVs & Indels**, **Structural Variants**, and **DNA Methylation**, supporting union gene filtering across one or more selected HPO terms (including zero-truncation matching on broad HPO terms).
  - Added a dedicated **Clinical Dictionaries** tab (`hpo-view`, `fa-book-medical`) in the left sidebar to search the entire HPO catalog by HPO ID, phenotype name, or gene symbol, inspect all associated genes, and jump straight to filtering SNVs, SVs, or 5mC.
- **MANE Select / MANE Plus Clinical Exon-Level Coverage & Report Limitation Export**:
  - Added `GET /api/cases/<id>/gene_exon_coverage?gene=<SYMBOL>` resolving MANE Select and MANE Plus Clinical transcript exon structures (cached locally from Ensembl GRCh38) and computing per-exon Mean Depth, Min Depth, `% >=15x / >=20x / >=30x`, and ISO 15189 status from `mosdepth` BED tracks.
  - Added expandable gene rows in **Virtual Gene Panel Coverage & ISO 15189 Sensitivity Audit** showing an interactive exon structure SVG diagram (click any exon to jump to IGV), exon-by-exon coverage table, and **Add Limitation to Report** / **Export Panel Limitations to Report** buttons.

### Fixed
- **ONT Depth Coverage Track in Multi-Track Locus (IGV)**: Registered `mosdepth` `*.regions.bed.gz` as `coverage_bedgraph` in `epi2me_importer.py`, backfilled all existing EPI2ME cases, and added automatic fallback discovery in `GET /api/igv/config` (with `indexed: false` when unindexed so IGV.js streams the gzipped bedGraph cleanly).
- **High-Resolution Clínic Barcelona / CDB Logo**: Re-rendered `clinic_cdb_logo.png` at crisp supersampled `1720×308` resolution (4× Retina DPI) for the header and clinical reports.

---

## [1.5.1] - 2026-12-11

### Added
- **Case Elimination (`DELETE /api/cases/<id>`)**: Added a header **Delete Case** button with confirmation dialog and cascading database deletion across all variant, methylation, repeat, file registry, report, and ACMG audit tables (source EPI2ME files on disk remain untouched).
- **Live EPI2ME Ingestion Progress Bar**: Added `POST /api/cases/import_epi2me_async` and `GET /api/cases/import_jobs/<job_id>` with stage-by-stage progress callbacks (`import_epi2me_directory`) and a live percentage/stage/elapsed-time progress bar inside the **New Case / Ingest** modal.
- **Interactive Cohort KDE Density Plot inside Yield & Depth**: Replaced the redundant 2×2 Cohort QC Benchmarking block with a single smooth **Gaussian KDE density plot** embedded in the right half of the **Yield & Depth** card (defaulting to **Mean Coverage** with the active sample's vertical red dashed line); clicking **Total Yield**, **Mean Coverage**, **Read Length N50**, or **Mean Q-Score** switches the density plot dynamically.

### Changed
- **Header Branding Layout**: Placed the CoreBM Variant Explorer hexagonal logo (Proposal 2A) cleanly on the left and moved the paired **Clínic Barcelona | CDB** logo pill to the far right of the header.

---

## [1.5.0] - 2026-12-11

### Added
- **Cohort QC Benchmarking with Active Sample Marker**: Added 2x2 SVG cohort distribution plots (`Mean Coverage`, `Total Yield`, `Read Length N50`, `Mean Q-Score`) in **Case QC & Phasing** showing all analyzed cases in the database, clinical threshold floors, rank/percentile badges, and a prominent **vertical red dashed line** marking the active case.
- **Per-Chromosome Coverage & Sex-Karyotype Profile**: Parses `*.mosdepth.summary.txt` to render an interactive per-chromosome mean depth bar chart (`chr1–chr22`, `chrX`, `chrY`, `chrM`) with an autosomal diploid median line and anomaly highlighting (`<0.75x` or `>1.25x`).
- **Authentic LongPhase Haplotype Phasing Continuity Metrics**: Parses `*.wf_snp.haploblocks.gtf` and `variants_snv` to display authentic Phase Block N50, Largest Phase Block (Mb), Total Blocks / Phased Span (Gb), and % Phased Heterozygous SNVs in Card 4 of **Case QC & Phasing**.
- **Integrated Multi-Hit & Compound Heterozygosity Candidate Detector**: Cross-modal engine (`compute_multi_hit_genes`) flagging genes with ≥2 hits across SNVs (including phased *in trans* compound-het pairs via `PhasingEngine`), Structural Variants, 5mC Hypermethylation, and Tandem Repeats with one-click IGV inspection.
- **Interactive ACMG/AMP Criteria Override & Clinician Audit Log**: Added `snv_acmg_audit` table, `POST /api/variants/snv/<id>/acmg_override`, `GET /api/variants/snv/<id>/acmg_audit`, and interactive Tavtigian Bayesian criteria chips in the SNV Variant Detail Drawer with live point calculation, reviewer/rationale capture, and persistent audit history.
- **Virtual Gene Panel Coverage & ISO 15189 Sensitivity Audit**: Added `GET /api/cases/<id>/panel_coverage?panel_id=<id>` streaming `mosdepth` `*.regions.bed.gz` and `*.thresholds.bed.gz` to report per-gene Mean Depth, Min Depth, `% >=15x`, `% >=20x`, `% >=30x`, and ISO 15189 status (`Pass >=20x`, `Borderline 15-20x`, `Low <15x`) sorted with lowest coverage first.
- **Challenging Medical Genes (CMRG) & Pharmacogenomics Quick-Review**: Added dedicated flagship long-read locus cards (`CYP2D6`, `SMN1`, `GBA1`, `PKD1`, `HBA1`, `HBA2`, `FMR1`) summarizing SNV, SV/CNV, phasing, 5mC, and STR status with one-click IGV navigation.
- **CoreBM Variant Explorer Tool Logo (Proposal 2A)**: Integrated the Clínic-colored hexagonal phased-helix emblem (`corebm_variant_explorer_logo.png`) with transparent exterior and crisp ice-white outer rim into the dark navy header and browser favicon.

---

## [1.4.1] - 2026-12-09

### Added
- **Two-Tone Filtered/Total Sidebar Badges**: Whenever a filter is active in SNVs, Structural Variants, DNA Methylation, or Tandem Repeats, the left sidebar badge displays a clearly styled `filtered/total` fraction with distinct colors for numerator and denominator.
- **Multi-Gene & Multi-Region Live Methylation Queries**: Extended `GET /api/methylation` to evaluate comma/space-separated gene lists and genomic intervals (`chr:start-end`) live via Tabix.
- **Clinical Report Official Branding**: Added the paired **Clínic Barcelona | Centre de Diagnòstic Biomèdic** logo to both the in-app Clinical Report view and standalone downloadable HTML/PDF reports (inline base64 PNG).

### Changed
- **Prompt-First DNA Methylation View**: Opening DNA Methylation now displays the genome-wide 5mC classification summary in the header and prompts the user to select a Virtual Gene Panel, gene list, or genomic region before rendering table rows (with an optional button to load the 16 pre-screened sentinel loci).
- **Color-Coded Dynamic IGV Track Summary**: Replaced static text in **Active Streaming Tracks** with color-coded pills matching each track checkbox below, updating immediately when tracks are toggled.

### Fixed
- **Pinned Non-Scrolling Left Sidebar**: Locked viewport layout (`height: 100vh`) with independent scrolling on central content so the left navigation menu and its **Collapse / Expand** button remain permanently visible.

---

## [1.4.0] - 2026-12-09

### Added
- **Native EPI2ME `wf-human-variation` Web UI & Dynamic Discovery**:
  - Added `discover_epi2me_files()` supporting any `--sample_name` prefix (no longer hardcoded to `bam_pass.*`), automatically detecting SNV, SV, CNV, STR, phased `bedMethyl` (aggregate, H1, H2), BigWigs (5mC, H1, H2), CRAM/BAM alignments, `stats.json`, and local GRCh38 reference FASTA from `params.json`.
  - Added `POST /api/cases/scan_epi2me` and `POST /api/cases/import_epi2me` REST endpoints and wired the Web UI **New Case / Ingest** modal with both **EPI2ME Directory (with Scan preview)** and **Manual File Upload** workflows.
- **Genome-Wide DNA Methylation & Virtual Gene Panel Filtering**:
  - Added **Virtual Gene Panel** selector (`#methPanelFilter`) and arbitrary gene / `chr:start-end` live Tabix evaluation on `GET /api/methylation`, enabling on-the-fly 5mC and HP1/HP2 ASM quantification across any gene or panel in the genome.
  - Added a top-level **Mean 5mC % Classification Summary** banner reporting Evaluated Regions, Global Mean 5mC %, Hypermethylated (≥60%), Intermediate (20–59%), Unmethylated/Low (<20%), and ASM Imprinting counts.
  - Enhanced `/api/methylation/methylartist` and `methylartist_visualizer.py` to plot real per-CpG 5mC dots, phased HP1/HP2 curves from Tabix-indexed `bedMethyl` files, and canonical RefSeq exons.
- **Hospital Clínic Barcelona · CDB Brand Architecture & Resizable Sidebar**:
  - Integrated the official paired **Clínic Barcelona | Centre de Diagnòstic Biomèdic** logo in the upper-left header.
  - Added a draggable, collapsible left sidebar (ported from `coreBM-panel_explorer`) that snaps to large centered icons (`72px`) with tooltips when dragged narrow or toggled via `Ctrl+B`.
- **Detail Drawer Close Action & Compact SV Table Rows**:
  - Added an explicit **Close** button to the right-side variant detail drawer footer and capped drawer title wrapping.
  - Truncated Structural Variant `Overlap Gene(s)` cells beyond 5 genes with a `... (+N)` hover tooltip and click-to-expand inline gene list, plus direct **IGV** inspection buttons on every SV row.

### Changed
- **Upgraded IGV.js to v3.1.4 & Light Clinical Theme**:
  - Upgraded vendored `igv.min.js` from v2.15 to **v3.1.4**, fixing `RangeError: Offset is outside the bounds of the DataView` when streaming ONT `modkit` / Rust `bigtools` BigWig files (`chromTreeOffset` at end of file).
  - Switched IGV Multi-Track Locus, Methylartist Studio, and Circos Fusion Viewer to a high-contrast light clinical theme while preserving the dark header, left sidebar, and Virtual Panel Manager.
  - Added horizontal 50% / 60% guide lines (`autoscale: false, min: 0, max: 100`) to IGV 5mC Aggregate, HP1, and HP2 BigWig tracks.
- **Prioritized Circos SV Rendering**:
  - Updated `/api/variants/sv/circos` to prioritize up to 300 clinically relevant / large / inter-chromosomal SVs (with `sv_type` filtering and `total_sv_count`), preventing browser freezes on 38k+ WGS SV callsets and skipping unplaced contigs.

### Fixed
- **5mC vs 5hmC Dilution Bug**: Filtered `modkit bedMethyl` rows strictly to 5mC (`col[3] == 'm'`) so 5hmC (`h`) rows no longer halve reported 5mC percentages.
- **Authentic EPI2ME `stats.json` & Sniffles2/Spectre Parsing**: Parsed official capitalized `wf-human-variation` `stats.json` keys with Zero Simulation defaults; parsed real Sniffles2 `DR+DV` depth, `VAF`, `STRAND`, normalized `chr2`, filtered `intergenic_region` pseudo-genes, and extracted Spectre `FORMAT/CN`.
- **IGV Track Classification & Cross-Case Isolation**: Tagged tracks with explicit `category` fields so EPI2ME SNV, SV, CNV, STR, and phased 5mC BigWig tracks are never dropped or misclassified; reset IGV, Circos, and Methylation caches on case switch; added CRAM + local reference FASTA support in `igv_manager.py`.
- **Tandem Repeats Tooltip Viewport Clamping**: Switched `#repeatsPlotTooltip` to `position: fixed` with automatic viewport edge flipping so hover cards always stay inside visible space.
- **Security & Endpoint Fixes**: Replaced `LIKE '%basename'` in `/api/stream/files` with exact normalized path matching; fixed `get_case_report_findings` import/argument order in `/api/reports/<case_id>/download`; fixed `addSvToReportFromCircos` (`renderComplexVariantInspector`) and `inspectMethInLocusTrack` (`jumpToLocusRange`).
- **Testing**: Added `tests/test_v14_epi2me_sv_meth_igv.py` bringing the suite to 80 passing tests.

---

## [1.3.0] - 2026-10-20

### Added
- **Astra Clinical Compliance & Action Plan Implementation (H01–H39)**:
  - **Zero Simulation Policy & De-Fabrication**: Eradicated all synthetic sine-wave coverage, fabricated metrics, and benchmark mock annotations across the platform (H01, H08, H19, H29). Missing metrics strictly display as `"-"` or `"Not Evaluated"`.
  - **Sample Isolation & File Registry**: Added `sample_files` registry in SQLite ensuring patient cases never inherit or fall back to HG002 benchmark files (H05).
  - **Curated Report & Notes Persistence**: Synchronized DB schemas with JSON finding payloads; report generation prioritizes curated findings and preserves all user clinical notes (H06, H07, H27). Added Section 5 for Short Tandem Repeats (STRs) in HTML diagnostic reports.
  - **Genomic Rigor & Physical Phasing**: Physical phasing strictly requires `|` (e.g. `1|0` -> hap 1, `0|1` -> hap 2); unphased `/` sets `haplotype = None` per VCF 4.3 specification (H04, H11). Phasing engine checks chromosome matching and phase set IDs; two VUS in trans are strictly classified as non-diagnostic ("VUS Pair in Trans (Non-Diagnostic)") (H04).
  - **Methylation Parser Contig Checking**: Required chromosome matching before mapping promoter methylation to genes, and removed modkit columns 14 & 15 (`N_delete`, `N_fail`) mis-parsing (H17).
  - **Transparent Gzip Decompression**: Automated detection and decompression of `.gz` files and gzip magic bytes (`\x1f\x8b`) upon upload (H32).
  - **Strict HTTP Input Validation & Non-Fallback**: Validated `page`, `limit`, `max_gnomad_af`, `min_vaf`, `min_len`, `max_len`, and `min_support` returning HTTP 400 on malformed inputs (H36). Eliminated silent fallback to Case 1 across IGV, phasing, and repeat endpoints; missing or non-existent cases return 400/404 (H36).
  - **Cache Invalidation & Performance**: Invalidate SNV stats cache upon sample ingestion (H35). Added single-pass BAM depth calculation in `igv_manager.py` reducing query times from ~40s to <50ms (H35).
  - **Frontend Race Condition Guards & On-Demand Fetching**: Added requested case ID checks across `app.js`, `snv_table.js`, `sv_viewer.js`, `methylation_view.js`, and `repeats_view.js` (H26). Circos plot data is now fetched on-demand and cached per case, eliminating repetitive full downloads during SV table pagination (H35).
  - **Packaging & Dependency Harmonization**: Synchronized `setup.py` dependencies (`pysam`, `numpy`, `requests`) with `requirements.txt` (H37).
  - **Comprehensive Remediation Test Suite**: Added `tests/test_v13_astra_remediations.py` covering all Astra findings, expanding unit test coverage to 66 passing tests (H38).
- **Interactive Tandem Repeat Expansion Sizing Distribution Plot**:
  - Implemented single-molecule sizing distribution plot modeled after ExpansionHunter and TRGT clinical reports.
  - Horizontal multi-gene tracks displaying *ATXN3*, *FXN*, *ATN1*, *AR*, *DMPK*, *HTT*, *FMR1*, *ATXN1*, *ATXN2*, *CACNA1A*, *ATXN7*, *C9orf72*, *RFC1*, and *NOTCH2NLC*.
  - Three distinct background shaded clinical range zones per gene track: Normal Range (Sky Blue), Risk / Premutation Range (Light Amber), and Disease / Full Expansion Range (Soft Peach / Coral).
  - Calibrated reference population cohort swarm distribution and glowing diamond marker for the active patient sample.
  - Sizing unit toggle: Switch dynamically between **Base Pairs (bp)** and **Repeat Copies**.
  - Interactive SVG tooltips with allele sizing, disease association, and quick action shortcuts ("Inspect in IGV" and "Add to Report").
  - View switcher toolbar to toggle between the **Expansion Sizing Distribution Plot** and the **Repeat Callset Table**.
- **External Standard JSON Catalog for Tandem Repeat Loci (Zero Hard-Coding)**:
  - Replaced all hardcoded loci definitions in Python with a standard external JSON catalog (`variant_explorer/data/tandem_repeat_catalog.json`).
  - Supported multi-tier resolution: `REPEAT_CATALOG_PATH` env var, `data_store/tandem_repeat_catalog.json` user workspace override, or bundled catalog.
  - Hot-reloading on catalog file modification via `mtime` checking without server restarts.
  - REST API endpoint `/api/repeats/catalog` (`GET` to fetch definitions, `POST` to programmatically add or update repeat loci).
  - Recessive inheritance support (e.g. *FXN*, *RFC1*) properly differentiating heterozygous carriers from biallelic expansions.

---

## [1.2.0] - 2026-10-16

### Added
- **Persistent Clinical Report Findings in SQLite**:
  - Implemented `case_report_findings` SQLite table with comprehensive metadata tracking: `finding_type`, `variant_id`, `gene_symbol`, coordinates, ACMG classification, somatic tier, and custom clinical curation notes.
  - Findings added by clinical geneticists now reliably persist across browser reloads, page navigation, and server restarts.
  - RESTful API endpoints for findings: `GET`, `POST`, `PUT`, and `DELETE` under `/api/cases/<case_id>/report_findings`.
  - Added real-time inline note editing (`editFindingNotes`) directly from the Clinical Report view.
- **Dedicated Tandem Repeat Expansions (TRGT / Straglr) Section**:
  - Moved Short Tandem Repeats (STR) out of Case QC into an independent first-class navigation section (`#repeats-view`).
  - Added dedicated endpoint `/api/repeats` and database table `tandem_repeats` supporting single-molecule sizing across *HTT*, *C9orf72*, *FMR1*, *FXN*, *DMPK*, *ATXN1*, *ATXN2*, *ATXN3*, *CACNA1A*, and *ATXN7*.
  - Added interactive filtering by gene symbol, disease, and expansion status (Pathogenic, Premutation, Intermediate, Normal Range).
  - Added direct "Inspect in IGV" locus tracking and "Add to Report" actions for repeat expansions.
- **Gene Symbol Validation for Clinical Panels**:
  - Implemented `/api/genes/validate` endpoint using approved HGNC and CMRG gene catalogs.
  - Added fuzzy string matching with `difflib` for automatic typo correction and suggestions (e.g. `BRAFF` &rarr; `BRAF`, `FXNN` &rarr; `FXN`).
  - Interactive validation in gene panel creation modal with live status chips (green for approved, red/amber for unrecognized) and one-click replacement.
  - Gated panel creation to guard against unverified or misspelled gene symbols.
- **DNA Methylation Callset Table & View Switcher**:
  - Restructured DNA Methylation view to default to a high-density, filterable callset table.
  - Implemented view switcher matching the Structural Variants section to toggle between the **Callset Table** and the **Methylartist Epigenetic Studio**.
  - Added row-level "Inspect in Studio", "IGV Locus", and "Add to Report" shortcuts.

### Changed
- **Structural Variants Default View**:
  - Default view mode for Structural Variants is now the **Callset Table** rather than the interactive Circos plot, providing rapid access to breakpoint coordinates, variant sizes, and read depths upon loading.
  - Preserved full toggle capability to open the Circos fusion viewer on demand via `#svViewCircosBtn`.
- **Case QC & Phasing View Streamlining**:
  - Removed duplicate tandem repeat expansion cards and compound heterozygosity tables from Case QC, ensuring Case QC remains strictly focused on run metrics, base accuracy (Q-scores), read length N50, depth distributions, and phase block continuity.
- **Gene Catalog Enrichment**:
  - Added full GRCh38 canonical coordinates for major repeat-expansion and neurological genes (*FXN*, *ATXN1*, *ATXN2*, *ATXN3*, *CACNA1A*, *ATXN7*, *DMPK*, *FMR1*, *HTT*, *C9orf72*).
  - Synchronized dynamically created panels with catalog lookups.

### Fixed
- Fixed finding removal and note update endpoints to support both database auto-increment IDs and string variant identifiers.
- Resolved race conditions in report builder by synchronizing findings from the backend database upon active case selection.
- Eliminated invalid mock chromosome generations in epigenetic plotting routines.

---

## [1.1.0] - 2026-10-15

### Added
- Native integration with Broad IGV.js v2.15 for nucleotide-resolution multi-track genomic visualization.
- Interactive Circos plot for genome-wide structural rearrangements, inversions, and fusions (*BCR*::*ABL1*, *KMT2A*::*AFF1*).
- GIAB HG002 Platinum Genome ONT PromethION R10.4.1 clinical benchmark datasets.
- Fast gene panel filtering supporting ACMG Secondary Findings v3.2, Hereditary Breast/Ovarian Cancer, Lynch Syndrome, and Cardio/Neuro gene sets.

---

## [1.0.0] - 2026-10-14

### Initial Release
- Initial deployment of CoreBM Long-Read Variant Explorer for Hospital Clínic de Barcelona.
- Clair3 and DeepVariant SNV/Indel calling integration.
- Sniffles2 and cuteSV structural variant parsing.
- Dorado + modkit bedMethyl epigenetic methylation pipeline.
- Automated ACMG/AMP 2015 germline classification and AMP/ASCO/CAP somatic tiering.
