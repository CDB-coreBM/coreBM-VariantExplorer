// Tandem Repeat Expansions (TRGT / Straglr) Module
// Hospital Clínic de Barcelona - CoreBM Variant Explorer
// Evaluates active patient sample alleles against clinical rules (56 diagnostic loci).

let repeatsData = [];
let nonEvaluatedData = [];
let clinicalLociDefs = {};
let currentRepeatsUnit = 'copies'; // 'copies' or 'bp'
let currentRepeatsMode = 'plot'; // 'plot' or 'table'
let isTooltipPinned = false;
let pinnedGene = null;
let hideTooltipTimer = null;
let activeSampleMetadata = { sampleName: '-', patientName: '', caseCode: '' };

/**
 * Loads tandem repeat data and clinical cutoffs for active case.
 */
async function loadRepeats(resetFilters = false) {
  const tbody = document.getElementById('repeatsTableBody');
  const plotContainer = document.getElementById('repeatsSvgContainer');
  const activeSampleSpan = document.getElementById('repeatsPlotActiveSample');

  if (!AppState.activeCaseId) {
    if (tbody) {
      tbody.innerHTML = '<tr><td colspan="10" style="text-align: center; color: var(--text-muted); padding: 3rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case from the header dropdown or ingest a new sample.</td></tr>';
    }
    if (plotContainer) {
      plotContainer.innerHTML = '<div style="text-align: center; padding: 4rem 1rem; color: #64748b;"><i class="fa-solid fa-folder-open" style="font-size: 2.5rem; margin-bottom: 1rem; color: #94a3b8; display: block;"></i>Please select a clinical case to visualize repeat expansion sizing distribution.</div>';
    }
    if (activeSampleSpan) activeSampleSpan.textContent = 'None';
    return;
  }

  if (resetFilters) {
    const sInput = document.getElementById('repeatsSearchInput');
    const stSelect = document.getElementById('repeatsStatusFilter');
    if (sInput) sInput.value = '';
    if (stSelect) stSelect.value = '';
  }

  if (tbody) {
    tbody.innerHTML = '<tr><td colspan="10" style="text-align: center; color: var(--text-muted); padding: 2rem;"><div class="spinner" style="margin: 0 auto 0.5rem auto;"></div>Loading tandem repeat expansions...</td></tr>';
  }

  const requestedCaseId = AppState.activeCaseId;
  try {
    const res = await fetch(`/api/repeats?case_id=${encodeURIComponent(requestedCaseId)}`);
    if (AppState.activeCaseId !== requestedCaseId) return;
    if (!res.ok) throw new Error(`HTTP ${res.status}: Failed to fetch repeats`);
    const data = await res.json();
    if (AppState.activeCaseId !== requestedCaseId) return;

    repeatsData = data.repeats || data.repeat_expansions || [];
    nonEvaluatedData = data.non_evaluated || [];
    clinicalLociDefs = data.clinical_loci_definitions || {};

    // Sort alphabetically by gene symbol
    repeatsData.sort((a, b) => (a.gene_symbol || a.gene || '').localeCompare(b.gene_symbol || b.gene || ''));
    nonEvaluatedData.sort((a, b) => (a.gene_symbol || a.gene || '').localeCompare(b.gene_symbol || b.gene || ''));

    // Cache human-readable sample metadata
    activeSampleMetadata = {
      sampleName: data.sample_name || data.case_code || AppState.activeCaseName || AppState.activeCaseId,
      patientName: data.patient_name || '',
      caseCode: data.case_code || String(requestedCaseId)
    };

    if (activeSampleSpan) {
      const pName = activeSampleMetadata.patientName ? ` (${activeSampleMetadata.patientName})` : '';
      activeSampleSpan.textContent = `${activeSampleMetadata.sampleName}${pName}`;
    }

    updateRepeatsStats(repeatsData, nonEvaluatedData);
    filterAndRenderRepeats();
    renderRepeatsDistributionPlot();
    renderNonEvaluatedTable(nonEvaluatedData);
  } catch (err) {
    console.error('Error fetching repeats:', err);
    if (tbody) {
      tbody.innerHTML = '<tr><td colspan="10" style="text-align: center; color: var(--badge-pathogenic); padding: 2rem;">Error loading tandem repeat expansions.</td></tr>';
    }
    if (plotContainer) {
      plotContainer.innerHTML = `<div style="text-align: center; padding: 3rem; color: #ef4444;"><i class="fa-solid fa-triangle-exclamation" style="font-size: 2rem; margin-bottom: 0.5rem; display: block;"></i>Failed to load sizing distribution: ${err.message}</div>`;
    }
  }
}

/**
 * Switch view mode between Plot and Table
 */
window.switchRepeatsViewMode = function(mode) {
  currentRepeatsMode = mode;
  const plotSec = document.getElementById('repeatsPlotSection');
  const tableSec = document.getElementById('repeatsTableSection');
  const plotBtn = document.getElementById('repeatsViewPlotBtn');
  const tableBtn = document.getElementById('repeatsViewTableBtn');

  if (mode === 'plot') {
    if (plotSec) plotSec.style.display = 'block';
    if (tableSec) tableSec.style.display = 'none';
    if (plotBtn) plotBtn.className = 'btn btn-primary';
    if (tableBtn) tableBtn.className = 'btn btn-secondary';
    renderRepeatsDistributionPlot();
  } else {
    if (plotSec) plotSec.style.display = 'none';
    if (tableSec) tableSec.style.display = 'block';
    if (plotBtn) plotBtn.className = 'btn btn-secondary';
    if (tableBtn) tableBtn.className = 'btn btn-primary';
  }
};

/**
 * Toggle unit between Base Pairs (bp) and Repeat Copies
 */
window.setRepeatsUnit = function(unit) {
  currentRepeatsUnit = unit;
  const bpBtn = document.getElementById('repeatsUnitBpBtn');
  const copiesBtn = document.getElementById('repeatsUnitCopiesBtn');

  if (unit === 'bp') {
    if (bpBtn) bpBtn.className = 'btn btn-primary';
    if (copiesBtn) copiesBtn.className = 'btn btn-secondary';
  } else {
    if (bpBtn) bpBtn.className = 'btn btn-secondary';
    if (copiesBtn) copiesBtn.className = 'btn btn-primary';
  }

  renderRepeatsDistributionPlot();
};

/**
 * Updates summary KPIs and badges.
 */
function updateRepeatsStats(repeats, nonEvalList = []) {
  const badge = document.getElementById('badgeRepeatsCount');
  const evalEl = document.getElementById('repeatsSummaryEvaluated');
  const statusEl = document.getElementById('repeatsSummaryStatus');
  const pathPill = document.getElementById('pillRepeatsPath');
  const premutPill = document.getElementById('pillRepeatsPremut');
  const normPill = document.getElementById('pillRepeatsNorm');
  const nonEvalPill = document.getElementById('pillRepeatsNonEval');
  const badgeNonEval = document.getElementById('badgeNonEvaluatedCount');
  const nonEvalCalledCount = document.getElementById('nonEvalCalledCount');

  if (badge) badge.textContent = repeats.length;
  if (evalEl) evalEl.textContent = repeats.length;
  if (nonEvalCalledCount) nonEvalCalledCount.textContent = repeats.length;
  if (badgeNonEval) badgeNonEval.textContent = nonEvalList.length;
  if (nonEvalPill) nonEvalPill.textContent = nonEvalList.length;

  let pathCount = 0;
  let premutCount = 0;
  let normCount = 0;

  repeats.forEach((r) => {
    const s = r.status || '';
    if (s.includes('Pathogenic')) pathCount++;
    else if (s.includes('Premutation') || s.includes('Carrier') || s.includes('Reduced')) premutCount++;
    else normCount++;
  });

  if (pathPill) pathPill.textContent = pathCount;
  if (premutPill) premutPill.textContent = premutCount;
  if (normPill) normPill.textContent = normCount;

  if (statusEl) {
    if (pathCount > 0) {
      statusEl.textContent = `${pathCount} Pathogenic Expansion Detected`;
      statusEl.style.color = '#ef4444';
    } else if (premutCount > 0) {
      statusEl.textContent = `${premutCount} Premutation / Carrier Allele Detected`;
      statusEl.style.color = '#f59e0b';
    } else {
      statusEl.textContent = `All ${repeats.length} Evaluated Loci in Normal Range`;
      statusEl.style.color = '#10b981';
    }
  }
}

/**
 * Filters and renders the tabular callset view.
 */
function filterAndRenderRepeats() {
  const sInput = document.getElementById('repeatsSearchInput');
  const stSelect = document.getElementById('repeatsStatusFilter');

  const q = (sInput && sInput.value.trim().toUpperCase()) || '';
  const statusFilter = (stSelect && stSelect.value) || '';

  const filtered = repeatsData.filter((r) => {
    if (q) {
      const g = (r.gene_symbol || r.gene || '').toUpperCase();
      const d = (r.pathology || r.disease || '').toUpperCase();
      const m = (r.motif || '').toUpperCase();
      const cm = (r.clinical_motifs_str || '').toUpperCase();
      if (!g.includes(q) && !d.includes(q) && !m.includes(q) && !cm.includes(q)) return false;
    }
    if (statusFilter) {
      const s = r.status || '';
      if (!s.toLowerCase().includes(statusFilter.toLowerCase())) return false;
    }
    return true;
  });

  renderRepeatsTable(filtered);
  const hasRepFilter = Boolean(q || statusFilter);
  if (typeof window.updateSidebarBadgeCount === 'function') {
    window.updateSidebarBadgeCount('repeats', filtered.length, hasRepFilter);
  }
}

function renderRepeatsTable(repeats) {
  const tbody = document.getElementById('repeatsTableBody');
  if (!tbody) return;

  if (!repeats || repeats.length === 0) {
    tbody.innerHTML = '<tr><td colspan="10" style="text-align: center; color: var(--text-muted); padding: 2rem;">No tandem repeat expansions match current filters.</td></tr>';
    return;
  }

  tbody.innerHTML = repeats.map((r) => {
    const isEvaluated = (r.is_evaluated !== false);
    const st = r.status || 'Normal Range';
    let badgeClass = 'badge-likely-benign';
    if (!isEvaluated) badgeClass = 'badge-secondary';
    else if (st.includes('Pathogenic')) badgeClass = 'badge-pathogenic';
    else if (st.includes('Premutation') || st.includes('Carrier')) badgeClass = 'badge-warning';
    else if (st.includes('Intermediate')) badgeClass = 'badge-tier-3';

    const mLen = r.motif_len || (r.motif ? r.motif.length : 3);
    const normMax = (r.max_normal_n !== undefined && r.max_normal_n !== null) ? r.max_normal_n : ((r.normal_max !== undefined && r.normal_max !== null) ? r.normal_max : 'NA');
    const pathMin = (r.min_pathogenic_n !== undefined && r.min_pathogenic_n !== null) ? r.min_pathogenic_n : ((r.pathogenic_min !== undefined && r.pathogenic_min !== null) ? r.pathogenic_min : 'NA');

    let cutoffsStr = `Norm: ≤${normMax}, Path: ≥${pathMin}`;
    if (normMax === 0) {
      cutoffsStr = `Norm: 0 (No ins), Path: ≥${pathMin}`;
    }

    const isRecessive = (r.num_allele_pathogenic === 2 || (r.inheritance && r.inheritance.includes('Recessive')));
    const modeBadge = isRecessive
      ? '<span class="badge" style="background: #e0e7ff; color: #3730a3; font-size: 0.72rem; font-weight: 700;">AR (2 alleles)</span>'
      : '<span class="badge" style="background: #e2e8f0; color: #1e293b; font-size: 0.72rem; font-weight: 700;">AD / X-linked</span>';

    const coords = (r.chrom && r.start && r.end && r.start > 0) ? `${r.chrom}:${r.start}-${r.end}` : '';
    const motifsDisplay = r.clinical_motifs_str || (Array.isArray(r.clinical_motifs) ? r.clinical_motifs.join('/') : r.motif);

    const a1Str = isEvaluated 
      ? `<strong>${r.allele_1_count}</strong> copies (${r.allele_1_bp || r.allele_1_count * mLen} bp)`
      : `<span style="color: #94a3b8; font-style: italic;">— (Not targeted)</span>`;
    const a2Str = isEvaluated 
      ? `<strong>${r.allele_2_count}</strong> copies (${r.allele_2_bp || r.allele_2_count * mLen} bp)`
      : `<span style="color: #94a3b8; font-style: italic;">— (Not targeted)</span>`;

    const statusBadge = isEvaluated
      ? `<span class="badge ${badgeClass}">${st}</span>`
      : `<span class="badge" style="background: #f1f5f9; color: #64748b; border: 1px solid #cbd5e1; font-weight: 700;"><i class="fa-solid fa-ban" style="font-size: 0.7rem; margin-right: 3px;"></i>Not Evaluated</span>`;

    const assessmentStr = isEvaluated
      ? (r.clinical_significance || '-')
      : `<span style="color: #64748b; font-size: 0.78rem;">Locus not included in upstream Straglr/TRGT BED catalog for this sample.</span>`;

    return `
      <tr style="${!isEvaluated ? 'opacity: 0.85; background: #fafafa;' : ''}">
        <td>
          <strong style="font-size: 0.92rem; color: #0b2545;">${r.gene_symbol || r.gene}</strong>
          ${coords ? `<br><span style="font-family: monospace; font-size: 0.72rem; color: #64748b;">${coords}</span>` : ''}
        </td>
        <td>
          <strong style="color: #334155; font-size: 0.85rem;">${r.pathology || r.disease || '-'}</strong>
        </td>
        <td>
          <span class="badge badge-info" style="font-family: monospace; font-size: 0.78rem;">${motifsDisplay}</span>
        </td>
        <td>${modeBadge}</td>
        <td>${a1Str}</td>
        <td>${a2Str}</td>
        <td><span style="font-size: 0.75rem; color: #64748b; font-weight: 600;">${cutoffsStr}</span></td>
        <td>${statusBadge}</td>
        <td style="font-size: 0.8rem; color: #334155; max-width: 280px; line-height: 1.35;">${assessmentStr}</td>
        <td>
          <div style="display: flex; gap: 0.35rem;">
            ${coords ? `
              <button class="btn btn-secondary" style="padding: 0.2rem 0.45rem; font-size: 0.75rem;" onclick="inspectRepeatInLocus('${r.chrom}', ${r.start}, ${r.end})" title="Inspect in Multi-Track Locus (IGV)">
                <i class="fa-solid fa-magnifying-glass-location"></i> IGV
              </button>
            ` : ''}
            ${(typeof isVariantInReport === 'function' && isVariantInReport(r))
              ? `<button class="btn btn-secondary" style="padding: 0.2rem 0.45rem; font-size: 0.75rem; opacity: 0.85; cursor: not-allowed; color: #10b981;" disabled title="Already included in clinical report"><i class="fa-solid fa-check"></i> Included</button>`
              : `<button class="btn btn-primary" style="padding: 0.2rem 0.45rem; font-size: 0.75rem;" onclick="addRepeatToReport('${r.gene_symbol || r.gene}')" title="Add to Clinical Report"><i class="fa-solid fa-file-circle-plus"></i> Add</button>`
            }
          </div>
        </td>
      </tr>
    `;
  }).join('');
}

/**
 * Main SVG Rendering Engine for Tandem Repeat Allele Sizing Distribution.
 * Renders active patient sample alleles across clinical diagnostic bands.
 * Features:
 * - Scope toggle: 'evaluated' (29 assay loci), 'all' (58 panel loci), 'uncalled' (29 uncalled).
 * - Click-to-Pin Tooltip: clicking marker, lane, or gene locks tooltip with 'Pinned' badge and '✕' close button.
 * - Hover bridge: moving mouse into tooltip keeps it open without disappearing.
 * - Compact layout (34px lane height).
 * - Alphabetical gene sorting.
 * - Bi-linear focus+context scaling (magnifies normal/borderline ranges).
 * - Unambiguous visual differentiation between Allele 1 and Allele 2 with vertical dodging when close.
 * - Rich diagnostic tooltip with specimen info, motif, cutoffs, and report action button.
 */
function renderRepeatsDistributionPlot() {
  const container = document.getElementById('repeatsSvgContainer');
  if (!container) return;

  if (!repeatsData || repeatsData.length === 0) {
    container.innerHTML = '<div style="text-align: center; padding: 4rem; color: #64748b;">No repeat expansion data available for active case.</div>';
    return;
  }

  const isBp = (currentRepeatsUnit === 'bp');

  // Filter evaluated loci according to search query
  const sInput = document.getElementById('repeatsSearchInput');
  const q = (sInput && sInput.value.trim().toUpperCase()) || '';

  const lociList = repeatsData.filter((r) => {
    if (r.is_evaluated === false || r.allele_1_count === null || r.allele_1_count === undefined) return false;
    if (q) {
      const g = (r.gene_symbol || r.gene || '').toUpperCase();
      const d = (r.pathology || r.disease || '').toUpperCase();
      const m = (r.motif || '').toUpperCase();
      const cm = (r.clinical_motifs_str || '').toUpperCase();
      if (!g.includes(q) && !d.includes(q) && !m.includes(q) && !cm.includes(q)) return false;
    }
    return true;
  }).sort((a, b) => (a.gene_symbol || a.gene || '').localeCompare(b.gene_symbol || b.gene || ''));

  const lociCount = lociList.length;

  if (lociCount === 0) {
    container.innerHTML = '<div style="text-align: center; padding: 4rem; color: #64748b;">No evaluated repeat expansion loci match current search / filters.</div>';
    return;
  }

  // Compact Chart Dimensions & Margins
  const margin = { top: 35, right: 35, bottom: 55, left: 165 };
  const laneHeight = 34; // Compact lane height
  const plotWidth = 1000;
  const innerWidth = plotWidth - margin.left - margin.right;
  const innerHeight = lociCount * laneHeight;
  const totalHeight = innerHeight + margin.top + margin.bottom;

  // Determine domain limits
  let maxObservedVal = isBp ? 300 : 75;
  lociList.forEach(r => {
    const mLen = r.motif_len || (r.motif ? r.motif.length : 3);
    const pathMin = (r.min_pathogenic_n !== undefined && r.min_pathogenic_n !== null) ? r.min_pathogenic_n : (r.pathogenic_min || 50);
    const a1 = r.allele_1_count || 0;
    const a2 = r.allele_2_count || 0;
    const maxAllele = Math.max(a1, a2);

    const valPath = isBp ? (pathMin * mLen) : pathMin;
    const valPatient = isBp ? (maxAllele * mLen) : maxAllele;

    if (valPath > maxObservedVal && valPath <= 5000) maxObservedVal = valPath;
    if (valPatient > maxObservedVal && valPatient <= 5000) maxObservedVal = valPatient;
  });

  const maxXDomain = Math.ceil((maxObservedVal * 1.15) / 25) * 25;

  // Bi-linear Focus+Context Scaling
  // Magnifies the normal/borderline clinical range (0 to 50 copies / 0 to 150 bp) to take 58% of the lane width
  const focusThreshold = isBp ? 150 : 50;
  const focusFraction = 0.58;
  const focusWidth = innerWidth * focusFraction;
  const contextWidth = innerWidth * (1 - focusFraction);

  const scaleX = (val) => {
    const clamped = Math.max(0, Math.min(val, maxXDomain));
    if (clamped <= focusThreshold) {
      return margin.left + (clamped / focusThreshold) * focusWidth;
    } else {
      const frac = (clamped - focusThreshold) / Math.max(1, (maxXDomain - focusThreshold));
      return margin.left + focusWidth + frac * contextWidth;
    }
  };

  // Diagnostic Colors
  const colors = {
    normalBg: '#f0fdf4',
    normalBorder: '#bbf7d0',
    riskBg: '#fef3c7',
    riskBorder: '#fde68a',
    diseaseBg: '#fee2e2',
    diseaseBorder: '#fca5a5',
    laneLine: '#e2e8f0',
    axisLine: '#334155',
    textMain: '#0f172a',
    allele1Color: '#0284c7', // Primary Ocean Blue (Circle)
    allele2Color: '#8b5cf6', // Violet / Purple (Diamond)
    patientNormal: '#10b981',
    patientWarning: '#f59e0b',
    patientPathogenic: '#ef4444',
    connectorLine: '#64748b'
  };

  let svgHtml = `
    <svg id="repeatsDistributionSvg" viewBox="0 0 ${plotWidth} ${totalHeight}" width="100%" height="${totalHeight}" 
         style="background: #ffffff; font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; display: block; user-select: none;">
      <defs>
        <filter id="patientSampleGlowPath" x="-30%" y="-30%" width="160%" height="160%">
          <feDropShadow dx="0" dy="1" stdDeviation="2.5" flood-color="#ef4444" flood-opacity="0.8"/>
        </filter>
        <filter id="patientSampleGlowWarn" x="-30%" y="-30%" width="160%" height="160%">
          <feDropShadow dx="0" dy="1" stdDeviation="2.5" flood-color="#f59e0b" flood-opacity="0.8"/>
        </filter>
      </defs>

      <!-- Left Vertical Axis Label -->
      <g transform="translate(18, ${margin.top + innerHeight / 2}) rotate(-90)">
        <text text-anchor="middle" font-size="12" font-weight="700" fill="#475569" letter-spacing="0.3">
          Clinical STR Loci (Alphabetical)
        </text>
      </g>
  `;

  // Draw Gene Lanes
  lociList.forEach((r, idx) => {
    const laneY = margin.top + idx * laneHeight;
    const laneCenterY = laneY + laneHeight / 2;

    const gene = r.gene_symbol || r.gene;
    const motif = r.motif || 'CAG';
    const mLen = r.motif_len || motif.length || 3;
    const isEvaluated = (r.is_evaluated !== false);

    const normMax = (r.max_normal_n !== undefined && r.max_normal_n !== null) ? r.max_normal_n : ((r.normal_max !== undefined && r.normal_max !== null) ? r.normal_max : 30);
    const pathMin = (r.min_pathogenic_n !== undefined && r.min_pathogenic_n !== null) ? r.min_pathogenic_n : ((r.pathogenic_min !== undefined && r.pathogenic_min !== null) ? r.pathogenic_min : 50);

    const normCutoff = isBp ? (normMax * mLen) : normMax;
    const pathCutoff = isBp ? (pathMin * mLen) : pathMin;

    const x0 = scaleX(0);
    const xNorm = scaleX(normCutoff);
    const xPath = scaleX(pathCutoff);
    const xMax = scaleX(maxXDomain);

    // 1. Shaded Background Bands for Diagnostic Repeat Ranges
    // Normal Range (Emerald Tint)
    svgHtml += `
      <rect x="${x0}" y="${laneY}" width="${Math.max(0, xNorm - x0)}" height="${laneHeight}" 
            fill="${colors.normalBg}" stroke="${colors.normalBorder}" stroke-width="0.5" />
    `;

    // Risk / Intermediate Range (Soft Amber)
    if (xPath > xNorm) {
      svgHtml += `
        <rect x="${xNorm}" y="${laneY}" width="${Math.max(0, xPath - xNorm)}" height="${laneHeight}" 
              fill="${colors.riskBg}" stroke="${colors.riskBorder}" stroke-width="0.5" />
      `;
    }

    // Pathogenic / Full Expansion Range (Soft Red Tint)
    if (xMax > xPath) {
      svgHtml += `
        <rect x="${xPath}" y="${laneY}" width="${Math.max(0, xMax - xPath)}" height="${laneHeight}" 
              fill="${colors.diseaseBg}" stroke="${colors.diseaseBorder}" stroke-width="0.5" />
      `;
    }

    // Lane Divider Line
    svgHtml += `
      <line x1="${x0}" y1="${laneY}" x2="${xMax}" y2="${laneY}" stroke="${colors.laneLine}" stroke-width="0.7" />
    `;
    if (idx === lociCount - 1) {
      svgHtml += `
        <line x1="${x0}" y1="${laneY + laneHeight}" x2="${xMax}" y2="${laneY + laneHeight}" stroke="${colors.laneLine}" stroke-width="0.7" />
      `;
    }

    // Cutoff Threshold Marker Lines (Subtle Dotted Lines)
    svgHtml += `
      <line x1="${xNorm}" y1="${laneY}" x2="${xNorm}" y2="${laneY + laneHeight}" stroke="#059669" stroke-width="1.2" stroke-dasharray="2,2" opacity="0.75" />
      <line x1="${xPath}" y1="${laneY}" x2="${xPath}" y2="${laneY + laneHeight}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="2,2" opacity="0.75" />
    `;

    // Gene & Mode Label on Left (Clickable to Pin Tooltip)
    const isAR = (r.num_allele_pathogenic === 2 || (r.inheritance && r.inheritance.includes('Recessive')));
    const modeTag = isAR ? 'AR' : 'AD';

    const sampleNameLabel = escapeSvg(activeSampleMetadata.sampleName);
    const patientNameLabel = escapeSvg(activeSampleMetadata.patientName);
    const safeDisease = escapeSvg(r.pathology || r.disease || '');
    const safeStatus = escapeSvg(r.status || (isEvaluated ? 'Normal Range' : 'Not Evaluated in Assay'));
    const safeMotif = escapeSvg(r.clinical_motifs_str || motif);

    const a1Val = isEvaluated ? (r.allele_1_count || 0) : null;
    const a2Val = isEvaluated ? (r.allele_2_count || 0) : null;
    const a1Arg = (a1Val !== null) ? a1Val : 'null';
    const a2Arg = (a2Val !== null) ? a2Val : 'null';

    svgHtml += `
      <g style="cursor: pointer;" data-repeat-interactive="true"
         onclick="pinRepeatTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1Arg}, ${a2Arg}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, ${isEvaluated})"
         onmouseover="showRepeatPointTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1Arg}, ${a2Arg}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, ${isEvaluated})"
         onmouseout="hideRepeatTooltip()">
        <text x="${margin.left - 10}" y="${laneCenterY - 2}" text-anchor="end" font-size="11.5" font-weight="700" fill="${isEvaluated ? colors.textMain : '#64748b'}">
          ${gene}
        </text>
        <text x="${margin.left - 10}" y="${laneCenterY + 10}" text-anchor="end" font-size="9" font-weight="600" fill="${isEvaluated ? '#64748b' : '#94a3b8'}">
          (${modeTag}) ${safeMotif}
        </text>
      </g>
    `;

    // 2. Patient Sample Alleles (Circle for A1, Diamond for A2)
    const a1 = r.allele_1_count || 0;
    const a2 = r.allele_2_count || 0;
    const shortAllele = Math.min(a1, a2);
    const longAllele = Math.max(a1, a2);

    const valShort = isBp ? (shortAllele * mLen) : shortAllele;
    const valLong = isBp ? (longAllele * mLen) : longAllele;

      const xShort = scaleX(valShort);
      const xLong = scaleX(valLong);

      // Allele Diagnostic Call Color
      const getAlleleColor = (count) => {
        if (pathMin && count >= pathMin) return colors.patientPathogenic;
        if (normMax !== null && count > normMax) return colors.patientWarning;
        return colors.patientNormal;
      };

      const colorShort = getAlleleColor(shortAllele);
      const colorLong = getAlleleColor(longAllele);

      // Check if alleles are close together in pixels
      const deltaX = Math.abs(xLong - xShort);
      const isVeryClose = (deltaX < 14);

      // Vertical coordinates with anti-overlap dodge
      const yShort = isVeryClose ? (laneCenterY - 4) : laneCenterY;
      const yLong = isVeryClose ? (laneCenterY + 4) : laneCenterY;

      // Horizontal Dumbbell Connector Bar (if alleles differ)
      if (shortAllele !== longAllele) {
        svgHtml += `
          <line x1="${xShort}" y1="${yShort}" x2="${xLong}" y2="${yLong}" 
                stroke="${colors.connectorLine}" stroke-width="2.2" stroke-linecap="round" opacity="0.8" 
                style="cursor: pointer;" data-repeat-interactive="true"
                onclick="pinRepeatTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1}, ${a2}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, true)"
                onmouseover="showRepeatPointTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1}, ${a2}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, true)"
                onmouseout="hideRepeatTooltip()" />
        `;
      }

      // Allele 1 Marker: Circle
      svgHtml += `
        <g transform="translate(${xShort}, ${yShort})" style="cursor: pointer;" data-repeat-interactive="true"
           onclick="pinRepeatTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1}, ${a2}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, true)"
           onmouseover="showRepeatPointTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1}, ${a2}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, true)"
           onmouseout="hideRepeatTooltip()">
          <circle cx="0" cy="0" r="5.5" fill="${colorShort}" stroke="#ffffff" stroke-width="1.8" />
        </g>
      `;

      // Allele 2 Marker: Diamond (if distinct)
      if (shortAllele !== longAllele) {
        const isPath = (colorLong === colors.patientPathogenic);
        const isWarn = (colorLong === colors.patientWarning);
        const filterAttr = isPath ? 'filter="url(#patientSampleGlowPath)"' : (isWarn ? 'filter="url(#patientSampleGlowWarn)"' : '');

        svgHtml += `
          <g transform="translate(${xLong}, ${yLong})" ${filterAttr} style="cursor: pointer;" data-repeat-interactive="true"
             onclick="pinRepeatTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1}, ${a2}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, true)"
             onmouseover="showRepeatPointTooltip(event, '${gene}', '${sampleNameLabel}', '${patientNameLabel}', ${a1}, ${a2}, ${mLen}, '${safeMotif}', '${safeStatus}', '${safeDisease}', ${normMax}, ${pathMin}, '${r.chrom || ''}', ${r.start || 0}, ${r.end || 0}, true)"
             onmouseout="hideRepeatTooltip()">
            <polygon points="0,-6.5 6.5,0 0,6.5 -6.5,0" fill="${colorLong}" stroke="#ffffff" stroke-width="1.8" />
          </g>
        `;

        // Labels when alleles differ
        if (isVeryClose) {
          svgHtml += `
            <text x="${xShort}" y="${yShort - 8}" text-anchor="middle" font-size="9" font-weight="700" fill="${colorShort}">
              A1: ${shortAllele}
            </text>
            <text x="${xLong}" y="${yLong + 13}" text-anchor="middle" font-size="9" font-weight="700" fill="${colorLong}">
              A2: ${longAllele}
            </text>
          `;
        } else {
          svgHtml += `
            <text x="${xShort}" y="${laneCenterY - 8}" text-anchor="middle" font-size="9.5" font-weight="700" fill="${colorShort}">
              ${shortAllele}
            </text>
            <text x="${xLong}" y="${laneCenterY - 8}" text-anchor="middle" font-size="9.5" font-weight="700" fill="${colorLong}">
              ${longAllele}
            </text>
          `;
        }
      } else {
        // Homozygous (both alleles identical size): draw combined circle+diamond and single label
        svgHtml += `
          <polygon points="0,-7 7,0 0,7 -7,0" transform="translate(${xShort}, ${laneCenterY})" fill="none" stroke="${colorShort}" stroke-width="1.5" stroke-dasharray="2,2" />
          <text x="${xShort}" y="${laneCenterY - 9}" text-anchor="middle" font-size="9" font-weight="700" fill="${colorShort}">
            ${shortAllele} (hom)
          </text>
        `;
      }
  });

  // 3. Bottom X-Axis Ticks & Labels
  const axisY = margin.top + innerHeight;
  const x0 = scaleX(0);
  const xMax = scaleX(maxXDomain);

  svgHtml += `
    <line x1="${x0}" y1="${axisY}" x2="${xMax}" y2="${axisY}" stroke="${colors.axisLine}" stroke-width="1.2" />
  `;

  // Focus zone ticks (high resolution)
  const focusTicks = isBp ? [0, 25, 50, 75, 100, 150] : [0, 10, 20, 30, 40, 50];
  focusTicks.forEach(val => {
    const tickX = scaleX(val);
    svgHtml += `
      <line x1="${tickX}" y1="${axisY}" x2="${tickX}" y2="${axisY + 5}" stroke="${colors.axisLine}" stroke-width="1" />
      <text x="${tickX}" y="${axisY + 16}" text-anchor="middle" font-size="10" font-weight="600" fill="#334155">
        ${val}
      </text>
    `;
  });

  // Scale break demarcation line at focus threshold
  const xThresh = scaleX(focusThreshold);
  svgHtml += `
    <line x1="${xThresh}" y1="${axisY - 4}" x2="${xThresh}" y2="${axisY + 7}" stroke="#94a3b8" stroke-width="1.8" stroke-dasharray="2,2" />
  `;

  // Context zone ticks (extended range)
  const contextTicks = isBp 
    ? [300, 600, 1000, 1500, 2000].filter(v => v > focusThreshold && v <= maxXDomain)
    : [100, 150, 200, 400, 600, 800].filter(v => v > focusThreshold && v <= maxXDomain);

  contextTicks.forEach(val => {
    const tickX = scaleX(val);
    svgHtml += `
      <line x1="${tickX}" y1="${axisY}" x2="${tickX}" y2="${axisY + 5}" stroke="${colors.axisLine}" stroke-width="1" />
      <text x="${tickX}" y="${axisY + 16}" text-anchor="middle" font-size="10" font-weight="600" fill="#64748b">
        ${val}
      </text>
    `;
  });

  // Axis Title
  const axisLabel = isBp 
    ? 'Allele size in Base Pairs (bp) — High-Resolution Focus [0-150 bp] | Extended Range [>150 bp]'
    : 'Allele size in Repeat Copies (units) — High-Resolution Focus [0-50 copies] | Extended Range [>50 copies]';

  svgHtml += `
    <text x="${margin.left + innerWidth / 2}" y="${axisY + 36}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0f172a" letter-spacing="0.2">
      ${axisLabel}
    </text>
  `;

  svgHtml += `</svg>`;
  container.innerHTML = svgHtml;
}

/**
 * Escapes strings for safe inclusion in SVG attributes
 */
function escapeSvg(str) {
  if (!str) return '';
  return String(str)
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

/**
 * Interactive Tooltip Display for STR Locus
 */
window.showRepeatPointTooltip = function(event, gene, sampleName, patientName, a1, a2, motifLen, motifStr, statusLabel, disease, normMax, pathMin, chrom, start, end, isEvaluated = true, isClickPin = false) {
  const tooltip = document.getElementById('repeatsPlotTooltip');
  if (!tooltip) return;

  if (hideTooltipTimer) {
    clearTimeout(hideTooltipTimer);
    hideTooltipTimer = null;
  }

  // If tooltip is already pinned to another gene and this is just a hover event, keep pinned gene open
  if (isTooltipPinned && !isClickPin && pinnedGene && pinnedGene !== gene) {
    return;
  }

  if (isClickPin) {
    isTooltipPinned = true;
    pinnedGene = gene;
  }

  let badgeColor = '#10b981';
  if (!isEvaluated || statusLabel.includes('Not Evaluated')) badgeColor = '#64748b';
  else if (statusLabel.includes('Pathogenic')) badgeColor = '#ef4444';
  else if (statusLabel.includes('Premutation') || statusLabel.includes('Carrier')) badgeColor = '#f59e0b';
  else if (statusLabel.includes('Intermediate')) badgeColor = '#8b5cf6';

  const mLen = motifLen || 3;
  const bp1 = (a1 !== null && a1 !== undefined) ? (a1 * mLen) : null;
  const bp2 = (a2 !== null && a2 !== undefined) ? (a2 * mLen) : null;

  const r = repeatsData.find(item => (item.gene_symbol || item.gene) === gene);
  const inReport = r && (typeof isVariantInReport === 'function') && isVariantInReport(r);

  let html = `
    <div style="font-weight: 700; font-size: 0.95rem; margin-bottom: 0.25rem; display: flex; justify-content: space-between; align-items: center; gap: 0.5rem;">
      <div style="display: flex; align-items: center; gap: 0.45rem;">
        <span style="color: #0369a1; font-size: 1.05rem;">${gene}</span>
        <span style="font-size: 0.68rem; background: ${badgeColor}; padding: 0.15rem 0.5rem; border-radius: 4px; color: #fff; font-weight: 700;">${statusLabel}</span>
      </div>
      <div style="display: flex; align-items: center; gap: 0.4rem;">
        ${isTooltipPinned ? `
          <span style="font-size: 0.66rem; background: #0284c7; color: #ffffff; padding: 0.12rem 0.45rem; border-radius: 4px; font-weight: 700; display: inline-flex; align-items: center; gap: 3px;">
            <i class="fa-solid fa-thumbtack"></i> Pinned
          </span>
          <button onclick="closeRepeatTooltip(true)" style="background: transparent; border: none; color: #64748b; font-size: 1.2rem; line-height: 1; cursor: pointer; padding: 0 4px;" title="Unpin & Close (or press Esc)">&times;</button>
        ` : `
          <span style="font-size: 0.65rem; color: #64748b; font-style: italic;">(Click to pin)</span>
          <button onclick="closeRepeatTooltip(true)" style="background: transparent; border: none; color: #64748b; font-size: 1.05rem; line-height: 1; cursor: pointer; padding: 0 3px;" title="Close">&times;</button>
        `}
      </div>
    </div>
    ${disease ? `<div style="font-size: 0.78rem; color: #475569; margin-bottom: 0.45rem; line-height: 1.35;">${disease}</div>` : ''}

    <div style="background: #f8fafc; border: 1px solid #e2e8f0; padding: 0.45rem 0.6rem; border-radius: 6px; margin-bottom: 0.45rem; font-size: 0.78rem; color: #0f172a;">
      <div style="margin-bottom: 0.2rem;"><span style="color: #64748b;">Specimen / Sample:</span> <strong>${sampleName}</strong> ${patientName ? `<span style="color: #475569;">(${patientName})</span>` : ''}</div>
      <div style="margin-bottom: 0.2rem;"><span style="color: #64748b;">Repeat Motif:</span> <strong style="font-family: monospace; color: #0369a1;">${motifStr}</strong> (${mLen} bp/unit)</div>
      ${(chrom && start && end && start > 0) ? `<div><span style="color: #64748b;">Genomic Locus:</span> <span style="font-family: monospace; font-size: 0.72rem; color: #334155;">${chrom}:${start}-${end}</span></div>` : ''}
    </div>
  `;

  if (isEvaluated && a1 !== null && a2 !== null) {
    html += `
      <div style="font-size: 0.8rem; margin-bottom: 0.45rem; color: #0f172a;">
        <div style="display: flex; justify-content: space-between; margin-bottom: 0.2rem;">
          <span><strong style="color: #0284c7;">● Allele 1:</strong> <strong>${a1} repeat copies</strong></span>
          <span style="color: #64748b;">(${bp1} bp)</span>
        </div>
        <div style="display: flex; justify-content: space-between; margin-bottom: 0.2rem;">
          <span><strong style="color: #7e22ce;">◆ Allele 2:</strong> <strong>${a2} repeat copies</strong></span>
          <span style="color: #64748b;">(${bp2} bp)</span>
        </div>
        <div style="font-size: 0.74rem; color: #475569; margin-top: 0.3rem; border-top: 1px solid #e2e8f0; padding-top: 0.3rem;">
          Cutoffs: Normal ≤ <strong>${normMax}</strong> copies (${normMax * mLen} bp) | Pathogenic ≥ <strong>${pathMin}</strong> copies (${pathMin * mLen} bp)
        </div>
      </div>
    `;
  } else {
    html += `
      <div style="background: #f8fafc; padding: 0.45rem 0.6rem; border-radius: 6px; margin-bottom: 0.45rem; font-size: 0.76rem; border: 1px solid #e2e8f0; border-left: 3px solid #64748b;">
        <div style="color: #334155; font-weight: 600; margin-bottom: 0.2rem;"><i class="fa-solid fa-ban" style="margin-right: 4px; color: #64748b;"></i> Not Evaluated in Active Assay</div>
        <div style="font-size: 0.73rem; color: #64748b; line-height: 1.35;">This locus was not included in the upstream Straglr/TRGT BED catalog for this sample.</div>
        <div style="font-size: 0.73rem; color: #475569; margin-top: 0.3rem;">
          Established Cutoffs: Normal ≤ <strong>${normMax}</strong> copies | Pathogenic ≥ <strong>${pathMin}</strong> copies
        </div>
      </div>
    `;
  }

  html += `
    <div style="margin-top: 0.5rem; padding-top: 0.45rem; border-top: 1px solid #e2e8f0; display: flex; gap: 0.4rem; justify-content: flex-end; align-items: center;">
      ${(chrom && start && end && start > 0) ? `
        <button class="btn btn-secondary" style="padding: 0.25rem 0.6rem; font-size: 0.74rem;" onclick="inspectRepeatInLocus('${chrom}', ${start}, ${end})">
          <i class="fa-solid fa-magnifying-glass-location"></i> View in IGV
        </button>
      ` : ''}
      ${inReport ? `
        <button class="btn btn-secondary" style="padding: 0.25rem 0.6rem; font-size: 0.74rem; opacity: 0.9; cursor: not-allowed; color: #10b981;" disabled title="Included in clinical report">
          <i class="fa-solid fa-check"></i> In Report
        </button>
      ` : `
        <button id="btnTooltipAddReport" class="btn btn-primary" style="padding: 0.25rem 0.6rem; font-size: 0.74rem; font-weight: 700;" onclick="handleTooltipAddToReport('${gene}', event)">
          <i class="fa-solid fa-file-circle-plus"></i> Add to Report
        </button>
      `}
      ${isTooltipPinned ? `
        <button class="btn btn-secondary" style="padding: 0.25rem 0.55rem; font-size: 0.74rem;" onclick="closeRepeatTooltip(true)" title="Close Tooltip">
          Close
        </button>
      ` : ''}
    </div>
  `;

  tooltip.innerHTML = html;
  tooltip.style.position = 'fixed';
  tooltip.style.visibility = 'hidden';
  tooltip.style.display = 'block';

  // Wire hover bridge on tooltip element
  tooltip.onmouseenter = function() {
    if (hideTooltipTimer) {
      clearTimeout(hideTooltipTimer);
      hideTooltipTimer = null;
    }
  };
  tooltip.onmouseleave = function() {
    if (!isTooltipPinned) {
      hideTooltipTimer = setTimeout(() => {
        if (!isTooltipPinned) closeRepeatTooltip(false);
      }, 200);
    }
  };

  // Smart viewport-aware positioning so tooltip NEVER falls outside visible space
  const margin = 12;
  const offset = 14;
  const vw = window.innerWidth || document.documentElement.clientWidth;
  const vh = window.innerHeight || document.documentElement.clientHeight;
  const tipWidth = tooltip.offsetWidth || 340;
  const tipHeight = tooltip.offsetHeight || 220;

  // Prefer right of cursor; flip left if it would overflow the right viewport edge
  let left = event.clientX + offset;
  if (left + tipWidth + margin > vw) {
    left = event.clientX - tipWidth - offset;
  }
  left = Math.max(margin, Math.min(left, vw - tipWidth - margin));

  // Prefer slightly below cursor; flip above if it would overflow the bottom viewport edge
  let top = event.clientY + offset;
  if (top + tipHeight + margin > vh) {
    top = event.clientY - tipHeight - offset;
  }
  top = Math.max(margin, Math.min(top, vh - tipHeight - margin));

  tooltip.style.left = `${Math.round(left)}px`;
  tooltip.style.top = `${Math.round(top)}px`;
  tooltip.style.visibility = 'visible';
};

/**
 * Pins the tooltip in place on click so user can freely interact with buttons
 */
window.pinRepeatTooltip = function(event, gene, sampleName, patientName, a1, a2, motifLen, motifStr, statusLabel, disease, normMax, pathMin, chrom, start, end, isEvaluated = true) {
  if (event) {
    if (event.stopPropagation) event.stopPropagation();
    if (event.preventDefault) event.preventDefault();
  }
  isTooltipPinned = true;
  pinnedGene = gene;
  if (hideTooltipTimer) {
    clearTimeout(hideTooltipTimer);
    hideTooltipTimer = null;
  }
  window.showRepeatPointTooltip(event, gene, sampleName, patientName, a1, a2, motifLen, motifStr, statusLabel, disease, normMax, pathMin, chrom, start, end, isEvaluated, true);
};

window.hideRepeatTooltip = function() {
  if (isTooltipPinned) return;
  if (hideTooltipTimer) clearTimeout(hideTooltipTimer);
  hideTooltipTimer = setTimeout(() => {
    if (!isTooltipPinned) closeRepeatTooltip(false);
  }, 250);
};

window.closeRepeatTooltip = function(force = true) {
  isTooltipPinned = false;
  pinnedGene = null;
  if (hideTooltipTimer) {
    clearTimeout(hideTooltipTimer);
    hideTooltipTimer = null;
  }
  const tooltip = document.getElementById('repeatsPlotTooltip');
  if (tooltip) {
    tooltip.style.display = 'none';
  }
};

/**
 * Add repeat finding from tooltip and provide immediate visual feedback
 */
window.handleTooltipAddToReport = function(geneSymbol, event) {
  if (event && event.stopPropagation) event.stopPropagation();
  window.addRepeatToReport(geneSymbol);
  const btn = document.getElementById('btnTooltipAddReport');
  if (btn) {
    btn.className = 'btn btn-secondary';
    btn.style.opacity = '0.9';
    btn.style.cursor = 'not-allowed';
    btn.style.color = '#10b981';
    btn.disabled = true;
    btn.innerHTML = '<i class="fa-solid fa-check"></i> In Report';
  }
  if (typeof showToast === 'function') {
    showToast(`Added ${geneSymbol} repeat finding to clinical report`, 'success');
  }
};

/**
 * Navigation to multi-track IGV viewer
 */
function inspectRepeatInLocus(chrom, start, end) {
  closeRepeatTooltip(true);
  if (typeof switchView === 'function') {
    switchView('locus-view');
    const locInput = document.getElementById('locusSearchInput');
    const pad = 2000;
    const s = Math.max(1, start - pad);
    const e = end + pad;
    if (locInput) locInput.value = `${chrom}:${s}-${e}`;
    if (typeof igvGoTo === 'function') igvGoTo(`${chrom}:${s}-${e}`);
  }
}

/**
 * Add repeat finding to persistent clinical report
 */
window.addRepeatToReport = function(geneSymbol) {
  const r = repeatsData.find(item => (item.gene_symbol || item.gene) === geneSymbol);
  if (!r) {
    if (typeof showToast === 'function') showToast('Repeat locus not found', 'warning');
    return;
  }
  if (typeof addVariantToClinicalReport === 'function') {
    addVariantToClinicalReport(r);
    filterAndRenderRepeats();
  }
};

// Global click & keyboard listeners for pinned tooltip dismissal
document.addEventListener('click', (e) => {
  if (!isTooltipPinned) return;
  const tooltip = document.getElementById('repeatsPlotTooltip');
  if (tooltip && !tooltip.contains(e.target) && !e.target.closest('[data-repeat-interactive]')) {
    closeRepeatTooltip(true);
  }
});

document.addEventListener('keydown', (e) => {
  if (e.key === 'Escape' && isTooltipPinned) {
    closeRepeatTooltip(true);
  }
});

/**
 * Render non-evaluated panel loci table (clean list under plot/table)
 */
function renderNonEvaluatedTable(nonEvaluatedList) {
  const tbody = document.getElementById('repeatsNonEvaluatedTableBody');
  if (!tbody) return;

  if (!nonEvaluatedList || nonEvaluatedList.length === 0) {
    tbody.innerHTML = '<tr><td colspan="6" style="text-align: center; color: #10b981; padding: 1.5rem;"><i class="fa-solid fa-circle-check" style="margin-right: 6px;"></i>All 56 clinical panel loci were targeted and evaluated in this assay.</td></tr>';
    return;
  }

  tbody.innerHTML = nonEvaluatedList.map((item) => {
    const gene = item.gene_symbol || item.gene;
    const disease = item.pathology || item.disease || '—';
    const motifs = item.clinical_motifs_str || (Array.isArray(item.clinical_motifs) ? item.clinical_motifs.join('/') : (item.motif || '—'));
    const isRecessive = (item.num_allele_pathogenic === 2 || (item.inheritance && item.inheritance.includes('Recessive')));
    const modeBadge = isRecessive
      ? '<span class="badge" style="background: #e0e7ff; color: #3730a3; font-size: 0.72rem; font-weight: 700;">AR (2 alleles)</span>'
      : '<span class="badge" style="background: #e2e8f0; color: #1e293b; font-size: 0.72rem; font-weight: 700;">AD / X-linked</span>';

    return `
      <tr>
        <td><strong style="color: #0f172a; font-size: 0.9rem;">${gene}</strong></td>
        <td style="color: #334155; font-size: 0.82rem;">${disease}</td>
        <td><code style="color: #0284c7; font-size: 0.78rem;">${motifs}</code></td>
        <td>${modeBadge}</td>
        <td><span class="badge" style="background: #f1f5f9; color: #64748b; border: 1px solid #cbd5e1; font-size: 0.74rem;"><i class="fa-solid fa-ban" style="margin-right: 4px;"></i>Not Evaluated</span></td>
        <td style="color: #64748b; font-size: 0.78rem;">
          Locus was not included in the assay's default BED file. To evaluate in future runs, provide <code>variant_explorer/data/wf_str_clinical_repeats_hg38.bed</code> to <code>--tr_bed</code>.
        </td>
      </tr>
    `;
  }).join('');
}

window.toggleNonEvaluatedList = function() {
  const body = document.getElementById('repeatsNonEvaluatedBody');
  const icon = document.getElementById('toggleNonEvalIcon');
  if (!body) return;
  const isHidden = (body.style.display === 'none' || body.style.display === '');
  body.style.display = isHidden ? 'block' : 'none';
  if (icon) {
    icon.style.transform = isHidden ? 'rotate(180deg)' : 'rotate(0deg)';
  }
};

// Event Listeners Initialization
document.addEventListener('DOMContentLoaded', () => {
  const applyBtn = document.getElementById('repeatsApplyFilterBtn');
  if (applyBtn) applyBtn.addEventListener('click', filterAndRenderRepeats);

  const resetBtn = document.getElementById('repeatsResetFilterBtn');
  if (resetBtn) resetBtn.addEventListener('click', () => loadRepeats(true));

  const sInput = document.getElementById('repeatsSearchInput');
  if (sInput) {
    sInput.addEventListener('keydown', (e) => {
      if (e.key === 'Enter') {
        e.preventDefault();
        filterAndRenderRepeats();
      }
    });
    sInput.addEventListener('input', () => {
      filterAndRenderRepeats();
    });
  }

  const stSelect = document.getElementById('repeatsStatusFilter');
  if (stSelect) stSelect.addEventListener('change', filterAndRenderRepeats);
});
