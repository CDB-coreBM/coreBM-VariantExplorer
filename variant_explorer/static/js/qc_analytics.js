// Clinical Interpretation & Cohort QC Analytics Module (v1.5.0)
// Hospital Clínic de Barcelona - CoreBM Variant Explorer
// Strict Zero Simulation Policy: renders authentic metrics from SQLite & EPI2ME artifacts.

function escapeQcHtml(str) {
  return String(str === null || str === undefined ? '' : str)
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

function jumpToIgvLocus(chrom, start, end, label) {
  const c = chrom && chrom.startsWith('chr') ? chrom : (chrom ? `chr${chrom}` : 'chr17');
  const s = Math.max(1, Number(start) || 1);
  const e = Math.max(s + 2000, Number(end) || (s + 20000));
  if (typeof window.jumpToLocusRange === 'function') {
    window.jumpToLocusRange(c, s, e);
  } else if (typeof switchView === 'function') {
    switchView('locus-view');
  }
  if (typeof showToast === 'function') {
    showToast(`Opened ${label || `${c}:${s.toLocaleString()}-${e.toLocaleString()}`} in Multi-Track IGV`, 'info');
  }
}

window._qcCohortData = null;
window._activeYieldMetric = 'mean_depth';

async function loadQcAnalytics(caseId) {
  if (!caseId) return;
  const requestedCaseId = caseId;

  const densityBox = document.getElementById('qcYieldDepthDensityBox');
  const chromBox = document.getElementById('qcChromDepthContainer');
  const multiHitBox = document.getElementById('qcMultiHitContainer');
  const cmrgBox = document.getElementById('qcCmrgPgxContainer');

  if (densityBox) {
    densityBox.innerHTML = '<div style="text-align: center; color: #64748b; font-size: 0.75rem; padding: 1.4rem 0.5rem;"><i class="fa-solid fa-spinner fa-spin"></i> Loading cohort density...</div>';
  }

  try {
    const res = await fetch(`/api/cases/${encodeURIComponent(requestedCaseId)}/qc_analytics`);
    if (AppState.activeCaseId != requestedCaseId) return;
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    if (AppState.activeCaseId != requestedCaseId) return;

    renderPhasingCardMetrics(data.phasing || {});
    renderCohortDistributions(data.cohort_qc || {});
    renderChromDepthChart(data.chrom_depth || {});
    renderMultiHitGenes(data.multi_hit || {});
    renderCmrgPgxCards(data.cmrg_pgx || []);

    // Reset panel coverage table when switching cases
    const panelSum = document.getElementById('qcPanelCoverageSummary');
    const panelCont = document.getElementById('qcPanelCoverageContainer');
    const panelSel = document.getElementById('qcPanelCoverageSelect');
    if (panelSum) panelSum.style.display = 'none';
    if (panelSel && panelSel.value) {
      loadPanelCoverageAudit();
    } else if (panelCont) {
      panelCont.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; font-size: 0.84rem;">Select a Virtual Gene Panel above and click <strong>Audit Panel</strong> to evaluate clinical coverage completeness.</div>';
    }
  } catch (err) {
    console.error('Failed to load QC analytics:', err);
    if (densityBox) {
      densityBox.innerHTML = '<div style="text-align: center; color: #dc2626; font-size: 0.75rem; padding: 1rem;">Error loading cohort density.</div>';
    }
    if (chromBox) chromBox.innerHTML = '';
    if (multiHitBox) multiHitBox.innerHTML = '';
    if (cmrgBox) cmrgBox.innerHTML = '';
  }
}

function renderPhasingCardMetrics(phasing) {
  const elN50 = document.getElementById('qcPhaseBlockN50');
  const elMax = document.getElementById('qcMaxPhaseBlock');
  const elHet = document.getElementById('qcPhasedHetPct');
  const elCnt = document.getElementById('qcPhaseBlockCount');

  if (elN50) {
    if (phasing.phase_block_n50_kb !== null && phasing.phase_block_n50_kb !== undefined) {
      elN50.textContent = phasing.phase_block_n50_kb >= 1000
        ? `${(phasing.phase_block_n50_kb / 1000).toFixed(2)} Mb`
        : `${phasing.phase_block_n50_kb.toLocaleString()} kb`;
    } else {
      elN50.textContent = 'Not available';
    }
  }
  if (elMax) {
    elMax.textContent = (phasing.max_block_mb !== null && phasing.max_block_mb !== undefined)
      ? `${phasing.max_block_mb.toFixed(2)} Mb`
      : 'Not available';
  }
  if (elHet) {
    elHet.textContent = (phasing.phased_het_pct !== null && phasing.phased_het_pct !== undefined)
      ? `${phasing.phased_het_pct.toFixed(1)}%`
      : 'Not available';
  }
  if (elCnt) {
    if (phasing.total_blocks && phasing.total_blocks > 0) {
      const span = phasing.total_phased_gb ? ` (${phasing.total_phased_gb.toFixed(2)} Gb phased)` : '';
      elCnt.textContent = `${phasing.total_blocks.toLocaleString()} blocks${span}`;
    } else {
      elCnt.textContent = 'Not available';
    }
  }
}

function renderCohortDistributions(cohortQc) {
  window._qcCohortData = cohortQc || { total_cases_in_db: 0, distributions: [] };
  const badge = document.getElementById('qcCohortCountBadge');
  const totalCases = window._qcCohortData.total_cases_in_db || 0;
  if (badge) {
    badge.textContent = `Cohort: ${totalCases} ${totalCases === 1 ? 'case' : 'cases'}`;
  }
  selectYieldDepthMetric(window._activeYieldMetric || 'mean_depth');
}

function selectYieldDepthMetric(metricKey) {
  window._activeYieldMetric = metricKey || 'mean_depth';
  document.querySelectorAll('.yield-metric-row').forEach((btn) => {
    btn.classList.toggle('active', btn.dataset.metric === window._activeYieldMetric);
  });

  const container = document.getElementById('qcYieldDepthDensityBox');
  if (!container) return;

  const dists = (window._qcCohortData && window._qcCohortData.distributions) || [];
  const d = dists.find((item) => item.key === window._activeYieldMetric) || dists[0];
  if (!d) {
    container.innerHTML = '<div style="text-align: center; color: #94a3b8; font-size: 0.75rem; padding: 1.25rem 0.5rem;">No cohort metrics available.</div>';
    return;
  }

  container.innerHTML = buildCohortDensitySvg(d);
}

function buildCohortDensitySvg(d) {
  const points = d.points || [];
  const activeVal = d.active_value;
  const threshold = d.threshold;
  const unit = d.unit || '';

  const fmtVal = (v) => {
    if (v === null || v === undefined) return 'N/A';
    if (d.key === 'n50') return `${(v / 1000).toFixed(1)} kb`;
    if (d.key === 'q_score') return `Q${Number(v).toFixed(1)}`;
    return `${v}${unit}`;
  };

  if (points.length === 0 && activeVal === null) {
    return `
      <div style="text-align:center; color:#64748b; font-size:0.75rem; padding:1.25rem 0.5rem; background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px;">
        <strong>${escapeQcHtml(d.label)}</strong><br>No cohort values recorded yet.
      </div>
    `;
  }

  const vals = points.map((p) => p.value);
  const allVals = [...vals];
  if (threshold !== null && threshold !== undefined) allVals.push(threshold);
  if (activeVal !== null && activeVal !== undefined) allVals.push(activeVal);

  let minV = Math.min(...allVals);
  let maxV = Math.max(...allVals);
  const rawSpan = maxV - minV;
  if (rawSpan <= 0) {
    minV = Math.max(0, minV * 0.7);
    maxV = maxV * 1.3 + 1;
  } else {
    const pad = rawSpan * 0.18;
    minV = Math.max(0, minV - pad);
    maxV = maxV + pad;
  }

  // Gaussian KDE bandwidth (Silverman's rule of thumb with floor)
  let std = 0;
  if (vals.length > 1) {
    const mean = vals.reduce((a, b) => a + b, 0) / vals.length;
    std = Math.sqrt(vals.reduce((acc, v) => acc + Math.pow(v - mean, 2), 0) / vals.length);
  }
  const bw = Math.max((maxV - minV) * 0.09, vals.length > 1 && std > 0 ? 1.06 * std * Math.pow(vals.length, -0.2) : (maxV - minV) * 0.14);

  const W = 280;
  const H = 104;
  const padL = 12;
  const padR = 12;
  const padT = 16;
  const padB = 22;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const xScale = (val) => padL + ((val - minV) / (maxV - minV)) * plotW;

  // Evaluate smooth KDE density across 64 grid points
  const nGrid = 64;
  const xs = [];
  const ys = [];
  for (let i = 0; i <= nGrid; i++) {
    const xVal = minV + (i / nGrid) * (maxV - minV);
    let dens = 0;
    for (let j = 0; j < vals.length; j++) {
      const z = (xVal - vals[j]) / bw;
      dens += Math.exp(-0.5 * z * z);
    }
    xs.push(xVal);
    ys.push(dens);
  }
  const maxY = Math.max(1e-9, ...ys);

  const curvePts = xs.map((xVal, i) => {
    const px = xScale(xVal).toFixed(1);
    const py = (padT + plotH - (ys[i] / maxY) * (plotH * 0.86)).toFixed(1);
    return `${px},${py}`;
  });

  const baseY = (padT + plotH).toFixed(1);
  const areaPath = `M ${xScale(xs[0]).toFixed(1)},${baseY} L ${curvePts.join(' L ')} L ${xScale(xs[xs.length - 1]).toFixed(1)},${baseY} Z`;
  const linePath = `M ${curvePts.join(' L ')}`;

  // Sample rug ticks along baseline
  const rugSvg = points.map((p) => {
    const rx = xScale(p.value).toFixed(1);
    const stroke = p.is_active ? '#dc2626' : '#0072ce';
    const sw = p.is_active ? 2.0 : 1.1;
    return `<line x1="${rx}" y1="${baseY}" x2="${rx}" y2="${(padT + plotH - 6).toFixed(1)}" stroke="${stroke}" stroke-width="${sw}" opacity="${p.is_active ? 1 : 0.7}"><title>${escapeQcHtml(p.sample_name)}: ${escapeQcHtml(fmtVal(p.value))}</title></line>`;
  }).join('');

  // Clinical threshold floor line
  let threshSvg = '';
  if (threshold !== null && threshold !== undefined) {
    const tx = xScale(threshold).toFixed(1);
    threshSvg = `
      <line x1="${tx}" y1="${padT}" x2="${tx}" y2="${baseY}" stroke="#0d9488" stroke-width="1.1" stroke-dasharray="3,2"/>
      <text x="${tx}" y="${padT - 4}" text-anchor="middle" font-size="8" fill="#0f766e" font-weight="600">${escapeQcHtml(fmtVal(threshold))}</text>
    `;
  }

  // Active sample VERTICAL RED LINE
  let activeLineSvg = '';
  if (activeVal !== null && activeVal !== undefined) {
    const ax = xScale(activeVal).toFixed(1);
    activeLineSvg = `
      <line x1="${ax}" y1="${padT - 2}" x2="${ax}" y2="${(padT + plotH + 2).toFixed(1)}" stroke="#dc2626" stroke-width="2.1" stroke-dasharray="3.5,2"/>
      <polygon points="${ax},${padT - 1} ${Number(ax) - 3.5},${padT - 7} ${Number(ax) + 3.5},${padT - 7}" fill="#dc2626"/>
    `;
  }

  const percText = d.percentile !== null && d.percentile !== undefined
    ? `P${Math.round(d.percentile)} (#${d.rank}/${d.cohort_size})`
    : 'N/A';

  return `
    <div style="display:flex; justify-content:space-between; align-items:center; gap:0.35rem;">
      <span style="font-size:0.74rem; font-weight:700; color:#0b2545;">${escapeQcHtml(d.label)} Density</span>
      <span style="font-size:0.7rem; background:#fee2e2; color:#b91c1c; border:1px solid #fecaca; padding:0.06rem 0.4rem; border-radius:999px; font-weight:700;">
        ${escapeQcHtml(percText)}
      </span>
    </div>
    <svg viewBox="0 0 ${W} ${H}" style="width:100%; height:auto; display:block; background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px;">
      <defs>
        <linearGradient id="kdeFill_${escapeQcHtml(d.key)}" x1="0" y1="0" x2="0" y2="1">
          <stop offset="0%" stop-color="#0072ce" stop-opacity="0.32"/>
          <stop offset="100%" stop-color="#0072ce" stop-opacity="0.04"/>
        </linearGradient>
      </defs>
      <line x1="${padL}" y1="${baseY}" x2="${W - padR}" y2="${baseY}" stroke="#cbd5e1" stroke-width="1"/>
      <path d="${areaPath}" fill="url(#kdeFill_${escapeQcHtml(d.key)})"/>
      <path d="${linePath}" fill="none" stroke="#0072ce" stroke-width="1.8"/>
      ${threshSvg}
      ${rugSvg}
      ${activeLineSvg}
      <text x="${padL}" y="${H - 5}" font-size="8" fill="#64748b">${escapeQcHtml(fmtVal(Number(minV.toFixed(1))))}</text>
      <text x="${(W / 2).toFixed(1)}" y="${H - 5}" text-anchor="middle" font-size="8" fill="#475569">Med: ${escapeQcHtml(fmtVal(d.cohort_median))}</text>
      <text x="${W - padR}" y="${H - 5}" text-anchor="end" font-size="8" fill="#64748b">${escapeQcHtml(fmtVal(Number(maxV.toFixed(1))))}</text>
    </svg>
  `;
}

function renderChromDepthChart(chromDepth) {
  const container = document.getElementById('qcChromDepthContainer');
  const medBadge = document.getElementById('qcChromMedianBadge');
  if (!container) return;

  if (!chromDepth || !chromDepth.available || !chromDepth.chromosomes || chromDepth.chromosomes.length === 0) {
    if (medBadge) medBadge.textContent = 'Autosomal Median: N/A';
    container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; font-size: 0.84rem;">No <code>mosdepth.summary.txt</code> file available for this case.</div>';
    return;
  }

  const autoMed = chromDepth.autosomal_median || 0;
  if (medBadge) {
    medBadge.textContent = `Autosomal Median: ${autoMed.toFixed(1)}x (${chromDepth.source_file || 'mosdepth'})`;
  }

  // Exclude chrM from Y-axis max calculation so mitochondrial high depth (e.g. 500x) does not squash autosomes
  const chroms = chromDepth.chromosomes;
  const nuclearDepths = chroms.filter((c) => c.chrom !== 'chrM').map((c) => c.mean_depth);
  const yMax = Math.max(autoMed * 1.5, ...nuclearDepths, 10);

  const W = 960;
  const H = 200;
  const padL = 44;
  const padR = 16;
  const padT = 20;
  const padB = 34;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const step = plotW / chroms.length;
  const barW = Math.max(12, step * 0.68);
  const yScale = (val) => padT + plotH - (Math.min(val, yMax) / yMax) * plotH;

  const medY = yScale(autoMed).toFixed(1);
  const halfY = yScale(autoMed * 0.5).toFixed(1);

  const barsSvg = chroms.map((c, idx) => {
    const cx = padL + idx * step + (step - barW) / 2;
    const capped = Math.min(c.mean_depth, yMax);
    const by = yScale(capped);
    const bh = Math.max(2, padT + plotH - by);

    let fill = '#0072ce'; // Clínic Blue for autosomes
    if (c.chrom === 'chrX') fill = '#7c3aed';
    else if (c.chrom === 'chrY') fill = '#00a896';
    else if (c.chrom === 'chrM') fill = '#d97706';
    else if (c.norm_ratio !== null && (c.norm_ratio < 0.75 || c.norm_ratio > 1.25)) fill = '#dc2626';

    const label = c.chrom.replace(/^chr/, '');
    const capIndicator = c.mean_depth > yMax ? `<text x="${(cx + barW / 2).toFixed(1)}" y="${(by - 3).toFixed(1)}" text-anchor="middle" font-size="8.5" font-weight="700" fill="#b45309">${Math.round(c.mean_depth)}x</text>` : '';

    return `
      <g>
        <rect x="${cx.toFixed(1)}" y="${by.toFixed(1)}" width="${barW.toFixed(1)}" height="${bh.toFixed(1)}" rx="2.5" fill="${fill}" opacity="0.88">
          <title>${c.chrom}: ${c.mean_depth}x mean depth (norm ratio: ${c.norm_ratio !== null ? c.norm_ratio + 'x diploid' : 'N/A'})</title>
        </rect>
        ${capIndicator}
        <text x="${(cx + barW / 2).toFixed(1)}" y="${H - 12}" text-anchor="middle" font-size="10" font-weight="600" fill="#334155">${escapeQcHtml(label)}</text>
      </g>
    `;
  }).join('');

  container.innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" style="width:100%; min-width:680px; height:auto; display:block; background:#ffffff; border:1px solid #e2e8f0; border-radius:6px;">
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + plotH}" stroke="#cbd5e1" stroke-width="1"/>
      <line x1="${padL}" y1="${padT + plotH}" x2="${W - padR}" y2="${padT + plotH}" stroke="#cbd5e1" stroke-width="1"/>
      <line x1="${padL}" y1="${medY}" x2="${W - padR}" y2="${medY}" stroke="#0b2545" stroke-width="1.3" stroke-dasharray="5,3"/>
      <line x1="${padL}" y1="${halfY}" x2="${W - padR}" y2="${halfY}" stroke="#94a3b8" stroke-width="1" stroke-dasharray="3,3"/>
      <text x="${padL - 6}" y="${Number(medY) + 3}" text-anchor="end" font-size="9" font-weight="700" fill="#0b2545">${autoMed.toFixed(0)}x</text>
      <text x="${padL - 6}" y="${Number(halfY) + 3}" text-anchor="end" font-size="8.5" fill="#64748b">${(autoMed * 0.5).toFixed(0)}x</text>
      <text x="${padL - 6}" y="${padT + 4}" text-anchor="end" font-size="8.5" fill="#64748b">${yMax.toFixed(0)}x</text>
      <text x="${padL - 6}" y="${padT + plotH}" text-anchor="end" font-size="8.5" fill="#64748b">0x</text>
      ${barsSvg}
    </svg>
    <div style="display:flex; gap:1rem; flex-wrap:wrap; margin-top:0.45rem; font-size:0.74rem; color:#475569;">
      <span><span style="display:inline-block;width:10px;height:10px;background:#0072ce;border-radius:2px;margin-right:4px;"></span>Autosomes (1–22)</span>
      <span><span style="display:inline-block;width:10px;height:10px;background:#7c3aed;border-radius:2px;margin-right:4px;"></span>chrX</span>
      <span><span style="display:inline-block;width:10px;height:10px;background:#00a896;border-radius:2px;margin-right:4px;"></span>chrY</span>
      <span><span style="display:inline-block;width:10px;height:10px;background:#d97706;border-radius:2px;margin-right:4px;"></span>chrM (capped at axis max)</span>
      <span><span style="display:inline-block;width:10px;height:10px;background:#dc2626;border-radius:2px;margin-right:4px;"></span>Anomalous Autosomal Ratio (&lt;0.75x or &gt;1.25x)</span>
    </div>
  `;
}

function renderMultiHitGenes(multiHit) {
  const container = document.getElementById('qcMultiHitContainer');
  const badge = document.getElementById('qcMultiHitBadge');
  if (!container) return;

  const genes = (multiHit && multiHit.genes) || [];
  const total = (multiHit && multiHit.total_multi_hit_genes) || 0;
  if (badge) {
    badge.textContent = `${total} Multi-Hit ${total === 1 ? 'Gene' : 'Genes'} · ${multiHit.phased_compound_het_count || 0} Phased Pairs`;
  }

  if (genes.length === 0) {
    container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; font-size: 0.84rem;">No multi-hit or compound heterozygous candidate genes detected in this case.</div>';
    return;
  }

  const modColors = {
    SNV: 'background:#dbeafe; color:#1d4ed8; border:1px solid #93c5fd;',
    SV: 'background:#ede9fe; color:#6d28d9; border:1px solid #c4b5fd;',
    '5mC': 'background:#fef3c7; color:#b45309; border:1px solid #fcd34d;',
    STR: 'background:#fce7f3; color:#be185d; border:1px solid #f9a8d4;',
  };

  container.innerHTML = `
    <table class="clinic-table" style="font-size: 0.82rem;">
      <thead>
        <tr>
          <th>Gene</th>
          <th>Modalities</th>
          <th>Hit Configuration</th>
          <th>Evidence Breakdown</th>
          <th style="width: 110px;">Action</th>
        </tr>
      </thead>
      <tbody>
        ${genes.map((g) => {
          const mods = (g.modalities || []).map((m) => `<span class="badge" style="${modColors[m] || ''} font-size:0.7rem; margin-right:0.2rem;">${escapeQcHtml(m)}</span>`).join('');
          const evLines = [
            ...(g.snvs || []).map((x) => `<div><strong>SNV:</strong> ${escapeQcHtml(x.label)} ${x.haplotype ? `<span style="color:#0072ce;">[${escapeQcHtml(x.haplotype)}]</span>` : ''}</div>`),
            ...(g.svs || []).map((x) => `<div><strong>SV:</strong> ${escapeQcHtml(x.label)}</div>`),
            ...(g.methylation || []).map((x) => `<div><strong>5mC:</strong> ${escapeQcHtml(x.label)}</div>`),
            ...(g.repeats || []).map((x) => `<div><strong>STR:</strong> ${escapeQcHtml(x.label)}</div>`),
          ].join('');
          const hitBadgeStyle = g.priority === 1
            ? 'background:#fee2e2; color:#b91c1c; border:1px solid #fecaca;'
            : 'background:#fef9c3; color:#a16207; border:1px solid #fde047;';
          return `
            <tr>
              <td><strong style="color:#0b2545;">${escapeQcHtml(g.gene_symbol)}</strong><div style="font-size:0.72rem; color:#64748b; font-family:monospace;">${escapeQcHtml(g.chrom)}:${Number(g.pos || 0).toLocaleString()}</div></td>
              <td>${mods}</td>
              <td><span class="badge" style="${hitBadgeStyle} font-size:0.72rem;">${escapeQcHtml(g.hit_type)}</span></td>
              <td style="font-size:0.76rem; line-height:1.45;">${evLines}</td>
              <td>
                <button type="button" class="btn btn-secondary" style="padding:0.2rem 0.5rem; font-size:0.74rem;"
                        onclick="jumpToIgvLocus('${escapeQcHtml(g.chrom)}', ${Math.max(1, (g.pos || 10000) - 10000)}, ${(g.pos || 10000) + 10000}, '${escapeQcHtml(g.gene_symbol)}')">
                  <i class="fa-solid fa-magnifying-glass-location"></i> IGV
                </button>
              </td>
            </tr>
          `;
        }).join('')}
      </tbody>
    </table>
  `;
}

window._lastPanelCoverageData = null;

function exportCoverageLimitationToReport(titleLabel, limitationText, chrom, start, end) {
  if (typeof addVariantToClinicalReport === 'function') {
    addVariantToClinicalReport({
      id: `cov-lim-${Date.now()}`,
      type: 'COVERAGE_LIMITATION',
      gene_symbol: titleLabel,
      chrom: chrom || 'Panel-Wide',
      pos: start || 0,
      start: start || 0,
      end: end || 0,
      acmg_class: 'ISO 15189 Coverage Limitation',
      hgvs_p: 'Sequencing Depth Limitation',
      notes: limitationText,
      clinical_significance: limitationText,
    });
  } else if (typeof showToast === 'function') {
    showToast('Clinical Report module not ready.', 'warning');
  }
}

async function exportPanelCoverageLimitations(btnEl) {
  const d = window._lastPanelCoverageData;
  const sel = document.getElementById('qcPanelCoverageSelect');
  const panelId = sel ? sel.value : '';
  if (!AppState.activeCaseId || !panelId) return;

  const origHtml = btnEl ? btnEl.innerHTML : '';
  if (btnEl) {
    btnEl.disabled = true;
    btnEl.innerHTML = '<i class="fa-solid fa-spinner fa-spin"></i> Computing Low Exons...';
  }

  try {
    const res = await fetch(`/api/cases/${encodeURIComponent(AppState.activeCaseId)}/panel_coverage_limitations?panel_id=${encodeURIComponent(panelId)}`);
    const data = await res.json();
    if (!res.ok || !data.available) {
      throw new Error(data.message || `HTTP ${res.status}`);
    }
    const label = `${data.panel_name || (d && d.panel_name) || 'Virtual Panel'} (${data.panel_version || ''})`;
    exportCoverageLimitationToReport(label, data.limitation_text, 'Panel-Wide', 0, 0);
  } catch (err) {
    console.error('Failed to compute exon-level panel limitations:', err);
    if (typeof showToast === 'function') {
      showToast(`Error computing exon limitations: ${err.message}`, 'error');
    }
  } finally {
    if (btnEl) {
      btnEl.disabled = false;
      btnEl.innerHTML = origHtml || '<i class="fa-solid fa-file-medical"></i> Export Panel Limitations to Report';
    }
  }
}

async function toggleGeneExonCoverage(geneSymbol, btnEl) {
  const rowId = `exonRow_${geneSymbol.replace(/[^a-zA-Z0-9_]/g, '_')}`;
  const subRow = document.getElementById(rowId);
  if (!subRow) return;

  const isOpen = subRow.style.display !== 'none';
  if (isOpen) {
    subRow.style.display = 'none';
    if (btnEl) btnEl.innerHTML = '<i class="fa-solid fa-chevron-right"></i>';
    return;
  }

  subRow.style.display = 'table-row';
  if (btnEl) btnEl.innerHTML = '<i class="fa-solid fa-chevron-down"></i>';

  const contentCell = subRow.querySelector('.exon-detail-container');
  if (!contentCell || contentCell.dataset.loaded === '1') return;

  contentCell.innerHTML = `<div style="padding:0.75rem; color:#64748b; font-size:0.8rem;"><i class="fa-solid fa-spinner fa-spin"></i> Loading MANE Select / MANE Plus Clinical exon coverage for <strong>${escapeQcHtml(geneSymbol)}</strong>...</div>`;

  try {
    const res = await fetch(`/api/cases/${encodeURIComponent(AppState.activeCaseId)}/gene_exon_coverage?gene=${encodeURIComponent(geneSymbol)}`);
    const data = await res.json();
    if (!res.ok || !data.available || !data.transcripts || data.transcripts.length === 0) {
      contentCell.innerHTML = `<div style="padding:0.65rem; color:#b45309; font-size:0.8rem;">${escapeQcHtml(data.message || 'Exon-level coverage unavailable for this gene.')}</div>`;
      return;
    }

    contentCell.dataset.loaded = '1';
    contentCell.innerHTML = data.transcripts.map((tr, tIdx) => {
      const exons = tr.exons || [];
      const txTitle = `${tr.mane_type}: ${tr.transcript_id}` + (tr.refseq_id ? ` (${tr.refseq_id})` : '');
      const svgW = 760;
      const svgH = 54;
      const padX = 16;
      const tStart = tr.start || (exons.length ? Math.min(...exons.map((e) => e.start)) : 0);
      const tEnd = tr.end || (exons.length ? Math.max(...exons.map((e) => e.end)) : 1);
      const span = Math.max(1, tEnd - tStart);
      const xMap = (pos) => padX + ((pos - tStart) / span) * (svgW - padX * 2);

      const exRects = exons.map((ex) => {
        const x1 = xMap(ex.start);
        const x2 = xMap(ex.end);
        const w = Math.max(4, x2 - x1);
        let fill = '#16a34a';
        if (ex.qc_status.startsWith('Borderline')) fill = '#d97706';
        else if (ex.qc_status.startsWith('Low')) fill = '#dc2626';
        return `<rect x="${x1.toFixed(1)}" y="14" width="${w.toFixed(1)}" height="22" rx="1.5" fill="${fill}" stroke="#ffffff" stroke-width="0.6" style="cursor:pointer;" onclick="jumpToIgvLocus('${escapeQcHtml(data.chrom)}', ${Math.max(1, ex.start - 250)}, ${ex.end + 250}, '${escapeQcHtml(geneSymbol)} Exon ${ex.exon_number}')"><title>Exon ${ex.exon_number} (${ex.length} bp): ${ex.mean_depth}x mean, ${ex.pct_20x !== null ? ex.pct_20x + '%' : '-'} >=20x (${ex.qc_status})</title></rect>`;
      }).join('');

      const limEncoded = encodeURIComponent(tr.limitation_text || '');
      return `
        <div style="background:#f8fafc; border:1px solid #cbd5e1; border-radius:6px; padding:0.75rem; margin-bottom:${tIdx < data.transcripts.length - 1 ? '0.6rem' : '0'};">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:0.5rem; margin-bottom:0.45rem;">
            <div>
              <span class="badge" style="background:#dbeafe; color:#1d4ed8; border:1px solid #93c5fd; font-size:0.72rem;">${escapeQcHtml(txTitle)}</span>
              ${data.coverage_source ? `<span class="badge" style="background:#f0fdf4; color:#15803d; border:1px solid #bbf7d0; font-size:0.68rem; margin-left:0.3rem;">${escapeQcHtml(data.coverage_source)}</span>` : ''}
              <span style="font-size:0.74rem; color:#475569; margin-left:0.4rem;">${exons.length} exons · Strand: ${data.strand === -1 ? '− (3\'←5\')' : '+ (5\'→3\')'} · Pass: <strong>${tr.summary.pass_20x}</strong>, Borderline: <strong>${tr.summary.borderline}</strong>, Low: <strong style="color:#dc2626;">${tr.summary.low}</strong></span>
            </div>
            <button type="button" class="btn btn-secondary" style="padding:0.2rem 0.55rem; font-size:0.74rem; color:#0b2545;"
                    onclick="exportCoverageLimitationToReport('${escapeQcHtml(geneSymbol)} (${escapeQcHtml(tr.mane_type)})', decodeURIComponent('${limEncoded}'), '${escapeQcHtml(data.chrom)}', ${tStart}, ${tEnd})">
              <i class="fa-solid fa-file-medical"></i> Add Limitation to Report
            </button>
          </div>
          <svg viewBox="0 0 ${svgW} ${svgH}" style="width:100%; height:auto; display:block; background:#ffffff; border:1px solid #e2e8f0; border-radius:4px; margin-bottom:0.5rem;">
            <line x1="${padX}" y1="25" x2="${svgW - padX}" y2="25" stroke="#94a3b8" stroke-width="1.5"/>
            ${exRects}
            <text x="${padX}" y="49" font-size="9" fill="#64748b">${escapeQcHtml(data.chrom)}:${tStart.toLocaleString()}</text>
            <text x="${svgW / 2}" y="49" text-anchor="middle" font-size="9" fill="#475569">Click any exon to inspect in IGV (Green &ge;20x · Amber 15–20x · Red &lt;15x)</text>
            <text x="${svgW - padX}" y="49" text-anchor="end" font-size="9" fill="#64748b">${tEnd.toLocaleString()}</text>
          </svg>
          <div style="max-height:190px; overflow-y:auto;">
            <table class="clinic-table" style="font-size:0.76rem; margin:0;">
              <thead>
                <tr>
                  <th>Exon</th>
                  <th>Coordinates (GRCh38)</th>
                  <th>Length</th>
                  <th>Mean Depth</th>
                  <th>Min Depth</th>
                  <th>%&ge;20x</th>
                  <th>Status</th>
                  <th>IGV</th>
                </tr>
              </thead>
              <tbody>
                ${exons.map((ex) => {
                  let est = 'background:#dcfce7; color:#166534;';
                  if (ex.qc_status.startsWith('Borderline')) est = 'background:#fef3c7; color:#92400e;';
                  else if (ex.qc_status.startsWith('Low')) est = 'background:#fee2e2; color:#991b1b;';
                  return `
                    <tr>
                      <td><strong>Exon ${ex.exon_number}</strong></td>
                      <td style="font-family:monospace; color:#475569;">${escapeQcHtml(data.chrom)}:${ex.start.toLocaleString()}-${ex.end.toLocaleString()}</td>
                      <td>${ex.length} bp</td>
                      <td><strong>${ex.mean_depth.toFixed(1)}x</strong></td>
                      <td>${ex.min_depth.toFixed(1)}x</td>
                      <td>${ex.pct_20x !== null ? ex.pct_20x.toFixed(1) + '%' : '-'}</td>
                      <td><span class="badge" style="${est} font-size:0.68rem;">${escapeQcHtml(ex.qc_status)}</span></td>
                      <td><button type="button" class="btn btn-secondary" style="padding:0.12rem 0.35rem; font-size:0.68rem;" onclick="jumpToIgvLocus('${escapeQcHtml(data.chrom)}', ${Math.max(1, ex.start - 250)}, ${ex.end + 250}, '${escapeQcHtml(geneSymbol)} Exon ${ex.exon_number}')"><i class="fa-solid fa-eye"></i></button></td>
                    </tr>
                  `;
                }).join('')}
              </tbody>
            </table>
          </div>
        </div>
      `;
    }).join('');
  } catch (err) {
    contentCell.innerHTML = `<div style="padding:0.65rem; color:#dc2626; font-size:0.8rem;">Error loading exon coverage: ${escapeQcHtml(err.message)}</div>`;
  }
}

async function loadPanelCoverageAudit() {
  if (!AppState.activeCaseId) {
    if (typeof showToast === 'function') showToast('Please select an active case first.', 'warning');
    return;
  }
  const sel = document.getElementById('qcPanelCoverageSelect');
  const panelId = sel ? sel.value : '';
  const summaryEl = document.getElementById('qcPanelCoverageSummary');
  const container = document.getElementById('qcPanelCoverageContainer');
  if (!panelId) {
    if (summaryEl) summaryEl.style.display = 'none';
    if (container) container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; font-size: 0.84rem;">Select a Virtual Gene Panel above to compute per-gene clinical coverage.</div>';
    return;
  }

  if (container) {
    container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem;"><i class="fa-solid fa-spinner fa-spin"></i> Streaming <code>mosdepth</code> BED coverage across panel genes...</div>';
  }

  try {
    const res = await fetch(`/api/cases/${encodeURIComponent(AppState.activeCaseId)}/panel_coverage?panel_id=${encodeURIComponent(panelId)}`);
    const data = await res.json();
    if (!res.ok || data.status !== 'success') {
      throw new Error(data.message || `HTTP ${res.status}`);
    }

    if (!data.available) {
      if (summaryEl) summaryEl.style.display = 'none';
      if (container) {
        container.innerHTML = `<div style="text-align:center; color:#b45309; background:#fffbeb; border:1px solid #fde68a; border-radius:6px; padding:1rem; font-size:0.84rem;">${escapeQcHtml(data.message || 'mosdepth coverage tracks not available for this case.')}</div>`;
      }
      return;
    }

    window._lastPanelCoverageData = data;
    const s = data.summary || {};
    if (summaryEl) {
      summaryEl.style.display = 'flex';
      summaryEl.innerHTML = `
        <span class="badge" style="background:#f1f5f9; color:#334155; border:1px solid #cbd5e1;">Evaluated: <strong>${s.total || 0}</strong> genes</span>
        <span class="badge" style="background:#dcfce7; color:#166534; border:1px solid #86efac;"><i class="fa-solid fa-circle-check"></i> Pass (&ge;20x): <strong>${s.pass_20x || 0}</strong></span>
        <span class="badge" style="background:#fef3c7; color:#92400e; border:1px solid #fcd34d;"><i class="fa-solid fa-triangle-exclamation"></i> Borderline (15–20x): <strong>${s.borderline || 0}</strong></span>
        <span class="badge" style="background:#fee2e2; color:#991b1b; border:1px solid #fca5a5;"><i class="fa-solid fa-circle-xmark"></i> Low (&lt;15x): <strong>${s.low || 0}</strong></span>
        <button type="button" class="btn btn-secondary" style="margin-left:auto; padding:0.2rem 0.6rem; font-size:0.75rem;" onclick="exportPanelCoverageLimitations(this)">
          <i class="fa-solid fa-file-medical"></i> Export Panel Limitations to Report
        </button>
      `;
    }

    const genes = data.genes || [];
    if (genes.length === 0) {
      container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem;">No canonical GRCh38 coordinates resolved for this panel.</div>';
      return;
    }

    container.innerHTML = `
      <table class="clinic-table" style="font-size: 0.82rem;">
        <thead>
          <tr>
            <th style="width: 34px;"></th>
            <th>Gene</th>
            <th>Coordinates (GRCh38)</th>
            <th>Mean Depth</th>
            <th>Min Depth</th>
            <th>%&ge;15x</th>
            <th>%&ge;20x</th>
            <th>%&ge;30x</th>
            <th>ISO 15189 Status</th>
            <th>IGV</th>
          </tr>
        </thead>
        <tbody>
          ${genes.map((g) => {
            let stStyle = 'background:#dcfce7; color:#166534; border:1px solid #86efac;';
            if (g.qc_status.startsWith('Borderline')) stStyle = 'background:#fef3c7; color:#92400e; border:1px solid #fcd34d;';
            else if (g.qc_status.startsWith('Low')) stStyle = 'background:#fee2e2; color:#991b1b; border:1px solid #fca5a5;';
            const rowId = `exonRow_${g.gene_symbol.replace(/[^a-zA-Z0-9_]/g, '_')}`;
            return `
              <tr>
                <td>
                  <button type="button" class="btn btn-secondary" style="padding:0.12rem 0.35rem; font-size:0.7rem;" title="Expand MANE Select / Plus Clinical exon-level coverage"
                          onclick="toggleGeneExonCoverage('${escapeQcHtml(g.gene_symbol)}', this)">
                    <i class="fa-solid fa-chevron-right"></i>
                  </button>
                </td>
                <td><strong>${escapeQcHtml(g.gene_symbol)}</strong></td>
                <td style="font-family:monospace; font-size:0.75rem; color:#475569;">${escapeQcHtml(g.chrom)}:${Number(g.start).toLocaleString()}-${Number(g.end).toLocaleString()}</td>
                <td><strong>${g.mean_depth.toFixed(1)}x</strong></td>
                <td>${g.min_depth.toFixed(1)}x</td>
                <td>${g.pct_15x !== null ? g.pct_15x.toFixed(1) + '%' : '-'}</td>
                <td><strong>${g.pct_20x !== null ? g.pct_20x.toFixed(1) + '%' : '-'}</strong></td>
                <td>${g.pct_30x !== null ? g.pct_30x.toFixed(1) + '%' : '-'}</td>
                <td><span class="badge" style="${stStyle} font-size:0.72rem;">${escapeQcHtml(g.qc_status)}</span></td>
                <td>
                  <button type="button" class="btn btn-secondary" style="padding:0.18rem 0.45rem; font-size:0.72rem;"
                          onclick="jumpToIgvLocus('${escapeQcHtml(g.chrom)}', ${g.start}, ${g.end}, '${escapeQcHtml(g.gene_symbol)}')">
                    <i class="fa-solid fa-eye"></i>
                  </button>
                </td>
              </tr>
              <tr id="${rowId}" style="display:none; background:#ffffff;">
                <td colspan="10" class="exon-detail-container" style="padding:0.5rem 0.75rem;"></td>
              </tr>
            `;
          }).join('')}
        </tbody>
      </table>
    `;
  } catch (err) {
    console.error('Panel coverage audit failed:', err);
    if (container) {
      container.innerHTML = `<div style="text-align:center; color:#dc2626; padding:1rem;">Error auditing panel coverage: ${escapeQcHtml(err.message)}</div>`;
    }
  }
}

function renderCmrgPgxCards(loci) {
  const container = document.getElementById('qcCmrgPgxContainer');
  if (!container) return;

  if (!loci || loci.length === 0) {
    container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; grid-column: 1 / -1;">No CMRG/PGx summary available.</div>';
    return;
  }

  container.innerHTML = loci.map((l) => {
    const pathBadge = l.pathogenic_snv_count > 0
      ? `<span class="badge" style="background:#fee2e2; color:#b91c1c; border:1px solid #fecaca; font-size:0.7rem;">${l.pathogenic_snv_count} P/LP SNV</span>`
      : `<span class="badge" style="background:#f1f5f9; color:#334155; border:1px solid #cbd5e1; font-size:0.7rem;">${l.snv_count} SNVs (${l.phased_snv_count} phased)</span>`;
    const svBadge = l.sv_count > 0
      ? `<span class="badge" style="background:#ede9fe; color:#6d28d9; border:1px solid #c4b5fd; font-size:0.7rem;">${l.sv_count} SV (${escapeQcHtml(l.sv_types)})</span>`
      : `<span class="badge" style="background:#f8fafc; color:#64748b; border:1px solid #e2e8f0; font-size:0.7rem;">0 SVs</span>`;
    const methBadge = l.methylation_pct !== null && l.methylation_pct !== undefined
      ? `<span class="badge" style="background:#fef3c7; color:#b45309; border:1px solid #fcd34d; font-size:0.7rem;">5mC: ${Number(l.methylation_pct).toFixed(1)}%</span>`
      : '';
    const repBadge = l.repeat_summary
      ? `<span class="badge" style="background:#fce7f3; color:#be185d; border:1px solid #f9a8d4; font-size:0.7rem;">STR: ${escapeQcHtml(l.repeat_summary)}</span>`
      : '';

    return `
      <div class="qc-cmrg-card">
        <div style="display:flex; justify-content:space-between; align-items:flex-start; gap:0.4rem;">
          <div>
            <strong style="font-size:0.95rem; color:#0b2545;">${escapeQcHtml(l.gene)}</strong>
            <div style="font-size:0.72rem; color:#6d28d9; font-weight:600;">${escapeQcHtml(l.category)}</div>
          </div>
          <button type="button" class="btn btn-secondary" style="padding:0.2rem 0.5rem; font-size:0.72rem;"
                  onclick="jumpToIgvLocus('${escapeQcHtml(l.chrom)}', ${l.start}, ${l.end}, '${escapeQcHtml(l.gene)}')">
            <i class="fa-solid fa-magnifying-glass-location"></i> IGV
          </button>
        </div>
        <div style="font-size:0.74rem; color:#475569; line-height:1.35;">${escapeQcHtml(l.clinical_focus)}</div>
        <div style="display:flex; flex-wrap:wrap; gap:0.3rem; margin-top:auto; padding-top:0.25rem;">
          ${pathBadge}
          ${svBadge}
          ${methBadge}
          ${repBadge}
        </div>
      </div>
    `;
  }).join('');
}

window.loadQcAnalytics = loadQcAnalytics;
window.loadPanelCoverageAudit = loadPanelCoverageAudit;
window.jumpToIgvLocus = jumpToIgvLocus;
window.selectYieldDepthMetric = selectYieldDepthMetric;
window.toggleGeneExonCoverage = toggleGeneExonCoverage;
window.exportPanelCoverageLimitations = exportPanelCoverageLimitations;
window.exportCoverageLimitationToReport = exportCoverageLimitationToReport;
