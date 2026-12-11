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
  if (typeof switchView === 'function') {
    switchView('locus-view');
  }
  const c = chrom && chrom.startsWith('chr') ? chrom : (chrom ? `chr${chrom}` : 'chr17');
  const s = Math.max(1, Number(start) || 1);
  const e = Math.max(s + 2000, Number(end) || (s + 20000));
  const cInput = document.getElementById('locusChrom');
  const sInput = document.getElementById('locusStart');
  const eInput = document.getElementById('locusEnd');
  if (cInput) cInput.value = c;
  if (sInput) sInput.value = s;
  if (eInput) eInput.value = e;
  if (typeof initNativeIgv === 'function') {
    initNativeIgv();
  } else if (typeof initIgvBrowser === 'function') {
    initIgvBrowser();
  }
  if (typeof showToast === 'function') {
    showToast(`Opened ${label || `${c}:${s.toLocaleString()}-${e.toLocaleString()}`} in Multi-Track IGV`, 'info');
  }
}

async function loadQcAnalytics(caseId) {
  if (!caseId) return;
  const requestedCaseId = caseId;

  const cohortBox = document.getElementById('qcCohortDistributionsContainer');
  const chromBox = document.getElementById('qcChromDepthContainer');
  const multiHitBox = document.getElementById('qcMultiHitContainer');
  const cmrgBox = document.getElementById('qcCmrgPgxContainer');

  if (cohortBox) {
    cohortBox.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; grid-column: 1 / -1;"><i class="fa-solid fa-spinner fa-spin"></i> Computing cohort QC distributions &amp; EPI2ME analytics...</div>';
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
    if (cohortBox) {
      cohortBox.innerHTML = '<div style="text-align: center; color: #dc2626; padding: 1rem; grid-column: 1 / -1;">Error loading QC analytics.</div>';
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
  const container = document.getElementById('qcCohortDistributionsContainer');
  const badge = document.getElementById('qcCohortCountBadge');
  if (!container) return;

  const totalCases = cohortQc.total_cases_in_db || 0;
  if (badge) {
    badge.textContent = `Cohort: ${totalCases} ${totalCases === 1 ? 'case' : 'cases'} in DB`;
  }

  const dists = cohortQc.distributions || [];
  if (dists.length === 0) {
    container.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.25rem; grid-column: 1 / -1;">No cohort QC metrics available.</div>';
    return;
  }

  container.innerHTML = dists.map((d) => buildCohortDistributionCardSvg(d)).join('');
}

function buildCohortDistributionCardSvg(d) {
  const points = d.points || [];
  const activeVal = d.active_value;
  const threshold = d.threshold;
  const unit = d.unit || '';

  const fmtVal = (v) => {
    if (v === null || v === undefined) return 'N/A';
    if (d.key === 'n50') return `${(v / 1000).toFixed(1)} kb`;
    return `${v}${unit === 'Q' ? '' : unit}`;
  };

  if (points.length === 0 && activeVal === null) {
    return `
      <div class="qc-dist-card">
        <div style="display:flex; justify-content:space-between; align-items:center;">
          <strong style="font-size:0.84rem; color:#0b2545;">${escapeQcHtml(d.label)}</strong>
          <span style="font-size:0.75rem; color:#94a3b8;">No data</span>
        </div>
        <div style="font-size:0.76rem; color:#64748b; padding:1rem 0; text-align:center;">Not available for this cohort</div>
      </div>
    `;
  }

  const allVals = points.map((p) => p.value);
  if (threshold !== null && threshold !== undefined) allVals.push(threshold);
  if (activeVal !== null && activeVal !== undefined) allVals.push(activeVal);

  let minV = Math.min(...allVals);
  let maxV = Math.max(...allVals);
  if (minV === maxV) {
    minV = Math.max(0, minV * 0.7);
    maxV = maxV * 1.3 + 1;
  } else {
    const pad = (maxV - minV) * 0.14;
    minV = Math.max(0, minV - pad);
    maxV = maxV + pad;
  }

  const W = 320;
  const H = 112;
  const padL = 16;
  const padR = 16;
  const padT = 18;
  const padB = 24;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const xScale = (val) => padL + ((val - minV) / (maxV - minV)) * plotW;

  // Build 10-bin histogram for cohort distribution
  const numBins = 10;
  const binW = (maxV - minV) / numBins;
  const bins = new Array(numBins).fill(0);
  points.forEach((p) => {
    let idx = Math.floor((p.value - minV) / binW);
    if (idx < 0) idx = 0;
    if (idx >= numBins) idx = numBins - 1;
    bins[idx]++;
  });
  const maxBin = Math.max(1, ...bins);

  const barSvg = bins.map((cnt, i) => {
    if (cnt === 0) return '';
    const bx = padL + (i / numBins) * plotW + 1;
    const bw = Math.max(3, (plotW / numBins) - 2);
    const bh = (cnt / maxBin) * (plotH * 0.72);
    const by = padT + plotH - bh;
    return `<rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${bw.toFixed(1)}" height="${bh.toFixed(1)}" rx="2" fill="#bfdbfe" stroke="#60a5fa" stroke-width="0.6" opacity="0.85"><title>${cnt} sample(s) in bin</title></rect>`;
  }).join('');

  // Individual cohort sample dots along baseline
  const dotsSvg = points.map((p) => {
    const cx = xScale(p.value).toFixed(1);
    const cy = (padT + plotH - 5).toFixed(1);
    const fill = p.is_active ? '#dc2626' : '#0072ce';
    const r = p.is_active ? 4.5 : 3;
    return `<circle cx="${cx}" cy="${cy}" r="${r}" fill="${fill}" stroke="#ffffff" stroke-width="1"><title>${escapeQcHtml(p.sample_name)}: ${escapeQcHtml(fmtVal(p.value))}</title></circle>`;
  }).join('');

  // Clinical threshold line (teal/slate dashed)
  let threshSvg = '';
  if (threshold !== null && threshold !== undefined) {
    const tx = xScale(threshold).toFixed(1);
    threshSvg = `
      <line x1="${tx}" y1="${padT}" x2="${tx}" y2="${padT + plotH}" stroke="#0d9488" stroke-width="1.2" stroke-dasharray="3,2"/>
      <text x="${tx}" y="${padT - 4}" text-anchor="middle" font-size="8.5" fill="#0f766e" font-weight="600">${escapeQcHtml(fmtVal(threshold))} floor</text>
    `;
  }

  // Active sample VERTICAL RED LINE
  let activeLineSvg = '';
  if (activeVal !== null && activeVal !== undefined) {
    const ax = xScale(activeVal).toFixed(1);
    activeLineSvg = `
      <line x1="${ax}" y1="${padT - 2}" x2="${ax}" y2="${padT + plotH + 2}" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="4,2"/>
      <polygon points="${ax},${padT - 2} ${Number(ax) - 4},${padT - 8} ${Number(ax) + 4},${padT - 8}" fill="#dc2626"/>
    `;
  }

  const percText = d.percentile !== null && d.percentile !== undefined
    ? `P${Math.round(d.percentile)} (#${d.rank}/${d.cohort_size})`
    : 'N/A';

  const passStatus = activeVal !== null && threshold !== null
    ? (activeVal >= threshold ? '<span style="color:#059669; font-weight:700;">PASS</span>' : '<span style="color:#dc2626; font-weight:700;">LOW</span>')
    : '';

  return `
    <div class="qc-dist-card">
      <div style="display:flex; justify-content:space-between; align-items:center; gap:0.4rem;">
        <strong style="font-size:0.84rem; color:#0b2545;">${escapeQcHtml(d.label)}</strong>
        <span style="font-size:0.74rem; background:#fee2e2; color:#b91c1c; border:1px solid #fecaca; padding:0.1rem 0.45rem; border-radius:999px; font-weight:700;">
          ${escapeQcHtml(fmtVal(activeVal))} · ${escapeQcHtml(percText)}
        </span>
      </div>
      <svg viewBox="0 0 ${W} ${H}" style="width:100%; height:auto; display:block; background:#ffffff; border:1px solid #e2e8f0; border-radius:6px;">
        <line x1="${padL}" y1="${padT + plotH}" x2="${W - padR}" y2="${padT + plotH}" stroke="#cbd5e1" stroke-width="1"/>
        ${barSvg}
        ${threshSvg}
        ${dotsSvg}
        ${activeLineSvg}
        <text x="${padL}" y="${H - 6}" font-size="8.5" fill="#64748b">${escapeQcHtml(fmtVal(Number(minV.toFixed(1))))}</text>
        <text x="${(W / 2).toFixed(1)}" y="${H - 6}" text-anchor="middle" font-size="8.5" fill="#475569">Median: ${escapeQcHtml(fmtVal(d.cohort_median))}</text>
        <text x="${W - padR}" y="${H - 6}" text-anchor="end" font-size="8.5" fill="#64748b">${escapeQcHtml(fmtVal(Number(maxV.toFixed(1))))}</text>
      </svg>
      <div style="display:flex; justify-content:space-between; font-size:0.72rem; color:#64748b;">
        <span>${escapeQcHtml(d.threshold_label || '')}</span>
        <span>${passStatus}</span>
      </div>
    </div>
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

    const s = data.summary || {};
    if (summaryEl) {
      summaryEl.style.display = 'flex';
      summaryEl.innerHTML = `
        <span class="badge" style="background:#f1f5f9; color:#334155; border:1px solid #cbd5e1;">Evaluated: <strong>${s.total || 0}</strong> genes</span>
        <span class="badge" style="background:#dcfce7; color:#166534; border:1px solid #86efac;"><i class="fa-solid fa-circle-check"></i> Pass (&ge;20x): <strong>${s.pass_20x || 0}</strong></span>
        <span class="badge" style="background:#fef3c7; color:#92400e; border:1px solid #fcd34d;"><i class="fa-solid fa-triangle-exclamation"></i> Borderline (15–20x): <strong>${s.borderline || 0}</strong></span>
        <span class="badge" style="background:#fee2e2; color:#991b1b; border:1px solid #fca5a5;"><i class="fa-solid fa-circle-xmark"></i> Low (&lt;15x): <strong>${s.low || 0}</strong></span>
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
            return `
              <tr>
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
