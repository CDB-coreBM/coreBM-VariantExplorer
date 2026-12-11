// DNA Methylation Explorer Module with Methylartist Studio Integration
let methData = [];
let currentMethylartistSvg = '';
let methShowCuratedSentinel = false;

window.resetMethylationCache = function() {
  methData = [];
  currentMethylartistSvg = '';
  methShowCuratedSentinel = false;
  const container = document.getElementById('methylartistContainer');
  if (container) {
    container.innerHTML = '<div style="color: #64748b; text-align: center; padding: 3rem;">Select a methylation region to render authentic 5mC epigenetic tracks.</div>';
  }
};

window.loadCuratedSentinelMethylation = function() {
  methShowCuratedSentinel = true;
  loadMethylationRegions();
};

async function loadMethylationRegions() {
  if (!AppState.activeCaseId) {
    const tbody = document.getElementById('methTableBody');
    if (tbody) {
      tbody.innerHTML = '<tr><td colspan="9" style="text-align: center; color: var(--text-muted); padding: 3rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case from the header dropdown or ingest a new sample.</td></tr>';
    }
    const container = document.getElementById('methylartistContainer');
    if (container) {
      container.innerHTML = '<div style="color: #94a3b8; text-align: center; padding: 4rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case to view authentic 5mC epigenetic plots.</div>';
    }
    return;
  }

  const pEl = document.getElementById('methPanelFilter');
  const gEl = document.getElementById('methGeneFilter');
  const tEl = document.getElementById('methTargetFilter');
  const mEl = document.getElementById('methMinPercentFilter');
  const aEl = document.getElementById('methAsmOnlyFilter');

  const panelId = (pEl && pEl.value) || '';
  const gene = (gEl && gEl.value.trim()) || '';
  const target = (tEl && tEl.value) || '';
  const minPercent = (mEl && mEl.value) || '';
  const asmOnly = (aEl && aEl.checked) ? 'true' : 'false';

  const requestedCaseId = AppState.activeCaseId;
  const params = new URLSearchParams({
    case_id: requestedCaseId,
    gene: gene || target,
    min_percent: minPercent,
    asm_only: asmOnly,
  });
  if (panelId) params.append('panel_id', panelId);
  const hpoIds = typeof getSelectedHpoIds === 'function' ? getSelectedHpoIds('meth') : [];
  if (hpoIds.length > 0) params.append('hpo_ids', hpoIds.join(','));

  const tbody = document.getElementById('methTableBody');
  if (tbody) {
    tbody.innerHTML = '<tr><td colspan="9" style="text-align: center; color: var(--text-muted); padding: 2rem;"><div class="spinner" style="margin: 0 auto 0.5rem auto;"></div>Loading DNA methylation data...</td></tr>';
  }

  try {
    const res = await fetch(`/api/methylation?${params.toString()}`);
    if (AppState.activeCaseId !== requestedCaseId) return;
    const result = await res.json();
    if (AppState.activeCaseId !== requestedCaseId) return;
    methData = result.regions || result.methylation_regions || [];
    const gw = result.genome_summary || null;

    const scopeEl = document.getElementById('methGenomeScopeLabel');
    if (scopeEl) {
      scopeEl.textContent = gw
        ? `Whole-Genome modkit 5mC (${Number(gw.total_loci).toLocaleString()} CpGs)`
        : (result.has_live_bedmethyl ? 'Whole-Genome modkit 5mC (Live Tabix Indexed)' : 'Ingested Clinical Methylation Regions');
    }

    const hasExplicitSelection = Boolean(panelId || gene || target || minPercent || asmOnly === 'true' || hpoIds.length > 0 || methShowCuratedSentinel);
    const methTotalEl = document.getElementById('methSummaryTotal');

    // Before the user selects a panel, gene list, or genomic interval:
    // 1. Show the TRUE genome-wide 5mC classification summary (all Hyper/Intermediate/Low/ASM across the genome)
    // 2. Show the clean prompt card in the table (never auto-dumping the 16 curated sentinel rows)
    if (!hasExplicitSelection) {
      if (gw) {
        updateMethStatsFromGenomeSummary(gw);
        if (methTotalEl) methTotalEl.textContent = `${Number(gw.total_loci).toLocaleString()} CpGs`;
        if (typeof window.updateSidebarBadgeCount === 'function') {
          window.updateSidebarBadgeCount('meth', gw.total_loci, false);
        }
      } else {
        updateMethStats(methData);
        if (methTotalEl) methTotalEl.textContent = methData.length.toLocaleString();
        if (typeof window.updateSidebarBadgeCount === 'function') {
          window.updateSidebarBadgeCount('meth', methData.length, false);
        }
      }

      if (tbody) {
        const totalLabel = gw
          ? `<strong>${Number(gw.total_loci).toLocaleString()}</strong> genome-wide 5mC CpG sites (Mean 5mC: <strong>${Number(gw.global_mean_5mc).toFixed(1)}%</strong>)`
          : `<strong>${methData.length.toLocaleString()}</strong> methylation regions`;
        tbody.innerHTML = `
          <tr>
            <td colspan="9" style="text-align: center; padding: 3rem 1.5rem; color: #334155; background: #f8fafc;">
              <i class="fa-solid fa-sliders" style="font-size: 2.1rem; color: #0284c7; margin-bottom: 0.75rem; display: block;"></i>
              <div style="font-size: 1.05rem; font-weight: 700; color: #0b2545; margin-bottom: 0.45rem;">
                Select a Virtual Gene Panel, Gene List, or Genomic Region
              </div>
              <p style="font-size: 0.85rem; color: #475569; max-width: 660px; margin: 0 auto 1.15rem auto; line-height: 1.55;">
                The summary banner above shows the genome-wide 5mC classification across ${totalLabel}.
                Choose a <strong>Virtual Gene Panel</strong>, enter one or more genes (e.g. <code>BRCA1, BRCA2, PALB2</code>), or specify a genomic interval (<code>chr17:7668000-7688000</code>) above to evaluate and narrow the table to those loci.
              </p>
              <button type="button" class="btn btn-secondary" onclick="loadCuratedSentinelMethylation()">
                <i class="fa-solid fa-star"></i> Load ${methData.length} Curated Clinical Sentinel Loci (Optional)
              </button>
            </td>
          </tr>
        `;
      }
    } else {
      updateMethStats(methData);
      if (methTotalEl) methTotalEl.textContent = `${methData.length.toLocaleString()} loci`;
      if (typeof window.updateSidebarBadgeCount === 'function') {
        window.updateSidebarBadgeCount('meth', methData.length, true);
      }
      renderMethTable(methData);
    }

    // If methylartist is empty or newly loaded, load the first gene or preset; otherwise clear stale plot
    if (methData.length > 0) {
      const gInputEl = document.getElementById('maGeneInput');
      const activeGene = gInputEl ? gInputEl.value.trim() : '';
      const matching = methData.find((m) => m.gene_symbol === activeGene) || methData[0];
      loadMethylartistPlot(matching.gene_symbol, matching.chrom, matching.start, matching.end);
    } else {
      currentMethylartistSvg = '';
      const container = document.getElementById('methylartistContainer');
      if (container) {
        container.innerHTML = '<div style="color: #94a3b8; text-align: center; padding: 3rem;">No sequenced methylation regions found for this case with the current filters.</div>';
      }
    }
  } catch (err) {
    console.error('Error fetching methylation:', err);
    if (tbody) {
      tbody.innerHTML = '<tr><td colspan="9" style="text-align: center; color: var(--badge-pathogenic); padding: 2rem;">Error loading methylation data</td></tr>';
    }
  }
}

function renderMethTable(regions) {
  const tbody = document.getElementById('methTableBody');
  if (!tbody) return;
  if (!regions || regions.length === 0) {
    tbody.innerHTML = '<tr><td colspan="9" style="text-align: center; color: var(--text-muted); padding: 2rem;">No methylation regions match the filter criteria.</td></tr>';
    return;
  }

  tbody.innerHTML = regions.map((r) => {
    const pctVal = r.percent_modified !== null && r.percent_modified !== undefined ? r.percent_modified : (r.mean_methylated_pct || 0);
    const methPercent = pctVal.toFixed(1);
    
    let methBadge = `<span class="badge badge-benign">${methPercent}% 5mC</span>`;
    if (pctVal >= 60.0) {
      methBadge = `<span class="badge badge-pathogenic">${methPercent}% Hypermethylated</span>`;
    } else if (pctVal >= 25.0) {
      methBadge = `<span class="badge badge-likely-path">${methPercent}% Intermediate</span>`;
    }

    const isAsm = r.is_asm === 1 || r.is_allele_specific;
    const asmBadge = isAsm 
      ? '<span class="badge badge-tier-2"><i class="fa-solid fa-code-branch"></i> ASM Confirmed</span>'
      : '<span style="color: #94a3b8;">Biallelic</span>';

    const covVal = r.n_valid_cov || r.mean_valid_coverage || 0;
    const notesCpgMatch = (r.notes || '').match(/across\s+(\d+)\s+CpGs/i);
    const cpgCountDisplay = notesCpgMatch
      ? `${Number(notesCpgMatch[1]).toLocaleString()} CpGs`
      : ((r.n_mod || 0) + (r.n_canonical || 0) > 0 ? `${((r.n_mod || 0) + (r.n_canonical || 0)).toLocaleString()} calls` : '-');

    return `
      <tr onclick="selectMethRegion('${r.gene_symbol}', '${r.chrom}', ${r.start}, ${r.end}, '${r.id}')" style="cursor: pointer;">
        <td><strong>${r.gene_symbol || r.name || '-'}</strong></td>
        <td><span style="font-family: monospace; font-size: 0.8rem;">${r.chrom}:${r.start.toLocaleString()}-${r.end.toLocaleString()}</span></td>
        <td><span class="badge badge-tier-4">${r.region_type || 'Promoter CpG'}</span></td>
        <td>${methBadge}</td>
        <td>${cpgCountDisplay}</td>
        <td>${covVal ? covVal.toFixed(1) : 0}x</td>
        <td><span style="font-size: 0.82rem;">${r.clinical_significance || 'Epigenetic biomarker'}</span></td>
        <td>${asmBadge}</td>
        <td>
          <button class="btn btn-teal" style="padding: 0.2rem 0.45rem; font-size: 0.75rem;" onclick="event.stopPropagation(); selectMethRegion('${r.gene_symbol}', '${r.chrom}', ${r.start}, ${r.end}, '${r.id}')" title="Inspect in Methylartist Studio">
            <i class="fa-solid fa-paintbrush"></i> Studio
          </button>
          <button class="btn btn-secondary" style="padding: 0.2rem 0.45rem; font-size: 0.75rem;" onclick="event.stopPropagation(); inspectMethInLocusTrack('${r.chrom}', ${r.start}, ${r.end})" title="Inspect in Multi-Track Locus (IGV)">
            <i class="fa-solid fa-magnifying-glass-location"></i> IGV
          </button>
          ${(typeof isVariantInReport === 'function' && isVariantInReport(r))
            ? `<button class="btn btn-secondary" style="padding: 0.2rem 0.45rem; font-size: 0.75rem; opacity: 0.85; cursor: not-allowed; color: #10b981;" disabled title="Already included in clinical report"><i class="fa-solid fa-check"></i> Included</button>`
            : `<button class="btn btn-primary" style="padding: 0.2rem 0.45rem; font-size: 0.75rem;" onclick="event.stopPropagation(); addMethToReport('${r.id}')" title="Add to Clinical Report"><i class="fa-solid fa-file-circle-plus"></i> Add</button>`
          }
        </td>
      </tr>
    `;
  }).join('');
}

function switchMethViewMode(mode) {
  const tableSec = document.getElementById('methTableSection');
  const studioSec = document.getElementById('methStudioSection');
  const tableBtn = document.getElementById('methViewTableBtn');
  const studioBtn = document.getElementById('methViewStudioBtn');

  if (mode === 'studio') {
    if (studioSec) studioSec.style.display = 'block';
    if (tableSec) tableSec.style.display = 'none';
    if (studioBtn) studioBtn.className = 'btn btn-primary';
    if (tableBtn) tableBtn.className = 'btn btn-secondary';
  } else {
    if (studioSec) studioSec.style.display = 'none';
    if (tableSec) tableSec.style.display = 'block';
    if (studioBtn) studioBtn.className = 'btn btn-secondary';
    if (tableBtn) tableBtn.className = 'btn btn-primary';
  }
}

function selectMethRegion(gene, chrom, start, end, id) {
  switchMethViewMode('studio');
  loadMethylartistPlot(gene, chrom, start, end);
  const studio = document.getElementById('methylartistContainer');
  if (studio) {
    studio.scrollIntoView({ behavior: 'smooth', block: 'nearest' });
  }
}

function inspectMethInLocusTrack(chrom, start, end) {
  if (typeof window.jumpToLocusRange === 'function') {
    window.jumpToLocusRange(chrom, start, end);
  } else if (typeof window.jumpToLocus === 'function') {
    window.jumpToLocus(chrom, Math.round((Number(start) + Number(end)) / 2));
  } else if (typeof switchView === 'function') {
    switchView('locus-view');
  }
}

window.addMethToReport = function(regionId) {
  const r = methData.find(item => String(item.id) === String(regionId));
  if (!r) {
    if (typeof showToast === 'function') showToast('Methylation region not found', 'warning');
    return;
  }
  if (typeof addVariantToClinicalReport === 'function') {
    addVariantToClinicalReport(r);
    renderMethTable(methData);
  }
};

async function loadMethylartistPlot(gene, chrom, start, end) {
  const container = document.getElementById('methylartistContainer');
  if (!container) return;

  if (!AppState.activeCaseId) {
    container.innerHTML = '<div style="color: #94a3b8; text-align: center; padding: 3rem;">Please select an active clinical case to render methylation plots.</div>';
    return;
  }

  const gInput = document.getElementById('maGeneInput');
  const cInput = document.getElementById('maChromInput');
  const sInput = document.getElementById('maStartInput');
  const eInput = document.getElementById('maEndInput');

  if (gInput && gene !== undefined && gene !== null) gInput.value = gene;
  if (cInput && chrom !== undefined && chrom !== null) cInput.value = chrom;
  if (sInput && start !== undefined && start !== null) sInput.value = start;
  if (eInput && end !== undefined && end !== null) eInput.value = end;

  const currentGene = (gInput ? gInput.value.trim() : (gene || '')).trim();
  const currentChrom = (cInput ? cInput.value.trim() : (chrom || '')).trim();
  const currentStart = (sInput ? sInput.value.trim() : (start || '')).toString().trim();
  const currentEnd = (eInput ? eInput.value.trim() : (end || '')).toString().trim();

  if (!currentGene && !currentChrom) {
    container.innerHTML = '<div style="color: #94a3b8; text-align: center; padding: 3rem;">Please enter a gene symbol or chromosome coordinates to render epigenetic plot.</div>';
    return;
  }

  const displayTarget = currentGene || `${currentChrom}:${Number(currentStart).toLocaleString()}-${Number(currentEnd).toLocaleString()}`;
  container.innerHTML = `
    <div style="color: #94a3b8; text-align: center; padding: 3rem;">
      <div class="spinner" style="margin: 0 auto 0.75rem auto;"></div>
      Querying verified 5mC calls for <strong>${displayTarget}</strong>...
    </div>
  `;

  try {
    const params = new URLSearchParams({
      case_id: AppState.activeCaseId
    });
    if (currentGene) params.append('gene', currentGene);
    if (currentChrom) params.append('chrom', currentChrom);
    if (currentStart) params.append('start', currentStart);
    if (currentEnd) params.append('end', currentEnd);

    const res = await fetch(`/api/methylation/methylartist?${params.toString()}`);
    if (!res.ok) {
      let errText = 'No authentic methylation data found.';
      try {
        const errJson = await res.json();
        if (errJson && errJson.message) errText = errJson.message;
      } catch (_) {}
      throw new Error(errText);
    }
    const svgText = await res.text();
    currentMethylartistSvg = svgText;
    container.innerHTML = svgText;
  } catch (err) {
    console.warn('Methylartist plot rendering notice:', err);
    container.innerHTML = `
      <div style="background: #fef2f2; border: 1px solid #fecaca; border-radius: 8px; padding: 2.25rem 1.5rem; text-align: center; color: #1e293b; max-width: 650px; margin: 2rem auto; box-shadow: 0 4px 12px rgba(15,23,42,0.08);">
        <div style="width: 50px; height: 50px; line-height: 50px; border-radius: 50%; background: #fee2e2; color: #dc2626; font-size: 1.5rem; margin: 0 auto 1rem auto;">
          <i class="fa-solid fa-triangle-exclamation"></i>
        </div>
        <h4 style="margin: 0 0 0.5rem 0; font-size: 1.1rem; color: #991b1b;">No Methylation Data for "${displayTarget}"</h4>
        <p style="font-size: 0.85rem; color: #475569; margin-bottom: 1.25rem; line-height: 1.5;">
          ${err.message || 'No authentic methylation records found.'}<br>
          <strong style="color: #0f172a;">Zero Simulation Policy:</strong> Only verified sequenced loci with Dorado / modkit bedMethyl calls are plotted.
        </p>
        <div style="font-size: 0.8rem; color: #64748b; margin-bottom: 0.75rem;">Select an authentic sequenced clinical locus:</div>
        <div style="display: flex; gap: 0.5rem; justify-content: center; flex-wrap: wrap;">
          <button class="btn btn-secondary" onclick="loadMethylartistPreset('MLH1', 'chr3', 36993100, 36993600)">MLH1</button>
          <button class="btn btn-secondary" onclick="loadMethylartistPreset('TP53', 'chr17', 7676000, 7676600)">TP53</button>
          <button class="btn btn-secondary" onclick="loadMethylartistPreset('H19/IGF2', 'chr11', 1977700, 1982700)">H19/IGF2 (ASM)</button>
          <button class="btn btn-secondary" onclick="loadMethylartistPreset('MGMT', 'chr10', 129467200, 129467500)">MGMT</button>
          <button class="btn btn-secondary" onclick="loadMethylartistPreset('CYP2D6', 'chr22', 42125000, 42125800)">CYP2D6</button>
        </div>
      </div>
    `;
  }
}

function loadMethylartistPreset(gene, chrom, start, end) {
  switchMethViewMode('studio');
  loadMethylartistPlot(gene, chrom, start, end);
}

function downloadMethylartistSvg() {
  if (!currentMethylartistSvg) {
    showToast('No methylartist plot rendered yet to download', 'warning');
    return;
  }
  const maGInput = document.getElementById('maGeneInput');
  const gene = (maGInput && maGInput.value) || 'locus';
  const blob = new Blob([currentMethylartistSvg], { type: 'image/svg+xml' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = `methylartist_${gene}_5mC_epigenetics.svg`;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
  showToast(`Downloaded methylartist SVG for ${gene}`, 'success');
}

function zoomMethylartist(factor) {
  const sInput = document.getElementById('maStartInput');
  const eInput = document.getElementById('maEndInput');
  if (!sInput || !eInput) return;

  const start = parseInt(sInput.value);
  const end = parseInt(eInput.value);
  const mid = (start + end) / 2;
  const newSpan = Math.max(200, (end - start) * factor);
  sInput.value = Math.max(1, Math.round(mid - newSpan / 2));
  eInput.value = Math.round(mid + newSpan / 2);
  loadMethylartistPlot();
}

function updateMethStatsFromGenomeSummary(gw) {
  if (!gw) return;
  const pHyper = document.getElementById('pillHypermethylated');
  const pInter = document.getElementById('pillIntermediateMeth');
  const pAsm = document.getElementById('pillAsmCount');
  const pNorm = document.getElementById('pillNormalMeth');
  const gMean = document.getElementById('methSummaryGlobalMean');
  if (pHyper) pHyper.textContent = Number(gw.hyper_count || 0).toLocaleString();
  if (pInter) pInter.textContent = Number(gw.intermediate_count || 0).toLocaleString();
  if (pNorm) pNorm.textContent = Number(gw.low_count || 0).toLocaleString();
  if (pAsm) pAsm.textContent = Number(gw.asm_count || 0).toLocaleString();
  if (gMean) {
    gMean.textContent = gw.global_mean_5mc !== null && gw.global_mean_5mc !== undefined
      ? `${Number(gw.global_mean_5mc).toFixed(1)}%`
      : '-';
  }
}

function updateMethStats(regions) {
  let hyper = 0, intermediate = 0, low = 0, asm = 0;
  let pctSum = 0;
  (regions || []).forEach((r) => {
    const pctVal = Number(r.percent_modified !== null && r.percent_modified !== undefined ? r.percent_modified : (r.mean_methylated_pct || 0));
    pctSum += pctVal;
    if (pctVal >= 60.0) hyper++;
    else if (pctVal >= 20.0) intermediate++;
    else low++;
    if (r.is_asm === 1 || r.is_allele_specific) asm++;
  });

  const pHyper = document.getElementById('pillHypermethylated');
  const pInter = document.getElementById('pillIntermediateMeth');
  const pAsm = document.getElementById('pillAsmCount');
  const pNorm = document.getElementById('pillNormalMeth');
  const gMean = document.getElementById('methSummaryGlobalMean');
  if (pHyper) pHyper.textContent = hyper.toLocaleString();
  if (pInter) pInter.textContent = intermediate.toLocaleString();
  if (pNorm) pNorm.textContent = low.toLocaleString();
  if (pAsm) pAsm.textContent = asm.toLocaleString();
  if (gMean) {
    gMean.textContent = (regions && regions.length > 0)
      ? `${(pctSum / regions.length).toFixed(1)}%`
      : '-';
  }
}

function inspectMethDetail(methId) {
  const r = methData.find((item) => item.id == methId);
  if (!r) return;

  const pctVal = r.percent_modified !== null && r.percent_modified !== undefined ? r.percent_modified : (r.mean_methylated_pct || 0);
  const methPercent = pctVal.toFixed(1);
  const isAsm = r.is_asm === 1 || r.is_allele_specific;
  const covVal = r.n_valid_cov || r.mean_valid_coverage || 0;

  const html = `
    <div class="drawer-section">
      <h4 class="drawer-section-title">Epigenetic Diagnostic Target</h4>
      <div class="drawer-kv-grid">
        <span class="drawer-kv-label">Gene / Target:</span>
        <span class="drawer-kv-value"><strong>${r.gene_symbol || r.name || '-'}</strong></span>
        <span class="drawer-kv-label">Locus (GRCh38):</span>
        <span class="drawer-kv-value" style="font-family: monospace;">${r.chrom}:${r.start.toLocaleString()}-${r.end.toLocaleString()}</span>
        <span class="drawer-kv-label">Region Category:</span>
        <span class="drawer-kv-value">${r.region_type || 'Promoter CpG Island'}</span>
        <span class="drawer-kv-label">Clinical Role:</span>
        <span class="drawer-kv-value">${r.clinical_significance || '-'}</span>
      </div>
    </div>

    <div class="drawer-section">
      <h4 class="drawer-section-title">Direct Oxford Nanopore 5mC Quantification</h4>
      <div class="drawer-kv-grid">
        <span class="drawer-kv-label">Mean 5mC Level:</span>
        <span class="drawer-kv-value" style="font-size: 1.1rem; font-weight: 800; color: ${pctVal >= 60 ? '#d90429' : '#058c42'}">
          ${methPercent}%
        </span>
        <span class="drawer-kv-label">Valid Coverage:</span>
        <span class="drawer-kv-value">${covVal ? covVal.toFixed(1) : 0}x valid ONT reads</span>
        <span class="drawer-kv-label">Imprinting (ASM):</span>
        <span class="drawer-kv-value">${isAsm ? '<strong style="color: #0284c7;">Allele-Specific Methylation Confirmed</strong>' : 'Biallelic methylation'}</span>
        <span class="drawer-kv-label">Haplotype 1 / 2:</span>
        <span class="drawer-kv-value">HP1: ${r.hp1_percent !== null && r.hp1_percent !== undefined ? Number(r.hp1_percent).toFixed(1) + '%' : '-'} | HP2: ${r.hp2_percent !== null && r.hp2_percent !== undefined ? Number(r.hp2_percent).toFixed(1) + '%' : '-'}</span>
      </div>
    </div>

    <div style="margin-top: 1rem;">
      <button class="btn btn-teal" style="width: 100%;" onclick="selectMethRegion('${r.gene_symbol}', '${r.chrom}', ${r.start}, ${r.end}, '${r.id}'); closeDetailDrawer();">
        <i class="fa-solid fa-paintbrush"></i> Load in Methylartist Studio
      </button>
    </div>
  `;

  openDetailDrawer(
    `5mC Methylation: ${r.gene_symbol || r.name}`,
    `${r.chrom}:${r.start}-${r.end}`,
    html,
    r
  );
}

// Live Autocomplete for Methylation Gene Input and Table Filter
function setupMethylationGeneAutocomplete() {
  const maInput = document.getElementById('maGeneInput');
  const maDropdown = document.getElementById('maGeneDropdown');
  const cInput = document.getElementById('maChromInput');
  const sInput = document.getElementById('maStartInput');
  const eInput = document.getElementById('maEndInput');

  if (maInput && maDropdown) {
    let timer = null;
    maInput.addEventListener('input', (e) => {
      const q = e.target.value.trim();
      clearTimeout(timer);
      if (!q) {
        maDropdown.style.display = 'none';
        return;
      }
      timer = setTimeout(async () => {
        try {
          const res = await fetch(`/api/genes/search?q=${encodeURIComponent(q)}&limit=10`);
          if (!res.ok) return;
          const data = await res.json();
          const genes = data.genes || [];

          if (genes.length === 0) {
            maDropdown.innerHTML = '<div style="padding: 0.65rem 0.85rem; color: #94a3b8; font-size: 0.75rem;">No matching genes found.</div>';
            maDropdown.style.display = 'block';
            return;
          }

          maDropdown.innerHTML = genes.map((g) => `
            <div class="gene-suggest-item" style="padding: 0.5rem 0.85rem; cursor: pointer; border-bottom: 1px solid #e2e8f0; color: #0f172a;" 
                 data-symbol="${g.symbol}" data-chrom="${g.chrom}" data-start="${g.start}" data-end="${g.end}">
              <div style="display: flex; justify-content: space-between; align-items: center;">
                <strong style="color: #0369a1; font-size: 0.82rem;">${g.symbol}</strong>
                <span style="font-family: monospace; font-size: 0.72rem; color: #64748b;">${g.chrom}:${g.start.toLocaleString()}-${g.end.toLocaleString()}</span>
              </div>
              <div style="font-size: 0.7rem; color: #64748b; margin-top: 2px;">${g.description || g.source}</div>
            </div>
          `).join('');
          maDropdown.style.display = 'block';

          maDropdown.querySelectorAll('.gene-suggest-item').forEach((item) => {
            item.addEventListener('mouseenter', () => { item.style.background = '#f1f5f9'; });
            item.addEventListener('mouseleave', () => { item.style.background = 'transparent'; });
            item.addEventListener('click', () => {
              const sym = item.getAttribute('data-symbol');
              const chrom = item.getAttribute('data-chrom');
              const gStart = parseInt(item.getAttribute('data-start'));
              const gEnd = parseInt(item.getAttribute('data-end'));

              maInput.value = sym;
              if (cInput) cInput.value = chrom;
              if (sInput) sInput.value = gStart;
              if (eInput) eInput.value = gEnd;
              maDropdown.style.display = 'none';

              loadMethylartistPlot(sym, chrom, gStart, gEnd);
              showToast(`Coordinates adjusted for ${sym} (${chrom}:${gStart.toLocaleString()}-${gEnd.toLocaleString()})`, 'info');
            });
          });
        } catch (err) {
          console.warn('Methylation gene search error:', err);
        }
      }, 200);
    });

    maInput.addEventListener('keydown', async (e) => {
      if (e.key === 'Enter') {
        e.preventDefault();
        const first = maDropdown.querySelector('.gene-suggest-item');
        if (first && maDropdown.style.display !== 'none') {
          first.click();
        } else {
          loadMethylartistPlot();
        }
      }
    });

    document.addEventListener('click', (e) => {
      if (!maInput.contains(e.target) && !maDropdown.contains(e.target)) {
        maDropdown.style.display = 'none';
      }
    });
  }

  // Table filter autocomplete (searches full gene catalog for live genome-wide evaluation)
  const filterInput = document.getElementById('methGeneFilter');
  const filterDropdown = document.getElementById('methFilterDropdown');
  if (filterInput && filterDropdown) {
    let fTimer = null;
    filterInput.addEventListener('input', (e) => {
      const q = e.target.value.trim();
      clearTimeout(fTimer);
      if (!q) {
        filterDropdown.style.display = 'none';
        loadMethylationRegions();
        return;
      }
      if (q.includes(':')) {
        filterDropdown.style.display = 'none';
        return;
      }
      fTimer = setTimeout(async () => {
        try {
          const res = await fetch(`/api/genes/search?q=${encodeURIComponent(q)}&limit=10`);
          if (!res.ok) return;
          const data = await res.json();
          const matches = data.genes || [];
          if (matches.length === 0) {
            filterDropdown.innerHTML = '<div style="padding: 0.5rem 0.75rem; color: #64748b; font-size: 0.75rem;">Press Filter/Enter to query directly.</div>';
            filterDropdown.style.display = 'block';
            return;
          }
          filterDropdown.innerHTML = matches.map(g => `
            <div class="filter-suggest-item" style="padding: 0.45rem 0.75rem; cursor: pointer; border-bottom: 1px solid #e2e8f0; color: #0f172a;" data-symbol="${g.symbol}"
                 onmouseover="this.style.background='#f1f5f9'" onmouseout="this.style.background='transparent'">
              <strong style="color: #0369a1; font-size: 0.8rem;">${g.symbol}</strong>
              <span style="font-size: 0.72rem; color: #64748b; margin-left: 0.5rem; font-family: monospace;">${g.chrom}:${Number(g.start).toLocaleString()}-${Number(g.end).toLocaleString()}</span>
            </div>
          `).join('');
          filterDropdown.style.display = 'block';

          filterDropdown.querySelectorAll('.filter-suggest-item').forEach(it => {
            it.addEventListener('click', () => {
              filterInput.value = it.getAttribute('data-symbol');
              filterDropdown.style.display = 'none';
              loadMethylationRegions();
            });
          });
        } catch (err) {
          console.warn('Methylation filter search error:', err);
        }
      }, 180);
    });

    filterInput.addEventListener('keydown', (e) => {
      if (e.key === 'Enter') {
        e.preventDefault();
        filterDropdown.style.display = 'none';
        loadMethylationRegions();
      }
    });

    document.addEventListener('click', (e) => {
      if (!filterInput.contains(e.target) && !filterDropdown.contains(e.target)) {
        filterDropdown.style.display = 'none';
      }
    });
  }
}

document.addEventListener('DOMContentLoaded', () => {
  setupMethylationGeneAutocomplete();
  switchMethViewMode('table');

  const panelSelect = document.getElementById('methPanelFilter');
  if (panelSelect) panelSelect.addEventListener('change', loadMethylationRegions);

  const applyBtn = document.getElementById('methApplyFilterBtn');
  if (applyBtn) applyBtn.addEventListener('click', loadMethylationRegions);

  const resetBtn = document.getElementById('methResetFilterBtn');
  if (resetBtn) {
    resetBtn.addEventListener('click', () => {
      const pF = document.getElementById('methPanelFilter');
      const gF = document.getElementById('methGeneFilter');
      const tF = document.getElementById('methTargetFilter');
      const mF = document.getElementById('methMinPercentFilter');
      const aF = document.getElementById('methAsmOnlyFilter');
      if (pF) pF.value = '';
      if (gF) gF.value = '';
      if (tF) tF.value = '';
      if (mF) mF.value = '';
      if (aF) aF.checked = false;
      if (typeof clearHpoSelection === 'function') clearHpoSelection('meth', false);
      methShowCuratedSentinel = false;
      loadMethylationRegions();
    });
  }

  const renderBtn = document.getElementById('maRenderBtn');
  if (renderBtn) renderBtn.addEventListener('click', () => loadMethylartistPlot());

  const dlBtn = document.getElementById('maDownloadSvgBtn');
  if (dlBtn) dlBtn.addEventListener('click', downloadMethylartistSvg);

  const zInBtn = document.getElementById('maZoomInBtn');
  if (zInBtn) zInBtn.addEventListener('click', () => zoomMethylartist(0.6));

  const zOutBtn = document.getElementById('maZoomOutBtn');
  if (zOutBtn) zOutBtn.addEventListener('click', () => zoomMethylartist(1.6));
});

