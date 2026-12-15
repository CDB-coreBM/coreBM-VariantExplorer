// CoreBM Variant Explorer - Global App Controller
const AppState = {
  activeCaseId: null,
  activeCaseData: null,
  currentView: 'qc-view',
  snvPage: 1,
  snvPageSize: 50,
  svPage: 1,
  svPageSize: 50,
  selectedVariant: null,
  caseTotals: { snv: 0, sv: 0, meth: 0, repeats: 0 },
};

function formatCompactBadgeCount(n) {
  const num = Number(n || 0);
  if (num >= 1_000_000) return `${(num / 1_000_000).toFixed(1)}M`;
  return num.toLocaleString();
}

window.updateSidebarBadgeCount = function(category, filteredCount, isFiltered = false) {
  const map = {
    snv: 'badgeSnvCount',
    sv: 'badgeSvCount',
    meth: 'badgeMethCount',
    repeats: 'badgeRepeatsCount',
  };
  const el = document.getElementById(map[category]);
  if (!el) return;
  const total = AppState.caseTotals[category] || 0;
  const fNum = Number(filteredCount || 0);
  if (isFiltered && total > 0) {
    el.classList.add('is-filtered');
    el.innerHTML = `<span class="badge-num">${formatCompactBadgeCount(fNum)}</span><span class="badge-sep">/</span><span class="badge-den">${formatCompactBadgeCount(total)}</span>`;
    el.title = `Showing ${fNum.toLocaleString()} filtered of ${total.toLocaleString()} total`;
  } else {
    el.classList.remove('is-filtered');
    const val = (filteredCount !== null && filteredCount !== undefined) ? fNum : total;
    el.textContent = formatCompactBadgeCount(val);
    el.title = `${val.toLocaleString()} total`;
  }
};

function showToast(message, type = 'info') {
  const container = document.getElementById('toastContainer');
  if (!container) return;
  
  const toast = document.createElement('div');
  toast.className = `toast ${type}`;
  let icon = 'fa-circle-info';
  if (type === 'success') icon = 'fa-circle-check';
  if (type === 'error') icon = 'fa-circle-xmark';
  if (type === 'warning') icon = 'fa-triangle-exclamation';

  toast.innerHTML = `
    <div style="display: flex; align-items: center; gap: 0.5rem;">
      <i class="fa-solid ${icon}"></i>
      <span>${message}</span>
    </div>
    <button style="background: transparent; border: none; cursor: pointer; color: #94a3b8; font-size: 1.1rem;" onclick="this.parentElement.remove()">&times;</button>
  `;
  container.appendChild(toast);
  setTimeout(() => { if (toast.parentElement) toast.remove(); }, 4000);
}

async function loadCases() {
  try {
    const res = await fetch('/api/cases');
    const data = await res.json();
    const select = document.getElementById('activeCaseSelect');
    select.innerHTML = '<option value="" disabled selected>-- Select a Clinical Case --</option>';
    
    const cases = data.cases || [];
    if (cases.length === 0) {
      select.innerHTML = '<option value="">No cases ingested</option>';
      renderNoCaseSelectedState();
      return;
    }
    
    cases.forEach((c) => {
      const opt = document.createElement('option');
      opt.value = c.id;
      opt.textContent = `${c.sample_name || c.case_id} (${c.platform || c.instrument || 'ONT'})`;
      select.appendChild(opt);
    });

    // Default policy: Do not auto-select or load any case. Prompt user to select or ingest.
    AppState.activeCaseId = null;
    AppState.activeCaseData = null;
    select.value = '';
    renderNoCaseSelectedState();
  } catch (err) {
    console.error('Failed to load cases:', err);
    showToast('Failed to load clinical cases', 'error');
  }
}

function renderNoCaseSelectedState() {
  // 1. Reset header badges
  const bSnv = document.getElementById('badgeSnvCount');
  const bSv = document.getElementById('badgeSvCount');
  const bMeth = document.getElementById('badgeMethCount');
  const bRepeats = document.getElementById('badgeRepeatsCount');
  if (bSnv) bSnv.textContent = '-';
  if (bSv) bSv.textContent = '-';
  if (bMeth) bMeth.textContent = '-';
  if (bRepeats) bRepeats.textContent = '-';

  const sSample = document.getElementById('snvSummarySample');
  const sDepth = document.getElementById('snvSummaryDepth');
  const sTitv = document.getElementById('snvSummaryTitv');
  if (sSample) sSample.textContent = 'No case selected';
  if (sDepth) sDepth.textContent = '-';
  if (sTitv) sTitv.textContent = '-';

  // 2. Render prominent advisory banner in Case QC View
  const qcView = document.getElementById('qc-view');
  if (qcView && !document.getElementById('noCaseAdvisoryCard')) {
    const banner = document.createElement('div');
    banner.id = 'noCaseAdvisoryCard';
    banner.style.cssText = 'background: linear-gradient(135deg, #0b2545 0%, #133c55 100%); border: 1px solid rgba(56, 189, 248, 0.35); border-radius: 8px; padding: 2.25rem 1.5rem; text-align: center; color: #f8fafc; margin-bottom: 1.25rem; box-shadow: 0 10px 25px rgba(0,0,0,0.3);';
    banner.innerHTML = `
      <div style="width: 52px; height: 52px; border-radius: 50%; background: rgba(56, 189, 248, 0.15); display: flex; align-items: center; justify-content: center; margin: 0 auto 0.85rem auto; color: #38bdf8; font-size: 1.5rem;">
        <i class="fa-solid fa-folder-open"></i>
      </div>
      <h3 style="margin: 0 0 0.5rem 0; font-size: 1.25rem; font-weight: 700; color: #ffffff;">No Clinical Case Loaded</h3>
      <p style="color: #cbd5e1; font-size: 0.9rem; max-width: 560px; margin: 0 auto 1.25rem auto; line-height: 1.55;">
        Please select a sequenced patient case from the <strong>Active Case</strong> dropdown above to inspect Run QC, Small Variants, Structural Variants, and Methylation, or ingest a new sequencing run.
      </p>
      <div style="display: flex; gap: 0.75rem; justify-content: center; flex-wrap: wrap;">
        <button class="btn btn-primary" onclick="openUploadModal()"><i class="fa-solid fa-cloud-arrow-up"></i> Ingest New Sample</button>
      </div>
    `;
    qcView.insertBefore(banner, qcView.firstChild);
  }

  // 3. Inform empty states in other view tables
  const snvTbody = document.getElementById('snvTableBody');
  if (snvTbody) {
    snvTbody.innerHTML = '<tr><td colspan="11" style="text-align: center; color: var(--text-muted); padding: 3rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case from the header dropdown or ingest a new sample.</td></tr>';
  }
  const svTbody = document.getElementById('svTableBody');
  if (svTbody) {
    svTbody.innerHTML = '<tr><td colspan="10" style="text-align: center; color: var(--text-muted); padding: 3rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case from the header dropdown or ingest a new sample.</td></tr>';
  }
  const methTbody = document.getElementById('methTableBody');
  if (methTbody) {
    methTbody.innerHTML = '<tr><td colspan="9" style="text-align: center; color: var(--text-muted); padding: 3rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case from the header dropdown or ingest a new sample.</td></tr>';
  }
  const repContainer = document.getElementById('repeatsTableContainer');
  if (repContainer) {
    repContainer.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.5rem;">Select a case to inspect tandem repeat expansion calls.</div>';
  }
  const repTbody = document.getElementById('repeatsTableBody');
  if (repTbody) {
    repTbody.innerHTML = '<tr><td colspan="10" style="text-align: center; color: var(--text-muted); padding: 3rem;"><i class="fa-solid fa-folder-open" style="font-size: 2rem; margin-bottom: 0.75rem; color: #64748b; display: block;"></i>Please select a clinical case from the header dropdown or ingest a new sample.</td></tr>';
  }
  const delBtn = document.getElementById('deleteCaseBtn');
  if (delBtn) delBtn.disabled = true;
}

async function deleteActiveCase() {
  if (!AppState.activeCaseId) {
    showToast('Please select a clinical case first.', 'warning');
    return;
  }
  const c = (AppState.activeCaseData && AppState.activeCaseData.case) || {};
  const label = c.sample_name || c.case_id || `ID ${AppState.activeCaseId}`;
  const confirmed = window.confirm(
    `Permanently eliminate case "${label}" from the platform?\n\nThis removes all ingested SNV, SV, methylation, repeat, and report records from the database (source EPI2ME files on disk are NOT deleted).`
  );
  if (!confirmed) return;

  try {
    const res = await fetch(`/api/cases/${AppState.activeCaseId}`, { method: 'DELETE' });
    const data = await res.json();
    if (!res.ok || data.status !== 'success') {
      throw new Error(data.message || `HTTP ${res.status}`);
    }
    showToast(data.message || `Case "${label}" deleted.`, 'success');
    await loadCases();
  } catch (err) {
    console.error('Failed to delete case:', err);
    showToast(`Failed to delete case: ${err.message}`, 'error');
  }
}
window.deleteActiveCase = deleteActiveCase;

async function fetchActiveCaseDetails() {
  if (!AppState.activeCaseId) {
    renderNoCaseSelectedState();
    return;
  }
  const delBtn = document.getElementById('deleteCaseBtn');
  if (delBtn) delBtn.disabled = false;
  const requestedCaseId = AppState.activeCaseId;
  try {
    const res = await fetch(`/api/cases/${requestedCaseId}`);
    const data = await res.json();
    if (AppState.activeCaseId !== requestedCaseId) return;
    const caseData = data.data || data;
    if (data.status === 'error') {
      showToast(data.message || 'Error fetching case', 'error');
      return;
    }
    AppState.activeCaseData = caseData;

    // Remove no-case advisory card if present
    const advisory = document.getElementById('noCaseAdvisoryCard');
    if (advisory) advisory.remove();

    updateHeaderBadges(caseData);
    updateQcView(caseData);
    
    // Sync persistent findings from backend DB
    if (typeof fetchCaseReportFindings === 'function') {
      fetchCaseReportFindings(AppState.activeCaseId);
    }

    if (AppState.currentView === 'qc-view') loadCaseQcAndPhasing();
    else if (AppState.currentView === 'snv-view') loadSnvVariants(true);
    else if (AppState.currentView === 'sv-view') loadSvVariants(true);
    else if (AppState.currentView === 'repeats-view') { if (typeof loadRepeats === 'function') loadRepeats(); }
    else if (AppState.currentView === 'methylation-view') loadMethylationRegions();
    else if (AppState.currentView === 'locus-view') { if (typeof initIgvBrowser === 'function') initIgvBrowser(); }
    else if (AppState.currentView === 'report-view') updateClinicalReport(caseData);
  } catch (err) {
    console.error('Error fetching case details:', err);
  }
}

function switchView(viewId) {
  document.querySelectorAll('.sidebar-item').forEach((i) => i.classList.remove('active'));
  document.querySelectorAll('.view-section').forEach((v) => v.classList.remove('active'));

  const navItem = document.querySelector(`.sidebar-item[data-view="${viewId}"]`);
  if (navItem) navItem.classList.add('active');

  const targetView = document.getElementById(viewId);
  if (targetView) targetView.classList.add('active');

  AppState.currentView = viewId;

  if (viewId === 'qc-view') loadCaseQcAndPhasing();
  else if (viewId === 'snv-view') loadSnvVariants(false);
  else if (viewId === 'sv-view') loadSvVariants(false);
  else if (viewId === 'repeats-view') { if (typeof loadRepeats === 'function') loadRepeats(); }
  else if (viewId === 'methylation-view') loadMethylationRegions();
  else if (viewId === 'locus-view') { if (typeof initIgvBrowser === 'function') initIgvBrowser(); }
  else if (viewId === 'report-view') updateClinicalReport(AppState.activeCaseData);
  else if (viewId === 'hpo-view') { if (typeof loadHpoDictionaryView === 'function') loadHpoDictionaryView(); }
  else if (viewId === 'panels-view') { if (typeof initPanelsView === 'function') initPanelsView(); }
}

function updateHeaderBadges(caseData) {
  const c = caseData.case || {};
  const snvM = caseData.snv_metrics || {};
  const svM = caseData.sv_metrics || {};
  const methM = caseData.methylation_metrics || {};
  
  const bSnv = document.getElementById('badgeSnvCount');
  const bSv = document.getElementById('badgeSvCount');
  const bMeth = document.getElementById('badgeMethCount');
  const bRepeats = document.getElementById('badgeRepeatsCount');
  const totalSnv = snvM.total_snv || 0;
  const totalSv = svM.total_sv || 0;
  const totalMeth = methM.genome_wide_total || methM.total_regions || 0;
  const repM = caseData.repeats_metrics || {};
  const totalRepeats = (repM.total_repeats !== undefined && repM.total_repeats !== null) ? repM.total_repeats : 0;

  AppState.caseTotals = {
    snv: totalSnv,
    sv: totalSv,
    meth: totalMeth,
    repeats: totalRepeats,
  };

  if (bSnv) {
    bSnv.classList.remove('is-filtered');
    bSnv.textContent = formatCompactBadgeCount(totalSnv);
    bSnv.title = `${totalSnv.toLocaleString()} total small variants`;
    if (c.case_id === 'HG002-GIAB-ONT-R10') {
      bSnv.title = '27,939 GIAB CMRG Medical Gene calls + 3,923,548 WGS Truth Set Small Variants';
    }
  }
  if (bSv) {
    bSv.classList.remove('is-filtered');
    bSv.textContent = formatCompactBadgeCount(totalSv);
    bSv.title = `${totalSv.toLocaleString()} total structural variants`;
    if (c.case_id === 'HG002-GIAB-ONT-R10') {
      bSv.title = '250 GIAB CMRG Medical Gene SVs + 74,012 WGS Tier 1 SVs';
    }
  }
  if (bMeth) {
    bMeth.classList.remove('is-filtered');
    bMeth.textContent = formatCompactBadgeCount(totalMeth);
    bMeth.title = methM.genome_wide_total
      ? `${totalMeth.toLocaleString()} evaluated genome-wide 5mC CpG loci`
      : `${totalMeth.toLocaleString()} methylation regions`;
  }
  if (bRepeats) {
    bRepeats.classList.remove('is-filtered');
    bRepeats.textContent = formatCompactBadgeCount(totalRepeats);
    bRepeats.title = `${totalRepeats.toLocaleString()} evaluated repeat loci`;
  }

  const sSample = document.getElementById('snvSummarySample');
  const sDepth = document.getElementById('snvSummaryDepth');
  const sTitv = document.getElementById('snvSummaryTitv');
  if (sSample) sSample.textContent = c.sample_name || c.case_id || '-';
  if (sDepth) sDepth.textContent = `${c.mean_depth ? c.mean_depth.toFixed(1) : 0}x`;
  if (sTitv) sTitv.textContent = c.ti_tv_ratio ? c.ti_tv_ratio.toFixed(2) : '-';

  const svTotal = document.getElementById('svSummaryTotal');
  if (svTotal) svTotal.textContent = svM.total_sv || 0;

  const methTotal = document.getElementById('methSummaryTotal');
  if (methTotal) methTotal.textContent = methM.total_regions || 0;
}

function openDetailDrawer(title, subtitle, htmlContent, variantData = null) {
  const drawer = document.getElementById('detailDrawer');
  const dTitle = document.getElementById('drawerTitle');
  const dSubtitle = document.getElementById('drawerSubtitle');
  const dContent = document.getElementById('drawerContent');
  
  if (dTitle) dTitle.textContent = title;
  if (dSubtitle) dSubtitle.textContent = subtitle;
  if (dContent) dContent.innerHTML = htmlContent;
  
  AppState.selectedVariant = variantData;
  if (typeof updateDrawerReportButtonState === 'function') {
    updateDrawerReportButtonState();
  }
  if (drawer) drawer.classList.add('open');
}

function closeDetailDrawer() {
  const drawer = document.getElementById('detailDrawer');
  if (drawer) drawer.classList.remove('open');
  AppState.selectedVariant = null;
}

document.addEventListener('DOMContentLoaded', () => {
  document.querySelectorAll('.sidebar-item').forEach((item) => {
    item.addEventListener('click', () => {
      const viewId = item.getAttribute('data-view');
      switchView(viewId);
    });
  });

  const caseSelect = document.getElementById('activeCaseSelect');
  if (caseSelect) {
    caseSelect.addEventListener('change', (e) => {
      AppState.activeCaseId = e.target.value;
      // Clear cross-case visualization caches before switching
      if (typeof window.resetIgvBrowser === 'function') window.resetIgvBrowser();
      if (typeof window.resetCircosCache === 'function') window.resetCircosCache();
      if (typeof window.resetMethylationCache === 'function') window.resetMethylationCache();
      // Per clinical workflow: Once a case is selected by default it goes to the Case QC & Phasing tab
      switchView('qc-view');
      fetchActiveCaseDetails();
    });
  }

  const refreshBtn = document.getElementById('refreshCaseBtn');
  if (refreshBtn) {
    refreshBtn.addEventListener('click', () => {
      fetchActiveCaseDetails();
      showToast('Refreshed case data', 'success');
    });
  }

  const closeDrawerBtn = document.getElementById('closeDrawerBtn');
  if (closeDrawerBtn) closeDrawerBtn.addEventListener('click', closeDetailDrawer);

  const drawerInspectBtn = document.getElementById('drawerInspectLocusBtn');
  if (drawerInspectBtn) {
    drawerInspectBtn.addEventListener('click', () => {
      if (AppState.selectedVariant) {
        const v = AppState.selectedVariant;
        const chrom = v.chrom;
        const pos = Number(v.pos || v.start || 1);
        const gene = v.gene_symbol || v.genes_affected || v.gene || chrom;
        closeDetailDrawer();

        if (typeof window.jumpToLocus === 'function') {
          window.jumpToLocus(chrom, pos);
          showToast(`Navigated to ${gene}:${pos.toLocaleString()}`, 'info');
        } else {
          // Direct fallback: switch to locus tab and update coordinates
          document.querySelectorAll('.sidebar-item').forEach((i) => i.classList.remove('active'));
          document.querySelectorAll('.view-section').forEach((view) => view.classList.remove('active'));
          const locusNav = document.querySelector('.sidebar-item[data-view="locus-view"]');
          if (locusNav) locusNav.classList.add('active');
          const locusView = document.getElementById('locus-view');
          if (locusView) locusView.classList.add('active');
          AppState.currentView = 'locus-view';

          const cInput = document.getElementById('locusChromInput');
          const sInput = document.getElementById('locusStartInput');
          const eInput = document.getElementById('locusEndInput');
          if (cInput) cInput.value = chrom;
          if (sInput) sInput.value = Math.max(1, pos - 10000);
          if (eInput) eInput.value = pos + 10000;

          if (typeof initNativeIgv === 'function') {
            initNativeIgv();
          }
          showToast(`Navigated to ${gene}:${pos.toLocaleString()}`, 'info');
        }
      } else {
        showToast('No variant selected to inspect', 'warning');
      }
    });
  }

  const drawerAddToReportBtn = document.getElementById('drawerAddToReportBtn');
  if (drawerAddToReportBtn) {
    drawerAddToReportBtn.addEventListener('click', () => {
      if (AppState.selectedVariant) {
        if (typeof addVariantToClinicalReport === 'function') {
          addVariantToClinicalReport(AppState.selectedVariant);
        } else {
          showToast('Report builder module not ready', 'warning');
        }
      } else {
        showToast('No variant selected to add to report', 'warning');
      }
    });
  }

  loadCases();
});

async function loadCaseQcAndPhasing() {
  if (!AppState.activeCaseId) return;
  const requestedCaseId = AppState.activeCaseId;
  if (typeof loadQcAnalytics === 'function') {
    loadQcAnalytics(requestedCaseId);
  }
  const repContainer = document.getElementById('repeatsTableContainer');

  // Fetch Tandem Repeat Expansions (TRGT / Straglr long-read assay)
  if (repContainer) {
    try {
      const res = await fetch(`/api/repeats?case_id=${requestedCaseId}`);
      if (AppState.activeCaseId !== requestedCaseId) return;
      if (res.ok) {
        const data = await res.json();
        const repeats = data.repeat_expansions || [];
        if (repeats.length === 0) {
          repContainer.innerHTML = '<div style="text-align: center; color: #64748b; padding: 1.5rem;">No pathogenic repeat expansions detected across evaluated repeat expansion loci.</div>';
        } else {
          repContainer.innerHTML = `
            <table class="clinic-table" style="font-size: 0.85rem;">
              <thead>
                <tr>
                  <th>Locus / Disease</th>
                  <th>Repeat Motif</th>
                  <th>Allele 1 Size</th>
                  <th>Allele 2 Size</th>
                  <th>Expansion Status</th>
                  <th>Clinical Assessment</th>
                </tr>
              </thead>
              <tbody>
                ${repeats.map(r => `
                  <tr>
                    <td><strong>${r.gene_symbol}</strong> <span style="font-size: 0.75rem; color: #64748b;">(${r.disease})</span></td>
                    <td><span class="badge badge-info" style="font-family: monospace;">${r.motif}</span></td>
                    <td><strong>${r.allele_1_count}</strong> repeats</td>
                    <td><strong>${r.allele_2_count}</strong> repeats</td>
                    <td><span class="badge ${r.status.includes('Pathogenic') ? 'badge-pathogenic' : 'badge-likely-benign'}">${r.status}</span></td>
                    <td style="font-size: 0.8rem;">${r.clinical_significance}</td>
                  </tr>
                `).join('')}
              </tbody>
            </table>
          `;
        }
      }
    } catch (e) {
      console.warn('Error loading repeats:', e);
    }
  }
}

let activeIngestMode = 'epi2me';

function switchIngestMode(mode) {
  activeIngestMode = mode === 'manual' ? 'manual' : 'epi2me';
  const epiForm = document.getElementById('ingestEpi2meForm');
  const manForm = document.getElementById('ingestCaseForm');
  const epiBtn = document.getElementById('ingestTabEpi2meBtn');
  const manBtn = document.getElementById('ingestTabManualBtn');

  if (activeIngestMode === 'epi2me') {
    if (epiForm) epiForm.style.display = 'flex';
    if (manForm) manForm.style.display = 'none';
    if (epiBtn) epiBtn.className = 'btn btn-primary';
    if (manBtn) manBtn.className = 'btn btn-secondary';
  } else {
    if (epiForm) epiForm.style.display = 'none';
    if (manForm) manForm.style.display = 'flex';
    if (epiBtn) epiBtn.className = 'btn btn-secondary';
    if (manBtn) manBtn.className = 'btn btn-primary';
  }
}

function openUploadModal() {
  const modal = document.getElementById('uploadModal');
  if (modal) modal.classList.add('open');
}

function closeUploadModal() {
  const modal = document.getElementById('uploadModal');
  if (modal) modal.classList.remove('open');
}

async function scanEpi2meDirectory() {
  const dirInput = document.getElementById('epi2meDirInput');
  const resBox = document.getElementById('epi2meScanResult');
  const codeInput = document.getElementById('epi2meCaseCode');
  const sampleDir = dirInput ? dirInput.value.trim() : '';
  if (!sampleDir) {
    showToast('Please enter an EPI2ME wf-human-variation directory path', 'warning');
    return;
  }
  if (resBox) {
    resBox.style.display = 'block';
    resBox.innerHTML = '<i class="fa-solid fa-spinner fa-spin"></i> Scanning EPI2ME directory...';
  }
  try {
    const res = await fetch('/api/cases/scan_epi2me', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ sample_dir: sampleDir })
    });
    const data = await res.json();
    if (!res.ok) {
      if (resBox) resBox.innerHTML = `<span style="color: #ef4444;"><i class="fa-solid fa-circle-xmark"></i> ${data.message || 'Directory scan failed'}</span>`;
      return;
    }
    if (codeInput && !codeInput.value.trim() && data.suggested_case_code) {
      codeInput.value = data.suggested_case_code;
    }
    const f = data.files || {};
    const items = [
      ['Stats QC', f.stats_file],
      ['SNVs (Clair3)', f.snv_vcf || f.snv_clinvar_vcf],
      ['SVs (Sniffles2)', f.sv_vcf],
      ['CNVs (Spectre)', f.cnv_vcf],
      ['STRs (Straglr)', f.str_vcf],
      ['5mC bedMethyl', f.methylation_bed],
      ['5mC BigWig', f.methylation_bw],
      ['Alignments', f.cram || f.bam],
      ['Local Ref FASTA', f.reference_fasta]
    ];
    if (resBox) {
      resBox.innerHTML = `
        <div style="font-weight: 700; color: #10b981; margin-bottom: 0.35rem;">
          <i class="fa-solid fa-circle-check"></i> Detected EPI2ME Artifacts (Case: ${data.suggested_case_code})
        </div>
        <div style="display: grid; grid-template-columns: 1fr 1fr; gap: 0.25rem 0.75rem;">
          ${items.map(([label, val]) => `
            <div>
              <span style="color: #94a3b8;">${label}:</span>
              <span style="color: ${val ? '#38bdf8' : '#64748b'}; font-family: monospace;">${val || 'not found'}</span>
            </div>
          `).join('')}
        </div>
      `;
    }
  } catch (err) {
    if (resBox) resBox.innerHTML = `<span style="color: #ef4444;">Scan error: ${err.message}</span>`;
  }
}

async function handleIngestSubmit() {
  const submitBtn = document.getElementById('submitIngestBtn');
  if (submitBtn) {
    submitBtn.disabled = true;
    submitBtn.innerHTML = '<i class="fa-solid fa-spinner fa-spin"></i> Ingesting...';
  }

  try {
    if (activeIngestMode === 'epi2me') {
      const sampleDir = (document.getElementById('epi2meDirInput')?.value || '').trim();
      const caseCode = (document.getElementById('epi2meCaseCode')?.value || '').trim();
      const patientName = (document.getElementById('epi2mePatientName')?.value || '').trim();
      const indication = (document.getElementById('epi2meIndication')?.value || '').trim();
      if (!sampleDir) {
        showToast('Please enter the EPI2ME output directory path', 'warning');
        return;
      }

      const progBox = document.getElementById('epi2meProgressBox');
      const progBar = document.getElementById('epi2meProgressBar');
      const progPct = document.getElementById('epi2meProgressPct');
      const progStage = document.getElementById('epi2meProgressStage');
      const progElapsed = document.getElementById('epi2meProgressElapsed');

      const setProg = (pct, stage, elapsed) => {
        if (progBox) progBox.style.display = 'block';
        if (progBar) progBar.style.width = `${Math.max(0, Math.min(100, pct))}%`;
        if (progPct) progPct.textContent = `${Math.round(pct)}%`;
        if (progStage) progStage.textContent = stage;
        if (progElapsed && elapsed !== undefined) progElapsed.textContent = `(${Number(elapsed).toFixed(1)}s)`;
      };

      setProg(2, 'Starting EPI2ME ingestion job...', 0);

      const startRes = await fetch('/api/cases/import_epi2me_async', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          sample_dir: sampleDir,
          case_code: caseCode,
          patient_name: patientName,
          indication: indication
        })
      });
      const startData = await startRes.json();
      if (!startRes.ok || !startData.job_id) {
        if (progBox) progBox.style.display = 'none';
        showToast(startData.message || 'EPI2ME import failed to start', 'error');
        return;
      }

      const jobId = startData.job_id;
      let finalJob = null;
      while (true) {
        await new Promise((r) => setTimeout(r, 750));
        const pollRes = await fetch(`/api/cases/import_jobs/${encodeURIComponent(jobId)}`);
        const pollData = await pollRes.json();
        if (!pollRes.ok || !pollData.job) {
          throw new Error(pollData.message || 'Lost connection to ingestion job');
        }
        const job = pollData.job;
        setProg(job.percent || 0, job.stage || 'Ingesting...', job.elapsed_seconds || 0);
        if (job.status === 'completed') {
          finalJob = job;
          break;
        }
        if (job.status === 'error') {
          throw new Error(job.error || 'EPI2ME import failed');
        }
      }

      showToast(`Imported case in ${finalJob.elapsed_seconds}s`, 'success');
      if (progBox) setTimeout(() => { progBox.style.display = 'none'; }, 1200);
      closeUploadModal();
      await loadCases();
      const select = document.getElementById('activeCaseSelect');
      if (select && finalJob.case_id) {
        select.value = String(finalJob.case_id);
        select.dispatchEvent(new Event('change'));
      }
    } else {
      const caseIdStr = (document.getElementById('newCaseId')?.value || '').trim();
      if (!caseIdStr) {
        showToast('Case / Sample ID is required', 'warning');
        return;
      }
      const createRes = await fetch('/api/cases', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          case_id: caseIdStr,
          patient_name: `Patient ${caseIdStr}`,
          sample_name: caseIdStr,
          indication: `Manual ONT Upload (${document.getElementById('newInstrument')?.value || 'PromethION'})`
        })
      });
      const createData = await createRes.json();
      if (!createRes.ok) {
        showToast(createData.message || 'Failed to create case', 'error');
        return;
      }
      const newCaseId = createData.case_id;

      const uploads = [
        ['snv_vcf', document.getElementById('vcfSnvFile')?.files?.[0]],
        ['sv_vcf', document.getElementById('vcfSvFile')?.files?.[0]],
        ['bedmethyl', document.getElementById('bedMethFile')?.files?.[0]]
      ];
      for (const [ftype, fileObj] of uploads) {
        if (!fileObj) continue;
        const fd = new FormData();
        fd.append('file_type', ftype);
        fd.append('file', fileObj);
        const upRes = await fetch(`/api/cases/${newCaseId}/upload`, { method: 'POST', body: fd });
        const upData = await upRes.json();
        if (!upRes.ok) {
          showToast(`Upload failed for ${ftype}: ${upData.message || 'error'}`, 'error');
        }
      }

      showToast(`Case '${caseIdStr}' ingested successfully`, 'success');
      closeUploadModal();
      await loadCases();
      const select = document.getElementById('activeCaseSelect');
      if (select && newCaseId) {
        select.value = String(newCaseId);
        select.dispatchEvent(new Event('change'));
      }
    }
  } catch (err) {
    showToast(`Ingestion error: ${err.message}`, 'error');
  } finally {
    if (submitBtn) {
      submitBtn.disabled = false;
      submitBtn.innerHTML = '<i class="fa-solid fa-cloud-arrow-up"></i> Process &amp; Ingest Case';
    }
  }
}

function setupSidebarResizer() {
  const sidebar = document.getElementById('appSidebar');
  const resizer = document.getElementById('sidebarResizer');
  const collapseToggle = document.getElementById('sidebarCollapseToggle');
  if (!sidebar || !resizer) return;

  const COLLAPSED_WIDTH = 72;
  const COLLAPSE_THRESHOLD = 150;
  const MIN_EXPANDED_WIDTH = 180;
  const DEFAULT_WIDTH = 250;
  const MAX_WIDTH = 440;

  let isDragging = false;
  let startX = 0;
  let startWidth = DEFAULT_WIDTH;
  let lastExpandedWidth = DEFAULT_WIDTH;

  function applyWidth(width, animate = false) {
    if (animate) {
      sidebar.classList.add('animate-resize');
      setTimeout(() => sidebar.classList.remove('animate-resize'), 220);
    }

    if (width <= COLLAPSE_THRESHOLD) {
      sidebar.classList.add('sidebar-collapsed');
      sidebar.style.width = `${COLLAPSED_WIDTH}px`;
      sidebar.style.minWidth = `${COLLAPSED_WIDTH}px`;
      sidebar.style.maxWidth = `${COLLAPSED_WIDTH}px`;
      localStorage.setItem('variant_explorer_sidebar_collapsed', 'true');
      if (collapseToggle) collapseToggle.setAttribute('title', 'Expand Menu (Ctrl+B)');
    } else {
      sidebar.classList.remove('sidebar-collapsed');
      const clamped = Math.min(MAX_WIDTH, Math.max(MIN_EXPANDED_WIDTH, width));
      sidebar.style.width = `${clamped}px`;
      sidebar.style.minWidth = `${clamped}px`;
      sidebar.style.maxWidth = `${clamped}px`;
      lastExpandedWidth = clamped;
      localStorage.setItem('variant_explorer_sidebar_width', String(clamped));
      localStorage.setItem('variant_explorer_sidebar_collapsed', 'false');
      if (collapseToggle) collapseToggle.setAttribute('title', 'Collapse Menu (Ctrl+B)');
    }
    window.dispatchEvent(new Event('resize'));
  }

  function toggleCollapse() {
    if (sidebar.classList.contains('sidebar-collapsed')) {
      applyWidth(lastExpandedWidth || DEFAULT_WIDTH, true);
    } else {
      applyWidth(COLLAPSED_WIDTH, true);
    }
  }

  // Restore saved state
  const savedCollapsed = localStorage.getItem('variant_explorer_sidebar_collapsed') === 'true';
  const savedWidth = parseInt(localStorage.getItem('variant_explorer_sidebar_width') || '', 10);
  if (!isNaN(savedWidth) && savedWidth >= MIN_EXPANDED_WIDTH && savedWidth <= MAX_WIDTH) {
    lastExpandedWidth = savedWidth;
  }
  if (savedCollapsed) {
    applyWidth(COLLAPSED_WIDTH, false);
  } else {
    applyWidth(lastExpandedWidth, false);
  }

  resizer.addEventListener('mousedown', (e) => {
    e.preventDefault();
    isDragging = true;
    startX = e.clientX;
    startWidth = sidebar.getBoundingClientRect().width;
    resizer.classList.add('is-dragging');
    document.body.classList.add('is-resizing-sidebar');
  });

  window.addEventListener('mousemove', (e) => {
    if (!isDragging) return;
    applyWidth(startWidth + (e.clientX - startX), false);
  });

  window.addEventListener('mouseup', () => {
    if (isDragging) {
      isDragging = false;
      resizer.classList.remove('is-dragging');
      document.body.classList.remove('is-resizing-sidebar');
    }
  });

  resizer.addEventListener('dblclick', toggleCollapse);
  if (collapseToggle) collapseToggle.addEventListener('click', toggleCollapse);

  window.addEventListener('keydown', (e) => {
    if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'b') {
      e.preventDefault();
      toggleCollapse();
    }
  });
}

document.addEventListener('DOMContentLoaded', () => {
  setupSidebarResizer();

  const uploadBtn = document.getElementById('openUploadModalBtn');
  if (uploadBtn) uploadBtn.addEventListener('click', openUploadModal);

  const scanBtn = document.getElementById('scanEpi2meDirBtn');
  if (scanBtn) scanBtn.addEventListener('click', scanEpi2meDirectory);

  const submitBtn = document.getElementById('submitIngestBtn');
  if (submitBtn) submitBtn.addEventListener('click', handleIngestSubmit);
});
