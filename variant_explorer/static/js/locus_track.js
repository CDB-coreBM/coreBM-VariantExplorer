// Broad Native IGV.js Multi-Track Genomic Browser Module
// Hospital Clínic de Barcelona - CoreBM Variant Explorer

let igvBrowserInstance = null;
let igvLoadedCaseId = null;
let isIgvInitializing = false;
let igvCachedTracks = {
  genes: [],
  coverage: [],
  alignment: [],
  sv: [],
  snv: [],
  methylation: []
};

const IGV_PRESETS = {
  'TP53': { locus: 'chr17:7,668,000-7,688,000', chrom: 'chr17', start: 7668000, end: 7688000, label: 'TP53 (Guardian of the Genome)' },
  'BRCA1': { locus: 'chr17:43,040,000-43,130,000', chrom: 'chr17', start: 43040000, end: 43130000, label: 'BRCA1 (DNA Repair)' },
  'BRCA2': { locus: 'chr13:32,315,000-32,400,000', chrom: 'chr13', start: 32315000, end: 32400000, label: 'BRCA2 (Homologous Recombination)' },
  'MLH1': { locus: 'chr3:36,990,000-37,055,000', chrom: 'chr3', start: 36990000, end: 37055000, label: 'MLH1 (Lynch Syndrome / Promoter 5mC)' },
  'MSH2': { locus: 'chr2:47,400,000-47,710,000', chrom: 'chr2', start: 47400000, end: 47710000, label: 'MSH2 (MMR-D / 14kb Deletion Locus)' },
  'CYP2D6': { locus: 'chr22:42,125,000-42,135,000', chrom: 'chr22', start: 42125000, end: 42135000, label: 'CYP2D6 (Pharmacogenomics)' },
  'EGFR': { locus: 'chr7:55,015,000-55,215,000', chrom: 'chr7', start: 55015000, end: 55215000, label: 'EGFR (L858R / Exon 19 del Locus)' },
  'KRAS': { locus: 'chr12:25,200,000-25,255,000', chrom: 'chr12', start: 25200000, end: 25255000, label: 'KRAS (Codon 12/13 Hotspots)' },
  'HBA': { locus: 'chr16:170,000-185,000', chrom: 'chr16', start: 170000, end: 185000, label: 'HBA1/HBA2 (Alpha-Thalassemia Locus)' },
  'BCR-ABL1': { locus: 'chr9:130,710,000-130,890,000', chrom: 'chr9', start: 130710000, end: 130890000, label: 'BCR::ABL1 Translocation Breakpoint' },
  '8p23.1-INV': { locus: 'chr8:8,000,000-12,500,000', chrom: 'chr8', start: 8000000, end: 12500000, label: '8p23.1 Recurrent Inversion (3.85 Mb)' },
  'H19-ASM': { locus: 'chr11:1,975,000-1,985,000', chrom: 'chr11', start: 1975000, end: 1985000, label: 'H19/IGF2 Imprinting ICR1 ASM' }
};

function updateActiveTracksSummary() {
  const summaryEl = document.getElementById('igvActiveTracksSummary');
  if (!summaryEl) return;

  const categoryStyles = {
    genes: { color: '#0369a1', bg: '#e0f2fe', border: '#bae6fd', icon: 'fa-code-commit' },
    coverage: { color: '#0f766e', bg: '#ccfbf1', border: '#99f6e4', icon: 'fa-chart-area' },
    snv: { color: '#b45309', bg: '#fef3c7', border: '#fde68a', icon: 'fa-circle-dot' },
    sv: { color: '#dc2626', bg: '#fee2e2', border: '#fecaca', icon: 'fa-arrows-split-up-and-left' },
    methylation: { color: '#059669', bg: '#d1fae5', border: '#a7f3d0', icon: 'fa-fingerprint' },
    alignment: { color: '#0284c7', bg: '#e0f2fe', border: '#7dd3fc', icon: 'fa-align-left' },
  };

  const toggleMap = [
    ['genes', 'trackToggleGenes', true],
    ['coverage', 'trackToggleCoverage', true],
    ['alignment', 'trackToggleBam', false],
    ['sv', 'trackToggleSv', true],
    ['snv', 'trackToggleSnv', true],
    ['methylation', 'trackToggleMeth', true],
  ];

  const pills = [];
  toggleMap.forEach(([cat, cbId, defaultChecked]) => {
    const cb = document.getElementById(cbId);
    const isOn = cb ? cb.checked : defaultChecked;
    const st = categoryStyles[cat] || categoryStyles.genes;
    if (isOn && igvCachedTracks[cat] && igvCachedTracks[cat].length > 0) {
      igvCachedTracks[cat].forEach(t => {
        if (t && t.name) {
          pills.push(
            `<span style="display:inline-flex; align-items:center; gap:0.3rem; padding:0.15rem 0.5rem; border-radius:999px; font-size:0.72rem; font-weight:700; color:${st.color}; background:${st.bg}; border:1px solid ${st.border};">` +
            `<i class="fa-solid ${st.icon}" style="font-size:0.68rem;"></i>${t.name}</span>`
          );
        }
      });
    }
  });

  summaryEl.innerHTML = pills.length > 0
    ? `<div style="display:flex; flex-wrap:wrap; gap:0.35rem; align-items:center;">${pills.join('')}</div>`
    : '<span style="color:#64748b; font-weight:500;">No streaming tracks currently selected</span>';
}

function clearIgvTrackCache() {
  igvCachedTracks = {
    genes: [],
    coverage: [],
    alignment: [],
    sv: [],
    snv: [],
    methylation: []
  };
}

function classifyIgvTrack(t) {
  if (t.category && igvCachedTracks[t.category] !== undefined) {
    return t.category;
  }
  const name = (t.name || '').toLowerCase();
  if (t.type === 'alignment' || t.format === 'bam' || t.format === 'cram') return 'alignment';
  if (name.includes('methylation') || name.includes('5mc')) return 'methylation';
  if (name.includes('coverage') || t.format === 'bedgraph') return 'coverage';
  if (t.format === 'refgene' || name.includes('refseq') || (name.includes('cmrg') && t.format === 'bed')) return 'genes';
  if (name.includes('structural') || name.includes('copy number') || name.includes('cnv') || name.includes(' sv')) return 'sv';
  if (name.includes('snv') || name.includes('small variant') || name.includes('tandem repeat') || name.includes('straglr') || name.includes('giab')) return 'snv';
  if (t.type === 'wig') return 'coverage';
  return 'snv';
}

window.resetIgvBrowser = function() {
  if (igvBrowserInstance && window.igv && typeof window.igv.removeBrowser === 'function') {
    try {
      window.igv.removeBrowser(igvBrowserInstance);
    } catch (e) {
      console.warn('IGV removeBrowser notice:', e);
    }
  }
  igvBrowserInstance = null;
  igvLoadedCaseId = null;
  clearIgvTrackCache();
  const container = document.getElementById('igvBrowserContainer');
  if (container) {
    container.innerHTML = `
      <div style="text-align: center; color: #94a3b8; padding: 5rem 1rem;">
        <i class="fa-solid fa-dna" style="font-size: 2rem; margin-bottom: 0.75rem; color: #38bdf8; display: block;"></i>
        Select the Multi-Track Locus (IGV) tab to load tracks for the active clinical case.
      </div>
    `;
  }
};

// -------------------------------------------------------------
// Global Entry Points (Immediately available on window)
// -------------------------------------------------------------
window.jumpToLocusRange = function(chrom, start, end) {
  const c = chrom || 'chr17';
  const s = Math.max(1, Number(start) || 7668000);
  let e = Number(end) || (s + 20000);
  if (e <= s) e = s + 20000;
  // Add modest visual padding if the range is very narrow
  const span = e - s;
  const pad = span < 2000 ? 2000 : Math.min(5000, Math.round(span * 0.15));
  const viewStart = Math.max(1, s - pad);
  const viewEnd = e + pad;
  const target = `${c}:${viewStart}-${viewEnd}`;

  const cInput = document.getElementById('locusChromInput');
  const sInput = document.getElementById('locusStartInput');
  const eInput = document.getElementById('locusEndInput');
  if (cInput) cInput.value = c;
  if (sInput) sInput.value = viewStart;
  if (eInput) eInput.value = viewEnd;

  // Switch to locus view tab if not active
  document.querySelectorAll('.sidebar-item').forEach((i) => i.classList.remove('active'));
  document.querySelectorAll('.view-section').forEach((v) => v.classList.remove('active'));
  const navItem = document.querySelector('.sidebar-item[data-view="locus-view"]');
  if (navItem) navItem.classList.add('active');
  const locusView = document.getElementById('locus-view');
  if (locusView) locusView.classList.add('active');
  if (typeof AppState !== 'undefined') AppState.currentView = 'locus-view';

  if (igvBrowserInstance && String(igvLoadedCaseId) === String(AppState.activeCaseId)) {
    igvBrowserInstance.search(target).then(() => updateStatusIndicator(target)).catch(err => {
      console.warn("IGV search failed, reinitializing:", err);
      initNativeIgv(target);
    });
  } else {
    initNativeIgv(target);
  }
};

window.jumpToLocus = function(chrom, pos) {
  const c = chrom || 'chr17';
  const p = Number(pos) || 7668000;
  window.jumpToLocusRange(c, Math.max(1, p - 10000), p + 10000);
};

window.jumpToIgvPreset = function(gene) {
  const preset = IGV_PRESETS[gene];
  if (!preset) return;

  const cInput = document.getElementById('locusChromInput');
  const sInput = document.getElementById('locusStartInput');
  const eInput = document.getElementById('locusEndInput');
  if (cInput) cInput.value = preset.chrom;
  if (sInput) sInput.value = preset.start;
  if (eInput) eInput.value = preset.end;

  if (igvBrowserInstance && String(igvLoadedCaseId) === String(AppState.activeCaseId)) {
    igvBrowserInstance.search(preset.locus).then(() => updateStatusIndicator(preset.locus)).catch(() => initNativeIgv(preset.locus));
  } else {
    initNativeIgv(preset.locus);
  }

  if (typeof showToast === 'function') {
    showToast(`Loaded ${preset.label}`, 'info');
  }
};

// Aliases for compatibility
window.initIgvBrowser = function(chrom, start, end) {
  let locus = null;
  if (chrom && start && end) {
    locus = `${chrom}:${start}-${end}`;
  }
  return initNativeIgv(locus);
};

// -------------------------------------------------------------
// Native Broad IGV.js Initializer
// -------------------------------------------------------------
async function initNativeIgv(targetLocus = null) {
  if (isIgvInitializing) return;

  const container = document.getElementById('igvBrowserContainer');
  if (!container) return;

  if (!AppState.activeCaseId) {
    container.innerHTML = `
      <div style="text-align: center; color: #94a3b8; padding: 6rem 1rem;">
        <i class="fa-solid fa-folder-open" style="font-size: 2.5rem; margin-bottom: 0.85rem; color: #64748b; display: block;"></i>
        <div style="font-size: 1.1rem; font-weight: 700; color: #ffffff; margin-bottom: 0.5rem;">No Clinical Case Selected</div>
        <div style="font-size: 0.85rem; color: #94a3b8; max-width: 480px; margin: 0 auto 1.25rem auto;">
          Please select an active clinical case from the header dropdown to initialize Broad IGV.js with patient-specific phased long-read alignments and variant tracks.
        </div>
      </div>
    `;
    return;
  }

  const cInput = document.getElementById('locusChromInput');
  const sInput = document.getElementById('locusStartInput');
  const eInput = document.getElementById('locusEndInput');

  let chrom = (cInput && cInput.value.trim()) || 'chr17';
  let start = (sInput && parseInt(sInput.value.trim(), 10)) || 7668000;
  let end = (eInput && parseInt(eInput.value.trim(), 10)) || 7688000;
  if (start >= end) end = start + 20000;

  const locus = targetLocus || `${chrom}:${start}-${end}`;
  const requestedCaseId = AppState.activeCaseId;

  // Reuse existing browser ONLY if it belongs to the exact same active case
  if (igvBrowserInstance && String(igvLoadedCaseId) === String(requestedCaseId)) {
    try {
      await igvBrowserInstance.search(locus);
      updateStatusIndicator(locus);
      return;
    } catch (err) {
      console.warn("IGV navigate failed, recreating browser instance...", err);
      window.resetIgvBrowser();
    }
  } else if (igvBrowserInstance) {
    window.resetIgvBrowser();
  }

  isIgvInitializing = true;
  container.innerHTML = `
    <div style="text-align: center; color: #94a3b8; padding: 6rem 1rem;">
      <div class="spinner" style="margin: 0 auto 0.75rem auto;"></div>
      <div>Loading Broad IGV.js multi-track browser with Phased Long Reads, SVs &amp; 5mC Methylation tracks...</div>
    </div>
  `;

  try {
    const res = await fetch(`/api/igv/config?case_id=${requestedCaseId}&locus=${encodeURIComponent(locus)}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}: Failed to load IGV configuration`);
    const data = await res.json();
    if (String(AppState.activeCaseId) !== String(requestedCaseId)) return;

    const config = data.config || {};
    clearIgvTrackCache();

    // Categorize all backend-provided tracks reliably by category
    const tracks = config.tracks || [];
    tracks.forEach(t => {
      const cat = classifyIgvTrack(t);
      if (igvCachedTracks[cat]) {
        igvCachedTracks[cat].push(t);
      }
    });

    // Update Active Streaming Tracks banner dynamically based on active toggles
    updateActiveTracksSummary();

    // Check toggle states: Alignment (BAM/CRAM) is NOT loaded by default to prevent overcomputing
    const bamCb = document.getElementById('trackToggleBam');
    const genesCb = document.getElementById('trackToggleGenes');
    const covCb = document.getElementById('trackToggleCoverage');
    const snvCb = document.getElementById('trackToggleSnv');
    const svCb = document.getElementById('trackToggleSv');
    const methCb = document.getElementById('trackToggleMeth');

    const shouldLoadBam = bamCb ? bamCb.checked : false;
    const shouldLoadGenes = genesCb ? genesCb.checked : true;
    const shouldLoadCov = covCb ? covCb.checked : true;
    const shouldLoadSnv = snvCb ? snvCb.checked : true;
    const shouldLoadSv = svCb ? svCb.checked : true;
    const shouldLoadMeth = methCb ? methCb.checked : true;

    const initialTracks = [];
    if (shouldLoadGenes) initialTracks.push(...igvCachedTracks.genes);
    if (shouldLoadCov) initialTracks.push(...igvCachedTracks.coverage);
    if (shouldLoadBam) initialTracks.push(...igvCachedTracks.alignment);
    if (shouldLoadSv) initialTracks.push(...igvCachedTracks.sv);
    if (shouldLoadSnv) initialTracks.push(...igvCachedTracks.snv);
    if (shouldLoadMeth) initialTracks.push(...igvCachedTracks.methylation);

    const activeConfig = Object.assign({}, config, { tracks: initialTracks });
    container.innerHTML = '';

    if (window.igv && typeof window.igv.createBrowser === 'function') {
      try {
        if (config.local_reference) {
          // Local reference FASTA streams directly without S3 dependency
          igvBrowserInstance = await window.igv.createBrowser(container, activeConfig);
        } else {
          const igvPromise = window.igv.createBrowser(container, activeConfig);
          const timeoutPromise = new Promise(function(_, reject) {
            setTimeout(function() { reject(new Error("Reference loading timeout")); }, 6000);
          });
          igvBrowserInstance = await Promise.race([igvPromise, timeoutPromise]);
        }
      } catch (refErr) {
        console.warn("Standard reference loading failed/timed out, falling back to local offline chromsizes:", refErr);
        container.innerHTML = '';
        const fallbackConfig = Object.assign({}, activeConfig, {
          reference: {
            id: "hg38",
            name: "Human (GRCh38 / hg38)",
            cytobandURL: "/static/vendor/cytoBand.txt",
            aliasURL: "/static/vendor/hg38_alias.tab",
            format: "chromsizes",
            fastaURL: "/static/vendor/hg38_chromsizes.txt"
          }
        });
        igvBrowserInstance = await window.igv.createBrowser(container, fallbackConfig);
      }

      igvLoadedCaseId = requestedCaseId;
      updateStatusIndicator(locus);

      if (igvBrowserInstance && typeof igvBrowserInstance.on === 'function') {
        igvBrowserInstance.on('trackclick', function(track, popoverData) {
          renderFeatureInspector(track, popoverData);
        });
        igvBrowserInstance.on('locuschange', function(referenceFrameList) {
          if (referenceFrameList && referenceFrameList.length > 0) {
            const rf = referenceFrameList[0];
            if (rf.chr && cInput) cInput.value = rf.chr;
            if (rf.start !== undefined && sInput) sInput.value = Math.max(1, Math.round(rf.start));
            if (rf.end !== undefined && eInput) eInput.value = Math.round(rf.end);
            if (rf.chr && rf.start !== undefined && rf.end !== undefined) {
              updateStatusIndicator(`${rf.chr}:${Math.max(1, Math.round(rf.start)).toLocaleString()}-${Math.round(rf.end).toLocaleString()}`);
            }
          }
        });
      }
    } else {
      container.innerHTML = `
        <div style="padding: 2rem; color: #ef4444; text-align: center;">
          <i class="fa-solid fa-triangle-exclamation" style="font-size: 2rem; margin-bottom: 0.5rem;"></i>
          <div>IGV.js library could not be loaded from local vendor scripts.</div>
        </div>
      `;
    }
  } catch (err) {
    console.error("Failed to initialize Broad IGV.js:", err);
    container.innerHTML = `
      <div style="padding: 2rem; color: #f59e0b; text-align: center; background: #0f172a; border-radius: 8px; margin: 1rem;">
        <i class="fa-solid fa-circle-exclamation" style="font-size: 2rem; margin-bottom: 0.5rem;"></i>
        <div style="font-weight: 700; margin-bottom: 0.5rem;">IGV.js Track Initialization Note</div>
        <div style="font-size: 0.85rem; color: #94a3b8; max-width: 600px; margin: 0 auto 1rem auto;">
          ${err.message || 'Error configuring genomic streaming tracks.'}
        </div>
        <button class="btn btn-teal" onclick="initNativeIgv()">
          <i class="fa-solid fa-arrows-rotate"></i> Retry Initializing IGV
        </button>
      </div>
    `;
  } finally {
    isIgvInitializing = false;
  }
}

function updateStatusIndicator(locus) {
  const indicator = document.getElementById('igvStatusIndicator');
  if (indicator) {
    indicator.innerHTML = `<i class="fa-solid fa-circle-check"></i> Broad IGV.js Active: <strong>${locus}</strong>`;
    indicator.style.color = '#10b981';
  }
}

function renderFeatureInspector(track, popoverData) {
  const panel = document.getElementById('igvVariantInspector');
  if (!panel) return;

  if (!popoverData || popoverData.length === 0) {
    panel.style.display = 'none';
    return;
  }

  const trackName = track ? (track.name || track.id || 'Genomic Feature') : 'Genomic Feature';
  let rowsHtml = popoverData.map(item => `
    <div style="display: flex; gap: 0.5rem; font-size: 0.8rem; padding: 0.25rem 0; border-bottom: 1px solid #e2e8f0;">
      <span style="color: #475569; min-width: 120px; font-weight: 600;">${item.name || ''}:</span>
      <span style="color: #0f172a; font-family: monospace;">${item.value !== undefined ? item.value : (item.html || '')}</span>
    </div>
  `).join('');

  panel.innerHTML = `
    <div style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 0.5rem; border-bottom: 1px solid #cbd5e1; padding-bottom: 0.35rem;">
      <span style="font-size: 0.85rem; font-weight: 700; color: #0369a1;">
        <i class="fa-solid fa-crosshairs"></i> Selected Feature: ${trackName}
      </span>
      <button class="btn btn-secondary" style="padding: 0.1rem 0.4rem; font-size: 0.7rem;" onclick="document.getElementById('igvVariantInspector').style.display='none'">
        <i class="fa-solid fa-xmark"></i> Close
      </button>
    </div>
    <div style="max-height: 180px; overflow-y: auto;">
      ${rowsHtml}
    </div>
  `;
  panel.style.display = 'block';
}

// -------------------------------------------------------------
// Live Dynamic Gene Search with Autocomplete
// -------------------------------------------------------------
function setupLocusGeneSearch() {
  const input = document.getElementById('locusGeneSearchInput');
  const dropdown = document.getElementById('locusGeneDropdown');
  if (!input || !dropdown) return;

  let debounceTimer = null;

  input.addEventListener('input', () => {
    clearTimeout(debounceTimer);
    const q = input.value.trim();
    if (q.length === 0) {
      dropdown.style.display = 'none';
      dropdown.innerHTML = '';
      return;
    }

    debounceTimer = setTimeout(async () => {
      try {
        const res = await fetch(`/api/genes/search?q=${encodeURIComponent(q)}&limit=12`);
        const data = await res.json();
        const genes = data.genes || [];

        if (genes.length === 0) {
          dropdown.innerHTML = `
            <div style="padding: 0.6rem 0.8rem; font-size: 0.78rem; color: #94a3b8;">
              <i class="fa-solid fa-circle-question" style="color: #f59e0b;"></i> No verified gene found for "<strong>${q}</strong>"
            </div>
          `;
          dropdown.style.display = 'block';
          return;
        }

        dropdown.innerHTML = genes.map(g => `
          <div class="locus-gene-suggestion" data-chrom="${g.chrom}" data-start="${g.start}" data-end="${g.end}" data-symbol="${g.symbol}"
               style="padding: 0.5rem 0.8rem; border-bottom: 1px solid #e2e8f0; cursor: pointer; display: flex; justify-content: space-between; align-items: center; color: #0f172a;"
               onmouseover="this.style.background='#f1f5f9'" onmouseout="this.style.background='transparent'">
            <div>
              <strong style="color: #0369a1; font-size: 0.82rem;">${g.symbol}</strong>
              <span style="font-size: 0.72rem; color: #64748b; margin-left: 0.4rem;">${g.description || ''}</span>
            </div>
            <span style="font-family: monospace; font-size: 0.72rem; color: #64748b;">${g.chrom}:${Number(g.start).toLocaleString()}-${Number(g.end).toLocaleString()}</span>
          </div>
        `).join('');

        dropdown.querySelectorAll('.locus-gene-suggestion').forEach(item => {
          item.addEventListener('click', () => {
            const chrom = item.getAttribute('data-chrom');
            const start = parseInt(item.getAttribute('data-start'), 10);
            const end = parseInt(item.getAttribute('data-end'), 10);
            const symbol = item.getAttribute('data-symbol');

            input.value = symbol;
            dropdown.style.display = 'none';
            window.jumpToLocusRange(chrom, start, end);

            if (typeof showToast === 'function') {
              showToast(`Navigated to ${symbol} (${chrom}:${start.toLocaleString()}-${end.toLocaleString()})`, 'info');
            }
          });
        });

        dropdown.style.display = 'block';
      } catch (err) {
        console.error("Gene search error:", err);
      }
    }, 200);
  });

  document.addEventListener('click', (e) => {
    if (!input.contains(e.target) && !dropdown.contains(e.target)) {
      dropdown.style.display = 'none';
    }
  });
}

async function toggleIgvTrackCategory(category, isChecked, labelForToast = null) {
  updateActiveTracksSummary();
  if (!igvBrowserInstance) return;
  const list = igvCachedTracks[category] || [];
  if (list.length === 0) {
    if (isChecked && labelForToast && typeof showToast === 'function') {
      showToast(`No ${labelForToast} track registered for this case`, 'warning');
    }
    return;
  }
  if (isChecked) {
    if (labelForToast && typeof showToast === 'function') {
      showToast(`Loading ${labelForToast}...`, 'info');
    }
    for (const trackCfg of list) {
      try {
        await igvBrowserInstance.loadTrack(trackCfg);
      } catch (e) {
        console.warn(`Error loading track ${trackCfg.name}:`, e);
      }
    }
  } else {
    for (const trackCfg of list) {
      try {
        igvBrowserInstance.removeTrackByName(trackCfg.name);
      } catch (e) {
        console.warn(`Error removing track ${trackCfg.name}:`, e);
      }
    }
  }
}

// -------------------------------------------------------------
// Toolbar Pan, Zoom & Track Toggle Handlers
// -------------------------------------------------------------
function setupLocusControls() {
  const renderBtn = document.getElementById('locusRenderBtn');
  if (renderBtn) {
    renderBtn.addEventListener('click', () => {
      const cEl = document.getElementById('locusChromInput');
      const sEl = document.getElementById('locusStartInput');
      const eEl = document.getElementById('locusEndInput');
      const c = (cEl && cEl.value.trim()) || 'chr17';
      const s = (sEl && parseInt(sEl.value.trim(), 10)) || 7668000;
      let e = (eEl && parseInt(eEl.value.trim(), 10)) || 7688000;
      if (s >= e) e = s + 20000;
      const target = `${c}:${s}-${e}`;

      if (igvBrowserInstance && String(igvLoadedCaseId) === String(AppState.activeCaseId)) {
        igvBrowserInstance.search(target).catch(() => initNativeIgv(target));
      } else {
        initNativeIgv(target);
      }
    });
  }

  const panLeftBtn = document.getElementById('locusPanLeftBtn');
  if (panLeftBtn) {
    panLeftBtn.addEventListener('click', () => {
      if (!igvBrowserInstance) return;
      const cInput = document.getElementById('locusChromInput');
      const sInput = document.getElementById('locusStartInput');
      const eInput = document.getElementById('locusEndInput');
      const chrom = cInput ? cInput.value.trim() : 'chr17';
      const start = sInput ? parseInt(sInput.value.trim(), 10) : 7668000;
      const end = eInput ? parseInt(eInput.value.trim(), 10) : 7688000;
      const shift = Math.round((end - start) * 0.25);
      const newStart = Math.max(1, start - shift);
      const newEnd = end - shift;

      if (sInput) sInput.value = newStart;
      if (eInput) eInput.value = newEnd;
      igvBrowserInstance.search(`${chrom}:${newStart}-${newEnd}`);
    });
  }

  const panRightBtn = document.getElementById('locusPanRightBtn');
  if (panRightBtn) {
    panRightBtn.addEventListener('click', () => {
      if (!igvBrowserInstance) return;
      const cInput = document.getElementById('locusChromInput');
      const sInput = document.getElementById('locusStartInput');
      const eInput = document.getElementById('locusEndInput');
      const chrom = cInput ? cInput.value.trim() : 'chr17';
      const start = sInput ? parseInt(sInput.value.trim(), 10) : 7668000;
      const end = eInput ? parseInt(eInput.value.trim(), 10) : 7688000;
      const shift = Math.round((end - start) * 0.25);
      const newStart = start + shift;
      const newEnd = end + shift;

      if (sInput) sInput.value = newStart;
      if (eInput) eInput.value = newEnd;
      igvBrowserInstance.search(`${chrom}:${newStart}-${newEnd}`);
    });
  }

  const zoomInBtn = document.getElementById('locusZoomInBtn');
  if (zoomInBtn) {
    zoomInBtn.addEventListener('click', () => {
      if (igvBrowserInstance && typeof igvBrowserInstance.zoomIn === 'function') {
        igvBrowserInstance.zoomIn();
      }
    });
  }

  const zoomOutBtn = document.getElementById('locusZoomOutBtn');
  if (zoomOutBtn) {
    zoomOutBtn.addEventListener('click', () => {
      if (igvBrowserInstance && typeof igvBrowserInstance.zoomOut === 'function') {
        igvBrowserInstance.zoomOut();
      }
    });
  }

  const resetBtn = document.getElementById('locusResetViewBtn');
  if (resetBtn) {
    resetBtn.addEventListener('click', () => {
      window.jumpToIgvPreset('TP53');
    });
  }

  const reloadBtn = document.getElementById('locusReloadIgvBtn');
  if (reloadBtn) {
    reloadBtn.addEventListener('click', () => {
      window.resetIgvBrowser();
      initNativeIgv();
      if (typeof showToast === 'function') {
        showToast('Reloading native IGV.js tracks', 'info');
      }
    });
  }

  // Track Checkbox Toggles (category-based, supports multi-track EPI2ME bundles)
  const bamCb = document.getElementById('trackToggleBam');
  if (bamCb) {
    bamCb.addEventListener('change', () => toggleIgvTrackCategory('alignment', bamCb.checked, 'Phased ONT alignments (CRAM/BAM)'));
  }

  const genesCb = document.getElementById('trackToggleGenes');
  if (genesCb) {
    genesCb.addEventListener('change', () => toggleIgvTrackCategory('genes', genesCb.checked, 'Gene annotations'));
  }

  const covCb = document.getElementById('trackToggleCoverage');
  if (covCb) {
    covCb.addEventListener('change', () => toggleIgvTrackCategory('coverage', covCb.checked, 'ONT Depth Coverage'));
  }

  const snvCb = document.getElementById('trackToggleSnv');
  if (snvCb) {
    snvCb.addEventListener('change', () => toggleIgvTrackCategory('snv', snvCb.checked, 'Small Variants & STR tracks'));
  }

  const svCb = document.getElementById('trackToggleSv');
  if (svCb) {
    svCb.addEventListener('change', () => toggleIgvTrackCategory('sv', svCb.checked, 'Structural & Copy Number Variants'));
  }

  const methCb = document.getElementById('trackToggleMeth');
  if (methCb) {
    methCb.addEventListener('change', () => toggleIgvTrackCategory('methylation', methCb.checked, 'DNA Methylation (5mC) tracks'));
  }
}

document.addEventListener('DOMContentLoaded', () => {
  setupLocusGeneSearch();
  setupLocusControls();

  const locusSection = document.getElementById('locus-view');
  if (locusSection && locusSection.classList.contains('active')) {
    initNativeIgv();
  }
});
