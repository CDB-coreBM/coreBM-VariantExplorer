// Human Phenotype Ontology (HPO) Multi-Select Filter & Clinical Dictionaries Module
// Hospital Clínic de Barcelona - CoreBM Variant Explorer

const HpoFilterState = {
  snv: [],  // [{id, name, gene_count}]
  sv: [],
  meth: [],
};

const HpoCallbacks = {
  snv: () => { if (typeof loadSnvVariants === 'function') loadSnvVariants(true); },
  sv: () => { if (typeof loadSvVariants === 'function') loadSvVariants(true); },
  meth: () => { if (typeof loadMethylationRegions === 'function') loadMethylationRegions(); },
};

function escapeHpoHtml(str) {
  return String(str === null || str === undefined ? '' : str)
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

function getSelectedHpoIds(prefix) {
  return (HpoFilterState[prefix] || []).map((t) => t.id);
}

function renderHpoChips(prefix) {
  const chipsEl = document.getElementById(`${prefix}HpoChips`);
  if (!chipsEl) return;
  const list = HpoFilterState[prefix] || [];
  if (list.length === 0) {
    chipsEl.innerHTML = '';
    return;
  }
  chipsEl.innerHTML = list.map((t) => `
    <span class="hpo-selected-chip" title="${escapeHpoHtml(t.name)} (${t.gene_count || '?'} genes)">
      <strong>${escapeHpoHtml(t.id)}</strong> ${escapeHpoHtml(t.name.length > 26 ? t.name.slice(0, 24) + '…' : t.name)}
      <button type="button" class="hpo-chip-remove" onclick="removeHpoFilterTerm('${prefix}', '${escapeHpoHtml(t.id)}')" aria-label="Remove ${escapeHpoHtml(t.id)}">&times;</button>
    </span>
  `).join('');
}

function addHpoFilterTerm(prefix, id, name, geneCount, triggerReload = true) {
  if (!HpoFilterState[prefix]) HpoFilterState[prefix] = [];
  if (!HpoFilterState[prefix].some((t) => t.id === id)) {
    HpoFilterState[prefix].push({ id, name, gene_count: geneCount });
  }
  renderHpoChips(prefix);
  const input = document.getElementById(`${prefix}HpoInput`);
  const dropdown = document.getElementById(`${prefix}HpoDropdown`);
  if (input) input.value = '';
  if (dropdown) dropdown.style.display = 'none';
  if (triggerReload && typeof HpoCallbacks[prefix] === 'function') {
    HpoCallbacks[prefix]();
  }
}

function removeHpoFilterTerm(prefix, id) {
  if (!HpoFilterState[prefix]) return;
  HpoFilterState[prefix] = HpoFilterState[prefix].filter((t) => t.id !== id);
  renderHpoChips(prefix);
  if (typeof HpoCallbacks[prefix] === 'function') {
    HpoCallbacks[prefix]();
  }
}

function clearHpoSelection(prefix, triggerReload = false) {
  HpoFilterState[prefix] = [];
  renderHpoChips(prefix);
  const input = document.getElementById(`${prefix}HpoInput`);
  const dropdown = document.getElementById(`${prefix}HpoDropdown`);
  if (input) input.value = '';
  if (dropdown) dropdown.style.display = 'none';
  if (triggerReload && typeof HpoCallbacks[prefix] === 'function') {
    HpoCallbacks[prefix]();
  }
}

function initHpoMultiSelect(prefix) {
  const input = document.getElementById(`${prefix}HpoInput`);
  const dropdown = document.getElementById(`${prefix}HpoDropdown`);
  if (!input || !dropdown) return;

  let debounceTimer = null;
  input.addEventListener('input', () => {
    clearTimeout(debounceTimer);
    const q = input.value.trim();
    if (q.length < 2) {
      dropdown.style.display = 'none';
      return;
    }
    debounceTimer = setTimeout(async () => {
      try {
        const res = await fetch(`/api/hpo/search?q=${encodeURIComponent(q)}&limit=12`);
        if (!res.ok) return;
        const data = await res.json();
        const terms = data.terms || [];
        if (terms.length === 0) {
          dropdown.innerHTML = '<div style="padding:0.5rem 0.7rem; font-size:0.78rem; color:#64748b;">No matching HPO terms</div>';
        } else {
          dropdown.innerHTML = terms.map((t) => `
            <div class="hpo-dropdown-item" onmousedown="addHpoFilterTerm('${prefix}', '${escapeHpoHtml(t.id)}', '${escapeHpoHtml(t.name)}', ${t.gene_count || 0}, true)">
              <div style="display:flex; justify-content:space-between; gap:0.5rem;">
                <span><strong style="color:#0072ce;">${escapeHpoHtml(t.id)}</strong> · ${escapeHpoHtml(t.name)}</span>
                <span style="font-size:0.7rem; color:#64748b; white-space:nowrap;">${t.gene_count} genes</span>
              </div>
            </div>
          `).join('');
        }
        dropdown.style.display = 'block';
      } catch (err) {
        console.warn('HPO autocomplete error:', err);
      }
    }, 180);
  });

  input.addEventListener('blur', () => {
    setTimeout(() => { dropdown.style.display = 'none'; }, 180);
  });
}

// =========================================================================
// Clinical Dictionaries Tab: Additive Builder (Union/Intersection) + Panels
// =========================================================================
let hpoDictOffset = 0;
const HPO_DICT_LIMIT = 40;
let hpoDictTotal = 0;
let hpoDictInitialized = false;

const DictBuilderState = {
  items: [], // [{type: 'hpo', id, name, genes: [...]} | {type: 'gene', symbol}]
  mode: 'union', // 'union' (Sum, default) | 'intersection' (Overlap)
  geneFilterQuery: '',
  geneSort: 'az', // 'az' | 'za' | 'freq'
};

function switchDictTab(tab) {
  const hpoSec = document.getElementById('dictHpoSection');
  const panSec = document.getElementById('dictPanelsSection');
  const hpoBtn = document.getElementById('dictTabHpoBtn');
  const panBtn = document.getElementById('dictTabPanelsBtn');

  if (tab === 'panels') {
    if (hpoSec) hpoSec.style.display = 'none';
    if (panSec) panSec.style.display = 'block';
    if (hpoBtn) hpoBtn.className = 'btn btn-secondary';
    if (panBtn) panBtn.className = 'btn btn-primary';
    loadDictPanelsList();
  } else {
    if (hpoSec) hpoSec.style.display = 'block';
    if (panSec) panSec.style.display = 'none';
    if (hpoBtn) hpoBtn.className = 'btn btn-primary';
    if (panBtn) panBtn.className = 'btn btn-secondary';
  }
}

async function loadHpoDictionaryView() {
  if (!hpoDictInitialized) {
    hpoDictInitialized = true;
    try {
      const sRes = await fetch('/api/hpo/stats');
      if (sRes.ok) {
        const sData = await sRes.json();
        const badge = document.getElementById('hpoDictStatsBadge');
        if (badge) {
          badge.textContent = `${Number(sData.term_count || 0).toLocaleString()} HPO Terms · ${Number(sData.unique_gene_count || 0).toLocaleString()} Genes`;
        }
      }
    } catch (e) {
      console.warn('HPO stats error:', e);
    }
    searchHpoDictionary(0);
  }
}

function setDictCombineMode(mode) {
  DictBuilderState.mode = mode === 'intersection' ? 'intersection' : 'union';
  const uBtn = document.getElementById('hpoModeUnionBtn');
  const iBtn = document.getElementById('hpoModeIntersectBtn');
  if (uBtn) uBtn.className = DictBuilderState.mode === 'union' ? 'btn btn-primary' : 'btn btn-secondary';
  if (iBtn) iBtn.className = DictBuilderState.mode === 'intersection' ? 'btn btn-primary' : 'btn btn-secondary';
  renderDictCombinedGenes();
}

function clearDictBuilder() {
  DictBuilderState.items = [];
  DictBuilderState.geneFilterQuery = '';
  renderDictBuilderChips();
  renderDictCombinedGenes();
}

function renderDictBuilderChips() {
  const el = document.getElementById('hpoBuilderChips');
  if (!el) return;
  if (DictBuilderState.items.length === 0) {
    el.innerHTML = '<span style="font-size:0.74rem; color:#94a3b8;">No HPO terms or genes added yet. Type above or click any HPO term below to add it.</span>';
    return;
  }
  el.innerHTML = DictBuilderState.items.map((item, idx) => {
    if (item.type === 'hpo') {
      return `
        <span class="hpo-selected-chip" title="${escapeHpoHtml(item.name)} (${item.genes.length} genes)">
          <strong>${escapeHpoHtml(item.id)}</strong> ${escapeHpoHtml(item.name)} <span style="color:#475569;">(${item.genes.length})</span>
          <button type="button" class="hpo-chip-remove" onclick="removeDictBuilderItem(${idx})">&times;</button>
        </span>
      `;
    }
    return `
      <span class="hpo-selected-chip" style="background:#f0fdf4; border-color:#86efac; color:#166534;">
        <i class="fa-solid fa-dna" style="font-size:0.68rem;"></i> <strong>${escapeHpoHtml(item.symbol)}</strong>
        <button type="button" class="hpo-chip-remove" style="color:#15803d;" onclick="removeDictBuilderItem(${idx})">&times;</button>
      </span>
    `;
  }).join('');
}

function removeDictBuilderItem(idx) {
  DictBuilderState.items.splice(idx, 1);
  renderDictBuilderChips();
  renderDictCombinedGenes();
}

async function addHpoToDictBuilder(hpoId) {
  const idUp = (hpoId || '').trim().toUpperCase();
  if (!idUp) return;
  if (DictBuilderState.items.some((x) => x.type === 'hpo' && x.id === idUp)) {
    renderDictCombinedGenes();
    return;
  }
  try {
    const res = await fetch(`/api/hpo/terms/${encodeURIComponent(idUp)}`);
    const data = await res.json();
    if (!res.ok || !data.term) return;
    DictBuilderState.items.push({
      type: 'hpo',
      id: data.term.id,
      name: data.term.name,
      genes: data.term.genes || [],
    });
    const inp = document.getElementById('hpoBuilderInput');
    const dd = document.getElementById('hpoBuilderDropdown');
    if (inp) inp.value = '';
    if (dd) dd.style.display = 'none';
    renderDictBuilderChips();
    renderDictCombinedGenes();
  } catch (err) {
    console.error('Failed to add HPO term:', err);
  }
}

function addGeneFromBuilderInput() {
  const inp = document.getElementById('hpoBuilderInput');
  if (!inp) return;
  const raw = inp.value.trim();
  if (!raw) return;
  if (/^HP:\d+$/i.test(raw)) {
    addHpoToDictBuilder(raw);
    return;
  }
  const tokens = raw.split(/[\s,;]+/).map((s) => s.trim().toUpperCase()).filter(Boolean);
  tokens.forEach((sym) => {
    if (!DictBuilderState.items.some((x) => x.type === 'gene' && x.symbol === sym)) {
      DictBuilderState.items.push({ type: 'gene', symbol: sym });
    }
  });
  inp.value = '';
  const dd = document.getElementById('hpoBuilderDropdown');
  if (dd) dd.style.display = 'none';
  renderDictBuilderChips();
  renderDictCombinedGenes();
}

function renderDictCombinedGenes() {
  const card = document.getElementById('hpoDictDetailCard');
  if (!card) return;

  const items = DictBuilderState.items;
  if (items.length === 0) {
    card.innerHTML = `
      <div style="text-align: center; color: #64748b; padding: 2.5rem 1rem; font-size: 0.84rem;">
        <i class="fa-solid fa-hand-pointer" style="font-size: 1.6rem; color: #94a3b8; display: block; margin-bottom: 0.5rem;"></i>
        Add one or more HPO terms or genes above (or click any row on the left) to inspect, search, and sort the resulting gene set.
      </div>
    `;
    return;
  }

  // Compute gene membership counts across all added items
  const sets = items.map((it) => (it.type === 'hpo' ? new Set(it.genes) : new Set([it.symbol])));
  const freqMap = new Map();
  sets.forEach((s) => {
    s.forEach((g) => {
      freqMap.set(g, (freqMap.get(g) || 0) + 1);
    });
  });

  let combined = [];
  if (DictBuilderState.mode === 'intersection' && sets.length > 1) {
    freqMap.forEach((cnt, g) => {
      if (cnt === sets.length) combined.push({ gene: g, count: cnt });
    });
  } else {
    freqMap.forEach((cnt, g) => {
      combined.push({ gene: g, count: cnt });
    });
  }

  const totalBeforeFilter = combined.length;
  const q = (DictBuilderState.geneFilterQuery || '').trim().toUpperCase();
  if (q) {
    combined = combined.filter((x) => x.gene.includes(q));
  }

  if (DictBuilderState.geneSort === 'za') {
    combined.sort((a, b) => b.gene.localeCompare(a.gene));
  } else if (DictBuilderState.geneSort === 'freq') {
    combined.sort((a, b) => (b.count - a.count) || a.gene.localeCompare(b.gene));
  } else {
    combined.sort((a, b) => a.gene.localeCompare(b.gene));
  }

  const modeBadge = DictBuilderState.mode === 'intersection'
    ? `<span class="badge" style="background:#fef3c7; color:#92400e; border:1px solid #fcd34d; font-size:0.72rem;">Overlap / Intersection (${sets.length} sets)</span>`
    : `<span class="badge" style="background:#dbeafe; color:#1d4ed8; border:1px solid #93c5fd; font-size:0.72rem;">Sum / Union (${sets.length} ${sets.length === 1 ? 'item' : 'items'})</span>`;

  const hpoLinks = items
    .filter((x) => x.type === 'hpo')
    .map((x) => `<a href="https://hpo.jax.org/browse/term/${encodeURIComponent(x.id)}" target="_blank" rel="noopener" style="font-size:0.72rem; color:#0072ce; margin-right:0.45rem;">${escapeHpoHtml(x.id)} <i class="fa-solid fa-arrow-up-right-from-square" style="font-size:0.64rem;"></i></a>`)
    .join('');

  card.innerHTML = `
    <div style="display:flex; justify-content:space-between; align-items:flex-start; flex-wrap:wrap; gap:0.5rem; margin-bottom:0.55rem;">
      <div>
        <div style="display:flex; align-items:center; gap:0.45rem; flex-wrap:wrap;">
          <strong style="font-size:0.95rem; color:#0b2545;">Resulting Gene Set</strong>
          ${modeBadge}
        </div>
        <div style="font-size:0.76rem; color:#475569; margin-top:0.2rem;">
          Showing <strong>${combined.length.toLocaleString()}</strong>${q ? ` of ${totalBeforeFilter.toLocaleString()}` : ''} genes
        </div>
        ${hpoLinks ? `<div style="margin-top:0.2rem;">${hpoLinks}</div>` : ''}
      </div>
    </div>

    <div style="display:flex; gap:0.45rem; align-items:center; margin-bottom:0.65rem; flex-wrap:wrap;">
      <input type="text" id="dictGeneSearchInput" class="filter-control" style="flex:1; min-width:150px; font-size:0.78rem;" placeholder="Filter genes (e.g. BRCA, SCN)..." value="${escapeHpoHtml(DictBuilderState.geneFilterQuery)}" oninput="onDictGeneFilterInput(this.value)">
      <select id="dictGeneSortSelect" class="filter-control" style="font-size:0.78rem;" onchange="onDictGeneSortChange(this.value)">
        <option value="az" ${DictBuilderState.geneSort === 'az' ? 'selected' : ''}>Sort: A &rarr; Z</option>
        <option value="za" ${DictBuilderState.geneSort === 'za' ? 'selected' : ''}>Sort: Z &rarr; A</option>
        <option value="freq" ${DictBuilderState.geneSort === 'freq' ? 'selected' : ''}>Sort: Overlap Count</option>
      </select>
    </div>

    <div style="display:flex; flex-wrap:wrap; gap:0.32rem; max-height:410px; overflow-y:auto;">
      ${combined.length === 0
        ? '<div style="width:100%; text-align:center; color:#64748b; padding:1.5rem; font-size:0.8rem;">No genes match the current selection / filter.</div>'
        : combined.map((x) => {
            const multiBadge = sets.length > 1 && x.count > 1
              ? `<span style="background:#dbeafe; color:#1d4ed8; font-size:0.66rem; font-weight:700; padding:0 0.25rem; border-radius:999px; margin-left:0.25rem;">${x.count}/${sets.length}</span>`
              : '';
            return `<span style="background:#f8fafc; border:1px solid #cbd5e1; color:#0f172a; font-family:monospace; font-size:0.74rem; padding:0.14rem 0.44rem; border-radius:4px;">${escapeHpoHtml(x.gene)}${multiBadge}</span>`;
          }).join('')}
    </div>
  `;

  // Keep focus & cursor at end of gene filter input if typing
  if (q) {
    const fEl = document.getElementById('dictGeneSearchInput');
    if (fEl) {
      fEl.focus();
      fEl.setSelectionRange(fEl.value.length, fEl.value.length);
    }
  }
}

function onDictGeneFilterInput(val) {
  DictBuilderState.geneFilterQuery = val || '';
  renderDictCombinedGenes();
}

function onDictGeneSortChange(val) {
  DictBuilderState.geneSort = val || 'az';
  renderDictCombinedGenes();
}

async function searchHpoDictionary(offset = 0) {
  hpoDictOffset = Math.max(0, offset);
  const input = document.getElementById('hpoDictSearchInput');
  const q = input ? input.value.trim() : '';
  const tbody = document.getElementById('hpoDictTableBody');
  const sumEl = document.getElementById('hpoDictResultSummary');

  if (tbody) {
    tbody.innerHTML = '<tr><td colspan="4" style="text-align:center; padding:1.5rem; color:#64748b;"><i class="fa-solid fa-spinner fa-spin"></i> Searching HPO catalog...</td></tr>';
  }

  try {
    const res = await fetch(`/api/hpo/search?q=${encodeURIComponent(q)}&limit=${HPO_DICT_LIMIT}&offset=${hpoDictOffset}`);
    const data = await res.json();
    hpoDictTotal = data.total || 0;
    const terms = data.terms || [];

    if (sumEl) {
      sumEl.innerHTML = q
        ? `Found <strong>${hpoDictTotal.toLocaleString()}</strong> HPO terms matching "<em>${escapeHpoHtml(q)}</em>"${data.matched_by_gene ? ` (includes phenotypes linked to <strong>${escapeHpoHtml(data.matched_by_gene)}</strong>)` : ''}.`
        : `Showing top annotated HPO terms out of <strong>${hpoDictTotal.toLocaleString()}</strong> total phenotypes.`;
    }

    if (tbody) {
      if (terms.length === 0) {
        tbody.innerHTML = '<tr><td colspan="4" style="text-align:center; padding:2rem; color:#64748b;">No matching HPO terms found.</td></tr>';
      } else {
        tbody.innerHTML = terms.map((t) => `
          <tr style="cursor:pointer;" onclick="addHpoToDictBuilder('${escapeHpoHtml(t.id)}')">
            <td style="font-family:monospace; font-weight:700; color:#0072ce;">${escapeHpoHtml(t.id)}</td>
            <td><strong>${escapeHpoHtml(t.name)}</strong></td>
            <td><span class="badge" style="background:#f1f5f9; color:#334155; border:1px solid #cbd5e1;">${t.gene_count}</span></td>
            <td>
              <button type="button" class="btn btn-secondary" style="padding:0.12rem 0.42rem; font-size:0.72rem;" onclick="event.stopPropagation(); addHpoToDictBuilder('${escapeHpoHtml(t.id)}')">
                <i class="fa-solid fa-plus"></i>
              </button>
            </td>
          </tr>
        `).join('');
      }
    }

    const pageNum = Math.floor(hpoDictOffset / HPO_DICT_LIMIT) + 1;
    const totalPages = Math.max(1, Math.ceil(hpoDictTotal / HPO_DICT_LIMIT));
    const pageInfo = document.getElementById('hpoDictPageInfo');
    if (pageInfo) pageInfo.textContent = `Page ${pageNum} of ${totalPages.toLocaleString()} (${hpoDictTotal.toLocaleString()} terms)`;
    const prevBtn = document.getElementById('hpoDictPrevBtn');
    const nextBtn = document.getElementById('hpoDictNextBtn');
    if (prevBtn) prevBtn.disabled = hpoDictOffset <= 0;
    if (nextBtn) nextBtn.disabled = hpoDictOffset + HPO_DICT_LIMIT >= hpoDictTotal;
  } catch (err) {
    console.error('HPO dictionary search failed:', err);
  }
}

function prevHpoDictPage() {
  if (hpoDictOffset > 0) searchHpoDictionary(Math.max(0, hpoDictOffset - HPO_DICT_LIMIT));
}

function nextHpoDictPage() {
  if (hpoDictOffset + HPO_DICT_LIMIT < hpoDictTotal) searchHpoDictionary(hpoDictOffset + HPO_DICT_LIMIT);
}

function resetHpoDictionarySearch() {
  const input = document.getElementById('hpoDictSearchInput');
  if (input) input.value = '';
  searchHpoDictionary(0);
}

// =========================================================================
// Virtual Gene Panels Sub-Tab inside Clinical Dictionaries
// =========================================================================
let dictActivePanelGenes = [];
let dictActivePanelMeta = null;
let dictPanelGeneFilter = '';
let dictPanelGeneSort = 'az';

async function loadDictPanelsList() {
  const listEl = document.getElementById('dictPanelsListContainer');
  if (!listEl) return;
  try {
    const res = await fetch('/api/panels');
    const data = await res.json();
    const panels = data.panels || [];
    if (panels.length === 0) {
      listEl.innerHTML = '<div style="text-align:center; color:#64748b; padding:1.5rem;">No Virtual Gene Panels defined.</div>';
      return;
    }
    listEl.innerHTML = panels.map((p) => `
      <div onclick="inspectDictPanel(${p.id})" style="background:#f8fafc; border:1px solid #cbd5e1; border-radius:6px; padding:0.65rem 0.8rem; cursor:pointer; transition:border-color 0.15s;">
        <div style="display:flex; justify-content:space-between; align-items:center; gap:0.4rem;">
          <strong style="font-size:0.86rem; color:#0b2545;">${escapeHpoHtml(p.name)}</strong>
          <span class="badge" style="background:#dbeafe; color:#1d4ed8; font-size:0.7rem;">${escapeHpoHtml(p.version_str || 'v1.0')}</span>
        </div>
        <div style="font-size:0.74rem; color:#475569; margin-top:0.2rem; display:flex; justify-content:space-between;">
          <span>${escapeHpoHtml(p.category || 'Clinical')} · <code>${escapeHpoHtml(p.code || '')}</code></span>
          <strong>${p.gene_count || 0} genes</strong>
        </div>
      </div>
    `).join('');
  } catch (err) {
    listEl.innerHTML = `<div style="color:#dc2626; padding:1rem;">Error loading panels: ${escapeHpoHtml(err.message)}</div>`;
  }
}

async function inspectDictPanel(panelId) {
  const detailEl = document.getElementById('dictPanelDetailContainer');
  if (!detailEl) return;
  detailEl.innerHTML = '<div style="text-align:center; padding:2rem; color:#64748b;"><i class="fa-solid fa-spinner fa-spin"></i> Loading panel genes...</div>';
  try {
    const res = await fetch(`/api/panels/${panelId}`);
    const data = await res.json();
    const p = data.panel || {};
    dictActivePanelMeta = p;
    dictActivePanelGenes = p.active_genes || [];
    dictPanelGeneFilter = '';
    renderDictPanelDetail();
  } catch (err) {
    detailEl.innerHTML = `<div style="color:#dc2626; padding:1rem;">Error: ${escapeHpoHtml(err.message)}</div>`;
  }
}

function renderDictPanelDetail() {
  const detailEl = document.getElementById('dictPanelDetailContainer');
  if (!detailEl || !dictActivePanelMeta) return;
  const p = dictActivePanelMeta;
  let genes = [...dictActivePanelGenes];
  const q = dictPanelGeneFilter.trim().toUpperCase();
  if (q) genes = genes.filter((g) => g.toUpperCase().includes(q));
  genes.sort((a, b) => (dictPanelGeneSort === 'za' ? b.localeCompare(a) : a.localeCompare(b)));

  detailEl.innerHTML = `
    <div style="display:flex; justify-content:space-between; align-items:flex-start; flex-wrap:wrap; gap:0.5rem; margin-bottom:0.6rem;">
      <div>
        <h4 style="margin:0 0 0.2rem 0; font-size:1rem; color:#0b2545;">${escapeHpoHtml(p.name)}</h4>
        <div style="font-size:0.78rem; color:#475569;">${escapeHpoHtml(p.description || '')}</div>
      </div>
      <button type="button" class="btn btn-secondary" style="padding:0.22rem 0.6rem; font-size:0.76rem;" onclick="openGenePanelModal()">
        <i class="fa-solid fa-pen-to-square"></i> Edit / New Version
      </button>
    </div>
    <div style="display:flex; gap:0.45rem; align-items:center; margin-bottom:0.6rem;">
      <input type="text" id="dictPanelGeneSearchInput" class="filter-control" style="flex:1; font-size:0.78rem;" placeholder="Search gene in panel..." value="${escapeHpoHtml(dictPanelGeneFilter)}" oninput="dictPanelGeneFilter=this.value; renderDictPanelDetail();">
      <select class="filter-control" style="font-size:0.78rem;" onchange="dictPanelGeneSort=this.value; renderDictPanelDetail();">
        <option value="az" ${dictPanelGeneSort === 'az' ? 'selected' : ''}>A &rarr; Z</option>
        <option value="za" ${dictPanelGeneSort === 'za' ? 'selected' : ''}>Z &rarr; A</option>
      </select>
    </div>
    <div style="font-size:0.75rem; color:#475569; margin-bottom:0.4rem;">Showing <strong>${genes.length}</strong> of ${dictActivePanelGenes.length} curated genes:</div>
    <div style="display:flex; flex-wrap:wrap; gap:0.3rem; max-height:380px; overflow-y:auto;">
      ${genes.map((g) => `<span style="background:#f8fafc; border:1px solid #cbd5e1; color:#0f172a; font-family:monospace; font-size:0.74rem; padding:0.14rem 0.44rem; border-radius:4px;">${escapeHpoHtml(g)}</span>`).join('')}
    </div>
  `;
  if (q) {
    const inp = document.getElementById('dictPanelGeneSearchInput');
    if (inp) { inp.focus(); inp.setSelectionRange(inp.value.length, inp.value.length); }
  }
}

function initDictBuilderAutocomplete() {
  const input = document.getElementById('hpoBuilderInput');
  const dropdown = document.getElementById('hpoBuilderDropdown');
  if (!input || !dropdown) return;

  let timer = null;
  input.addEventListener('input', () => {
    clearTimeout(timer);
    const q = input.value.trim();
    if (q.length < 2) { dropdown.style.display = 'none'; return; }
    timer = setTimeout(async () => {
      try {
        const res = await fetch(`/api/hpo/search?q=${encodeURIComponent(q)}&limit=10`);
        if (!res.ok) return;
        const data = await res.json();
        const terms = data.terms || [];
        dropdown.innerHTML = terms.length === 0
          ? `<div class="hpo-dropdown-item" onmousedown="addGeneFromBuilderInput()"><i class="fa-solid fa-dna" style="color:#16a34a;"></i> Add gene symbol <strong>${escapeHpoHtml(q.toUpperCase())}</strong></div>`
          : terms.map((t) => `
              <div class="hpo-dropdown-item" onmousedown="addHpoToDictBuilder('${escapeHpoHtml(t.id)}')">
                <div style="display:flex; justify-content:space-between; gap:0.5rem;">
                  <span><strong style="color:#0072ce;">${escapeHpoHtml(t.id)}</strong> · ${escapeHpoHtml(t.name)}</span>
                  <span style="font-size:0.7rem; color:#64748b;">${t.gene_count} genes</span>
                </div>
              </div>
            `).join('');
        dropdown.style.display = 'block';
      } catch (e) { /* ignore */ }
    }, 180);
  });

  input.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      e.preventDefault();
      addGeneFromBuilderInput();
    }
  });

  input.addEventListener('blur', () => {
    setTimeout(() => { dropdown.style.display = 'none'; }, 180);
  });
}

document.addEventListener('DOMContentLoaded', () => {
  initHpoMultiSelect('snv');
  initHpoMultiSelect('sv');
  initHpoMultiSelect('meth');
  initDictBuilderAutocomplete();
  renderDictBuilderChips();

  const dictInput = document.getElementById('hpoDictSearchInput');
  if (dictInput) {
    dictInput.addEventListener('keydown', (e) => {
      if (e.key === 'Enter') searchHpoDictionary(0);
    });
  }
});

window.getSelectedHpoIds = getSelectedHpoIds;
window.addHpoFilterTerm = addHpoFilterTerm;
window.removeHpoFilterTerm = removeHpoFilterTerm;
window.clearHpoSelection = clearHpoSelection;
window.loadHpoDictionaryView = loadHpoDictionaryView;
window.switchDictTab = switchDictTab;
window.setDictCombineMode = setDictCombineMode;
window.clearDictBuilder = clearDictBuilder;
window.addHpoToDictBuilder = addHpoToDictBuilder;
window.addGeneFromBuilderInput = addGeneFromBuilderInput;
window.removeDictBuilderItem = removeDictBuilderItem;
window.onDictGeneFilterInput = onDictGeneFilterInput;
window.onDictGeneSortChange = onDictGeneSortChange;
window.searchHpoDictionary = searchHpoDictionary;
window.prevHpoDictPage = prevHpoDictPage;
window.nextHpoDictPage = nextHpoDictPage;
window.resetHpoDictionarySearch = resetHpoDictionarySearch;
window.loadDictPanelsList = loadDictPanelsList;
window.inspectDictPanel = inspectDictPanel;
