// Human Phenotype Ontology (HPO) Multi-Select Filter & Clinical Dictionary Module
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
// Full Clinical Dictionary Browser (#hpo-view)
// =========================================================================
let hpoDictOffset = 0;
const HPO_DICT_LIMIT = 40;
let hpoDictTotal = 0;
let hpoDictInitialized = false;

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
        ? `Found <strong>${hpoDictTotal.toLocaleString()}</strong> HPO terms matching "<em>${escapeHpoHtml(q)}</em>"${data.matched_by_gene ? ` (includes phenotypes linked to gene <strong>${escapeHpoHtml(data.matched_by_gene)}</strong>)` : ''}.`
        : `Showing top annotated HPO terms out of <strong>${hpoDictTotal.toLocaleString()}</strong> total phenotypes.`;
    }

    if (tbody) {
      if (terms.length === 0) {
        tbody.innerHTML = '<tr><td colspan="4" style="text-align:center; padding:2rem; color:#64748b;">No matching HPO terms found.</td></tr>';
      } else {
        tbody.innerHTML = terms.map((t) => `
          <tr style="cursor:pointer;" onclick="inspectHpoTermDetail('${escapeHpoHtml(t.id)}')">
            <td style="font-family:monospace; font-weight:700; color:#0072ce;">${escapeHpoHtml(t.id)}</td>
            <td><strong>${escapeHpoHtml(t.name)}</strong></td>
            <td><span class="badge" style="background:#f1f5f9; color:#334155; border:1px solid #cbd5e1;">${t.gene_count}</span></td>
            <td style="font-size:0.74rem; color:#475569;">${escapeHpoHtml((t.sample_genes || []).slice(0, 6).join(', '))}${t.gene_count > 6 ? ' …' : ''}</td>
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

async function inspectHpoTermDetail(hpoId) {
  const card = document.getElementById('hpoDictDetailCard');
  if (!card) return;
  card.innerHTML = '<div style="text-align:center; padding:2rem; color:#64748b;"><i class="fa-solid fa-spinner fa-spin"></i> Loading associated genes...</div>';

  try {
    const res = await fetch(`/api/hpo/terms/${encodeURIComponent(hpoId)}`);
    const data = await res.json();
    if (!res.ok || !data.term) throw new Error(data.message || 'Not found');
    const t = data.term;
    const genes = t.genes || [];

    card.innerHTML = `
      <div style="display:flex; justify-content:space-between; align-items:flex-start; gap:0.5rem; margin-bottom:0.55rem;">
        <div>
          <span class="badge" style="background:#dbeafe; color:#1d4ed8; font-family:monospace; font-size:0.78rem;">${escapeHpoHtml(t.id)}</span>
          <h4 style="margin:0.35rem 0 0.15rem 0; font-size:1rem; color:#0b2545;">${escapeHpoHtml(t.name)}</h4>
          <div style="font-size:0.78rem; color:#475569;"><strong>${genes.length.toLocaleString()}</strong> associated human genes (JAX HPO)</div>
        </div>
        <a href="https://hpo.jax.org/browse/term/${encodeURIComponent(t.id)}" target="_blank" rel="noopener" class="btn btn-secondary" style="padding:0.2rem 0.55rem; font-size:0.74rem;">
          JAX HPO <i class="fa-solid fa-arrow-up-right-from-square"></i>
        </a>
      </div>

      <div style="display:flex; gap:0.4rem; flex-wrap:wrap; margin-bottom:0.75rem; padding-bottom:0.65rem; border-bottom:1px solid #e2e8f0;">
        <button type="button" class="btn btn-primary" style="padding:0.25rem 0.6rem; font-size:0.75rem;" onclick="applyHpoToView('${escapeHpoHtml(t.id)}', '${escapeHpoHtml(t.name)}', ${genes.length}, 'snv')">
          <i class="fa-solid fa-list-check"></i> Filter SNVs
        </button>
        <button type="button" class="btn btn-secondary" style="padding:0.25rem 0.6rem; font-size:0.75rem;" onclick="applyHpoToView('${escapeHpoHtml(t.id)}', '${escapeHpoHtml(t.name)}', ${genes.length}, 'sv')">
          <i class="fa-solid fa-scissors"></i> Filter SVs
        </button>
        <button type="button" class="btn btn-secondary" style="padding:0.25rem 0.6rem; font-size:0.75rem;" onclick="applyHpoToView('${escapeHpoHtml(t.id)}', '${escapeHpoHtml(t.name)}', ${genes.length}, 'meth')">
          <i class="fa-solid fa-circle-nodes"></i> Filter 5mC
        </button>
      </div>

      <div style="font-size:0.76rem; font-weight:700; color:#334155; margin-bottom:0.4rem;">Associated Genes:</div>
      <div style="display:flex; flex-wrap:wrap; gap:0.3rem; max-height:360px; overflow-y:auto;">
        ${genes.map((g) => `<span style="background:#f8fafc; border:1px solid #cbd5e1; color:#0f172a; font-family:monospace; font-size:0.74rem; padding:0.12rem 0.42rem; border-radius:4px;">${escapeHpoHtml(g)}</span>`).join('')}
      </div>
    `;
  } catch (err) {
    card.innerHTML = `<div style="color:#dc2626; padding:1rem;">Error: ${escapeHpoHtml(err.message)}</div>`;
  }
}

function applyHpoToView(hpoId, hpoName, geneCount, prefix) {
  addHpoFilterTerm(prefix, hpoId, hpoName, geneCount, false);
  const viewMap = { snv: 'snv-view', sv: 'sv-view', meth: 'methylation-view' };
  if (typeof switchView === 'function' && viewMap[prefix]) {
    switchView(viewMap[prefix]);
  }
  if (typeof HpoCallbacks[prefix] === 'function') {
    HpoCallbacks[prefix]();
  }
  if (typeof showToast === 'function') {
    showToast(`Applied ${hpoId} (${hpoName}) filter`, 'info');
  }
}

document.addEventListener('DOMContentLoaded', () => {
  initHpoMultiSelect('snv');
  initHpoMultiSelect('sv');
  initHpoMultiSelect('meth');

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
window.searchHpoDictionary = searchHpoDictionary;
window.prevHpoDictPage = prevHpoDictPage;
window.nextHpoDictPage = nextHpoDictPage;
window.resetHpoDictionarySearch = resetHpoDictionarySearch;
window.inspectHpoTermDetail = inspectHpoTermDetail;
window.applyHpoToView = applyHpoToView;
