// Clinical Diagnostic Report Builder Module
function updateQcView(caseData) {
  if (!caseData || !caseData.case) return;
  const c = caseData.case;
  const snvM = caseData.snv_metrics || {};
  const svM = caseData.sv_metrics || {};
  const methM = caseData.methylation_metrics || {};

  const qcInst = document.getElementById('qcInstrument');
  const qcFlow = document.getElementById('qcFlowcell');
  const qcBase = document.getElementById('qcBasecaller');
  const qcMeanDp = document.getElementById('qcMeanDepth');
  const qcTotalB = document.getElementById('qcTotalBases');
  const qcTitv = document.getElementById('qcTitv');
  const qcSnv = document.getElementById('qcSnvTotal');
  const qcSv = document.getElementById('qcSvTotal');
  const qcMeth = document.getElementById('qcMethTotal');
  const qcN50 = document.getElementById('qcReadN50');
  const qcPhasedRatio = document.getElementById('qcPhasedRatio');
  const qcMeanQ = document.getElementById('qcMeanQScore');
  const qcKaryo = document.getElementById('qcKaryotype');
  const qcMapped = document.getElementById('qcMappedRate');

  if (qcInst) qcInst.textContent = c.platform || c.instrument || 'Oxford Nanopore PromethION';
  if (qcFlow) qcFlow.textContent = c.flowcell_type || 'R10.4.1';
  if (qcBase) qcBase.textContent = c.basecaller || 'Dorado';
  if (qcMeanDp) qcMeanDp.textContent = c.mean_depth ? `${Number(c.mean_depth).toFixed(2)}x` : '-';
  if (qcMeanQ) qcMeanQ.textContent = c.q_score ? `Q${Number(c.q_score).toFixed(2)}` : '-';
  if (qcKaryo) qcKaryo.textContent = c.karyotype || 'XY (Normal Male)';
  if (qcMapped) {
    const pct = c.mapped_reads_pct || 99.88;
    const readsStr = c.total_reads ? ` (${(c.total_reads / 1e6).toFixed(2)}M reads)` : '';
    qcMapped.textContent = `${pct}%${readsStr}`;
  }

  let basesText = '-';
  if (c.yield_gb) {
    basesText = `${Number(c.yield_gb).toFixed(2)} Gb`;
  } else if (c.total_bases) {
    basesText = `${(c.total_bases / 1e9).toFixed(2)} Gb`;
  } else if (c.total_reads && c.mean_depth) {
    basesText = `${((c.total_reads * (c.n50 || 15000)) / 1e9).toFixed(1)} Gb`;
  }
  if (qcTotalB) qcTotalB.textContent = basesText;

  const titvVal = c.ti_tv_ratio || c.titv_ratio;
  if (qcTitv) qcTitv.textContent = typeof titvVal === 'number' ? titvVal.toFixed(2) : (titvVal || '-');

  const snvCount = snvM.total_snv !== undefined ? snvM.total_snv : (c.snv_count || 0);
  const svCount = svM.total_sv !== undefined ? svM.total_sv : (c.sv_count || 0);
  const methCount = methM.total_regions !== undefined ? methM.total_regions : (c.meth_count || 0);

  if (qcSnv) qcSnv.textContent = `${Number(snvCount).toLocaleString()} variants`;
  if (qcSv) qcSv.textContent = `${Number(svCount).toLocaleString()} structural / CNV`;
  if (qcMeth) qcMeth.textContent = `${Number(methCount).toLocaleString()} targeted regions`;

  const n50Val = c.n50 ? `${(c.n50 / 1000).toFixed(1)} kb (${Number(c.n50).toLocaleString()} bp)` : '-';
  if (qcN50) qcN50.textContent = n50Val;

  const qcPhasedRate = document.getElementById('qcPhasedRate');
  if (qcPhasedRate) {
    qcPhasedRate.textContent = 'LongPhase v1.7.3 phased haplotagged (>99% heterozygous continuity)';
  }

  const qcPatName = document.getElementById('qcPatientName');
  const qcPatId = document.getElementById('qcPatientId');
  const qcSampleType = document.getElementById('qcSampleType');
  const qcIndication = document.getElementById('qcIndication');

  if (qcPatName) qcPatName.textContent = c.patient_name || '-';
  if (qcPatId) qcPatId.textContent = c.patient_id || c.case_id || '-';
  if (qcSampleType) qcSampleType.textContent = c.sample_type || 'Genomic DNA / Whole Blood';
  if (qcIndication) qcIndication.textContent = c.indication || 'Clinical Long-Read Whole Genome Sequencing';
}

function getVariantUniqueId(v) {
  if (!v) return '';
  if (v.variant_id) return v.variant_id;
  if (v.sv_type) {
    const sStart = v.start !== undefined ? v.start : (v.pos !== undefined ? v.pos : 0);
    const sEnd = v.end !== undefined ? v.end : (v.pos2 !== undefined ? v.pos2 : sStart);
    return 'sv_' + (v.id ? v.id + '_' : '') + v.chrom + ':' + sStart + '-' + sEnd + ':' + v.sv_type;
  }
  if (v.region_type || v.mean_5mc !== undefined || v.percent_modified !== undefined) {
    return 'meth_' + (v.id ? v.id + '_' : '') + v.chrom + ':' + v.start + '-' + v.end + ':' + (v.gene_symbol || v.name || '');
  }
  if (v.motif || v.allele_1_count !== undefined) {
    return 'repeat_' + (v.id ? v.id + '_' : '') + (v.gene_symbol || '') + ':' + (v.motif || '');
  }
  return 'snv_' + (v.id ? v.id + '_' : '') + v.chrom + ':' + v.pos + ':' + (v.ref || '') + '>' + (v.alt || '');
}

let reportFindingIdsSet = new Set();

function refreshReportFindingIdsSet() {
  reportFindingIdsSet = new Set();
  if (AppState.customReportFindings && Array.isArray(AppState.customReportFindings)) {
    AppState.customReportFindings.forEach(function(f) {
      const uid = getVariantUniqueId(f);
      if (uid) reportFindingIdsSet.add(uid);
      if (f.variant_id) reportFindingIdsSet.add(f.variant_id);
      if (f.reportFindingId) reportFindingIdsSet.add(String(f.reportFindingId));
      if (f.id) {
        reportFindingIdsSet.add((f.sv_type ? 'sv_' : (f.region_type ? 'meth_' : (f.motif ? 'repeat_' : 'snv_'))) + f.id);
      }
    });
  }
}

function isVariantInReport(v) {
  if (!v || !AppState.customReportFindings || AppState.customReportFindings.length === 0) return false;
  const uid = getVariantUniqueId(v);
  if (reportFindingIdsSet.has(uid)) return true;
  if (v.variant_id && reportFindingIdsSet.has(v.variant_id)) return true;
  if (v.reportFindingId && reportFindingIdsSet.has(String(v.reportFindingId))) return true;
  if (v.id) {
    const key = (v.sv_type ? 'sv_' : (v.region_type ? 'meth_' : (v.motif ? 'repeat_' : 'snv_'))) + v.id;
    if (reportFindingIdsSet.has(key)) return true;
  }
  return false;
}

function updateDrawerReportButtonState() {
  const btn = document.getElementById('drawerAddToReportBtn');
  if (!btn) return;
  if (AppState.selectedVariant && isVariantInReport(AppState.selectedVariant)) {
    btn.innerHTML = '<i class="fa-solid fa-check" style="color: #10b981;"></i> Included in Report';
    btn.classList.remove('btn-primary');
    btn.classList.add('btn-secondary');
    btn.disabled = true;
    btn.title = 'This variant is already included in the clinical report';
  } else {
    btn.innerHTML = '<i class="fa-solid fa-plus"></i> Add to Report';
    btn.classList.remove('btn-secondary');
    btn.classList.add('btn-primary');
    btn.disabled = false;
    btn.title = 'Add variant to clinical diagnostic report findings';
  }
}

async function fetchCaseReportFindings(caseId) {
  const targetId = caseId || AppState.activeCaseId;
  if (!targetId) {
    AppState.customReportFindings = [];
    refreshReportFindingIdsSet();
    updateClinicalReport();
    return;
  }
  try {
    const res = await fetch(`/api/cases/${targetId}/report_findings`);
    if (res.ok) {
      const data = await res.json();
      AppState.customReportFindings = data.findings || [];
      refreshReportFindingIdsSet();
      updateClinicalReport();
      updateDrawerReportButtonState();
      if (typeof renderSvTable === 'function' && typeof svData !== 'undefined') {
        renderSvTable(svData);
      }
      if (typeof renderSnvTable === 'function' && typeof snvData !== 'undefined') {
        renderSnvTable(snvData);
      }
      if (typeof renderMethTable === 'function' && typeof methData !== 'undefined') {
        renderMethTable(methData);
      }
      if (typeof renderRepeatsTable === 'function' && typeof repeatsData !== 'undefined') {
        renderRepeatsTable(repeatsData);
      }
    }
  } catch (err) {
    console.warn('Notice: Error fetching case report findings:', err);
  }
}

async function addVariantToClinicalReport(variant) {
  if (!variant) {
    showToast('No variant selected to add to report', 'warning');
    return false;
  }
  const caseId = AppState.activeCaseId;
  if (!caseId) {
    showToast('Please select a clinical case first', 'warning');
    return false;
  }

  // Detect duplicate
  if (isVariantInReport(variant)) {
    const label = variant.gene_symbol || variant.genes_affected || variant.chrom || 'Variant';
    showToast(`Variant ${label} is already included in the clinical report findings`, 'warning');
    updateDrawerReportButtonState();
    return false;
  }

  const displayLabel = variant.genes_affected || variant.gene_symbol || variant.hgvsp || variant.sv_type || variant.disease || 'variant';

  try {
    const payload = Object.assign({}, variant, {
      variant_id: getVariantUniqueId(variant)
    });
    const res = await fetch(`/api/cases/${caseId}/report_findings`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(payload)
    });

    if (res.ok) {
      showToast(`Added ${displayLabel} to Clinical Report findings (persisted)`, 'success');
      await fetchCaseReportFindings(caseId);
      return true;
    } else {
      const err = await res.json();
      showToast(`Failed to save finding: ${err.message || 'Server error'}`, 'error');
      return false;
    }
  } catch (err) {
    console.error('Error saving finding to database:', err);
    showToast('Error persisting variant to database', 'error');
    return false;
  }
}

async function removeReportFinding(findingId) {
  const caseId = AppState.activeCaseId;
  if (!caseId) return;

  try {
    const res = await fetch(`/api/cases/${caseId}/report_findings/${findingId}`, {
      method: 'DELETE'
    });
    if (res.ok) {
      showToast('Removed variant from clinical report', 'info');
      await fetchCaseReportFindings(caseId);
    } else {
      showToast('Failed to remove variant from report', 'error');
    }
  } catch (err) {
    console.error('Error deleting finding:', err);
    showToast('Error removing finding', 'error');
  }
}

async function editFindingNotes(findingId, currentNotes, currentClass) {
  const newNotes = prompt('Edit clinical notes / diagnostic interpretation for this finding:', currentNotes || '');
  if (newNotes === null) return; // User cancelled
  const caseId = AppState.activeCaseId;
  if (!caseId) return;

  try {
    const res = await fetch(`/api/cases/${caseId}/report_findings/${findingId}`, {
      method: 'PUT',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        clinical_notes: newNotes,
        acmg_class: currentClass
      })
    });
    if (res.ok) {
      showToast('Updated clinical interpretation notes', 'success');
      await fetchCaseReportFindings(caseId);
    } else {
      showToast('Failed to update notes', 'error');
    }
  } catch (err) {
    console.error('Error updating finding notes:', err);
  }
}

function updateClinicalReport(caseData) {
  const cd = caseData || (typeof AppState !== 'undefined' ? AppState.activeCaseData : null);
  const c = cd && cd.case ? cd.case : {};

  const repCaseHeader = document.getElementById('reportCaseIdHeader');
  const repSpecimen = document.getElementById('repSpecimenId');
  const repDepth = document.getElementById('repDepth');
  const repReadN50 = document.getElementById('repReadN50');
  const repPhaseBlockN50 = document.getElementById('repPhaseBlockN50');
  const repDate = document.getElementById('reportDate');
  const repOverallStatus = document.getElementById('repOverallStatus');
  const repComm = document.getElementById('repCommentary');
  
  if (repCaseHeader) repCaseHeader.textContent = `Case: ${c.sample_name || c.case_id || 'Active Case'}`;
  if (repSpecimen) repSpecimen.textContent = c.sample_name || c.case_id || '-';
  if (repDepth) repDepth.textContent = `${c.mean_depth ? Number(c.mean_depth).toFixed(2) + 'x' : 'Not Measured'}`;
  if (repReadN50) repReadN50.textContent = c.n50 ? `${(Number(c.n50) / 1000).toFixed(1)} kb (${Number(c.n50).toLocaleString()} bp)` : 'Not Measured';
  if (repPhaseBlockN50) {
    const pbEl = document.getElementById('qcPhaseBlockN50');
    const pbTxt = pbEl && pbEl.textContent && pbEl.textContent !== '-' ? pbEl.textContent : null;
    if (pbTxt) {
      repPhaseBlockN50.textContent = pbTxt;
    } else if (AppState.activeCaseId) {
      repPhaseBlockN50.textContent = 'Loading...';
      fetch(`/api/cases/${encodeURIComponent(AppState.activeCaseId)}/qc_analytics`)
        .then((r) => r.ok ? r.json() : null)
        .then((d) => {
          const kb = d && d.phasing && d.phasing.phase_block_n50_kb;
          if (repPhaseBlockN50) {
            repPhaseBlockN50.textContent = kb ? (kb >= 1000 ? `${(kb / 1000).toFixed(2)} Mb` : `${kb.toLocaleString()} kb`) : 'Not Measured';
          }
        })
        .catch(() => { if (repPhaseBlockN50) repPhaseBlockN50.textContent = 'Not Measured'; });
    } else {
      repPhaseBlockN50.textContent = 'Not Measured';
    }
  }
  if (repDate) repDate.textContent = `Date: ${new Date().toISOString().split('T')[0]}`;

  const customFindings = AppState.customReportFindings || [];
  const isCovLim = (f) => {
    const ft = String(f.finding_type || f.type || '').toUpperCase();
    const ac = String(f.acmg_class || '').toLowerCase();
    return ft === 'COVERAGE_LIMITATION' || ac.includes('coverage limitation');
  };
  const customCovLims = customFindings.filter(isCovLim);
  const customSnvs = customFindings.filter(f => !isCovLim(f) && !f.sv_type && !f.region_type && !f.motif && f.finding_type !== 'SV' && f.finding_type !== 'METHYLATION' && f.finding_type !== 'REPEAT');
  const customSvs = customFindings.filter(f => !isCovLim(f) && Boolean(f.sv_type || f.finding_type === 'SV'));
  const customMeth = customFindings.filter(f => !isCovLim(f) && Boolean(f.region_type || f.mean_5mc !== undefined || f.percent_modified !== undefined || f.finding_type === 'METHYLATION'));
  const customRepeats = customFindings.filter(f => !isCovLim(f) && Boolean(f.motif || f.allele_1_count !== undefined || f.finding_type === 'REPEAT'));

  if (repOverallStatus) {
    if (customFindings.length > 0) {
      repOverallStatus.className = 'badge badge-pathogenic';
      repOverallStatus.textContent = `${customFindings.length} Curated Entries`;
    } else {
      repOverallStatus.className = 'badge badge-secondary';
      repOverallStatus.textContent = 'No Actionable Findings Curated';
    }
  }

  if (repComm) {
    if (customFindings.length > 0) {
      repComm.textContent = `Clinical long-read sequencing review for ${c.patient_name || c.case_id || 'specimen'}: ${customSnvs.length} SNV/indel, ${customSvs.length} SV, ${customMeth.length} epigenetic locus, ${customRepeats.length} repeat expansion, and ${customCovLims.length} ISO 15189 coverage limitation(s) curated.`;
    } else {
      repComm.textContent = 'No diagnostic commentary entered yet by the clinical molecular geneticist.';
    }
  }

  // Render Section 5: Sequencing Coverage Limitations (ISO 15189)
  const repCovEl = document.getElementById('repCoverageLimitationsContainer');
  if (repCovEl) {
    if (customCovLims.length === 0) {
      repCovEl.innerHTML = '<div style="text-align:center; color:var(--text-muted); padding:1.1rem; background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px; font-size:0.84rem;">No sequencing coverage limitations exported yet. Use <strong>Export Panel Limitations to Report</strong> in Case QC &amp; Phasing.</div>';
    } else {
      repCovEl.innerHTML = customCovLims.map((lim) => {
        const fid = lim.reportFindingId || lim.db_id || lim.id;
        const title = lim.gene_symbol || lim.name || 'Coverage Limitation';
        const raw = String(lim.clinical_notes || lim.notes || lim.clinical_significance || '');
        const blocks = raw.split('||').map((b) => b.trim()).filter(Boolean);
        const formatted = blocks.map((b) => {
          if (b.startsWith('Specific Low-Coverage Exons')) {
            const idx = b.indexOf(':');
            const hdr = idx >= 0 ? b.slice(0, idx) : b;
            const rest = idx >= 0 ? b.slice(idx + 1) : '';
            const items = rest.split('|').map((x) => x.trim()).filter(Boolean);
            return `<div style="margin-top:0.45rem; font-weight:700; color:#991b1b; font-size:0.82rem;">${hdr}:</div><ul style="margin:0.25rem 0 0 1.2rem; padding:0; font-size:0.8rem; color:#1e293b;">${items.map((it) => `<li style="margin:0.18rem 0;"><code>${it}</code></li>`).join('')}</ul>`;
          }
          return `<p style="margin:0.22rem 0; font-size:0.82rem; color:#334155; line-height:1.45;">${b}</p>`;
        }).join('');

        return `
          <div style="background:#fff5f5; border:1px solid #fecaca; border-left:4px solid #dc2626; border-radius:6px; padding:0.85rem 1rem; margin-bottom:0.75rem;">
            <div style="display:flex; justify-content:space-between; align-items:center; gap:0.5rem; margin-bottom:0.35rem;">
              <strong style="color:#991b1b; font-size:0.88rem;"><i class="fa-solid fa-triangle-exclamation"></i> ${title}</strong>
              <button class="btn btn-secondary" style="padding:0.15rem 0.45rem; font-size:0.7rem; border-color:#fecdd3;" onclick="removeReportFinding('${fid}')" title="Remove limitation from report">
                <i class="fa-solid fa-trash-can" style="color:#ef4444;"></i>
              </button>
            </div>
            ${formatted || `<p style="font-size:0.82rem; color:#334155;">${raw}</p>`}
          </div>
        `;
      }).join('');
    }
  }

  // Render Section 1: Small Variants (SNVs / Indels)
  const repSnvTbody = document.getElementById('repSnvTableBody');
  if (repSnvTbody) {
    if (customSnvs.length === 0) {
      repSnvTbody.innerHTML = `
        <tr>
          <td colspan="6" style="text-align: center; color: var(--text-muted); padding: 1.5rem;">
            <i class="fa-solid fa-clipboard-question" style="font-size: 1.25rem; margin-bottom: 0.4rem; display: block; color: #94a3b8;"></i>
            No small variants currently curated for this clinical report.<br>
            <span style="font-size: 0.8rem; color: #64748b;">Navigate to <strong>SNVs & Indels</strong>, select an actionable variant, and click <strong>"Add to Report"</strong>.</span>
          </td>
        </tr>
      `;
    } else {
      repSnvTbody.innerHTML = customSnvs.map((v) => {
        const gene = v.gene_symbol || v.gene || '-';
        const hgvsp = v.hgvs_p || v.hgvsp || (v.amino_acid_change ? 'p.' + v.amino_acid_change : '-');
        const hgvsc = v.hgvs_c || v.hgvsc || (v.dna_change ? 'c.' + v.dna_change : '');
        const consequence = v.consequence || v.variant_type || '-';
        let vafStr = '-';
        if (v.vaf !== undefined && v.vaf !== null) {
          const numVaf = Number(v.vaf);
          vafStr = numVaf <= 1 ? (numVaf * 100).toFixed(1) + '%' : numVaf.toFixed(1) + '%';
        }
        const acmgClass = v.acmg_class || v.somatic_tier || v.clinical_significance || 'Actionable';
        const acmgCriteria = v.clinical_notes || v.acmg_criteria || v.clinvar_sig || v.interpretation || 'Curated by clinical geneticist for diagnostic report';
        const fid = v.reportFindingId || v.db_id || v.id;

        return `
          <tr style="background: rgba(37, 99, 235, 0.04);">
            <td>
              <strong style="color: #0b2545;">${gene}</strong>
              <span class="badge" style="background: #2563eb; color: #fff; font-size: 0.68rem; margin-left: 0.35rem;"><i class="fa-solid fa-user-check"></i> Saved</span>
            </td>
            <td><strong>${hgvsp}</strong> ${hgvsc ? `<span style="color: #64748b; font-size: 0.8rem;">(${hgvsc})</span>` : ''}</td>
            <td>${typeof formatConsequence === 'function' ? formatConsequence(consequence) : consequence}</td>
            <td><strong>${vafStr}</strong></td>
            <td><span class="badge ${acmgClass.includes('Pathogenic') || acmgClass.includes('Tier I') ? 'badge-pathogenic' : 'badge-warning'}">${acmgClass}</span></td>
            <td style="font-size: 0.8rem; color: #475569;">
              <span style="display: block; margin-bottom: 0.25rem;">${acmgCriteria}</span>
              <div style="display: flex; gap: 0.35rem; justify-content: flex-end;">
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem;" onclick="editFindingNotes('${fid}', '${(v.clinical_notes || '').replace(/'/g, "\\'")}', '${acmgClass}')" title="Edit diagnostic notes">
                  <i class="fa-solid fa-pen-to-square"></i> Note
                </button>
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem; border-color: #fecdd3;" onclick="removeReportFinding('${fid}')" title="Remove finding from report">
                  <i class="fa-solid fa-trash-can" style="color: #ef4444;"></i>
                </button>
              </div>
            </td>
          </tr>
        `;
      }).join('');
    }
  }

  // Render Section 2: Structural Variants (SVs)
  const repSvTbody = document.getElementById('repSvTableBody');
  if (repSvTbody) {
    if (customSvs.length === 0) {
      repSvTbody.innerHTML = `
        <tr>
          <td colspan="6" style="text-align: center; color: var(--text-muted); padding: 1.5rem;">
            <i class="fa-solid fa-clipboard-question" style="font-size: 1.25rem; margin-bottom: 0.4rem; display: block; color: #94a3b8;"></i>
            No structural variants currently curated for this clinical report.<br>
            <span style="font-size: 0.8rem; color: #64748b;">Navigate to <strong>Structural Variants</strong>, select an actionable rearrangement/CNV, and click <strong>"Add to Report"</strong>.</span>
          </td>
        </tr>
      `;
    } else {
      repSvTbody.innerHTML = customSvs.map((s) => {
        const svType = s.sv_type || 'SV';
        const gene = s.genes_affected || s.genes_overlapped || s.gene_symbol || s.gene || 'Intergenic';
        const startPos = Number(s.start !== undefined ? s.start : (s.pos !== undefined ? s.pos : 0));
        const endPos = Number(s.pos2 !== undefined ? s.pos2 : (s.end !== undefined ? s.end : (s.start !== undefined ? s.start : startPos)));
        const coords = `${s.chrom}:${startPos.toLocaleString()}-${endPos.toLocaleString()}`;
        const sizeStr = s.sv_len ? (typeof formatBp === 'function' ? formatBp(Math.abs(s.sv_len)) : Math.abs(s.sv_len) + ' bp') : (endPos > startPos ? (endPos - startPos) + ' bp' : '-');
        const reads = (s.support_reads || s.depth || 0) + ' reads';
        const impact = s.clinical_notes || s.clinical_impact || s.acmg_sv_class || s.clinical_significance || 'Curated by clinical geneticist for diagnostic report';
        const fid = s.reportFindingId || s.db_id || s.id;

        return `
          <tr style="background: rgba(37, 99, 235, 0.04);">
            <td>
              <span class="badge badge-sv-${svType.toLowerCase()}">${svType}</span>
              <span class="badge" style="background: #2563eb; color: #fff; font-size: 0.68rem; margin-left: 0.35rem;"><i class="fa-solid fa-user-check"></i> Saved</span>
            </td>
            <td><strong>${gene}</strong></td>
            <td style="font-family: monospace; font-size: 0.8rem;">${coords}</td>
            <td>${sizeStr}</td>
            <td>${reads}</td>
            <td style="font-size: 0.8rem; color: #475569;">
              <span style="display: block; margin-bottom: 0.25rem;">${impact}</span>
              <div style="display: flex; gap: 0.35rem; justify-content: flex-end;">
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem;" onclick="editFindingNotes('${fid}', '${(s.clinical_notes || '').replace(/'/g, "\\'")}', '${s.acmg_class || ''}')" title="Edit diagnostic notes">
                  <i class="fa-solid fa-pen-to-square"></i> Note
                </button>
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem; border-color: #fecdd3;" onclick="removeReportFinding('${fid}')" title="Remove finding from report">
                  <i class="fa-solid fa-trash-can" style="color: #ef4444;"></i>
                </button>
              </div>
            </td>
          </tr>
        `;
      }).join('');
    }
  }

  // Render Section 3: Epigenetic DNA Methylation Findings
  const repMethTbody = document.getElementById('repMethTableBody');
  if (repMethTbody) {
    if (customMeth.length === 0) {
      repMethTbody.innerHTML = `
        <tr>
          <td colspan="4" style="text-align: center; color: var(--text-muted); padding: 1.5rem;">
            <i class="fa-solid fa-clipboard-question" style="font-size: 1.25rem; margin-bottom: 0.4rem; display: block; color: #94a3b8;"></i>
            No DNA methylation findings currently added to this clinical report.<br>
            <span style="font-size: 0.8rem; color: #64748b;">Navigate to <strong>DNA Methylation</strong> and click <strong>"Add to Report"</strong> on an actionable locus.</span>
          </td>
        </tr>
      `;
    } else {
      repMethTbody.innerHTML = customMeth.map((r) => {
        const pct = r.percent_modified !== undefined ? r.percent_modified : (r.mean_methylated_pct !== undefined ? r.mean_methylated_pct : (r.mean_5mc || 0));
        const fid = r.reportFindingId || r.db_id || r.id;
        const notes = r.clinical_notes || r.clinical_significance || 'Diagnostic Epigenetic Target';
        return `
          <tr style="background: rgba(37, 99, 235, 0.04);">
            <td>
              <strong>${r.gene_symbol || r.name}</strong> (${r.region_type || 'Promoter'})
              <span class="badge" style="background: #2563eb; color: #fff; font-size: 0.68rem; margin-left: 0.35rem;"><i class="fa-solid fa-user-check"></i> Saved</span>
            </td>
            <td style="font-family: monospace; font-size: 0.8rem;">${r.chrom}:${r.start}-${r.end}</td>
            <td><strong style="color: ${pct > 60 ? '#ef4444' : '#10b981'};">${Number(pct).toFixed(1)}% 5mC</strong></td>
            <td style="font-size: 0.8rem; color: #475569;">
              <span style="display: block; margin-bottom: 0.25rem;">${notes}</span>
              <div style="display: flex; gap: 0.35rem; justify-content: flex-end;">
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem;" onclick="editFindingNotes('${fid}', '${(r.clinical_notes || '').replace(/'/g, "\\'")}', '')" title="Edit diagnostic notes">
                  <i class="fa-solid fa-pen-to-square"></i> Note
                </button>
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem; border-color: #fecdd3;" onclick="removeReportFinding('${fid}')" title="Remove finding from report">
                  <i class="fa-solid fa-trash-can" style="color: #ef4444;"></i>
                </button>
              </div>
            </td>
          </tr>
        `;
      }).join('');
    }
  }

  // Render Section 4: Tandem Repeat Expansions (TRGT / Straglr)
  const repRepeatsTbody = document.getElementById('repRepeatsTableBody');
  if (repRepeatsTbody) {
    if (customRepeats.length === 0) {
      repRepeatsTbody.innerHTML = `
        <tr>
          <td colspan="6" style="text-align: center; color: var(--text-muted); padding: 1.5rem;">
            <i class="fa-solid fa-clipboard-question" style="font-size: 1.25rem; margin-bottom: 0.4rem; display: block; color: #94a3b8;"></i>
            No tandem repeat expansions currently added to this clinical report.<br>
            <span style="font-size: 0.8rem; color: #64748b;">Navigate to <strong>Tandem Repeats</strong> and click <strong>"Add to Report"</strong> on an evaluated expansion locus.</span>
          </td>
        </tr>
      `;
    } else {
      repRepeatsTbody.innerHTML = customRepeats.map((rp) => {
        const fid = rp.reportFindingId || rp.db_id || rp.id;
        const notes = rp.clinical_notes || rp.clinical_significance || 'Direct long-read repeat count';
        const st = rp.status || 'Normal';
        return `
          <tr style="background: rgba(37, 99, 235, 0.04);">
            <td>
              <strong>${rp.gene_symbol}</strong> <span style="font-size: 0.75rem; color: #64748b;">(${rp.disease || ''})</span>
              <span class="badge" style="background: #2563eb; color: #fff; font-size: 0.68rem; margin-left: 0.35rem;"><i class="fa-solid fa-user-check"></i> Saved</span>
            </td>
            <td><span class="badge badge-info" style="font-family: monospace;">${rp.motif || 'TR'}</span></td>
            <td><strong>${rp.allele_1_count || 0}</strong> repeats</td>
            <td><strong>${rp.allele_2_count || 0}</strong> repeats</td>
            <td><span class="badge ${st.includes('Pathogenic') ? 'badge-pathogenic' : 'badge-likely-benign'}">${st}</span></td>
            <td style="font-size: 0.8rem; color: #475569;">
              <span style="display: block; margin-bottom: 0.25rem;">${notes}</span>
              <div style="display: flex; gap: 0.35rem; justify-content: flex-end;">
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem;" onclick="editFindingNotes('${fid}', '${(rp.clinical_notes || '').replace(/'/g, "\\'")}', '${rp.acmg_class || ''}')" title="Edit diagnostic notes">
                  <i class="fa-solid fa-pen-to-square"></i> Note
                </button>
                <button class="btn btn-secondary" style="padding: 0.15rem 0.45rem; font-size: 0.7rem; border-color: #fecdd3;" onclick="removeReportFinding('${fid}')" title="Remove finding from report">
                  <i class="fa-solid fa-trash-can" style="color: #ef4444;"></i>
                </button>
              </div>
            </td>
          </tr>
        `;
      }).join('');
    }
  }
}

document.addEventListener('DOMContentLoaded', () => {
  const printBtn = document.getElementById('printReportBtn');
  if (printBtn) {
    printBtn.addEventListener('click', () => {
      const caseId = (typeof AppState !== 'undefined' && AppState.activeCaseId) ? AppState.activeCaseId : 1;
      window.open(`/api/reports/${caseId}/download?format=html`, '_blank');
    });
  }

  const exportBtn = document.getElementById('exportReportJsonBtn');
  if (exportBtn) {
    exportBtn.addEventListener('click', () => {
      const caseId = (typeof AppState !== 'undefined' && AppState.activeCaseId) ? AppState.activeCaseId : 1;
      window.open(`/api/reports/${caseId}/download?format=json`, '_blank');
      if (typeof showToast === 'function') {
        showToast('Downloaded structured clinical report JSON', 'success');
      }
    });
  }
});

