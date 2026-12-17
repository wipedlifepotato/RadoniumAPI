import { apiFetchResponse, requestJson } from '../core/api.js';
import { escapeHtml as coreEscapeHtml } from '../core/dom.js';
import { applyTranslations, toggleLanguage, translate } from '../core/i18n.js';
import { switchTab as switchTabCore } from '../core/tabs.js';
import { getNameToSmiles, getNMR, getProchirality, getRetrosynthesis, getRingConformation, getScaffold, getStereoisomers, getTautomers, getToxicity } from '../tools/analysis.js';

const originalFetch = window.fetch.bind(window);
function isLegacyApiRequest(value) {
    if (typeof value !== 'string') return false;
    let pathname;
    try { pathname = new URL(value, window.location.origin).pathname; } catch { return false; }
    return /^\/(?:api|rdkit\/api|inorg\/api|polarity\/api|rdkit\/(?:rdkit|inorg|polarity)\/api)\//.test(pathname);
}
window.fetch = (input, options = {}) => {
    const value = typeof input === 'string' ? input : input?.url;
    if (isLegacyApiRequest(value)) return apiFetchResponse(input, options);
    return originalFetch(input, options);
};

    // for nginx usage
    //const rdkit_api_h = `/rdkit/`;
    // for local usage
    const nginx_path = '/rdkit/';
    const isLocal = /(?:127\.0\.0\.1|localhost):\d+/.test(window.location.host);
    const rdkit_api_h = (() => {
     return isLocal ? '/' : nginx_path;
    })();

    // --- i18n ---
    // Translation dictionaries are loaded by the deferred ES module.
    var currentLang = new URLSearchParams(window.location.search).get('lang') || localStorage.getItem('lang') || 'en';
    function t(key) {
        return translate(key, currentLang);
    }
    function escapeHtml(str) {
        return coreEscapeHtml(str);
    }
    function applyI18n() {
        applyTranslations(currentLang);
    }
    function toggleLang() {
        currentLang = toggleLanguage();
    }

    // --- Help Modal ---
    function openHelp() {
        document.getElementById('help_modal').classList.add('active');
        document.body.style.overflow = 'hidden';
    }
    function closeHelp() {
        document.getElementById('help_modal').classList.remove('active');
        document.body.style.overflow = '';
    }
    document.getElementById('help_modal').addEventListener('click', function(e) {
        if (e.target === this) closeHelp();
    });
    document.addEventListener('keydown', function(e) {
        if (e.key === 'Escape') closeHelp();
    });

    let jsmeApplet = null;
    let baseMoleculeImage = new Image();

    // Canvas elements
    const canvas = document.getElementById('paint_canvas');
    const ctx = canvas.getContext('2d');
    let isDrawing = false;

    function jsmeOnLoad() {
        jsmeApplet = new JSApplet.JSME("jsme_container", "100%", "450px", {
            "options": "query,hydrogens"
        });

        jsmeApplet.setCallBack("AfterStructureModified", function(event) {
            const smiles = event.src.smiles();
            const inputEl = document.getElementById('smiles');

            if (document.activeElement !== inputEl) {
                inputEl.value = smiles;
                if (smiles && smiles.trim() !== '') {
                    getName(smiles);
                } else {
                    document.getElementById('iupac_name').innerText = '';
                    document.getElementById('chiral_info').innerText = '';
                }
            }
        });

        setTimeout(() => {
            const initialSmiles = document.getElementById('smiles').value.trim();
            if (initialSmiles) {
                try {
                    if (typeof jsmeApplet.readGenericMolecularInput === 'function') {
                        jsmeApplet.readGenericMolecularInput(initialSmiles);
                    }
                } catch (e) {
                    console.warn("Initial load error:", e);
                }
                getName(initialSmiles);
            }
        }, 200);
    }

    function loadToJSME() {
        if (!jsmeApplet) return;
        const smiles = document.getElementById('smiles').value.trim();

        if (smiles !== '') {
            try {
                jsmeApplet.readGenericMolecularInput(smiles);
                getName(smiles);
            } catch (e) {
                alert("Failed to load molecule. Check the SMILES string.");
            }
        } else {
            jsmeApplet.clear();
            document.getElementById('iupac_name').innerText = '';
            document.getElementById('chiral_info').innerText = '';
        }
    }

    async function getName(smiles) {
        const nameDiv = document.getElementById('iupac_name');
        try {
            const data = await requestJson('api/get_name', {
                params: { smiles },
                language: currentLang,
            });
            nameDiv.innerText = data.name || "Name not found";
        } catch (e) {
            const httpError = e.status && e.name !== 'ResponseFormatError';
            nameDiv.innerText = httpError ? "Name not found" : "API Offline";
        }
    }

    async function getChiral() {
        const smiles = document.getElementById('smiles').value.trim();
        const chiralDiv = document.getElementById('chiral_info');
        if (!smiles) return;
        try {
            const data = await requestJson('api/get_chiral', {
                params: { smiles },
                language: currentLang,
            });
            chiralDiv.innerText = `Chiral centers: ${data.centers_count} ${JSON.stringify(data.centers)}`;
        } catch (e) {
            const httpError = e.status && e.name !== 'ResponseFormatError';
            chiralDiv.innerText = httpError ? "Chiral error" : "API Offline";
        }
    }

    // --- Tab Switching ---
    function switchTab(event, tabName) {
        switchTabCore(event, tabName);
    }

    // --- Polarity / Solvation Endpoints ---

    function polVal(value, digits = 2) {
        if (value === null || value === undefined) return escapeHtml(t('polarityUnavailable'));
        if (typeof value === 'number') return Number(value).toFixed(digits);
        return escapeHtml(value);
    }

    function polTable(headerKeys, rows) {
        if (!rows.length) return `<div>${escapeHtml(t('polarityNoData'))}</div>`;
        const head = headerKeys.map(key => `<th>${escapeHtml(t(key))}</th>`).join('');
        const body = rows.map(cells => `<tr>${cells.map(cell => `<td>${cell}</td>`).join('')}</tr>`).join('');
        return `<div class="polarity-table-wrap"><table class="result-table"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table></div>`;
    }

    async function loadPolaritySystems() {
        const select = document.getElementById('polarity_system');
        const previous = select.value || 'rational';
        try {
            const res = await fetch(`${rdkit_api_h}polarity/api/systems?lang=${currentLang}`);
            const data = await res.json();
            if (!res.ok || !Array.isArray(data.systems)) throw new Error('systems');
            select.innerHTML = data.systems.map(system =>
                `<option value="${escapeHtml(system.key)}">${escapeHtml(system.name)}</option>`
            ).join('');
            if (Array.from(select.options).some(option => option.value === previous)) {
                select.value = previous;
            }
        } catch (e) {
            if (!select.options.length) {
                select.innerHTML = `<option value="rational">${escapeHtml(t('polarityUnavailable'))}</option>`;
            }
        }
        return select.value || 'rational';
    }

    async function getPolarity() {
        const smiles = document.getElementById('smiles').value.trim();
        const solvent = document.getElementById('polarity_solvent').value.trim() || 'O';
        const out = document.getElementById('polarity_out');
        if (!smiles) return;
        out.innerHTML = `<b>${escapeHtml(t('polaritySystemLoading'))}</b>`;

        const system = await loadPolaritySystems();
        try {
            const url = `${rdkit_api_h}polarity/api/analyze?smiles=${encodeURIComponent(smiles)}`
                + `&system=${encodeURIComponent(system)}&solvent_smiles=${encodeURIComponent(solvent)}`
                + `&lang=${currentLang}`;
            const res = await fetch(url);
            const data = await res.json();
            if (!res.ok) {
                out.innerHTML = `<span style="color:red">${escapeHtml(t('polarityError'))}: ${escapeHtml(data.detail || '')}</span>`;
                return;
            }

            const verdict = data.verdict;
            let html = `<div class="polarity-section">`
                + `<b>${escapeHtml(t('polarityVerdict'))}:</b> ${escapeHtml(verdict.grade)}<br>`
                + `<b>${escapeHtml(t('polaritySelected'))}:</b> ${escapeHtml(verdict.selected_system)} — `
                + `${escapeHtml(verdict.selected_grade)} (${polVal(verdict.value)})<br>`
                + `<b>${escapeHtml(t('polarityConsensus'))}:</b> ${escapeHtml(verdict.consensus_grade)}<br>`
                + `<b>${escapeHtml(t('polarityBasis'))}:</b> ${escapeHtml(verdict.basis)}<br>`
                + `<b>${escapeHtml(t('polarityIndex'))}:</b> ${polVal(verdict.index, 3)}`
                + ` (${escapeHtml(verdict.index_grade)})<br>`
                + (verdict.class_floor
                    ? `<b>${escapeHtml(t('polarityClassFloor'))}:</b> ${escapeHtml(verdict.class_floor)}<br>` : '')
                + (data.studfile && data.studfile.class
                    ? `<b>${escapeHtml(t('polarityStructClass'))}:</b> ${escapeHtml(data.studfile.class)}<br>` : '')
                + (verdict.selected_reason
                    ? `<b>${escapeHtml(t('polarityUnavailableReason'))}:</b> ${escapeHtml(verdict.selected_reason)}<br>` : '')
                + (data.dipole.value === null && data.dipole.info && data.dipole.info.reason
                    ? `<b>${escapeHtml(t('polarityUnavailableReason'))}:</b> ${escapeHtml(data.dipole.info.reason)}<br>` : '')
                + `<b>${escapeHtml(t('polaritySolventLabel'))}:</b> ${escapeHtml(data.solvent_smiles)}<br>`
                + `<b>${escapeHtml(t('polarityNotes'))}:</b> `
                + data.flags.rules.map(rule => escapeHtml(rule)).join('; ')
                + `</div>`;

            html += `<div class="polarity-section"><h4>${escapeHtml(t('polarityParameters'))}</h4>`
                + polTable(
                    ['polarityParam', 'polarityValue', 'polarityEvidence', 'polarityMethod', 'polarityApplicability', 'polarityUncertainty'],
                    data.parameters.map(p => [
                        escapeHtml(p.label),
                        polVal(p.value),
                        escapeHtml(p.evidence_label),
                        escapeHtml(p.method),
                        escapeHtml(p.applicability),
                        escapeHtml(p.uncertainty),
                    ])
                ) + `</div>`;

            html += `<div class="polarity-section"><h4>${escapeHtml(t('polaritySystems'))}</h4>`
                + polTable(
                    ['polaritySystem', 'polarityValue', 'polarityGrade', 'polarityBasis', 'polarityReason'],
                    data.systems.map(s => [
                        escapeHtml(s.name),
                        polVal(s.value),
                        escapeHtml(s.grade),
                        escapeHtml(s.basis),
                        escapeHtml(s.reason || ''),
                    ])
                ) + `</div>`;

            html += `<div class="polarity-section"><h4>${escapeHtml(t('polarityMechanisms'))}</h4>`
                + `<b>${escapeHtml(t('polarityApplied'))}:</b>`
                + polTable(
                    ['polarityMechanism', 'polarityScore', 'polarityStrength', 'polarityEvidence', 'polarityDetail'],
                    data.mechanisms.applied.map(m => [
                        escapeHtml(m.name),
                        `${polVal(m.score)} (${escapeHtml(m.score_type_label)})`,
                        escapeHtml(m.strength),
                        escapeHtml(m.evidence_label || m.score_type_label),
                        escapeHtml(m.evidence_text),
                    ])
                )
                + `<b>${escapeHtml(t('polarityExcluded'))}:</b>`
                + polTable(
                    ['polarityMechanism', 'polarityReason'],
                    data.mechanisms.excluded.map(m => [escapeHtml(m.name), escapeHtml(m.reason)])
                )
                + `<div>${escapeHtml(t('polarityScoreNote'))}</div></div>`;

            const sol = data.solubility;
            html += `<div class="polarity-section"><b>${escapeHtml(t('polaritySolubility'))}:</b> `
                + `${escapeHtml(sol.label)} — logS ${polVal(sol.logS_mol_L)}<br>`
                + `<b>${escapeHtml(t('polaritySolubilityMedium'))}:</b> ${escapeHtml(sol.medium)}<br>`
                + `${escapeHtml(sol.method)} (${escapeHtml(sol.evidence_label)})<br>`
                + `<b>${escapeHtml(t('polarityLevelBasis'))}:</b> ${escapeHtml(sol.level_basis)}<br>`
                + `${escapeHtml(sol.note || '')}<br>`
                + `${escapeHtml(sol.reason || '')}<br>`
                + sol.factors.map(f => `${escapeHtml(f.label)}: ${escapeHtml(f.value)}`).join(' | ')
                + `</div>`;

            html += `<div class="polarity-section"><b>${escapeHtml(t('polarityConfidence'))}:</b> `
                + `${escapeHtml(data.confidence.label)}<br>`
                + data.confidence.factors.map(f => `• ${escapeHtml(f)}<br>`).join('')
                + `<b>${escapeHtml(t('polarityNotes'))}:</b><br>`
                + data.notes.map(note => `• ${escapeHtml(note)}<br>`).join('')
                + `</div>`;

            out.innerHTML = html;
        } catch (e) {
            out.innerHTML = `<span style="color:red">${escapeHtml(t('polarityError'))}: ${escapeHtml(e.message || '')}</span>`;
        }
    }

    // --- Basic Endpoints ---

    async function getProperties() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('properties_out');
        if (!smiles) return;
        try {
            const res = await fetch(`${rdkit_api_h}api/get_properties?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                out.innerHTML = `<b>Formula:</b> ${escapeHtml(data.formula)} | <b>MW:</b> ${escapeHtml(data.molecular_weight.toFixed(2))} | <b>LogP:</b> ${escapeHtml(data.logp.toFixed(2))} | <b>HBD:</b> ${escapeHtml(data.hbd)} | <b>HBA:</b> ${escapeHtml(data.hba)} | <b>TPSA:</b> ${escapeHtml(data.tpsa.toFixed(2))}`;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail || 'Invalid input')}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function convertSmiles() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('properties_out');
        if (!smiles) return;
        try {
            const res = await fetch(`${rdkit_api_h}api/convert?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok && data.valid) {
                out.innerHTML = `<b>Canonical:</b> ${escapeHtml(data.canonical_smiles)}<br><b>InChI:</b> ${escapeHtml(data.inchi)}<br><b>InChIKey:</b> ${escapeHtml(data.inchikey)}`;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.error || data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    function downloadSDF() {
        const smiles = document.getElementById('smiles').value.trim();
        if (!smiles) return;
        window.open(`${rdkit_api_h}api/get_3d_sdf?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`, '_blank');
    }

    async function searchSubstructure() {
        const target = document.getElementById('smiles').value.trim();
        const pattern = document.getElementById('smarts_pattern').value.trim();
        const out = document.getElementById('advanced_out');
        if (!target || !pattern) { out.innerHTML = "Please enter both SMILES and SMARTS pattern."; return; }

        try {
            const res = await fetch(`${rdkit_api_h}api/substructure_search?target_smiles=${encodeURIComponent(target)}&pattern_smarts=${encodeURIComponent(pattern)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                out.innerHTML = `<b>Substructure Found:</b> ${data.has_match ? 'Yes ✅' : 'No ❌'} | <b>Matches Count:</b> ${escapeHtml(data.match_count)}`;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function checkSimilarity() {
        const s1 = document.getElementById('smiles').value.trim();
        const s2 = document.getElementById('smiles2').value.trim();
        const out = document.getElementById('advanced_out');
        if (!s1 || !s2) { out.innerHTML = "Please enter two SMILES strings to compare."; return; }

        try {
            const res = await fetch(`${rdkit_api_h}api/similarity?smiles1=${encodeURIComponent(s1)}&smiles2=${encodeURIComponent(s2)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                out.innerHTML = `<b>Tanimoto Similarity:</b> ${escapeHtml(data.tanimoto_similarity)} (0.0 to 1.0)`;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    // --- ADME Endpoints ---

    async function getADME() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('adme_out');
        if (!smiles) return;
        out.innerHTML = t('loadingADME');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/adme?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                out.innerHTML = `
                    <b>ADME / Drug-likeness Analysis</b><br>
                    <b>Formula:</b> ${escapeHtml(data.formula)} | <b>MW:</b> ${escapeHtml(data.molecular_weight)} | <b>LogP:</b> ${escapeHtml(data.logp)}<br>
                    <b>HBD:</b> ${escapeHtml(data.hbd)} | <b>HBA:</b> ${escapeHtml(data.hba)} | <b>TPSA:</b> ${escapeHtml(data.tpsa)}<br>
                    <b>Rotatable Bonds:</b> ${escapeHtml(data.rotatable_bonds)} | <b>Rings:</b> ${escapeHtml(data.num_rings)} | <b>Aromatic Rings:</b> ${escapeHtml(data.num_aromatic_rings)}<br>
                    <b>Lipinski Violations:</b> ${escapeHtml(data.lipinski_violations)} (${data.lipinski_pass ? 'PASS ✅' : 'FAIL ❌'})<br>
                    <b>QED:</b> ${escapeHtml(data.qed)} (${escapeHtml(data.qed_interpretation)})<br>
                    <b>SA Score:</b> ${escapeHtml(data.sa_score || 'N/A')} | <b>Stereocenters:</b> ${escapeHtml(data.num_stereocenters)}
                `;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getFunctionalGroups() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('adme_out');
        if (!smiles) return;
        out.innerHTML = t('searchingFG');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/functional_groups?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Functional Groups Found:</b> ${escapeHtml(data.total_groups_found)}<br>`;
                data.functional_groups.forEach(fg => {
                    html += `• ${escapeHtml(fg.name)} (${escapeHtml(fg.count)}x)<br>`;
                });
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function validateSMILES() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('adme_out');
        if (!smiles) return;
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/validate?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (data.valid) {
                out.innerHTML = `<b>✅ Valid SMILES</b><br><b>Canonical:</b> ${escapeHtml(data.canonical_smiles)}`;
                if (data.warnings.length > 0) {
                    out.innerHTML += `<br><b>Warnings:</b> ${escapeHtml(data.warnings.join(', '))}`;
                }
            } else {
                out.innerHTML = `<b>❌ Invalid SMILES</b><br><b>Error Type:</b> ${escapeHtml(data.error_type)}<br><b>Message:</b> ${escapeHtml(data.error_message)}`;
            }
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    // --- Analysis Endpoints ---

    async function getPKa() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('analysis_out');
        if (!smiles) return;
        out.innerHTML = t('estimatingPKa');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/pka?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>pKa Estimation</b> — ${escapeHtml(data.total_sites)} sites found<br>`;
                data.pka_sites.forEach(site => {
                    html += `• Atom ${escapeHtml(site.atom_idx)}: ${escapeHtml(site.type)} (pKa ~${escapeHtml(site.estimated_pka)}, ${escapeHtml(site.strength)})<br>`;
                });
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getDescriptors() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('analysis_out');
        if (!smiles) return;
        out.innerHTML = t('computingDescriptors');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/descriptors?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                const d = data.extra_descriptors;
                out.innerHTML = `
                    <b>Descriptors (${escapeHtml(data.descriptor_count)} total)</b><br>
                    <b>MW:</b> ${escapeHtml(d.MolWt)} | <b>LogP:</b> ${escapeHtml(d.MolLogP)} | <b>TPSA:</b> ${escapeHtml(d.TPSA)}<br>
                    <b>HBD:</b> ${escapeHtml(d.NumHDonors)} | <b>HBA:</b> ${escapeHtml(d.NumHAcceptors)} | <b>RotB:</b> ${escapeHtml(d.NumRotatableBonds)}<br>
                    <b>Rings:</b> ${escapeHtml(d.NumRings)} | <b>Aromatic Rings:</b> ${escapeHtml(d.NumAromaticRings)}<br>
                    <b>Fraction CSP3:</b> ${escapeHtml(d.FractionCSP3)} | <b>BalabanJ:</b> ${escapeHtml(d.BalabanJ)}<br>
                    <b>QED:</b> ${escapeHtml(d.QED?.score || 'N/A')}
                `;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    // --- Advanced Endpoints ---

    async function applyReaction() {
        const smiles = document.getElementById('smiles').value.trim();
        const reaction = document.getElementById('reaction_smarts').value.trim();
        const out = document.getElementById('reaction_out');
        if (!smiles || !reaction) { out.innerHTML = "Please enter both SMILES and SMIRKS reaction."; return; }
        out.innerHTML = t('applyingReaction');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/reaction?smiles=${encodeURIComponent(smiles)}&reaction_smarts=${encodeURIComponent(reaction)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                if (data.product_count > 0) {
                    out.innerHTML = `<b>Reaction Products (${escapeHtml(data.product_count)}):</b><br>` + data.products.map(p => `• ${escapeHtml(p)}`).join('<br>');
                } else {
                    out.innerHTML = "No reaction products formed.";
                }
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getByInChIKey() {
        const inchikey = document.getElementById('inchikey_input').value.trim();
        const out = document.getElementById('inchikey_out');
        if (!inchikey) { out.innerHTML = "Please enter an InChIKey."; return; }
        out.innerHTML = t('lookingUpInChIKey');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/by_inchikey?inchikey=${encodeURIComponent(inchikey)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                out.innerHTML = `
                    <b>InChIKey:</b> ${escapeHtml(data.inchikey)}<br>
                    <b>SMILES:</b> ${escapeHtml(data.smiles)}<br>
                    <b>Formula:</b> ${escapeHtml(data.formula)} | <b>MW:</b> ${escapeHtml(data.molecular_weight)}<br>
                    <b>LogP:</b> ${escapeHtml(data.logp)} | <b>QED:</b> ${escapeHtml(data.qed)}
                `;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    // --- Rendering & Paint ---

    async function render() {
        const smiles = document.getElementById('smiles').value.trim();
        const type = document.querySelector('input[name="type"]:checked').value;
        const err = document.getElementById('error');
        const saveBtn = document.getElementById('save_btn');
        const toolbar = document.getElementById('paint_toolbar');

        err.innerText = '';
        saveBtn.style.display = 'none';
        toolbar.style.display = 'none';
        canvas.style.display = 'none';

        if (!smiles) return;

        try {
            const res = await fetch(`${rdkit_api_h}api/render?smiles=${encodeURIComponent(smiles)}&draw_type=${type}&lang=${currentLang}`);
            const data = await res.json();

            if (res.ok && data.image_base64) {
                baseMoleculeImage.onload = () => {
                    canvas.width = baseMoleculeImage.width;
                    canvas.height = baseMoleculeImage.height;
                    redrawCanvas();
                    canvas.style.display = 'block';
                    saveBtn.style.display = 'inline-block';
                    toolbar.style.display = 'flex';
                };
                baseMoleculeImage.src = 'data:image/png;base64,' + data.image_base64;
            } else {
                err.innerText = data.detail || 'Render error';
            }
        } catch (e) {
            err.innerText = 'API Connection Error';
        }
    }

    function redrawCanvas() {
        ctx.drawImage(baseMoleculeImage, 0, 0);
    }

    function clearCanvasDrawings() {
        redrawCanvas();
    }

    // Paint Logic
    canvas.addEventListener('mousedown', (e) => {
        isDrawing = true;
        ctx.beginPath();
        ctx.moveTo(e.offsetX, e.offsetY);
    });

    canvas.addEventListener('mousemove', (e) => {
        if (!isDrawing) return;

        const isEraser = document.getElementById('eraser_mode').checked;
        const color = document.getElementById('brush_color').value;
        const size = document.getElementById('brush_size').value;

        ctx.lineWidth = size;
        ctx.lineCap = 'round';

        if (isEraser) {
            ctx.save();
            ctx.beginPath();
            ctx.arc(e.offsetX, e.offsetY, size, 0, Math.PI * 2);
            ctx.clip();
            ctx.drawImage(baseMoleculeImage, 0, 0);
            ctx.restore();
        } else {
            ctx.strokeStyle = color;
            ctx.lineTo(e.offsetX, e.offsetY);
            ctx.stroke();
        }
    });

    canvas.addEventListener('mouseup', () => isDrawing = false);
    canvas.addEventListener('mouseleave', () => isDrawing = false);

    function saveImage() {
        const smiles = document.getElementById('smiles').value.trim() || 'molecule';
        const dataUrl = canvas.toDataURL('image/png');

        const a = document.createElement('a');
        a.href = dataUrl;
        a.download = smiles + '_annotated.png';
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
    }

    // --- Chiral Rendering ---
    async function renderChiral() {
        const smiles = document.getElementById('smiles').value.trim();
        const err = document.getElementById('error');
        const saveBtn = document.getElementById('save_btn');
        const toolbar = document.getElementById('paint_toolbar');

        err.innerText = '';
        saveBtn.style.display = 'none';
        toolbar.style.display = 'none';
        canvas.style.display = 'none';

        if (!smiles) return;

        try {
            const res = await fetch(`${rdkit_api_h}api/render?smiles=${encodeURIComponent(smiles)}&draw_type=chiral&highlight_chiral=true&lang=${currentLang}`);
            const data = await res.json();

            if (res.ok && data.image_base64) {
                baseMoleculeImage.onload = () => {
                    canvas.width = baseMoleculeImage.width;
                    canvas.height = baseMoleculeImage.height;
                    redrawCanvas();
                    canvas.style.display = 'block';
                    saveBtn.style.display = 'inline-block';
                    toolbar.style.display = 'flex';
                };
                baseMoleculeImage.src = 'data:image/png;base64,' + data.image_base64;
            } else {
                err.innerText = data.detail || 'Render error';
            }
        } catch (e) {
            err.innerText = 'API Connection Error';
        }
    }

    // --- 3D Viewer (WebGL via 3Dmol.js) ---
    let viewer3D = null;
    let currentSDF = null;
    let isSpinning = false;

    async function load3D() {
        const smiles = document.getElementById('smiles').value.trim();
        const info = document.getElementById('3d_info');
        if (!smiles) return;
        info.innerHTML = 'Loading 3D structure...';

        try {
            // Получаем SDF и хиральные центры параллельно
            const [sdfRes, chiralRes] = await Promise.all([
                fetch(`${rdkit_api_h}rdkit/api/3d?smiles=${encodeURIComponent(smiles)}&format=sdf`),
                fetch(`${rdkit_api_h}api/get_chiral?smiles=${encodeURIComponent(smiles)}`)
            ]);
            const sdfText = await sdfRes.text();
            const chiralData = await chiralRes.json();

            if (!viewer3D) {
                viewer3D = $3Dmol.createViewer('viewer3d', { backgroundColor: 'white' });
            }

            viewer3D.clear();
            currentSDF = sdfText;
            viewer3D.addModel(sdfText, 'sdf');
            viewer3D.setStyle({}, { stick: { radius: 0.15 }, sphere: { scale: 0.3 } });

            // Розовые сферы для хиральных центров
            if (chiralData.centers && chiralData.centers.length > 0) {
                chiralData.centers.forEach(([atomIdx]) => {
                    viewer3D.addStyle({ serial: atomIdx + 1 }, { sphere: { color: '#FF69B4', scale: 0.35 } });
                });
            }

            viewer3D.zoomTo();
            viewer3D.render();

            const chiralCount = chiralData.centers ? chiralData.centers.length : 0;
            info.innerHTML = `<b>3D Structure loaded.</b> Chiral centers: ${chiralCount} (pink spheres). Drag to rotate, scroll to zoom.`;
        } catch (e) {
            info.innerHTML = `<span style="color:red">Error: ${e.message}</span>`;
        }
    }

    function setStyle3D(style) {
        if (!viewer3D) return;
        viewer3D.setStyle({}, {});
        if (style === 'ball-and-stick') {
            viewer3D.setStyle({}, { stick: { radius: 0.15 }, sphere: { scale: 0.3 } });
        } else if (style === 'stick') {
            viewer3D.setStyle({}, { stick: { radius: 0.15 } });
        } else if (style === 'sphere') {
            viewer3D.setStyle({}, { sphere: { scale: 0.5 } });
        }
        viewer3D.render();
    }

    function toggleSpin3D() {
        if (!viewer3D) return;
        isSpinning = !isSpinning;
        viewer3D.spin(isSpinning ? 'y' : false);
    }

    // --- NMR Endpoints ---

    // --- Toxicity Endpoints ---

    // --- Image to SMILES (OSRA, no ML/DL) ---
    async function imageToSmiles() {
        const input = document.getElementById('structure_image');
        const status = document.getElementById('image_to_smiles_status');
        const file = input && input.files ? input.files[0] : null;
        if (!file) {
            if (status) status.innerHTML = `<span style="color:#c0392b">${escapeHtml(t('imageSelectFile'))}</span>`;
            return;
        }
        if (status) status.textContent = t('imageRecognizing');

        const form = new FormData();
        form.append('file', file);

        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/image_to_smiles?lang=${encodeURIComponent(currentLang)}`, {
                method: 'POST',
                body: form
            });
            const data = await res.json().catch(() => ({}));
            if (!res.ok) {
                const detail = data && data.detail ? data.detail : `HTTP ${res.status}`;
                if (status) status.innerHTML = `<span style="color:#c0392b">${escapeHtml(String(detail))}</span>`;
                return;
            }
            if (!data.valid || !data.smiles) {
                const detail = data && data.detail ? data.detail : t('imageNoSmiles');
                if (status) status.innerHTML = `<span style="color:#c0392b">${escapeHtml(String(detail))}</span>`;
                return;
            }

            const smilesInput = document.getElementById('smiles');
            smilesInput.value = data.smiles;
            if (status) status.innerHTML = `<span style="color:#2e7d32">${escapeHtml(t('imageRecognized'))}: ${escapeHtml(data.smiles)}</span>`;
            loadToJSME();
        } catch (e) {
            if (status) status.innerHTML = `<span style="color:#c0392b">${escapeHtml(t('imageError'))}: ${escapeHtml(e.message || String(e))}</span>`;
        }
    }

    // --- Inorganic Chemistry Endpoints ---

    async function parseFormula() {
        const formula = document.getElementById('inorg_formula').value.trim();
        const out = document.getElementById('inorg_out');
        if (!formula) return;
        out.innerHTML = t('parsingFormula');
        try {
            const res = await fetch(`${rdkit_api_h}inorg/api/parse_formula?formula=${encodeURIComponent(formula)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Formula:</b> ${escapeHtml(data.formula)}<br>`;
                html += `<b>Molecular Mass:</b> ${escapeHtml(data.molecular_mass)} g/mol<br>`;
                html += `<b>Total Atoms:</b> ${escapeHtml(data.total_atoms)}<br><br>`;
                html += `<b>Elements:</b><br>`;
                data.elements.forEach(e => {
                    html += `• ${escapeHtml(e.element)}: ${escapeHtml(e.count)} atoms, ${escapeHtml(e.atomic_mass)} g/mol (${escapeHtml(e.mass_percent)}%)<br>`;
                });
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getOxidationStates() {
        const formula = document.getElementById('inorg_formula').value.trim();
        const out = document.getElementById('inorg_out');
        if (!formula) return;
        out.innerHTML = t('determiningOxidation');
        try {
            const res = await fetch(`${rdkit_api_h}inorg/api/oxidation_states?formula=${encodeURIComponent(formula)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Oxidation States for ${escapeHtml(data.formula)}:</b><br>`;
                for (const [elem, state] of Object.entries(data.oxidation_states)) {
                    html += `• ${escapeHtml(elem)}: ${escapeHtml(state > 0 ? '+' + state : state)}<br>`;
                }
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getElectronegativity() {
        const elem1 = document.getElementById('inorg_elem1').value.trim();
        const elem2 = document.getElementById('inorg_elem2').value.trim();
        const out = document.getElementById('inorg_bond_out');
        if (!elem1 || !elem2) return;
        out.innerHTML = t('calculatingBondType');
        try {
            const res = await fetch(`${rdkit_api_h}inorg/api/electronegativity?element1=${encodeURIComponent(elem1)}&element2=${encodeURIComponent(elem2)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Bond Type: ${escapeHtml(elem1)}-${escapeHtml(elem2)}</b><br>`;
                html += `ΔEN = ${escapeHtml(data.delta)}<br>`;
                const bondType = data['bond_type_' + currentLang] || data.bond_type_text || data.bond_type || '';
                html += `<b>${escapeHtml(bondType)}</b><br>`;
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getOrbitals() {
        const elem = document.getElementById('inorg_elem1').value.trim();
        const out = document.getElementById('inorg_bond_out');
        if (!elem) return;
        out.innerHTML = t('gettingOrbitals');
        try {
            const res = await fetch(`${rdkit_api_h}inorg/api/orbitals?element=${encodeURIComponent(elem)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Electron Configuration: ${escapeHtml(data.element)}</b><br>`;
                html += `${escapeHtml(data.electron_configuration)}<br>`;
                html += `<b>Unpaired electrons:</b> ${escapeHtml(data.unpaired_electrons)}<br>`;
                html += `<b>Valence electrons:</b> ${escapeHtml(data.valence_electrons)}<br>`;
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function checkSolubility() {
        const cation = document.getElementById('inorg_cation').value.trim();
        const anion = document.getElementById('inorg_anion').value.trim();
        const out = document.getElementById('inorg_sol_out');
        if (!cation || !anion) return;
        out.innerHTML = t('checkingSolubility');
        try {
            const res = await fetch(`${rdkit_api_h}inorg/api/solubility?cation=${encodeURIComponent(cation)}&anion=${encodeURIComponent(anion)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                const ruleKey = 'rule_' + currentLang;
                const rule = data[ruleKey] || data.rule || '';
                let html = `<b>Solubility: ${escapeHtml(data.compound)}</b><br>`;
                const solubility = data['solubility_' + currentLang] || data.solubility_text || data.solubility || '';
                html += `<b>${escapeHtml(solubility)}</b><br>`;
                html += `<i>${escapeHtml(rule)}</i><br>`;
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function analyzeRedox() {
        const reaction = document.getElementById('inorg_reaction').value.trim();
        const out = document.getElementById('inorg_redox_out');
        if (!reaction) return;
        out.innerHTML = t('analyzingRedox');
        try {
            const res = await fetch(`${rdkit_api_h}inorg/api/redox?reaction=${encodeURIComponent(reaction)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                const eqKey = 'equation_' + currentLang;
                const balanced = data[eqKey] || data.balanced || data.equation || '';
                let html = `<b>${t('redox')}</b><br>`;
                html += `<b>${t('balanced')}:</b> ${escapeHtml(balanced)}<br>`;
                if (data.oxidizing_agent) html += `<b>${t('oxidizingAgent')}:</b> ${escapeHtml(data.oxidizing_agent)}<br>`;
                if (data.reducing_agent) html += `<b>${t('reducingAgent')}:</b> ${escapeHtml(data.reducing_agent)}<br>`;
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = t('apiConnectionError'); }
    }

    // --- Retrosynthesis Endpoints ---

    async function getAiZynthFinder() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('retro_out');
        if (!smiles) return;
        out.innerHTML = 'Запуск AiZynthFinder...';
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/retrosynthesis/predict?smiles=${encodeURIComponent(smiles)}&max_routes=3&lang=${currentLang}`);
            const data = await res.json();
            if (!res.ok) {
                out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail || 'AiZynthFinder error')}</span>`;
                return;
            }
            if (data.status !== 'ok') {
                out.innerHTML = `<b>AiZynthFinder:</b> ${escapeHtml(data.message || 'недоступен')}<br><b>Доступен только RECAP.</b>`;
                return;
            }
            let html = `<b>AiZynthFinder routes</b><br><b>Routes:</b> ${escapeHtml((data.routes || []).length)}<br>`;
            (data.routes || []).forEach((route, i) => {
                html += `<details><summary>Route ${i + 1}</summary><pre style="white-space:pre-wrap">${escapeHtml(JSON.stringify(route, null, 2))}</pre></details>`;
            });
            out.innerHTML = html;
        } catch (e) {
            out.innerHTML = `<b>AiZynthFinder недоступен, доступен только RECAP.</b>`;
        }
    }

    // --- Conformers Endpoints ---

    let confViewer = null;
    async function getConformers() {
        const smiles = document.getElementById('smiles').value.trim();
        const count = document.getElementById('conf_count').value || 10;
        const out = document.getElementById('conf_out');
        const viewer = document.getElementById('conf_viewer');
        if (!smiles) return;
        out.innerHTML = t('generatingConformers').replace('{count}', escapeHtml(count));
        viewer.style.display = 'none';
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/conformers?smiles=${encodeURIComponent(smiles)}&num_conformers=${count}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Conformers Generated:</b> ${escapeHtml(data.total_conformers)}<br><br>`;
                data.conformers.forEach(c => {
                    html += `<b>Rank ${escapeHtml(c.rank)}</b> (Conf ${escapeHtml(c.conf_id)}): Energy = ${escapeHtml(c.energy)} kcal/mol<br>`;
                });
                out.innerHTML = html;

                // Show first conformer in viewer (отдельный viewer, не делим с блоком 3D)
                if (data.conformers.length > 0) {
                    if (typeof $3Dmol === 'undefined') {
                        out.innerHTML += `<span style="color:#e67e22">3D-просмотр недоступен: не загружен /StaticFiles/3Dmol-min.js</span>`;
                        return;
                    }
                    viewer.style.display = 'block';
                    if (!confViewer) {
                        confViewer = $3Dmol.createViewer('conf_viewer', { backgroundColor: 'white' });
                    }
                    confViewer.clear();
                    confViewer.addModel(data.conformers[0].sdf, 'sdf');
                    confViewer.setStyle({}, { stick: { radius: 0.15 }, sphere: { scale: 0.3 } });
                    confViewer.zoomTo();
                    confViewer.render();
                }
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) {
            console.error('getConformers:', e);
            out.innerHTML += `<br><span style="color:red">Error: ${escapeHtml(e && e.message ? e.message : e)}</span>`;
        }
    }

    // --- Export Endpoints ---

    async function exportSVG() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('export_out');
        const preview = document.getElementById('svg_preview');
        if (!smiles) return;
        out.innerHTML = t('generatingSVG');
        preview.style.display = 'none';
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/export_svg?smiles=${encodeURIComponent(smiles)}&width=400&height=400&lang=${currentLang}`);
            if (res.ok) {
                const svgText = await res.text();
                out.innerHTML = `<b>SVG Generated!</b> ✅<br><br>`;
                preview.innerHTML = svgText;
                preview.style.display = 'block';

                // Download link
                const blob = new Blob([svgText], { type: 'image/svg+xml' });
                const url = URL.createObjectURL(blob);
                const a = document.createElement('a');
                a.href = url;
                a.download = smiles.replace(/[^a-zA-Z0-9]/g, '_') + '.svg';
                a.textContent = 'Download SVG';
                a.style.display = 'block';
                a.style.marginTop = '10px';
                a.style.padding = '8px 16px';
                a.style.background = '#44bd32';
                a.style.color = 'white';
                a.style.borderRadius = '4px';
                a.style.textDecoration = 'none';
                a.style.cursor = 'pointer';
                out.appendChild(a);
            } else {
                const data = await res.json();
                out.innerHTML = `<span style="color:red">Error: ${data.detail}</span>`;
            }
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    async function getMS() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('export_out');
        if (!smiles) return;
        out.innerHTML = t('calculatingMS');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/ms?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Mass Spectrometry</b><br>`;
                html += `<b>SMILES:</b> ${escapeHtml(data.smiles)}<br>`;
                html += `<b>Formula:</b> ${escapeHtml(data.molecular_formula)}<br>`;
                html += `<b>Exact Mass:</b> ${escapeHtml(data.exact_mass)} Da<br><br>`;
                html += `<b>Isotope Pattern:</b><br>`;
                html += `<table style="border-collapse: collapse; width: 100%;">`;
                html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">#</th><th style="padding: 8px; text-align: left;">m/z</th><th style="padding: 8px; text-align: left;">Intensity (%)</th></tr>`;
                data.isotope_pattern.forEach((p, i) => {
                    html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px;">${i}</td><td style="padding: 8px;">${escapeHtml(p.m_z)}</td><td style="padding: 8px;">${escapeHtml(p.intensity_percent)}</td></tr>`;
                });
                html += `</table>`;
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    // --- Tautomers Endpoints ---

    // --- Scaffold Endpoints ---

    // --- Cluster Endpoints ---

    async function getClusters() {
        const smilesText = document.getElementById('cluster_smiles').value.trim();
        const cutoff = document.getElementById('cluster_cutoff').value || 0.7;
        const out = document.getElementById('cluster_out');
        if (!smilesText) { out.innerHTML = "Please enter SMILES list."; return; }
        const smilesList = smilesText.split('\n').map(s => s.trim()).filter(s => s);
        if (smilesList.length < 2) { out.innerHTML = "Please enter at least 2 SMILES."; return; }
        out.innerHTML = t('clusteringMolecules').replace('{count}', escapeHtml(smilesList.length));
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/cluster`, {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({ smiles_list: smilesList, cutoff: parseFloat(cutoff) })
            });
            const data = await res.json();
            if (res.ok) {
                let html = `<b>Clustering Results</b><br>`;
                html += `<b>Total molecules:</b> ${escapeHtml(data.total_molecules)} | <b>Cutoff:</b> ${escapeHtml(data.cutoff)} | <b>Clusters:</b> ${escapeHtml(data.cluster_count)}<br><br>`;
                data.clusters.forEach(c => {
                    html += `<b>Cluster ${escapeHtml(c.cluster_id)}</b> (${escapeHtml(c.size)} molecules):<br>`;
                    c.smiles.forEach(s => { html += `• ${escapeHtml(s)}<br>`; });
                    html += `<br>`;
                });
                out.innerHTML = html;
            } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
        } catch (e) { out.innerHTML = "API Connection Error"; }
    }

    // --- Stereoisomers Endpoints ---

    // --- Ring Conformation Endpoints ---

    // --- Hückel / π-system Endpoints ---

    const P_ORBITAL_LABELS = {
        bond: 'pOrbitalBond',
        lone_pair: 'pOrbitalLonePair',
        radical: 'pOrbitalRadical',
        empty: 'pOrbitalEmpty',
        exocyclic: 'pOrbitalExocyclic',
        none: 'pOrbitalNone'
    };
    const HUCKEL_STATUS_LABELS = {
        aromatic: 'huckelAromaticStatus',
        antiaromatic: 'huckelAntiaromaticStatus',
        nonaromatic: 'huckelNonaromaticStatus',
        nonconjugated: 'huckelNonconjugatedStatus'
    };
    function formatFormalCharge(value) {
        return value > 0 ? `+${value}` : `${value}`;
    }
    function huckelStatusClass(status) {
        if (status === 'aromatic') return 'status-good';
        if (status === 'antiaromatic') return 'status-bad';
        return 'status-muted';
    }

    async function getHuckelAnalysis() {
        const smiles = document.getElementById('smiles').value.trim();
        const out = document.getElementById('huckel_out');
        if (!smiles) return;
        out.innerHTML = t('loadingHuckel');
        try {
            const res = await fetch(`${rdkit_api_h}rdkit/api/huckel?smiles=${encodeURIComponent(smiles)}&lang=${currentLang}`);
            const data = await res.json();
            if (!res.ok) {
                out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail || 'Invalid input')}</span>`;
                return;
            }

            const summary = data.summary || {};
            const hc = summary.hybridization_counts || {};
            const hybridParts = [];
            ['sp', 'sp2', 'sp3', 'sp3d', 'sp3d2', 'other'].forEach(h => {
                if (hc[h]) hybridParts.push(`<b>${escapeHtml(h)}</b>: ${escapeHtml(hc[h])}`);
            });

            let html = `<b>${escapeHtml(t('huckelTitle'))}</b>`;
            html += `<div style="margin-top:6px;"><b>${escapeHtml(t('huckelSummary'))}:</b> `;
            html += `${hybridParts.join(' | ') || '—'}`;
            html += ` | <b>${escapeHtml(t('huckelTotalRingPi'))}:</b> ${escapeHtml(summary.total_ring_pi_electrons || 0)}`;
            html += ` | <b>${escapeHtml(t('huckelRdkitAromatic'))}:</b> ${summary.rdkit_aromatic ? escapeHtml(t('huckelYes')) : escapeHtml(t('huckelNo'))}`;
            html += ` | <b>${escapeHtml(t('huckelHuckelAromatic'))}:</b> ${escapeHtml(summary.huckel_aromatic_ring_systems || 0)}/${escapeHtml(summary.total_ring_systems || 0)}`;
            html += `</div>`;

            html += `<h4 style="margin:12px 0 4px;">${escapeHtml(t('huckelAtoms'))}</h4>`;
            html += `<table class="result-table"><thead><tr>`;
            html += `<th>${escapeHtml(t('huckelIndex'))}</th><th>${escapeHtml(t('huckelElement'))}</th>`;
            html += `<th>${escapeHtml(t('huckelHybridization'))}</th><th>${escapeHtml(t('huckelCharge'))}</th>`;
            html += `<th>${escapeHtml(t('huckelLonePairs'))}</th><th>${escapeHtml(t('huckelPiElectrons'))}</th>`;
            html += `<th>${escapeHtml(t('huckelPOribital'))}</th><th>${escapeHtml(t('huckelAromatic'))}</th>`;
            html += `</tr></thead><tbody>`;
            (data.atoms || []).forEach(atom => {
                const pKey = P_ORBITAL_LABELS[atom.p_orbital_status] || 'pOrbitalNone';
                const ringMark = atom.in_ring ? ' ⟳' : '';
                html += `<tr>`;
                html += `<td>${escapeHtml(atom.index)}</td>`;
                html += `<td>${escapeHtml(atom.element)}${ringMark}</td>`;
                html += `<td>${escapeHtml(atom.hybridization)}</td>`;
                html += `<td>${escapeHtml(formatFormalCharge(atom.formal_charge))}</td>`;
                html += `<td>${atom.lone_pairs === null || atom.lone_pairs === undefined ? '—' : escapeHtml(atom.lone_pairs)}</td>`;
                html += `<td>${escapeHtml(atom.pi_electrons)}</td>`;
                html += `<td>${escapeHtml(t(pKey))}</td>`;
                html += `<td>${atom.is_aromatic ? '✓' : '—'}</td>`;
                html += `</tr>`;
            });
            html += `</tbody></table>`;

            html += `<h4 style="margin:14px 0 4px;">${escapeHtml(t('huckelRings'))}</h4>`;
            if (!data.ring_systems || data.ring_systems.length === 0) {
                html += `<div class="status-muted">${escapeHtml(t('huckelNoRings'))}</div>`;
            } else {
                html += `<table class="result-table"><thead><tr>`;
                html += `<th>${escapeHtml(t('huckelSystem'))}</th><th>${escapeHtml(t('huckelRingAtoms'))}</th>`;
                html += `<th>${escapeHtml(t('huckelSize'))}</th><th>${escapeHtml(t('huckelHeterocycle'))}</th>`;
                html += `<th>${escapeHtml(t('huckelPiElectrons'))}</th><th>${escapeHtml(t('huckelHuckelAromatic'))}</th>`;
                html += `<th>${escapeHtml(t('huckelRdkitAromatic'))}</th><th>${escapeHtml(t('huckelStatus'))}</th>`;
                html += `</tr></thead><tbody>`;
                data.ring_systems.forEach(system => {
                    const huckel = system.huckel || {};
                    const statusKey = HUCKEL_STATUS_LABELS[huckel.status] || 'huckelNonaromaticStatus';
                    const huckelText = huckel.is_huckel_aromatic
                        ? `${escapeHtml(t('huckelYes'))} (${escapeHtml(huckel.formula)})`
                        : `${escapeHtml(t('huckelNo'))} (${escapeHtml(huckel.formula)})`;
                    html += `<tr>`;
                    html += `<td>${escapeHtml(system.id)}</td>`;
                    html += `<td>${escapeHtml((system.atom_indices || []).join(', '))}</td>`;
                    html += `<td>${escapeHtml(system.size)}</td>`;
                    html += `<td>${system.heterocycle ? escapeHtml(t('huckelYes')) : escapeHtml(t('huckelNo'))}</td>`;
                    html += `<td><b>${escapeHtml(system.pi_electrons)}</b></td>`;
                    html += `<td>${huckelText}</td>`;
                    html += `<td>${system.rdkit_aromatic ? escapeHtml(t('huckelYes')) : escapeHtml(t('huckelNo'))}</td>`;
                    html += `<td class="${huckelStatusClass(huckel.status)}">${escapeHtml(t(statusKey))}</td>`;
                    html += `</tr>`;
                    if (system.polycyclic) {
                        html += `<tr><td colspan="8" class="status-muted">${escapeHtml(t('huckelPolycyclicNote'))}</td></tr>`;
                    }
                });
                html += `</tbody></table>`;
            }

            out.innerHTML = html;
        } catch (e) {
            out.innerHTML = t('apiConnectionError');
        }
    }

    // --- Name to SMILES Endpoints ---

Object.defineProperty(window, 'jsmeApplet', { get: () => jsmeApplet, set: (value) => { jsmeApplet = value; }, configurable: true });

const actions = { getNameToSmiles, getNMR, getMS, getAiZynthFinder, getProchirality, getRetrosynthesis, getRingConformation, getScaffold, getStereoisomers, getTautomers, getToxicity, imageToSmiles };
for (const [name, handler] of Object.entries(actions)) window[name] = handler;

document.querySelectorAll('[data-action]').forEach((element) => element.addEventListener('click', () => window[element.dataset.action]?.()));
document.querySelectorAll('[data-tab]').forEach((element) => element.addEventListener('click', (event) => switchTab(event, element.dataset.tab)));
document.querySelectorAll('[data-style3d]').forEach((element) => element.addEventListener('click', () => setStyle3D(element.dataset.style3d)));
for (const id of ['periodaticTable', 'biochemistryPage']) {
    const link = document.getElementById(id);
    link.href = isLocal ? link.dataset.localHref : link.dataset.nginxHref;
}
applyI18n();
window.analyzeRedox = analyzeRedox;
window.applyI18n = applyI18n;
window.applyReaction = applyReaction;
window.checkSimilarity = checkSimilarity;
window.checkSolubility = checkSolubility;
window.clearCanvasDrawings = clearCanvasDrawings;
window.closeHelp = closeHelp;
window.convertSmiles = convertSmiles;
window.downloadSDF = downloadSDF;
window.escapeHtml = escapeHtml;
window.exportSVG = exportSVG;
window.formatFormalCharge = formatFormalCharge;
window.getADME = getADME;
window.getByInChIKey = getByInChIKey;
window.getChiral = getChiral;
window.getClusters = getClusters;
window.getConformers = getConformers;
window.getDescriptors = getDescriptors;
window.getElectronegativity = getElectronegativity;
window.getFunctionalGroups = getFunctionalGroups;
window.getHuckelAnalysis = getHuckelAnalysis;
window.getMS = getMS;
window.getName = getName;
window.getOrbitals = getOrbitals;
window.getOxidationStates = getOxidationStates;
window.getPKa = getPKa;
window.getPolarity = getPolarity;
window.getProperties = getProperties;
window.huckelStatusClass = huckelStatusClass;
window.isLegacyApiRequest = isLegacyApiRequest;
window.jsmeOnLoad = jsmeOnLoad;
window.load3D = load3D;
window.loadPolaritySystems = loadPolaritySystems;
window.loadToJSME = loadToJSME;
window.openHelp = openHelp;
window.parseFormula = parseFormula;
window.polTable = polTable;
window.polVal = polVal;
window.redrawCanvas = redrawCanvas;
window.render = render;
window.renderChiral = renderChiral;
window.saveImage = saveImage;
window.searchSubstructure = searchSubstructure;
window.setStyle3D = setStyle3D;
window.switchTab = switchTab;
window.t = t;
window.toggleLang = toggleLang;
window.toggleSpin3D = toggleSpin3D;
window.validateSMILES = validateSMILES;
