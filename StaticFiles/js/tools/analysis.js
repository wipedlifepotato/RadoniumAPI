import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

function spectrumSvg(points, xLabel, color) {
    if (!points || !points.length) return '';
    const width = 720, height = 220, left = 42, bottom = 30;
    const xs = points.map(p => Number(p.x));
    const maxX = Math.max(...xs), minX = Math.min(...xs);
    const maxY = Math.max(...points.map(p => Number(p.y)), 1);
    const scaleX = x => left + ((x - minX) / Math.max(maxX - minX, 1)) * (width - left - 12);
    const scaleY = y => height - bottom - (y / maxY) * (height - bottom - 12);
    const lines = points.map(p => {
        const x = scaleX(Number(p.x)), y = scaleY(Number(p.y));
        return `<line x1="${x.toFixed(1)}" y1="${height-bottom}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${color}" stroke-width="2"/><text x="${x.toFixed(1)}" y="${height-8}" text-anchor="middle" font-size="10">${escapeHtml(String(p.label ?? p.x))}</text>`;
    }).join('');
    return `<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="${xLabel} predicted spectrum" style="width:100%;max-width:720px;background:#fff;border:1px solid #ddd"><text x="8" y="16" font-size="12">${escapeHtml(xLabel)}</text>${lines}</svg>`;
}

// --- Name To Smiles ---
export async function getNameToSmiles() {
    const name = document.getElementById('name_input').value.trim();
    const out = document.getElementById('nametosmiles_out');
    if (!name) { out.innerHTML = "Please enter a molecule name."; return; }
    out.innerHTML = t('convertingNameToSmiles');
    try {
        const res = await fetch(`${apiBase}api/name_to_smiles?name=${encodeURIComponent(name)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            out.innerHTML = `<b>Name:</b> ${escapeHtml(data.name)}<br><b>SMILES:</b> ${escapeHtml(data.smiles)}<br><b>Source:</b> ${escapeHtml(data.source)}`;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Nmr ---
export async function getNMR() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('nmr_out');
    if (!smiles) return;
    out.innerHTML = t('estimatingNMR');
    try {
        const res = await fetch(`${apiBase}rdkit/api/nmr?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            let html = `<b>NMR Prediction</b><br>`;
            html += `<b>1H NMR (${data.proton_nmr.shifts.length} signals):</b><br>`;
            html += `<table style="border-collapse: collapse; width: 100%;">`;
            html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">Group</th><th style="padding: 8px; text-align: left;">Shift (ppm)</th><th style="padding: 8px; text-align: left;">Description</th><th style="padding: 8px; text-align: left;">Mult.</th><th style="padding: 8px; text-align: left;">Int.</th></tr>`;
            data.proton_nmr.shifts.forEach(s => {
                html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px;">${s.group}</td><td style="padding: 8px;">${s.shift_range[0]}-${s.shift_range[1]}</td><td style="padding: 8px;">${s.description}</td><td style="padding: 8px;">${s.multiplicity}</td><td style="padding: 8px;">${s.integration}</td></tr>`;
            });
            html += `</table>`;
            html += `<br><b>Possible 1H spectrum (range midpoint):</b><br>`;
            html += spectrumSvg(data.proton_nmr.shifts.map(s => ({x: (s.shift_range[0] + s.shift_range[1]) / 2, y: s.integration, label: `${s.group} ${s.shift_range[0]}-${s.shift_range[1]}`})), '1H chemical shift (ppm) / relative integration', '#2f80ed');
            html += `<br><b>13C NMR (${data.carbon_nmr.shifts.length} signals):</b><br>`;
            html += `<table style="border-collapse: collapse; width: 100%;">`;
            html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">Atom</th><th style="padding: 8px; text-align: left;">Shift (ppm)</th><th style="padding: 8px; text-align: left;">Description</th></tr>`;
            data.carbon_nmr.shifts.forEach(s => {
                html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px;">C-${s.atom_idx}</td><td style="padding: 8px;">${s.shift_range[0]}-${s.shift_range[1]}</td><td style="padding: 8px;">${s.description}</td></tr>`;
            });
            html += `</table>`;
            html += `<br><b>Possible 13C spectrum (range midpoint):</b><br>`;
            html += spectrumSvg(data.carbon_nmr.shifts.map(s => ({x: (s.shift_range[0] + s.shift_range[1]) / 2, y: 1, label: `C-${s.atom_idx} ${s.shift_range[0]}-${s.shift_range[1]}`})), '13C chemical shift (ppm) / relative intensity', '#27ae60');
            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- MS theoretical spectrum ---
export async function getMS() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('export_out');
    if (!smiles) return;
    out.innerHTML = 'Calculating theoretical MS1 isotope pattern...';
    try {
        const res = await fetch(`${apiBase}rdkit/api/ms?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (!res.ok) { out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`; return; }
        const peaks = data.isotope_pattern || [];
        out.innerHTML = `<b>Theoretical neutral MS1 isotope pattern</b><br><b>Formula:</b> ${escapeHtml(data.molecular_formula)}<br><b>Exact mass:</b> ${escapeHtml(data.exact_mass)}<br>${spectrumSvg(peaks.map(p => ({x: p.m_z, y: p.intensity_percent, label: `${p.m_z}`})), 'm/z / relative intensity (%)', '#9b51e0')}`;
    } catch (e) { out.innerHTML = 'API Connection Error'; }
}

// --- Retro ---
export async function getRetrosynthesis() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('retro_out');
    if (!smiles) return;
    out.innerHTML = t('analyzingRetro');
    try {
        const res = await fetch(`${apiBase}rdkit/api/retrosynthesis?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            let html = `<b>RECAP Rule-based Fragmentation</b><br>`;
            html += `<b>Terminal fragments:</b> ${escapeHtml(data.fragments_count)}<br><br>`;
            if (data.fragments_count > 0) {
                html += `<table style="border-collapse: collapse; width: 100%;">`;
                html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">Fragment</th><th style="padding: 8px; text-align: left;">Formula</th><th style="padding: 8px; text-align: left;">MW</th><th style="padding: 8px; text-align: left;">Attachment Points</th></tr>`;
                data.fragments.forEach(f => {
                    html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px; font-family: monospace;">${escapeHtml(f.smiles)}</td><td style="padding: 8px;">${escapeHtml(f.formula)}</td><td style="padding: 8px;">${escapeHtml(f.molecular_weight)}</td><td style="padding: 8px;">${escapeHtml(f.attachment_points)}</td></tr>`;
                });
                html += `</table>`;
                html += `<p style="font-size: 0.85em; color: #777; margin-top: 4px;">${escapeHtml(data.note || '')}</p>`;
            } else {
                html += `<i>No RECAP-cleavable bonds (amides, esters, ethers, ureas, etc.)</i><br>`;
            }
            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Ring Conformation ---
export async function getRingConformation() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('ringconf_out');
    if (!smiles) return;
    out.innerHTML = t('analyzingRingConf');
    try {
        const res = await fetch(`${apiBase}rdkit/api/ring_conformation?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            let html = `<b>Ring Conformation Analysis</b><br>`;
            if (data.warning) {
                html += `<div class="warning-box">${escapeHtml(data.warning)}</div>`;
            }
            html += `<b>Total rings:</b> ${escapeHtml(data.total_rings)}<br><br>`;
            data.rings.forEach((ring, i) => {
                html += `<b>Ring ${i + 1}</b> (size: ${escapeHtml(ring.ring_size)})<br>`;
                html += `<b>Most stable:</b> ${escapeHtml(ring.most_stable_conformation)} (${escapeHtml(ring.min_energy)} kcal/mol)<br>`;
                html += `<b>Least stable:</b> ${escapeHtml(ring.least_stable_conformation)} (${escapeHtml(ring.max_energy)} kcal/mol)<br>`;
                html += `<b>Conformations found:</b> ${escapeHtml(ring.total_conformations_found)}<br><br>`;
                ring.conformations.forEach((conf, j) => {
                    const cp = conf.cremer_pople;
                    const stable = conf.is_most_stable ? ' ✅ MOST STABLE' : '';
                    const unstable = conf.is_least_stable ? ' ⚠️ LEAST STABLE' : '';
                    html += `&nbsp;&nbsp;• <b>${escapeHtml(cp.conformation)}</b> (E=${escapeHtml(conf.energy)} kcal/mol)${stable}${unstable}<br>`;
                    const amp = cp.Q !== undefined ? `Q=${escapeHtml(cp.Q)} Å` : (cp.q !== undefined ? `q=${escapeHtml(cp.q)} Å` : '');
                    const th = (cp.theta !== null && cp.theta !== undefined) ? ` | θ=${escapeHtml(cp.theta)}°` : '';
                    if (amp) html += `&nbsp;&nbsp;&nbsp;&nbsp;${amp}${th} | φ=${escapeHtml(cp.phi)}°<br>`;
                });
                html += `<br>`;
            });
            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Scaffold ---
export async function getScaffold() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('scaffold_out');
    const svgPreview = document.getElementById('scaffold_svg');
    if (!smiles) return;
    out.innerHTML = t('extractingScaffold');
    svgPreview.style.display = 'none';
    try {
        const res = await fetch(`${apiBase}rdkit/api/scaffold?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            out.innerHTML = `<b>Bemis-Murcko Scaffold:</b> ${escapeHtml(data.scaffold_smiles)}`;
            svgPreview.innerHTML = `<img alt="scaffold" style="max-width:100%" src="data:image/svg+xml;charset=utf-8,${encodeURIComponent(data.scaffold_svg)}">`;
            svgPreview.style.display = 'block';
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Stereoisomers ---
export async function getStereoisomers() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('stereo_out');
    if (!smiles) return;
    out.innerHTML = t('enumeratingStereo');
    try {
        const res = await fetch(`${apiBase}rdkit/api/stereoisomers?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            let html = `<b>Stereoisomers (${escapeHtml(data.count)} found)</b><br>`;
            html += `<b>Chiral centers (N):</b> ${escapeHtml(data.chiral_centers_count)}<br>`;
            html += `<b>Formula:</b> ${escapeHtml(data.formula)}<br><br>`;
            data.stereoisomers.forEach((s, i) => {
                html += `• ${i + 1}. ${escapeHtml(s)}<br>`;
            });
            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Prochirality (pro-R/pro-S, Re/Si) ---
export async function getProchirality() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('stereo_out');
    if (!smiles) return;
    out.innerHTML = t('analyzingProchirality');
    try {
        const res = await fetch(`${apiBase}rdkit/api/prochirality?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (!res.ok) {
            out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail || 'Invalid input')}</span>`;
            return;
        }

        const summary = data.summary || {};
        let html = `<b>${escapeHtml(t('prochiralityTitle'))}</b><br>`;
        html += `<b>${escapeHtml(t('prochiralityChiralCenters'))}:</b> ${escapeHtml(String(summary.chiral_centers ?? data.chiral_centers_count ?? 0))}<br>`;
        html += `<b>${escapeHtml(t('prochiralityProRS'))}:</b> ${escapeHtml(String(summary.prochiral_sp3_centers ?? 0))}<br>`;
        html += `<b>${escapeHtml(t('prochiralityReSi'))}:</b> ${escapeHtml(String(summary.trigonal_prochiral_faces ?? 0))}<br>`;

        const centers = (data.prochiral_centers || []).filter(c => c.is_prochiral);
        html += `<br><b>${escapeHtml(t('prochiralityCentersHeader'))}</b><br>`;
        if (centers.length === 0) {
            html += `<i>${escapeHtml(t('prochiralityNoneCenters'))}</i><br>`;
        } else {
            html += `<table style="border-collapse: collapse; width: 100%;">`;
            html += `<tr style="background:#f5f6fa;"><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityAtom'))}</th><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityProbe'))}</th><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityResultCIP'))}</th><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityAssignment'))}</th></tr>`;
            centers.forEach(c => {
                (c.probe_hydrogens || []).forEach(p => {
                    html += `<tr style="border-bottom:1px solid #eee;">`
                        + `<td style="padding:8px;">${escapeHtml(String(c.atom_symbol))} #${escapeHtml(String(c.atom_index))}</td>`
                        + `<td style="padding:8px;">H #${escapeHtml(String(p.hydrogen_atom_index))} → D</td>`
                        + `<td style="padding:8px;">${escapeHtml(String(p.resulting_cip ?? '?'))}</td>`
                        + `<td style="padding:8px;"><b>${escapeHtml(String(p.prochirality ?? 'undetermined'))}</b></td>`
                        + `</tr>`;
                });
            });
            html += `</table>`;
        }

        const faces = (data.trigonal_faces || []).filter(f => f.is_prochiral);
        html += `<br><b>${escapeHtml(t('prochiralityFacesHeader'))}</b><br>`;
        if (faces.length === 0) {
            html += `<i>${escapeHtml(t('prochiralityNoneFaces'))}</i><br>`;
        } else {
            html += `<table style="border-collapse: collapse; width: 100%;">`;
            html += `<tr style="background:#f5f6fa;"><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityAtom'))}</th><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityPriority'))}</th><th style="padding:8px;text-align:left;">${escapeHtml(t('prochiralityFaceMap'))}</th></tr>`;
            faces.forEach(f => {
                const pri = (f.substituents || []).map((s, i) => `${i + 1}:${s.symbol}#${s.atom_index}`).join(', ');
                const map = `Re: ${f.faces?.re?.model_normal_direction ?? '?'} / Si: ${f.faces?.si?.model_normal_direction ?? '?'}`;
                html += `<tr style="border-bottom:1px solid #eee;">`
                    + `<td style="padding:8px;">${escapeHtml(String(f.atom_symbol))} #${escapeHtml(String(f.atom_index))}</td>`
                    + `<td style="padding:8px;">${escapeHtml(pri)}</td>`
                    + `<td style="padding:8px;">${escapeHtml(map)}</td>`
                    + `</tr>`;
            });
            html += `</table>`;
            html += `<p style="font-size:0.85em;color:#666;margin-top:6px;">${escapeHtml(t('prochiralityFaceNote'))}</p>`;
        }

        const notes = (data.notes || []).filter(Boolean);
        if (notes.length > 0) {
            html += `<br><b>${escapeHtml(t('prochiralityNotes'))}:</b><br>`;
            notes.forEach(n => { html += `• ${escapeHtml(String(n))}<br>`; });
        }
        html += `<p style="font-size:0.85em;color:#666;margin-top:8px;">${escapeHtml(t('prochiralityDisclaimer'))}</p>`;

        out.innerHTML = html;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Tautomers ---
export async function getTautomers() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('tautomers_out');
    if (!smiles) return;
    out.innerHTML = t('enumeratingTautomers');
    try {
        const res = await fetch(`${apiBase}rdkit/api/tautomers?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            let html = `<b>Tautomers (${escapeHtml(data.count)} found)</b><br>`;
            html += `<b>Canonical:</b> ${escapeHtml(data.canonical_tautomer)}<br><br>`;
            html += `<b>All Tautomers:</b><br>`;
            data.tautomers.forEach((t, i) => {
                html += `• ${i + 1}. ${escapeHtml(t)}<br>`;
            });
            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}

// --- Toxicity ---
export async function getToxicity() {
    const smiles = document.getElementById('smiles').value.trim();
    const out = document.getElementById('tox_out');
    if (!smiles) return;
    out.innerHTML = t('assessingToxicity');
    try {
        const res = await fetch(`${apiBase}api/combined_toxicity?smiles=${encodeURIComponent(smiles)}&lang=${getCurrentLanguage()}`);
        const data = await res.json();
        if (res.ok) {
            let html = `<b>Combined Toxicity Assessment (RDKit + PubChem GHS) (low not that 100% is not harmful!)</b><br>`;
            html += `<b>Overall Risk:</b> <b style="color:${data.overall_risk === 'HIGH' ? 'red' : data.overall_risk === 'MEDIUM' ? 'orange' : 'green'}">${escapeHtml(data.overall_risk)}</b><br>`;
            html += `<b>Total Alerts:</b> ${escapeHtml(data.total_alerts)}<br>`;

            // PubChem GHS Data
            if (data.pubchem_ghs && data.pubchem_ghs.pubchem_cid) {
                html += `<br><b>PubChem GHS Classification:</b> CID ${escapeHtml(data.pubchem_ghs.pubchem_cid)}<br>`;
                if (data.pubchem_ghs.high_toxicity_risk) {
                    html += `<b style="color:red">⚠️ HIGH TOXICITY RISK detected by PubChem</b><br>`;
                }
                if (data.pubchem_ghs.hazard_statements && data.pubchem_ghs.hazard_statements.length > 0) {
                    html += `<table style="border-collapse: collapse; width: 100%;">`;
                    html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">#</th><th style="padding: 8px; text-align: left;">Hazard Statement</th></tr>`;
                    data.pubchem_ghs.hazard_statements.forEach((h, i) => {
                        html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px;">${i + 1}</td><td style="padding: 8px;">${escapeHtml(h)}</td></tr>`;
                    });
                    html += `</table>`;
                } else {
                    html += `<i>No GHS hazard statements found in PubChem.</i><br>`;
                }
            } else {
                html += `<br><i>PubChem data not available (may be cached or API unavailable).</i><br>`;
            }

            // RDKit Alerts
            if (data.rdkit_alerts && data.rdkit_alerts.length > 0) {
                html += `<br><b>RDKit Alerts (Brenk / PAINS):</b><br>`;
                html += `<table style="border-collapse: collapse; width: 100%;">`;
                html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">#</th><th style="padding: 8px; text-align: left;">Alert</th><th style="padding: 8px; text-align: left;">Source</th></tr>`;
                data.rdkit_alerts.forEach((a, i) => {
                    html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px;">${i + 1}</td><td style="padding: 8px;">${escapeHtml(a.name)}</td><td style="padding: 8px;">${escapeHtml(a.heading)}</td></tr>`;
                });
                html += `</table>`;
            }

            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}
