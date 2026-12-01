import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
            html += `<br><b>13C NMR (${data.carbon_nmr.shifts.length} signals):</b><br>`;
            html += `<table style="border-collapse: collapse; width: 100%;">`;
            html += `<tr style="background: #f5f6fa;"><th style="padding: 8px; text-align: left;">Atom</th><th style="padding: 8px; text-align: left;">Shift (ppm)</th><th style="padding: 8px; text-align: left;">Description</th></tr>`;
            data.carbon_nmr.shifts.forEach(s => {
                html += `<tr style="border-bottom: 1px solid #eee;"><td style="padding: 8px;">C-${s.atom_idx}</td><td style="padding: 8px;">${s.shift_range[0]}-${s.shift_range[1]}</td><td style="padding: 8px;">${s.description}</td></tr>`;
            });
            html += `</table>`;
            out.innerHTML = html;
        } else out.innerHTML = `<span style="color:red">Error: ${escapeHtml(data.detail)}</span>`;
    } catch (e) { out.innerHTML = "API Connection Error"; }
}
