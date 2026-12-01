import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
