import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
