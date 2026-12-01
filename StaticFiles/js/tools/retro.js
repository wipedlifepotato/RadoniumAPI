import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
