import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
