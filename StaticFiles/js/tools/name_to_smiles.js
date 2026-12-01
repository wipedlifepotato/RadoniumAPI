import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
