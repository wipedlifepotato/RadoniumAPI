import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
