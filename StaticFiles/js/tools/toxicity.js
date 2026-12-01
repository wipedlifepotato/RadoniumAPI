import { apiBase } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import { getCurrentLanguage, translate as t } from '../core/i18n.js';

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
