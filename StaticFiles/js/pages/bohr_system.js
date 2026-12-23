// Historical periodic system of Thomson and Bohr (textbook diagram reconstruction).
// Data: ../data/elements.js (shared), ../data/bohr_system.js (diagram layout).
// Translations: ../locales/bohr/*.js.

import { ELEMENTS, byZ } from '../data/elements.js';
import { BOHR_DIAGRAM } from '../data/bohr_system.js';
import ru from '../locales/bohr/ru.js';
import en from '../locales/bohr/en.js';
import uk from '../locales/bohr/uk.js';
import es from '../locales/bohr/es.js';

const I18N = { ru, en, uk, es };
const LANGS = ['ru', 'en', 'uk', 'es'];

let currentLang = localStorage.getItem('bs_lang') || 'ru';
let mode1922 = localStorage.getItem('bs_mode') !== 'all';
let selectedZ = null;

function t(key) {
    return (I18N[currentLang] && I18N[currentLang][key]) || I18N['ru'][key] || key;
}

function elName(el) {
    return el.names[currentLang] || el.names.en || el.name_ru;
}

const CAT_COLORS = {
    alkali: '#c0392b', alkaline: '#e67e22', transition: '#2980b9', post: '#27ae60',
    metalloid: '#f39c12', nonmetal: '#2ecc71', halogen: '#e74c3c', noble: '#8e44ad',
    lanth: '#d35400', actin: '#7f8c8d'
};
const UNKNOWN_1922 = new Set(BOHR_DIAGRAM.unknown_1922 || []);
const MAX_Z = BOHR_DIAGRAM.max_z || 102;
const PEAKS = new Set([1,3,11,19,37,55,87]);

function visibleZ(z) {
    if (z > MAX_Z) return false;
    if (mode1922 && UNKNOWN_1922.has(z)) return true; // show but dashed
    return true;
}

// ── Language UI ──────────────────────────────────────────────────────────
function buildLangBar() {
    const bar = document.getElementById('lang-bar');
    let html = '';
    LANGS.forEach(l => {
        html += `<button class="lang-btn${l===currentLang?' active':''}" data-lang="${l}" onclick="setLang('${l}')">${l.toUpperCase()}</button>`;
    });
    bar.innerHTML = html;
}

function applyI18n() {
    document.querySelectorAll('[data-i18n]').forEach(el => el.textContent = t(el.getAttribute('data-i18n')));
    document.querySelectorAll('[data-i18n-placeholder]').forEach(el => el.placeholder = t(el.getAttribute('data-i18n-placeholder')));
    const modeBtn = document.getElementById('mode-btn');
    const modeNote = document.getElementById('mode-note');
    if (modeBtn) modeBtn.textContent = t(mode1922 ? 'mode_1922' : 'mode_all');
    if (modeNote) modeNote.textContent = t(mode1922 ? 'mode_note_1922' : 'mode_note_all');
    buildSelect();
    buildDiagram();
    buildTimeline();
    if (selectedZ) showDetail(selectedZ, true);
}

function setLang(l) {
    currentLang = l;
    localStorage.setItem('bs_lang', l);
    applyI18n();
}

function toggleMode() {
    mode1922 = !mode1922;
    localStorage.setItem('bs_mode', mode1922 ? '1922' : 'all');
    applyI18n();
}

function buildSelect() {
    const sel = document.getElementById('elem-select');
    let html = `<option value="">— ${t(mode1922 ? 'mode_1922' : 'mode_all')} —</option>`;
    for (const el of ELEMENTS) {
        if (el.z > MAX_Z) continue;
        html += `<option value="${el.z}">${el.z}. ${el.sym} — ${elName(el)}</option>`;
    }
    sel.innerHTML = html;
    if (selectedZ) sel.value = selectedZ;
}

function findElement(query) {
    const q = query.trim();
    if (!q) return null;
    if (/^\d+$/.test(q)) {
        const z = parseInt(q, 10);
        return (z >= 1 && z <= MAX_Z) ? byZ[z] : null;
    }
    const norm = q.charAt(0).toUpperCase() + q.slice(1).toLowerCase();
    return ELEMENTS.find(el => el.z <= MAX_Z && (el.sym === norm || el.sym.toLowerCase() === q.toLowerCase())) || null;
}

function onSelectInput() {
    const err = document.getElementById('err');
    err.textContent = '';
    const el = findElement(document.getElementById('elem-input').value);
    if (!el) { err.textContent = t('err_notfound'); return; }
    selectedZ = el.z;
    document.getElementById('elem-select').value = selectedZ;
    showDetail(selectedZ);
}

// ── Thomson model SVG ────────────────────────────────────────────────────
function thomsonSVG(z) {
    const el = byZ[z];
    if (!el) return '';
    const size = 300, cx = size / 2, cy = size / 2, R = size * 0.44;
    const show = Math.min(z, 118);
    const pts = [];
    let seed = z * 7 + 13;
    const rnd = () => { seed = (seed * 9301 + 49297) % 233280; return seed / 233280; };
    for (let i = 0; i < show; i++) {
        const r = R * 0.85 * Math.sqrt(rnd());
        const a = rnd() * Math.PI * 2;
        pts.push([cx + r * Math.cos(a), cy + r * Math.sin(a)]);
    }
    const dotR = show > 80 ? 2.4 : show > 40 ? 3.2 : 4.5;
    let svg = `<svg viewBox="0 0 ${size} ${size}" width="${size}" height="${size}">`;
    svg += `<defs><radialGradient id="sph${z}" cx="40%" cy="35%"><stop offset="0%" stop-color="#ff9f43"/><stop offset="100%" stop-color="#e67e22"/></radialGradient></defs>`;
    svg += `<circle cx="${cx}" cy="${cy}" r="${R}" fill="url(#sph${z})" stroke="#f39c12" stroke-width="2"/>`;
    for (let i = 0; i < 5; i++) {
        const r = R * 0.3 + rnd() * R * 0.5, a = rnd() * Math.PI * 2;
        const px = cx + r * Math.cos(a), py = cy + r * Math.sin(a);
        svg += `<text x="${px}" y="${py}" font-size="10" fill="#a05000" text-anchor="middle">+</text>`;
    }
    pts.forEach(p => {
        svg += `<circle cx="${p[0].toFixed(1)}" cy="${p[1].toFixed(1)}" r="${dotR}" fill="#2c3e50" stroke="#0f3460" stroke-width="0.8"/>`;
    });
    svg += `<circle cx="${cx}" cy="${cy}" r="${R + 8}" fill="none" stroke="#444" stroke-dasharray="3,4"/>`;
    svg += `<text x="${cx}" y="${cy - R - 14}" font-size="12" fill="#a29bfe" text-anchor="middle">e⁻ × ${show}</text>`;
    svg += `<text x="${cx}" y="${cy + R + 22}" font-size="11" fill="#999" text-anchor="middle">+${z} e</text>`;
    svg += '</svg>';
    return svg;
}

// ── Bohr model SVG ───────────────────────────────────────────────────────
function bohrSVG(z) {
    const el = byZ[z];
    if (!el) return { svg: '', shellLabels: [] };
    const size = 300, cx = size / 2, cy = size / 2;
    const shells = el.shells || [];
    const nShells = shells.filter(s => s > 0).length;
    const rNucleus = 12;
    const rStep = (size / 2 - 30 - rNucleus) / Math.max(nShells, 1);
    const SHELL_NAMES = ['K', 'L', 'M', 'N', 'O', 'P', 'Q'];
    let svg = `<svg viewBox="0 0 ${size} ${size}" width="${size}" height="${size}">`;
    svg += `<circle cx="${cx}" cy="${cy}" r="${rNucleus}" fill="#e74c3c" stroke="#c0392b" stroke-width="1.5"/>`;
    svg += `<text x="${cx}" y="${cy + 3}" font-size="8" fill="#fff" text-anchor="middle" font-weight="bold">${el.sym}</text>`;
    const shellLabels = [];
    for (let n = 1; n <= 7; n++) {
        const count = shells[n - 1] || 0;
        if (!count) continue;
        const r = rNucleus + rStep * n;
        svg += `<circle cx="${cx}" cy="${cy}" r="${r}" fill="none" stroke="#3b5998" stroke-width="1"/>`;
        const er = Math.max(2.2, 4.2 - n * 0.25);
        for (let i = 0; i < count; i++) {
            const a = (i / count) * Math.PI * 2 - Math.PI / 2;
            const ex = cx + r * Math.cos(a), ey = cy + r * Math.sin(a);
            svg += `<circle cx="${ex.toFixed(1)}" cy="${ey.toFixed(1)}" r="${er}" fill="#74b9ff"/>`;
        }
        shellLabels.push(`${SHELL_NAMES[n - 1]}=${count}`);
    }
    svg += '</svg>';
    return { svg, shellLabels };
}

// ── Detail panel ─────────────────────────────────────────────────────────
function showDetail(z, keepOpen) {
    const el = byZ[z];
    if (!el) return;
    const detail = document.getElementById('detail');
    detail.classList.add('open');
    document.getElementById('d-name').textContent = `${elName(el)} (${el.sym})`;
    const unknown = UNKNOWN_1922.has(z);
    document.getElementById('d-sub').textContent =
        `${t('atomic_number')}: ${z} · ${t('atomic_mass')}: ${el.mass}` +
        (unknown ? ' · ' + t('not_predicted') : '');
    const info = document.getElementById('d-info');
    let html = '';
    html += `<div class="row"><span class="label">${t('electron_config')}:</span> <span class="val" style="font-family:monospace">${el.conf}</span></div>`;
    const bl = bohrSVG(z);
    html += `<div class="row"><span class="label">${t('shells_label')}</span> <span class="val">${bl.shellLabels.join(', ')}</span></div>`;
    if (unknown) html += `<div class="row" style="color:#ff7675">${t('unknown_1922_note')}</div>`;
    info.innerHTML = html;
    const shown = Math.min(z, 118);
    document.getElementById('thomson-svg').innerHTML = thomsonSVG(z);
    document.getElementById('thomson-desc').textContent =
        t('thomsonDesc') + (z > 40 ? ' (' + t('electrons_shown').replace('{n}', shown).replace('{total}', z) + ')' : '');
    document.getElementById('bohr-svg').innerHTML = bl.svg;
    document.getElementById('bohr-desc').textContent = t('bohrDesc');
    highlightSelected(z);
    if (!keepOpen) detail.scrollIntoView({ behavior: 'smooth', block: 'nearest' });
}

function closeDetail() {
    document.getElementById('detail').classList.remove('open');
    selectedZ = null;
    highlightSelected(null);
}

function highlightSelected(z) {
    const svg = document.getElementById('diagram');
    if (!svg) return;
    svg.querySelectorAll('.el-node').forEach(g => {
        const isSel = z && Number(g.dataset.z) === z;
        g.querySelector('.el-label')?.setAttribute('fill', isSel ? '#ff7675' : '#f5f6fa');
        g.querySelector('.el-label')?.setAttribute('font-weight', isSel ? 'bold' : 'normal');
        g.querySelector('.el-shape')?.setAttribute('stroke', isSel ? '#ff7675' : (g.dataset.color || '#b2bec3'));
        g.querySelector('.el-shape')?.setAttribute('stroke-width', isSel ? '2.4' : '1.1');
        g.style.opacity = (z && !isSel) ? '0.72' : '1';
    });
    svg.querySelectorAll('.link').forEach(l => {
        const hit = z && (Number(l.dataset.from) === z || Number(l.dataset.to) === z);
        l.setAttribute('stroke-width', hit ? '2.2' : '1.2');
        l.setAttribute('opacity', z ? (hit ? '1' : '0.28') : '0.75');
    });
}

// ── Diagram (vertical series, straight main links + fan side links) ──────
function buildDiagram() {
    const svg = document.getElementById('diagram');
    const { viewBox, columns, elements, connections, frames } = BOHR_DIAGRAM;
    const W = viewBox.w;
    const H = viewBox.h;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('width', W);
    svg.setAttribute('height', H);
    svg.style.minWidth = Math.min(W, 1100) + 'px';

    const pos = new Map();
    elements.forEach(e => { if (e.z <= MAX_Z) pos.set(e.z, e); });

    let out = '';
    out += `<defs><filter id="glow"><feDropShadow dx="0" dy="0" stdDeviation="3" flood-color="#ffeaa7" flood-opacity="0.9"/></filter></defs>`;
    out += `<rect x="0" y="0" width="${W}" height="${H}" fill="transparent"/>`;

    // Frames around side/rare-earth/heavy series (as in the printed scheme)
    (frames || []).forEach(f => {
        const dash = f.style === 'dashed' ? 'stroke-dasharray="6,4"' : '';
        if (f.style === 'u') {
            out += `<path d="M${f.x} ${f.y} V${f.y + f.h} H${f.x + f.w} V${f.y}" fill="none" stroke="#8e8779" stroke-width="1.25" opacity="0.85"/>`;
        } else {
            out += `<rect x="${f.x}" y="${f.y}" width="${f.w}" height="${f.h}" fill="none" stroke="#8e8779" stroke-width="1.25" ${dash} opacity="0.85"/>`;
        }
        if (f.label) out += `<text x="${f.x + 4}" y="${f.y - 5}" font-size="9" fill="#9aa4ae" font-family="serif">${f.label}</text>`;
    });

    // Connections: straight lines for ordinary rows, fan/dashed links for side rows
    (connections || []).forEach(c => {
        const a = pos.get(c.from), b = pos.get(c.to);
        if (!a || !b) return;
        const unknown = UNKNOWN_1922.has(c.from) || UNKNOWN_1922.has(c.to);
        const dashed = c.style === 'dashed' || (mode1922 && unknown);
        const stroke = dashed ? '#d2a679' : '#93b8d8';
        const dashAttr = dashed ? (c.note === 'Na—Cu' ? 'stroke-dasharray="10,6"' : 'stroke-dasharray="7,6"') : '';
        out += `<line class="link" data-from="${c.from}" data-to="${c.to}" x1="${c.x1}" y1="${c.y1}" x2="${c.x2}" y2="${c.y2}" stroke="${stroke}" stroke-width="1.3" ${dashAttr} opacity="0.8"/>`;
    });

    // Element columns: "Z Symbol" with horizontal underline
    (columns || []).forEach(col => {
        col.z.forEach((z, i) => {
            const el = byZ[z];
            if (!el || z > MAX_Z) return;
            const y = col.ys[i];
            const isUnknown = UNKNOWN_1922.has(z);
            const dash = (mode1922 && isUnknown) ? 'stroke-dasharray="3,2"' : '';
            const color = CAT_COLORS[el.cat] || '#b2bec3';
            out += `<g class="el-node" data-z="${z}" transform="translate(${col.x},${y})" onclick="pickElement(${z})" style="cursor:pointer" tabindex="0">`;
            out += `<rect x="-4" y="-13" width="86" height="18" fill="transparent"/>`;
            out += `<text class="el-label" y="0" font-size="14" fill="#f5f6fa" font-family="Georgia,serif">${z} ${el.sym}</text>`;
            out += `<line class="el-shape" x1="31" y1="3" x2="78" y2="3" stroke="${color}" stroke-width="1.1" ${dash}/>`;
            out += `</g>`;
        });
    });

    out += `<text x="14" y="${H - 8}" font-size="10" fill="#9aa4ae" font-family="serif">${t('diagram_legend')}</text>`;
    svg.innerHTML = out;
    highlightSelected(selectedZ);
}

function pickElement(z) {
    if (z > MAX_Z) return;
    selectedZ = z;
    const sel = document.getElementById('elem-select');
    if (sel) sel.value = String(z);
    const inp = document.getElementById('elem-input');
    if (inp) inp.value = '';
    const err = document.getElementById('err');
    if (err) err.textContent = '';
    showDetail(z);
}

// ── Timeline ─────────────────────────────────────────────────────────────
function buildTimeline() {
    const tl = t('timeline');
    const el = document.getElementById('timeline');
    if (!el || !Array.isArray(tl)) return;
    el.innerHTML = tl.map(item => `
        <div class="tl-item">
            <span class="year">${item.year}</span>
            ${item.text}
            <div class="explains"><b>✔</b> ${item.explains}</div>
            <div class="fails"><b>✘</b> ${item.fails}</div>
        </div>
    `).join('');
}

// Inline HTML handlers need these on the global object.
window.setLang = setLang;
window.toggleMode = toggleMode;
window.pickElement = pickElement;
window.closeDetail = closeDetail;

// ── init ─────────────────────────────────────────────────────────────────
buildLangBar();
applyI18n();
document.getElementById('elem-select').addEventListener('change', e => {
    if (e.target.value) pickElement(parseInt(e.target.value, 10));
});
document.getElementById('elem-input').addEventListener('change', onSelectInput);
document.getElementById('elem-input').addEventListener('keydown', e => {
    if (e.key === 'Enter') onSelectInput();
});
