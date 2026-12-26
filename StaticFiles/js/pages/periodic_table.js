// Periodic table page logic.
// Data comes from ../data/elements.js and ../data/periodic_table.js.
// Translations come from ../locales/periodic_table/*.js.

import { ELEMENTS, byZ } from '../data/elements.js';
import { MIN, POS, LANTH, ACTIN, TRIADS } from '../data/periodic_table.js';
import ru from '../locales/periodic_table/ru.js';
import en from '../locales/periodic_table/en.js';
import uk from '../locales/periodic_table/uk.js';
import es from '../locales/periodic_table/es.js';

const I18N = { ru, en, uk, es };
const LANGS = ['ru', 'en', 'uk', 'es'];
let currentLang = localStorage.getItem('pt_lang') || 'ru';

function t(key) {
    return (I18N[currentLang] && I18N[currentLang][key]) || I18N['ru'][key] || key;
}

function elName(el) {
    return el.names[currentLang] || el.names.en || el.name_ru;
}

function applyI18n() {
    document.querySelectorAll('[data-i18n]').forEach(el => {
        el.textContent = t(el.getAttribute('data-i18n'));
    });
    document.querySelectorAll('.lang-btn').forEach(b => {
        b.classList.toggle('active', b.dataset.lang === currentLang);
    });
}

function buildLangBar() {
    const bar = document.getElementById('lang-bar');
    let html = '';
    LANGS.forEach(l => {
        html += `<button class="lang-btn${l===currentLang?' active':''}" data-lang="${l}" onclick="setLang('${l}')">${l.toUpperCase()}</button>`;
    });
    bar.innerHTML = html;
}

function setLang(l) {
    currentLang = l;
    localStorage.setItem('pt_lang', l);
    applyI18n();
    buildFilters();
    buildTriads();
    buildTable();
}

function cellHtml(el) {
    const sym = el.sym;
    return `<td class="cat-${el.cat}" onclick="showDetail(${el.z})">
        <span class="z">${el.z}</span>
        <span class="sym">${sym}</span>
        <span class="name">${elName(el)}</span>
        <span class="mass">${el.mass}</span>
    </td>`;
}

function buildTable() {
    const table = document.getElementById('main-table');
    let html = '';
    for (let p = 1; p <= 7; p++) {
        html += '<tr>';
        for (let c = 1; c <= 18; c++) {
            const z = Object.keys(POS).find(k => POS[k][0] === p && POS[k][1] === c);
            if (z) {
                html += cellHtml(byZ[Number(z)]);
            } else {
                html += '<td class="empty"></td>';
            }
        }
        html += '</tr>';
    }
    table.innerHTML = html;

    const lanth = document.getElementById('lanth-table');
    lanth.innerHTML = '<tr>' + LANTH.map(z => cellHtml(byZ[z])).join('') + '</tr>';

    const actin = document.getElementById('actin-table');
    actin.innerHTML = '<tr>' + ACTIN.map(z => cellHtml(byZ[z])).join('') + '</tr>';
}

function mineralsHtml(sym) {
    const list = MIN[sym];
    if (!list || !list.length) return `<span class="val">${t('no_minerals')}</span>`;
    // ru — русские названия, остальные языки — международные (латинские) названия
    return list.map(m => `<div class="min-item">${currentLang === 'ru' ? m[0] : m[1]} <span class="formula">${m[2]}</span></div>`).join('');
}

function showDetail(z) {
    const el = byZ[z];
    const detail = document.getElementById('detail');
    const content = document.getElementById('detail-content');
    const sym = el.sym;

    const catNames = {
        alkali: 'alkali', alkaline: 'alkaline',
        transition: 'transition', post: 'post',
        metalloid: 'metalloid', nonmetal: 'nonmetal',
        halogen: 'halogen', noble: 'noble',
        lanth: 'lanth', actin: 'actin'
    };

    const enVal = (el.en === null || el.en === undefined) ? '—' : el.en;
    const oxideVal = el.oxide || '—';
    const hydrideVal = el.hydride || '—';

    content.innerHTML = `
        <h2>${elName(el)} (${sym})</h2>
        <div class="row"><span class="label">${t('atomic_number')}:</span> <span class="val">${el.z}</span></div>
        <div class="row"><span class="label">${t('atomic_mass')}:</span> <span class="val">${el.mass}</span></div>
        <div class="row"><span class="label">${t('group')}:</span> <span class="val">${t('grp_' + el.group)}</span></div>
        <div class="row"><span class="label">${t('period')}:</span> <span class="val">${el.period}</span></div>
        <div class="row"><span class="label">${t('category')}:</span> <span class="val">${t(catNames[el.cat])}</span></div>
        <div class="row"><span class="label">${t('electronegativity')}:</span> <span class="val">${enVal}</span></div>
        <div class="row"><span class="label">${t('electron_config')}:</span></div>
        <div class="config-box">${el.conf}</div>
        <div class="row"><span class="label">${t('spins')}:</span></div>
        <div class="spin-box">${el.spins}</div>
        <div class="row"><span class="label">${t('ion_color')}:</span> <span class="val">${t(el.ion)}</span></div>
        <div class="row"><span class="label">${t('bio_role')}:</span> <span class="val">${t(el.bio)}</span></div>
        <div class="row"><span class="label">${t('toxicity_forms')}:</span> <span class="val">${t(el.tox)}</span></div>
        <div class="row"><span class="label">${t('highest_oxide')}:</span> <span class="val formula">${oxideVal}</span></div>
        <div class="row"><span class="label">${t('highest_hydride')}:</span> <span class="val formula">${hydrideVal}</span></div>
        <div class="row"><span class="label">${t('minerals')}:</span></div>
        <div class="minerals">${mineralsHtml(sym)}</div>
    `;
    detail.classList.add('open');
}

function closeDetail() {
    document.getElementById('detail').classList.remove('open');
}

function fmtMass(m) {
    // keep readable precision; avoid long floating tails
    const n = Number(m);
    if (!Number.isFinite(n)) return String(m);
    const s = (Math.round(n * 1000) / 1000).toString();
    return s;
}

function buildTriads() {
    const list = document.getElementById('triads-list');
    const rule = t('triad_rule');
    let html = `<div class="triad-rule">${rule}</div>`;
    TRIADS.forEach(tr => {
        const [z1, z2, z3] = tr.elems;
        const e1 = byZ[z1], e2 = byZ[z2], e3 = byZ[z3];
        const m1 = e1 ? Number(e1.mass) : NaN;
        const m2 = e2 ? Number(e2.mass) : NaN;
        const m3 = e3 ? Number(e3.mass) : NaN;
        const avg = (m1 + m3) / 2;
        const elems = [e1, e2, e3].map(el => `${el.sym} (${elName(el)}, ${fmtMass(el.mass)})`).join(' — ');
        const calc = (Number.isFinite(m1) && Number.isFinite(m2) && Number.isFinite(m3))
            ? `${t('triad_calc')}: (${fmtMass(m1)} + ${fmtMass(m3)}) / 2 = ${fmtMass(avg)} ≈ ${fmtMass(m2)}`
            : '';
        html += `<div class="triad-group">
            <div class="triad-title">${t(tr.name)}</div>
            <div class="triad-elems">${elems}</div>
            ${calc ? `<div class="triad-calc">${calc}</div>` : ''}
        </div>`;
    });
    list.innerHTML = html;
}

function buildFilters() {
    const filters = document.getElementById('filters');
    const cats = [
        ['all', 'filter_all'], ['alkali', 'cat_alkali'], ['alkaline', 'cat_alkaline'],
        ['transition', 'cat_transition'], ['post', 'cat_post'],
        ['metalloid', 'cat_metalloid'], ['nonmetal', 'cat_nonmetal'],
        ['halogen', 'cat_halogen'], ['noble', 'cat_noble'],
        ['lanth', 'cat_lanth'], ['actin', 'cat_actin']
    ];
    let html = '';
    cats.forEach(([key, labelKey]) => {
        html += `<button class="filter-btn" onclick="filterCat('${key}', this)">${t(labelKey)}</button>`;
    });
    filters.innerHTML = html;
}

function filterCat(cat, btn) {
    document.querySelectorAll('.filter-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');

    document.querySelectorAll('td[class^="cat-"]').forEach(td => {
        if (cat === 'all') {
            td.style.opacity = '1';
        } else {
            td.style.opacity = td.classList.contains('cat-' + cat) ? '1' : '0.15';
        }
    });
}

// Inline HTML handlers (onclick="...") need these on the global object.
window.setLang = setLang;
window.showDetail = showDetail;
window.closeDetail = closeDetail;
window.filterCat = filterCat;

buildLangBar();
applyI18n();
buildTable();
buildTriads();
buildFilters();
