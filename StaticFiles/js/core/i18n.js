import en from '../locales/en.js';
import ru from '../locales/ru.js';
import uk from '../locales/uk.js';
import es from '../locales/es.js';

export const languages = ['en', 'ru', 'uk', 'es'];
export const dictionaries = { en, ru, uk, es };

function validLanguage(value) {
    return languages.includes(value) ? value : 'en';
}

const queryLanguage = new URLSearchParams(window.location.search).get('lang');
const storedLanguage = localStorage.getItem('lang');
let currentLanguage = validLanguage(
    languages.includes(queryLanguage) ? queryLanguage : storedLanguage,
);
// The legacy inline script declares `var currentLang`; keep that global in sync
// until the remaining tool handlers are migrated in a later phase.
window.currentLang = currentLanguage;

export function getCurrentLanguage() {
    return currentLanguage;
}

export function translate(key, language = currentLanguage) {
    const selected = dictionaries[validLanguage(language)] || dictionaries.en;
    return selected[key] ?? dictionaries.en[key] ?? key;
}

export function applyTranslations(language = currentLanguage) {
    currentLanguage = validLanguage(language);
    window.currentLang = currentLanguage;
    document.documentElement.lang = currentLanguage;
    document.querySelectorAll('[data-i18n]').forEach((element) => {
        element.textContent = translate(element.getAttribute('data-i18n'));
    });
    document.querySelectorAll('[data-i18n-placeholder]').forEach((element) => {
        element.placeholder = translate(element.getAttribute('data-i18n-placeholder'));
    });
    document.getElementById('lang_btn')?.replaceChildren(document.createTextNode(currentLanguage.toUpperCase()));
    return currentLanguage;
}

export function setLanguage(language) {
    currentLanguage = validLanguage(language);
    window.currentLang = currentLanguage;
    localStorage.setItem('lang', currentLanguage);
    applyTranslations(currentLanguage);
    return currentLanguage;
}

export function toggleLanguage() {
    const index = languages.indexOf(currentLanguage);
    return setLanguage(languages[(index + 1) % languages.length]);
}
