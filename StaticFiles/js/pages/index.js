import { apiBase, apiFetch, apiFetchResponse, isLocal, nginxPath, requestJson } from '../core/api.js';
import { escapeHtml } from '../core/dom.js';
import {
    applyTranslations,
    getCurrentLanguage,
    setLanguage,
    toggleLanguage,
    translate,
} from '../core/i18n.js';
import { switchTab as switchTabCore } from '../core/tabs.js';
import { getNameToSmiles } from '../tools/name_to_smiles.js';
import { getNMR } from '../tools/nmr.js';
import { getRetrosynthesis } from '../tools/retro.js';
import { getRingConformation } from '../tools/ring_conformation.js';
import { getScaffold } from '../tools/scaffold.js';
import { getStereoisomers } from '../tools/stereoisomers.js';
import { getTautomers } from '../tools/tautomers.js';
import { getToxicity } from '../tools/toxicity.js';

// This is a compatibility bridge for the remaining inline legacy tool handlers.
window.AppCore = Object.freeze({
    apiBase,
    isLocal,
    nginxPath,
    requestJson,
    fetch: apiFetchResponse,
    apiFetch,
    escapeHtml,
    applyTranslations,
    getCurrentLanguage,
    setLanguage,
    toggleLanguage,
    translate,
    switchTab: switchTabCore,
});

// Transitional aliases for the still-inline onclick attributes. These names
// stay global until the markup is switched to module-bound event handlers.
window.getNMR = getNMR;
window.getToxicity = getToxicity;
window.getRetrosynthesis = getRetrosynthesis;
window.getTautomers = getTautomers;
window.getStereoisomers = getStereoisomers;
window.getScaffold = getScaffold;
window.getRingConformation = getRingConformation;
window.getNameToSmiles = getNameToSmiles;

// Route legacy API fetches through the common transport while preserving their
// already constructed URL and the browser Response interface.
const originalFetch = window.fetch.bind(window);
function isLegacyApiRequest(value) {
    if (typeof value !== 'string') return false;
    let pathname;
    try {
        pathname = new URL(value, window.location.origin).pathname;
    } catch {
        return false;
    }
    return /^\/(?:api|rdkit\/api|inorg\/api|polarity\/api|rdkit\/(?:rdkit|inorg|polarity)\/api)\//.test(pathname);
}

window.fetch = (input, options = {}) => {
    const value = typeof input === 'string' ? input : input?.url;
    if (isLegacyApiRequest(value)) return apiFetchResponse(input, options);
    return originalFetch(input, options);
};

// Apply the extracted dictionary after the module has loaded. The legacy
// script remains responsible for the initial JSME setup and tool handlers.
applyTranslations(getCurrentLanguage());
