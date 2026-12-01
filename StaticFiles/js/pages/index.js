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

// This is a compatibility bridge for the still-inline legacy tool handlers.
// Tool extraction is deliberately deferred to the next phase.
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

// Route legacy API fetches through the common transport while preserving their
// already constructed URL and the browser Response interface.
const originalFetch = window.fetch.bind(window);
window.fetch = (input, options = {}) => {
    const value = typeof input === 'string' ? input : input?.url;
    if (typeof value === 'string' && /^\/(?:api|rdkit\/api|inorg\/api|polarity\/api|rdkit\/(?:rdkit|inorg|polarity)\/api)\//.test(value)) {
        return apiFetchResponse(input, options);
    }
    return originalFetch(input, options);
};

// Apply the extracted dictionary after the module has loaded. The legacy
// script remains responsible for the initial JSME setup and tool handlers.
applyTranslations(getCurrentLanguage());
