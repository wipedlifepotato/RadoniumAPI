import { errorFromResponse, normalizeError } from './errors.js';

const NGINX_PATH = '/rdkit/';
const isLocalHost = /(?:127\.0\.0\.1|localhost):\d+/.test(window.location.host);
const nativeFetch = window.fetch.bind(window);

// Preserve the existing deployment decision used by index_jsme.html.
export const isLocal = isLocalHost;
export const nginxPath = NGINX_PATH;
export const apiBase = isLocalHost ? '/' : NGINX_PATH;

export async function apiFetch(input, options = {}) {
    const {
        timeout = 0,
        signal: callerSignal,
        ...fetchOptions
    } = options;
    const controller = new AbortController();
    let timedOut = false;
    const abortFromCaller = () => controller.abort(callerSignal?.reason);
    if (callerSignal) {
        if (callerSignal.aborted) controller.abort(callerSignal.reason);
        else callerSignal.addEventListener('abort', abortFromCaller, { once: true });
    }
    const timer = timeout > 0 ? setTimeout(() => {
        timedOut = true;
        controller.abort();
    }, timeout) : null;
    try {
        return await nativeFetch(input, { ...fetchOptions, signal: controller.signal });
    } catch (error) {
        if (timedOut) {
            const timeoutError = new Error(`Request timed out after ${timeout} ms`);
            timeoutError.name = 'TimeoutError';
            throw timeoutError;
        }
        throw normalizeError(error);
    } finally {
        if (timer !== null) clearTimeout(timer);
        callerSignal?.removeEventListener('abort', abortFromCaller);
    }
}

export async function apiFetchResponse(input, options = {}) {
    const response = await apiFetch(input, options);
    const contentType = response.headers.get('content-type') || '';
    if (response.ok || response.status === 204) return response;

    const data = contentType.includes('application/json')
        ? await response.clone().json().catch(() => null)
        : null;
    const message = errorFromResponse(data, response).message;
    // Preserve extra error fields (for example `error`) while replacing the
    // FastAPI `detail` array/object with a readable string.
    const normalized = data && typeof data === 'object' && !Array.isArray(data)
        ? { ...data, detail: message }
        : { detail: message };
    return new Response(JSON.stringify(normalized), {
        status: response.status,
        statusText: response.statusText,
        headers: { 'Content-Type': 'application/json' },
    });
}

/**
 * Build a URL for a logical FastAPI path such as `api/get_name` or
 * `rdkit/api/nmr`. The deployment prefix (`/` locally, `/rdkit/` behind nginx)
 * is added exactly once. Do not pass an already deployment-prefixed URL.
 */
export function buildApiUrl(endpoint, params = {}, { includeLanguage = true, language } = {}) {
    const logicalEndpoint = String(endpoint).replace(/^\/+/, '');
    const url = new URL(`${apiBase}${logicalEndpoint}`, window.location.origin);
    const query = new URLSearchParams(params);
    if (includeLanguage && !query.has('lang')) {
        query.set('lang', language || 'en');
    }
    url.search = query.toString();
    return `${url.pathname}${url.search}`;
}

export async function requestJson(endpoint, options = {}) {
    const {
        params,
        language,
        timeout = 15000,
        signal,
        includeLanguage = true,
        ...fetchOptions
    } = options;
    const response = await apiFetch(
        buildApiUrl(endpoint, params, { includeLanguage, language }),
        { ...fetchOptions, signal, timeout },
    );
    if (response.status === 204) return null;
    const contentType = response.headers.get('content-type') || '';
    if (!contentType.includes('application/json')) {
        if (!response.ok) throw errorFromResponse(null, response);
        const unexpected = new Error('Unexpected response format: expected JSON');
        unexpected.name = 'ResponseFormatError';
        unexpected.status = response.status;
        throw unexpected;
    }
    let data;
    try {
        data = await response.json();
    } catch (cause) {
        const unexpected = new Error('Unexpected response format: invalid JSON');
        unexpected.name = 'ResponseFormatError';
        unexpected.status = response.status;
        unexpected.cause = cause;
        throw unexpected;
    }
    if (!response.ok) throw errorFromResponse(data, response);
    return data;
}

export const getJson = (endpoint, options = {}) => requestJson(endpoint, options);

export const postJson = (endpoint, body, options = {}) => requestJson(endpoint, {
    ...options,
    method: 'POST',
    headers: { 'Content-Type': 'application/json', ...(options.headers || {}) },
    body: JSON.stringify(body),
});
