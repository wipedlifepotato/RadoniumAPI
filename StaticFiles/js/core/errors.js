/**
 * Normalize errors returned by fetch, FastAPI, and the browser.
 *
 * This module deliberately returns plain Error objects so legacy handlers can
 * adopt it without changing their rendering code.
 */
export function formatErrorDetail(detail) {
    if (detail === null || detail === undefined) return '';
    if (typeof detail === 'string') return detail;
    if (Array.isArray(detail)) {
        return detail.map(formatErrorDetail).filter(Boolean).join('; ');
    }
    if (typeof detail === 'object') {
        if ('msg' in detail) return String(detail.msg);
        if ('message' in detail) return String(detail.message);
        return Object.entries(detail)
            .map(([key, value]) => `${key}: ${formatErrorDetail(value)}`)
            .join('; ');
    }
    return String(detail);
}

export function errorFromResponse(data, response) {
    const detail = data && typeof data === 'object' && !Array.isArray(data)
        ? (data.detail ?? data.error ?? data.message ?? data)
        : data;
    const message = formatErrorDetail(detail) || response?.statusText || `HTTP ${response?.status || 'error'}`;
    const error = new Error(message);
    error.status = response?.status;
    error.payload = data;
    return error;
}

export function normalizeError(error, fallback = 'Request failed') {
    if (error?.name === 'AbortError') {
        const cancelled = new Error('Request was cancelled');
        cancelled.name = 'AbortError';
        return cancelled;
    }
    if (error instanceof TypeError && /fetch|network/i.test(error.message)) {
        const network = new Error('Network request failed');
        network.name = 'NetworkError';
        network.cause = error;
        return network;
    }
    if (error instanceof Error && error.message) return error;
    return new Error(formatErrorDetail(error) || fallback);
}
