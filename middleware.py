"""
HTTP request logging middleware.

Logs method, path, status, and processing time to the application log
(visible in `python3 main.py` output).
"""

import logging
import time

from starlette.middleware.base import BaseHTTPMiddleware
from starlette.requests import Request

logger = logging.getLogger("http")


class LoggingMiddleware(BaseHTTPMiddleware):
    """Log each HTTP request with processing time."""

    async def dispatch(self, request: Request, call_next):
        start_time = time.perf_counter()
        response = await call_next(request)
        process_ms = (time.perf_counter() - start_time) * 1000
        logger.info(
            "%s %s %s %.2fms",
            request.method,
            request.url.path + (f"?{request.url.query}" if request.url.query else ""),
            response.status_code,
            process_ms,
        )
        return response
