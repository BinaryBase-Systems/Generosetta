import hashlib
import json
import logging
from typing import Any

import requests
from django.core.cache import cache
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)

MAX_RESPONSE_BYTES = 5 * 1024 * 1024  # 5 MB safety cap for upstream fetches

DEFAULT_HEADERS = {
    "User-Agent": "GeneRosetta/2.0 (+https://generosetta.binarybase.systems; BinaryBase Systems)",
    "Accept": "application/json",
}


def build_session(retries: int = 2, backoff_factor: float = 0.6) -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=retries,
        connect=retries,
        read=retries,
        status=retries,
        backoff_factor=backoff_factor,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=("GET", "POST"),
        respect_retry_after_header=True,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=16, pool_maxsize=32)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update(DEFAULT_HEADERS)
    return session


_SESSION = build_session()


def _cache_key(prefix: str, url: str, params: Any = None, body: Any = None) -> str:
    payload = json.dumps({"u": url, "p": params, "b": body}, sort_keys=True, default=str)
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:32]
    return f"gr:http:{prefix}:{digest}"


def _read_bounded_bytes(resp: requests.Response, max_bytes: int = MAX_RESPONSE_BYTES) -> bytes:
    """Streams response body up to max_bytes to prevent memory exhaustion on oversized payloads."""
    content_length = resp.headers.get("Content-Length")
    if content_length:
        try:
            if int(content_length) > max_bytes:
                raise ValueError(f"Upstream response exceeds {max_bytes} byte limit ({content_length} bytes)")
        except ValueError as exc:
            if "exceeds" in str(exc):
                raise

    chunks: list[bytes] = []
    total = 0
    for chunk in resp.iter_content(chunk_size=65536):
        if not chunk:
            continue
        total += len(chunk)
        if total > max_bytes:
            raise ValueError(f"Upstream response exceeded {max_bytes} byte limit during download")
        chunks.append(chunk)
    return b"".join(chunks)


def cached_get_json(
    url: str,
    params: dict[str, Any] | None = None,
    headers: dict[str, str] | None = None,
    timeout: int = 12,
    ttl: int = 21600,
    cache_prefix: str = "get",
    max_bytes: int = MAX_RESPONSE_BYTES,
) -> Any | None:
    key = _cache_key(cache_prefix, url, params=params)
    cached = cache.get(key)
    if cached is not None:
        return cached

    try:
        with _SESSION.get(url, params=params, headers=headers, timeout=timeout, stream=True) as resp:
            if resp.status_code == 404:
                return None
            resp.raise_for_status()
            raw = _read_bounded_bytes(resp, max_bytes=max_bytes)
            data = json.loads(raw.decode(resp.encoding or "utf-8", errors="replace"))
        cache.set(key, data, timeout=ttl)
        return data
    except Exception as exc:
        logger.warning("HTTP GET JSON failed [%s]: %s", url, exc)
        return None


def cached_get_text(
    url: str,
    params: dict[str, Any] | None = None,
    headers: dict[str, str] | None = None,
    timeout: int = 15,
    ttl: int = 21600,
    cache_prefix: str = "text",
    max_bytes: int = MAX_RESPONSE_BYTES,
) -> str | None:
    key = _cache_key(cache_prefix, url, params=params)
    cached = cache.get(key)
    if cached is not None:
        return cached

    try:
        with _SESSION.get(url, params=params, headers=headers, timeout=timeout, stream=True) as resp:
            if resp.status_code == 404:
                return None
            resp.raise_for_status()
            raw = _read_bounded_bytes(resp, max_bytes=max_bytes)
            text = raw.decode(resp.encoding or "utf-8", errors="replace")
        cache.set(key, text, timeout=ttl)
        return text
    except Exception as exc:
        logger.warning("HTTP GET text failed [%s]: %s", url, exc)
        return None


def cached_post_json(
    url: str,
    json_body: dict[str, Any],
    headers: dict[str, str] | None = None,
    timeout: int = 15,
    ttl: int = 43200,
    cache_prefix: str = "post",
    max_bytes: int = MAX_RESPONSE_BYTES,
) -> Any | None:
    key = _cache_key(cache_prefix, url, body=json_body)
    cached = cache.get(key)
    if cached is not None:
        return cached

    try:
        with _SESSION.post(url, json=json_body, headers=headers, timeout=timeout, stream=True) as resp:
            if resp.status_code == 404:
                return None
            resp.raise_for_status()
            raw = _read_bounded_bytes(resp, max_bytes=max_bytes)
            data = json.loads(raw.decode(resp.encoding or "utf-8", errors="replace"))
        cache.set(key, data, timeout=ttl)
        return data
    except Exception as exc:
        logger.warning("HTTP POST JSON failed [%s]: %s", url, exc)
        return None
