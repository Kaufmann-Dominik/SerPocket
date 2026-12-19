"""HTTP access with retries, polite rate limiting and an on-disk response cache.

Every response that the pipeline uses is stored in ``data/metadata/api_cache/`` together with
the request and retrieval time. ``offline=True`` replays the cache and fails loudly on a miss,
so a run can be repeated against exactly the same database snapshot.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from . import __version__
from .provenance import utc_now

log = logging.getLogger(__name__)

USER_AGENT = f"protease-pockets/{__version__} (academic research; University of Basel)"


class CacheMiss(RuntimeError):
    """Raised in offline mode when a request is not in the cache."""


class HttpError(RuntimeError):
    def __init__(self, url: str, status: int, body: str = ""):
        super().__init__(f"HTTP {status} for {url}: {body[:300]}")
        self.url = url
        self.status = status


@dataclass
class CachedResponse:
    url: str
    status: int
    retrieved_at: str
    text: str
    from_cache: bool

    def json(self) -> Any:
        return json.loads(self.text)


class HttpClient:
    def __init__(
        self,
        cache_dir: Path,
        offline: bool = False,
        refresh: bool = False,
        min_interval_s: float = 0.15,
        timeout_s: float = 60.0,
    ):
        self.cache_dir = cache_dir
        self.offline = offline
        self.refresh = refresh
        self.min_interval_s = min_interval_s
        self.timeout_s = timeout_s
        self._last: dict[str, float] = {}
        self._lock = threading.Lock()
        self.session = requests.Session()
        retry = Retry(
            total=5,
            backoff_factor=1.0,
            status_forcelist=(429, 500, 502, 503, 504),
            allowed_methods=("GET", "POST", "HEAD"),
            respect_retry_after_header=True,
        )
        self.session.mount("https://", HTTPAdapter(max_retries=retry))
        self.session.mount("http://", HTTPAdapter(max_retries=retry))
        self.session.headers["User-Agent"] = USER_AGENT

    # ------------------------------------------------------------------ cache helpers
    @staticmethod
    def request_key(method: str, url: str, params: dict | None, body: Any) -> str:
        blob = json.dumps(
            {"m": method.upper(), "u": url, "p": params or {}, "b": body}, sort_keys=True, default=str
        ).encode()
        return hashlib.sha256(blob).hexdigest()

    def _cache_path(self, key: str, url: str) -> Path:
        host = url.split("/")[2] if "://" in url else "local"
        return self.cache_dir / host / key[:2] / f"{key}.json.gz"

    def _read_cache(self, path: Path) -> dict | None:
        if not path.is_file():
            return None
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return json.load(fh)

    def _write_cache(self, path: Path, record: dict) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        with gzip.open(tmp, "wt", encoding="utf-8") as fh:
            json.dump(record, fh)
        tmp.replace(path)

    def _throttle(self, url: str) -> None:
        host = url.split("/")[2] if "://" in url else "local"
        with self._lock:
            wait = self.min_interval_s - (time.monotonic() - self._last.get(host, 0.0))
            if wait > 0:
                time.sleep(wait)
            self._last[host] = time.monotonic()

    # ------------------------------------------------------------------ public API
    def request(
        self,
        method: str,
        url: str,
        params: dict | None = None,
        json_body: Any = None,
        accept_status: tuple[int, ...] = (200,),
        use_cache: bool = True,
    ) -> CachedResponse:
        key = self.request_key(method, url, params, json_body)
        path = self._cache_path(key, url)
        if use_cache and not self.refresh:
            rec = self._read_cache(path)
            if rec is not None:
                return CachedResponse(rec["url"], rec["status"], rec["retrieved_at"], rec["text"], True)
        if self.offline:
            raise CacheMiss(f"offline mode: no cached response for {method} {url} params={params}")
        self._throttle(url)
        log.debug("%s %s %s", method, url, params or "")
        resp = self.session.request(method, url, params=params, json=json_body, timeout=self.timeout_s)
        if resp.status_code not in accept_status:
            raise HttpError(resp.url, resp.status_code, resp.text)
        rec = {
            "url": resp.url,
            "method": method.upper(),
            "params": params,
            "body": json_body,
            "status": resp.status_code,
            "retrieved_at": utc_now(),
            "text": resp.text,
        }
        if use_cache:
            self._write_cache(path, rec)
        return CachedResponse(rec["url"], rec["status"], rec["retrieved_at"], rec["text"], False)

    def get_json(self, url: str, params: dict | None = None, **kw) -> Any:
        return self.request("GET", url, params=params, **kw).json()

    def post_json(self, url: str, body: Any, **kw) -> Any:
        return self.request("POST", url, json_body=body, **kw).json()

    def download(self, url: str, dest: Path) -> tuple[bytes, str]:
        """Download raw bytes (not cached here; callers store raw files immutably)."""
        if self.offline:
            raise CacheMiss(f"offline mode: cannot download {url}")
        self._throttle(url)
        resp = self.session.get(url, timeout=self.timeout_s)
        if resp.status_code != 200:
            raise HttpError(url, resp.status_code, resp.text[:200])
        return resp.content, utc_now()
