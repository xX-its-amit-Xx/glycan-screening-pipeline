"""Polite public-API client: generic client name, on-disk cache, delay between calls, every call logged."""
import hashlib, json, time
import requests
from .paths import RAW

UA = "glycan-screening-pipeline/0.1 (open-source research client)"
LOG = RAW / "calls.log"
_last = [0.0]


def _key(method, url, body):
    return hashlib.sha256((method + url + json.dumps(body, sort_keys=True)).encode()).hexdigest()[:24]


def get(url, binary=False, delay=0.4):
    return _call("GET", url, None, binary, delay)


def post_json(url, body, delay=0.4):
    return _call("POST", url, body, False, delay)


def _call(method, url, body, binary, delay):
    cache = RAW / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / _key(method, url, body)
    if f.exists():
        return f.read_bytes() if binary else f.read_text(encoding="utf8")
    wait = delay - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    r = requests.request(method, url, json=body, headers={"User-Agent": UA}, timeout=60)
    _last[0] = time.time()
    with open(LOG, "a", encoding="utf8") as fh:
        fh.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')}\t{method}\t{url}\t{r.status_code}\n")
    r.raise_for_status()
    f.write_bytes(r.content)
    return r.content if binary else r.text
