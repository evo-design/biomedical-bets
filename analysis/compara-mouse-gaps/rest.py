"""Ensembl REST helper (release 116 answers), at most 3 requests per second, with an on-disk JSON cache.
Answers already in DATA/compara-mouse-gaps/rest are read from there; missing ones are fetched from rest.ensembl.org,
which serves only the current release. Before the first uncached request the helper checks that rest.ensembl.org still
serves release 116 and stops with an error otherwise, so that answers from different releases are never mixed."""
import hashlib
import json
import time
import threading
import requests
from common import REST_CACHE

SERVER = "https://rest.ensembl.org"
RELEASE = 116
UA = "generic-research-client/1.0 (python-requests)"
_lock = threading.Lock()
_last = [0.0]
_release_ok = [False]
REST_CACHE.mkdir(parents=True, exist_ok=True)


def get(path, params=None, tries=6):
    key = hashlib.md5((path + json.dumps(params or {}, sort_keys=True)).encode()).hexdigest()
    fp = REST_CACHE / f"{key}.json"
    if fp.exists():
        return json.load(open(fp))
    with _lock:
        if not _release_ok[0]:
            r = requests.get(SERVER + "/info/data", headers={"Content-Type": "application/json", "User-Agent": UA},
                             timeout=120)
            r.raise_for_status()
            served = r.json().get("releases")
            if served != [RELEASE]:
                raise RuntimeError(f"rest.ensembl.org serves release {served}, not {RELEASE}; the cached answers in "
                                   f"{REST_CACHE} are release {RELEASE}, so new requests would mix releases")
            _release_ok[0] = True
    for i in range(tries):
        with _lock:
            wait = 0.34 - (time.time() - _last[0])
            if wait > 0:
                time.sleep(wait)
            _last[0] = time.time()
        r = requests.get(SERVER + path, params=params, headers={"Content-Type": "application/json", "User-Agent": UA}, timeout=120)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 5)) + 1); continue
        if r.status_code >= 500:
            time.sleep(3 * (i + 1)); continue
        js = r.headers.get("content-type", "").startswith("application/json")
        out = {"status": r.status_code, "path": path, "params": params, "json": r.json() if js else None,
               "text": None if js else r.text[:2000]}
        json.dump(out, open(fp, "w"))
        return out
    raise RuntimeError(f"REST request failed after {tries} tries: {path} {params}")
