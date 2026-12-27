"""Shared KBase helpers for the wetland 1 kb re-assembly on KBase (2026-12-03). Token read from ~/.kbase/token."""
import fcntl, glob, hashlib, json, os, socket, time, urllib.error, urllib.request

WS_URL, EE2_URL, HS_URL = "https://kbase.us/services/ws", "https://kbase.us/services/ee2", "https://kbase.us/services/handle_service"
READS_WSID = 261700                                       # wetlands narrative: read libraries + 2 kb originals
OUT_WSNAME = "freiburgermsu:wetland_reasm1k_min1000"      # outputs kept apart: scripts glob 261700's assemblies
SERVICE_VER = "e2e6d557da8a92d8b9a6cb4893a2a7293a3068bf"  # MEGAHIT/run_megahit version of all 822 originals
HERE = os.path.dirname(os.path.abspath(__file__))
LEDGER = os.path.join(HERE, "jobs.json")


def token():
    return open(os.path.expanduser("~/.kbase/token")).read().strip()


def rpc(url, method, params, tries=4):
    body = json.dumps({"version": "1.1", "id": "1", "method": method, "params": params}).encode()
    for k in range(tries):
        req = urllib.request.Request(url, data=body, headers={"Authorization": token(), "Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                res = json.load(r)
        except urllib.error.HTTPError as e:
            try:
                res = json.load(e)
            except Exception:
                res = None
        except (urllib.error.URLError, TimeoutError, socket.timeout, ConnectionError):
            res = None
        if res is not None:
            if res.get("error"):
                raise RuntimeError(f"{method}: {str(res['error'].get('message') or res['error'])[:400]}")
            return res["result"]
        if k == tries - 1:
            raise RuntimeError(f"{method}: no usable response after {tries} tries")
        time.sleep(15 * (k + 1))


def list_rows():
    """run -> (read_count, base_count) from the 777-sample ENA lists."""
    rows = {}
    for f in glob.glob(os.path.expanduser("~/gtdbtk_kbase/reasm1k_list_*.tsv")):
        for l in open(f):
            p = l.rstrip("\n").split("\t")
            if len(p) > 2:
                rows[p[0]] = (int(p[1]), int(p[2]))
    return rows


def load_ledger():
    with open(LEDGER + ".lock", "a") as lk:
        fcntl.flock(lk, fcntl.LOCK_SH)
        return json.load(open(LEDGER)) if os.path.exists(LEDGER) else {}


def update_ledger(fn):
    """Read-modify-write jobs.json under an exclusive lock (submit.py and process.py both write it)."""
    with open(LEDGER + ".lock", "a") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        led = json.load(open(LEDGER)) if os.path.exists(LEDGER) else {}
        out = fn(led)
        json.dump(led, open(LEDGER + ".tmp", "w"), indent=1)
        os.replace(LEDGER + ".tmp", LEDGER)
        return out


def set_run(run, **kw):
    update_ledger(lambda led: led.setdefault(run, {}).update(kw))


def shock_download(node_url, node_id, dest, md5=None):
    """Stream a Shock/Blobstore node to dest (atomic), checking md5 if given. Returns bytes, seconds."""
    url = f'{node_url.replace("https://services.kbase.us", "https://kbase.us")}/node/{node_id}?download_raw'
    for attempt in range(4):
        try:
            t0, h, n = time.time(), hashlib.md5(), 0
            req = urllib.request.Request(url, headers={"Authorization": "OAuth " + token()})
            with urllib.request.urlopen(req, timeout=900) as r, open(dest + ".part", "wb") as fh:
                while True:
                    b = r.read(1 << 22)
                    if not b:
                        break
                    fh.write(b); h.update(b); n += len(b)
            if md5 and h.hexdigest() != md5:
                raise IOError(f"md5 mismatch {h.hexdigest()} != {md5}")
            os.replace(dest + ".part", dest)
            return n, time.time() - t0
        except Exception:
            if attempt == 3:
                raise
            time.sleep(30 * (attempt + 1))
