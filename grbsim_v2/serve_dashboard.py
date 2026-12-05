"""
grbsim v2 mission-control server (stdlib only).

    python serve_dashboard.py            # http://localhost:8765
    python serve_dashboard.py --port 9000 --no-browser

Serves dashboard/ at /, dashboard_data/ at /data/, and a small API:
    GET  /api/status   simulator run state + the 'generated' stamp of the current datasets
    GET  /api/tle      live two-line elements of the observatories (CelesTrak, cached 6 h, offline fallback)
    POST /api/run      {"draws": 24, "years": 4, "synthetic": false} -> run_v2.py + export_dashboard.py
The page polls /api/status, so a finished run refreshes every panel without reloading.
"""
from concurrent.futures import ThreadPoolExecutor
import argparse, json, subprocess, sys, threading, time, urllib.request, webbrowser
from datetime import datetime, timezone
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from pathlib import Path

HERE = Path(__file__).resolve().parent
DASH, DATA = HERE / "dashboard", HERE / "dashboard_data"
TLE_CACHE = DATA / "tle_cache.json"
TLE_MAX_AGE = 6 * 3600

# NORAD catalogue numbers of the observatories shown on the globe
CATNR = {"SVOM": 60089, "Einstein Probe": 58753, "Fermi": 33053, "Swift": 28485, "ISS (MAXI, CALET)": 25544,
         "NuSTAR": 38358, "AstroSat": 40930, "Insight-HXMT": 42758, "IXPE": 49954, "XRISM": 57800,
         "INTEGRAL": 27540, "XMM-Newton": 25989, "Chandra": 25867}

RUN = {"running": False, "started": None, "finished": None, "ok": None, "log": "", "args": None}
LOCK = threading.Lock()


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def fetch_tles(force=False):
    if TLE_CACHE.exists() and not force:
        c = json.loads(TLE_CACHE.read_text())
        if time.time() - c.get("ts", 0) < TLE_MAX_AGE:
            return c
    def one(item):
        name, n = item
        url = f"https://celestrak.org/NORAD/elements/gp.php?CATNR={n}&FORMAT=tle"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "grbsim-dashboard/2"})
            txt = urllib.request.urlopen(req, timeout=10).read().decode().strip().splitlines()
            l1 = next((l for l in txt if l.startswith("1 ")), None)
            l2 = next((l for l in txt if l.startswith("2 ")), None)
            if l1 and l2:
                return {"name": name, "catnr": n, "line1": l1.strip(), "line2": l2.strip()}, None
            return None, f"{name}: no current elements"
        except Exception as ex:  # offline or blocked
            return None, f"{name}: {ex.__class__.__name__}"
    with ThreadPoolExecutor(max_workers=8) as pool:
        res = list(pool.map(one, CATNR.items()))
    sats = [r for r, _ in res if r]; errors = [e for _, e in res if e]
    if not sats and TLE_CACHE.exists():  # keep the last good set when offline
        c = json.loads(TLE_CACHE.read_text()); c["stale"] = True; c["errors"] = errors
        return c
    out = {"ts": time.time(), "fetched": _now(), "source": "CelesTrak GP", "sats": sats, "errors": errors}
    if sats:
        TLE_CACHE.write_text(json.dumps(out))
    return out


def run_sim(draws, years, synthetic):
    py = sys.executable
    cmd = [py, "run_v2.py", "--draws", str(draws), "--years", str(years)] + (["--synthetic"] if synthetic else [])
    log = []
    try:
        for c in (cmd, [py, "export_dashboard.py", "results", "dashboard_data"]):
            log.append("$ " + " ".join(c[1:]))
            p = subprocess.run(c, cwd=HERE, capture_output=True, text=True)
            log.append((p.stdout + p.stderr)[-4000:])
            if p.returncode != 0:
                raise RuntimeError(f"{c[1]} exited {p.returncode}")
        ok = True
    except Exception as ex:
        log.append(f"ERROR: {ex}"); ok = False
    with LOCK:
        RUN.update(running=False, finished=_now(), ok=ok, log="\n".join(log))


def generated_stamp():
    try:
        rows = json.loads((DATA / "run_info.json").read_text())["rows"]
        return {r["key"]: r["value"] for r in rows}
    except Exception:
        return {}


class Handler(SimpleHTTPRequestHandler):
    def log_message(self, fmt, *a):
        pass

    def _json(self, obj, code=200):
        b = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json"); self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(b))); self.end_headers(); self.wfile.write(b)

    def translate_path(self, path):
        p = path.split("?", 1)[0].split("#", 1)[0]
        if p.startswith("/data/"):
            return str(DATA / p[len("/data/"):])
        if p in ("/", ""):
            p = "/mission_control.html"
        return str(DASH / p.lstrip("/"))

    def end_headers(self):
        if self.path.startswith("/data/"):
            self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def do_GET(self):
        if self.path.startswith("/api/status"):
            with LOCK:
                st = dict(RUN)
            st["info"] = generated_stamp(); st["server_time"] = _now()
            return self._json(st)
        if self.path.startswith("/api/tle"):
            return self._json(fetch_tles(force="force" in self.path))
        return super().do_GET()

    def do_POST(self):
        if not self.path.startswith("/api/run"):
            return self._json({"error": "not found"}, 404)
        n = int(self.headers.get("Content-Length") or 0)
        try:
            body = json.loads(self.rfile.read(n) or b"{}")
            draws = max(2, min(200, int(body.get("draws", 24))))
            years = max(0.5, min(20.0, float(body.get("years", 4))))
            synthetic = bool(body.get("synthetic", False))
        except Exception:
            return self._json({"error": "bad request"}, 400)
        with LOCK:
            if RUN["running"]:
                return self._json({"error": "a run is already in progress"}, 409)
            RUN.update(running=True, started=_now(), finished=None, ok=None, log="",
                       args={"draws": draws, "years": years, "synthetic": synthetic})
        threading.Thread(target=run_sim, args=(draws, years, synthetic), daemon=True).start()
        return self._json({"started": True})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    url = f"http://localhost:{a.port}/"
    print(f"grbsim v2 mission control at {url}  (Ctrl+C to stop)", flush=True)
    if not a.no_browser:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
