#!/usr/bin/env python3
"""
grbsim v2 - download the public GRB data sets used by the real-data replay.

Run on any computer with normal internet access (standard library only):

    python fetch_real_data.py              # all core sources (~40 MB)
    python fetch_real_data.py --tte 5      # also GBM photon-by-photon (TTE) files for 5 bright bursts

Files go to ./data/raw/. Each source is independent: a failure is reported and the
rest continue. Re-running skips files already present (use --force to refresh).

Sources
  1 Fermi GBM burst catalogue (incl. Band/Comptonized spectral fits, Poolakkil+2021)  HEASARC table fermigbrst
  2 Swift GRB catalogue (BAT/XRT/UVOT positions, redshift)                             HEASARC table swiftgrb
  3 Swift BAT3 catalogue (Lien+2016)                                                  HEASARC table batgrbcat
  4 GRBweb merged summary table (IceCube)                                             user-web.icecube.wisc.edu
  5 All GCN Circulars (JSON archive, updated daily)                                   gcn.nasa.gov
  6 Greiner GRB table (X/O/R afterglow + redshift per burst)                          www.mpe.mpg.de/~jcg
  7 GBM TTE photon lists (optional)                                                   HEASARC FTP
"""
import argparse, sys, time, urllib.parse, urllib.request
from pathlib import Path

RAW = Path(__file__).resolve().parent / "data" / "raw"
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
W3 = "https://heasarc.gsfc.nasa.gov/cgi-bin/W3Browse/w3query.pl"
UA = {"User-Agent": "grbsim-v2/2.0 (TUM Space Mission Design student project)"}


def get(url, dest, force=False, timeout=300):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 1000 and not force:
        print(f"  [skip] {dest.name} already present ({dest.stat().st_size/1e6:.1f} MB)")
        return True
    t0 = time.time()
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
            data = r.read()
    except Exception as e:  # noqa: BLE001
        print(f"  [FAIL] {dest.name}: {e}")
        return False
    if len(data) < 500 or data[:200].lower().find(b"error") >= 0 and len(data) < 5000:
        print(f"  [FAIL] {dest.name}: response too short / error page ({len(data)} B)")
        return False
    dest.write_bytes(data)
    print(f"  [ok]   {dest.name}  {len(data)/1e6:.2f} MB  in {time.time()-t0:.0f} s")
    return True


def tap(table, dest, force):
    q = f"SELECT * FROM {table}"
    url = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=q))
    if get(url, dest, force):
        return True
    # fallback: classic W3Browse batch interface (pipe-separated text)
    url = W3 + "?" + urllib.parse.urlencode({"tablehead": f"name=heasarc_{table}", "Action": "Query",
                                             "Fields": "All", "ResultMax": 0, "displaymode": "BatchDisplay",
                                             "Coordinates": "Equatorial", "Equinox": 2000})
    return get(url, Path(str(dest).replace(".csv", "_w3.txt")), force)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--tte", type=int, default=0, help="number of bright GBM bursts to fetch TTE for")
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    ok = {}
    print("1-3  HEASARC catalogues (TAP)")
    ok["fermigbrst"] = tap("fermigbrst", RAW / "fermigbrst.csv", a.force)
    ok["swiftgrb"] = tap("swiftgrb", RAW / "swiftgrb.csv", a.force)
    ok["batgrbcat"] = tap("batgrbcat", RAW / "batgrbcat.csv", a.force)
    print("4    GRBweb summary table")
    ok["grbweb"] = get("https://user-web.icecube.wisc.edu/~grbweb_public/Summary_table.txt", RAW / "grbweb_summary.txt", a.force)
    print("5    GCN Circulars archive")
    ok["gcn"] = get("https://gcn.nasa.gov/circulars/archive.json.tar.gz", RAW / "gcn_circulars.json.tar.gz", a.force, timeout=900)
    print("6    Greiner GRB table")
    ok["greiner"] = get("https://www.mpe.mpg.de/~jcg/grbgen.html", RAW / "greiner_grbgen.html", a.force)
    if a.tte:
        print(f"7    GBM TTE for {a.tte} brightest bursts (needs fermigbrst.csv)")
        try:
            import csv
            rows = list(csv.DictReader(open(RAW / "fermigbrst.csv", encoding="utf-8")))
            key = next(k for k in rows[0] if k.lower() == "flux_64")
            rows = sorted([r for r in rows if r[key]], key=lambda r: -float(r[key]))[: a.tte]
            for r in rows:
                name = r.get("trigger_name") or r.get("name")
                bn = name.lower().replace("grb", "bn") if name.lower().startswith("grb") else name
                yr = "20" + bn[2:4]
                for det in ("n0", "n1", "n3", "b0"):
                    fn = f"glg_tte_{det}_{bn}_v00.fit"
                    get(f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/{yr}/{bn}/current/{fn}",
                        RAW / "tte" / fn if (RAW / "tte").mkdir(exist_ok=True) is None else None, a.force)
        except Exception as e:  # noqa: BLE001
            print("  [FAIL] TTE:", e)
    print("\nSummary:", ", ".join(f"{k}={'ok' if v else 'FAILED'}" for k, v in ok.items()))
    print(f"Files in {RAW}")
    return 0 if all(ok.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
