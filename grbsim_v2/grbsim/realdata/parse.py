"""
Readers for the public GRB data sets downloaded by fetch_real_data.py -> tidy pandas tables.

Column names differ between HEASARC TAP (lower-case) and W3Browse (pipe text); every reader
matches columns case-insensitively and by candidate lists, and reports what it found.
"""
import io, re, tarfile, json
from pathlib import Path
import numpy as np
import pandas as pd

RAW = Path(__file__).resolve().parents[2] / "data" / "raw"


def _col(df, *cands, required=False):
    low = {c.lower().strip(): c for c in df.columns}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    if required:
        raise KeyError(f"none of {cands} in columns {list(df.columns)[:40]}")
    return None


def _num(s):
    return pd.to_numeric(s, errors="coerce")


def read_heasarc(path):
    path = Path(path)
    txt = path.read_text(encoding="utf-8", errors="replace")
    if path.suffix == ".csv" and not txt.lstrip().startswith("<"):
        df = pd.read_csv(io.StringIO(txt), low_memory=False)
    else:  # W3Browse batch: pipe-separated with header line starting with |
        lines = [l for l in txt.splitlines() if l.startswith("|")]
        df = pd.read_csv(io.StringIO("\n".join(lines)), sep="|", low_memory=False)
        df = df.loc[:, ~df.columns.str.startswith("Unnamed")]
    df.columns = [c.strip() for c in df.columns]
    return df


def grb_name(s):
    """Normalise to 'GRB YYMMDDX' (X optional)."""
    m = re.search(r"(?:GRB)?\s*_?(\d{6})([A-Za-z]?)", str(s))
    return f"GRB {m.group(1)}{m.group(2).upper()}" if m else None


# ------------------------------------------------------------------ Fermi GBM burst catalogue
def gbm_catalogue(path=None):
    """One row per GBM GRB with best-fit spectrum on peak (1.024 s) and fluence intervals."""
    path = path or next(p for p in [RAW / "fermigbrst.csv", RAW / "fermigbrst_w3.txt"] if p.exists())
    df = read_heasarc(path)
    out = pd.DataFrame()
    out["gbm_name"] = df[_col(df, "name", "trigger_name", required=True)].astype(str).str.strip()
    out["grb"] = out["gbm_name"].map(grb_name)
    tt = df[_col(df, "trigger_time", "time", required=True)]
    out["mjd"] = _num(tt) if _num(tt).notna().mean() > 0.5 else pd.to_datetime(tt, errors="coerce").map(
        lambda x: x.to_julian_date() - 2400000.5 if pd.notna(x) else np.nan)
    out["ra"] = _num(df[_col(df, "ra", required=True)]); out["dec"] = _num(df[_col(df, "dec", required=True)])
    out["err_deg"] = _num(df[_col(df, "error_radius", "error_circle_radius")]) if _col(df, "error_radius", "error_circle_radius") else np.nan
    out["t90"] = _num(df[_col(df, "t90", required=True)])
    out["fluence"] = _num(df[_col(df, "fluence")]) if _col(df, "fluence") else np.nan
    out["pflux_1024"] = _num(df[_col(df, "flux_1024", required=True)])      # ph cm-2 s-1, 10-1000 keV
    out["pflux_64"] = _num(df[_col(df, "flux_64")]) if _col(df, "flux_64") else np.nan
    # spectral model: prefer the peak-flux best fit, fall back to fluence fit
    model = np.full(len(df), "comp", dtype=object)
    a = np.full(len(df), np.nan); b = np.full(len(df), np.nan); ep = np.full(len(df), np.nan)
    for interval in ("flnc", "pflx"):   # pflx last -> overrides where available
        best = _col(df, f"{interval}_best_fitting_model")
        bm = df[best].astype(str).str.lower() if best else pd.Series([""] * len(df))
        for mdl, key in (("band", "band"), ("comp", "comp"), ("sbpl", "band"), ("plaw", "plaw")):
            sel = bm.str.contains(key).values if best else np.zeros(len(df), bool)
            if mdl == "band" or mdl == "sbpl":
                ca, cb, ce = _col(df, f"{interval}_band_alpha"), _col(df, f"{interval}_band_beta"), _col(df, f"{interval}_band_epeak")
                if ca and cb and ce:
                    va, vb, ve = _num(df[ca]).values, _num(df[cb]).values, _num(df[ce]).values
                    ok = sel & np.isfinite(va) & np.isfinite(vb) & np.isfinite(ve)
                    model[ok] = "band"; a[ok] = va[ok]; b[ok] = vb[ok]; ep[ok] = ve[ok]
            elif mdl == "comp":
                ci, ce = _col(df, f"{interval}_comp_index"), _col(df, f"{interval}_comp_epeak")
                if ci and ce:
                    vi, ve = _num(df[ci]).values, _num(df[ce]).values
                    ok = sel & np.isfinite(vi) & np.isfinite(ve)
                    model[ok] = "comp"; a[ok] = vi[ok]; ep[ok] = ve[ok]
            else:
                ci = _col(df, f"{interval}_plaw_index")
                if ci:
                    vi = _num(df[ci]).values; ok = sel & np.isfinite(vi)
                    model[ok] = "plaw"; a[ok] = vi[ok]
    # bursts with no usable fit: typical Comptonized (alpha -1, Epeak 200 keV long / 500 short)
    miss = ~np.isfinite(a)
    model[miss] = "comp"; a[miss] = -1.0
    ep[miss & (out["t90"].values < 2)] = 500.0; ep[miss & ~(out["t90"].values < 2)] = 200.0
    out["model"], out["alpha"], out["beta"], out["epeak"] = model, a, b, ep
    out["spec_fallback"] = miss
    out["e1"], out["e2"] = 10.0, 1000.0
    return out.dropna(subset=["mjd", "ra", "dec", "pflux_1024"]).reset_index(drop=True)


# ------------------------------------------------------------------ Swift (swiftgrb / BAT3)
def swift_catalogue(path=None):
    path = path or next(p for p in [RAW / "swiftgrb.csv", RAW / "swiftgrb_w3.txt"] if p.exists())
    df = read_heasarc(path)
    out = pd.DataFrame()
    out["grb"] = df[_col(df, "name", "grb_name", required=True)].map(grb_name)
    tt = _col(df, "time", "trigger_time", "bat_trigger_time", "grb_time")
    out["mjd"] = _num(df[tt]) if tt else np.nan
    out["ra"] = _num(df[_col(df, "ra", "bat_ra", required=True)]); out["dec"] = _num(df[_col(df, "dec", "bat_dec", required=True)])
    for k, c in dict(t90=("bat_t90", "t90"), pflux_bat=("bat_1s_peak_flux", "peak_flux", "bat_peak_flux"),
                     fluence_bat=("bat_fluence", "fluence"), index_bat=("bat_photon_index", "photon_index", "bat_pl_index"),
                     z=("redshift", "z"), xrt_err=("xrt_error_radius", "xrt_err_radius", "xrt_error"),
                     xrt_t1=("xrt_time_to_first_obs", "xrt_first_obs")).items():
        cc = _col(df, *c); out[k] = _num(df[cc]) if cc else np.nan
    out["xrt_detected"] = np.isfinite(out["xrt_err"])
    return out.dropna(subset=["grb"]).reset_index(drop=True)


def bat3_catalogue(path=None):
    path = path or next(p for p in [RAW / "batgrbcat.csv", RAW / "batgrbcat_w3.txt"] if p.exists())
    df = read_heasarc(path)
    out = pd.DataFrame()
    out["grb"] = df[_col(df, "name", required=True)].map(grb_name)
    tt = _col(df, "trigger_time", "time")
    out["mjd"] = _num(df[tt]) if tt else np.nan
    out["ra"] = _num(df[_col(df, "ra", required=True)]); out["dec"] = _num(df[_col(df, "dec", required=True)])
    out["t90"] = _num(df[_col(df, "t90", required=True)])
    pf = _col(df, "peak_flux_1s", "flux_1s_peak", "peak_flux", "pflx_1s", "peak_flux_1sec")
    out["pflux_bat"] = _num(df[pf]) if pf else np.nan                           # ph cm-2 s-1, 15-150 keV
    ci = _col(df, "pl_index", "plaw_index", "photon_index", "cpl_alpha", "index")
    ce = _col(df, "cpl_epeak", "epeak")
    out["alpha"] = -np.abs(_num(df[ci])) if ci else -1.5        # BAT quotes positive photon index
    out["epeak"] = _num(df[ce]) if ce else np.nan
    out["model"] = np.where(np.isfinite(out["epeak"]), "comp", "plaw")
    out["beta"] = np.nan; out["e1"], out["e2"] = 15.0, 150.0
    return out.dropna(subset=["mjd", "ra", "dec", "pflux_bat"]).reset_index(drop=True)


# ------------------------------------------------------------------ GRBweb
def grbweb(path=RAW / "grbweb_summary.txt"):
    """GRBweb Summary_table.txt: '#'-commented header then fixed/whitespace or '|' separated rows."""
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    data = [l for l in lines if l.strip() and not l.startswith(("#", "---")) and re.match(r"\s*GRB", l)]
    hdr = [l for l in lines if l.startswith("#") and "GRB" in l and ("RA" in l or "T0" in l)]
    sep = "|" if data and data[0].count("|") >= 5 else r"\s+"
    df = pd.read_csv(io.StringIO("\n".join(data)), sep=sep, header=None, engine="python")
    cols = ["grb", "fermi_name", "t0", "ra", "dec", "pos_err_deg", "t90", "t90_err", "t90_start",
            "fluence", "fluence_err", "z", "t100", "gbm_located", "mjd"]
    df = df.iloc[:, :len(cols)]; df.columns = cols[:df.shape[1]]
    df["grb"] = df["grb"].map(grb_name)
    for c in ["ra", "dec", "pos_err_deg", "t90", "fluence", "z", "mjd"]:
        if c in df:
            df[c] = _num(df[c]).where(lambda s: s > -998)
    df["meta_header"] = hdr[0] if hdr else ""
    return df


# ------------------------------------------------------------------ Greiner table
INSTRUMENT_CLASS = {   # discovering mission -> localisation architecture class
    "swift": "Coded mask", "svom": "Coded mask", "integral": "Coded mask", "astrosat": "Coded mask",
    "ep": "Lobster-eye X-ray", "einstein": "Lobster-eye X-ray",
    "fermi": "Count-rate ratios", "gecam": "Count-rate ratios", "konus": "Count-rate ratios", "grid": "Count-rate ratios",
    "glowbug": "Count-rate ratios", "agile": "Count-rate ratios",
    "ipn": "Timing (IPN)", "maxi": "X-ray slit camera", "goto": "Optical survey", "ztf": "Optical survey",
    "atlas": "Optical survey", "lvk": "GW", "icecube": "Neutrino",
}

def instrument_class(s):
    s = str(s).lower()
    for k, v in INSTRUMENT_CLASS.items():
        if k in s:
            return v
    return "Other"

def greiner(path=RAW / "greiner_grbgen.html"):
    """Parse Greiner's table: GRB, discovering instrument, error box, X/O/R afterglow flags, z."""
    html = Path(path).read_text(encoding="latin-1", errors="replace")
    rows = re.findall(r"<tr[^>]*>(.*?)</tr>", html, flags=re.S | re.I)
    out = []
    for r in rows:
        cells = [re.sub(r"<[^>]+>", "", c).replace("&nbsp;", " ").strip()
                 for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, flags=re.S | re.I)]
        if not cells or not re.match(r"^\d{6}[A-Z]?", cells[0]):
            continue
        g = grb_name(cells[0])
        txt = " ".join(cells[1:])
        out.append(dict(grb=g, cells=cells))
    if not out:
        raise ValueError("no GRB rows found in Greiner table")
    # Identify columns from the header row: X, O, R flag columns and z, instrument, error box
    hdr = None
    for r in rows:
        cells = [re.sub(r"<[^>]+>", "", c).strip().lower() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, flags=re.S | re.I)]
        if cells and cells[0].startswith("grb"):
            hdr = cells; break
    recs = []
    for o in out:
        c = o["cells"]
        d = dict(grb=o["grb"])
        if hdr and len(hdr) == len(c):
            m = dict(zip(hdr, c))
            def pick(*keys):
                for k in keys:
                    for h in m:
                        if h.strip() == k or h.startswith(k):
                            return m[h]
                return ""
            d["instrument"] = pick("satellite", "instrument", "sat")
            d["errbox"] = pick("error", "err", "box")
            d["x"] = pick("xa", "x") not in ("", "-")
            d["o"] = pick("ot", "o") not in ("", "-")
            d["r"] = pick("ra", "r") not in ("", "-")
            d["z"] = pd.to_numeric(re.sub(r"[^\d.]", "", pick("z", "redshift")) or np.nan, errors="coerce")
        else:   # positional fallback: GRB | time | instrument | ra | dec | err | X | O | R | ... z
            d["instrument"] = c[2] if len(c) > 2 else ""
            d["errbox"] = c[5] if len(c) > 5 else ""
            d["x"] = len(c) > 6 and c[6] not in ("", "-")
            d["o"] = len(c) > 7 and c[7] not in ("", "-")
            d["r"] = len(c) > 8 and c[8] not in ("", "-")
            zs = [x for x in c[9:] if re.fullmatch(r"\d\.\d+", x)]
            d["z"] = float(zs[0]) if zs else np.nan
        recs.append(d)
    df = pd.DataFrame(recs)
    df["arch_class"] = df["instrument"].map(instrument_class)
    df["year"] = 2000 + df["grb"].str[4:6].astype(int)
    df.loc[df["year"] > 2090, "year"] -= 100
    return df


# ------------------------------------------------------------------ GCN circulars
def gcn_circulars(path=RAW / "gcn_circulars.json.tar.gz"):
    recs = []
    with tarfile.open(path, "r:gz") as tf:
        for m in tf:
            if not m.isfile() or not m.name.endswith(".json"):
                continue
            j = json.load(tf.extractfile(m))
            recs.append(dict(id=j.get("circularId"), subject=j.get("subject", ""), body=j.get("body", ""),
                             created=j.get("createdOn"), submitter=j.get("submitter", "")))
    df = pd.DataFrame(recs)
    df["created_unix"] = _num(df["created"]) / 1000.0
    df["grb"] = df["subject"].map(lambda s: grb_name(s) if re.search(r"GRB\s*\d{6}", str(s)) else None)
    return df
