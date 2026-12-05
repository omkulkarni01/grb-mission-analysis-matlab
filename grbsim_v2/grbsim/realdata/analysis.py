"""
Real-data analyses for grbsim v2.

1. build_population()    GBM catalogue (bright) + Swift BAT3 (faint, soft) -> completeness-weighted
                         all-sky burst set with measured spectra, positions and times (core.Bursts).
2. architecture_matrix() Greiner table: per discovering-architecture class, bursts/yr and the fraction
                         with X-ray, optical, radio afterglow and redshift  ->  "what each architecture
                         actually delivered to the follow-up community".
3. facility_response()   GCN Circulars: which facilities reported on which bursts, how fast after T0,
                         and detection vs upper limit.
4. calibrate_followup()  turns 2+3 into follow-up parameters for core.followup().
"""
import re
import numpy as np
import pandas as pd
from .. import core, engineering as eng

# ------------------------------------------------------------------ 1. population
GBM_ETA = 0.85 * 0.65    # SAA-free duty x unocculted sky fraction (Meegan+2009) -> all-sky = N/(T*eta)
BAT_SKY = 1.4 / (4 * np.pi)  # half-coded BAT field

def _bursts_from(df, flux_col, weight, e1, e2, p64=None):
    n = len(df)
    return core.Bursts(t=eng.mjd_to_j2000(df["mjd"].values), d=eng.radec_to_vec(df["ra"].values, df["dec"].values),
                       short=(df["t90"].values < 2.0), model=df["model"].values, a=df["alpha"].values,
                       b=df["beta"].values, Ep=df["epeak"].values, P_ref=df[flux_col].values, e_ref=(e1, e2),
                       weight=weight, P64_ref=p64, name=df["grb"].fillna("").values)

def _gbm_threshold_flux(bursts_gbm):
    """Empirical GBM completeness flux in 50-300 keV: 5th percentile of detected 1-s fluxes."""
    return float(np.nanpercentile(bursts_gbm.flux_in_band(50., 300.), 5))

def build_population(gbm, bat3, years_gbm=None, years_bat=None):
    """Return (Bursts, info). GBM bursts above GBM completeness carry weight 1/(T*eta_G);
    BAT3 bursts below that 50-300 keV flux carry weight 1/(T_B*eta_B), with eta_B fitted so that BAT
    bursts ABOVE the threshold reproduce the GBM all-sky rate above it (self-consistent completeness)."""
    years_gbm = years_gbm or (gbm["mjd"].max() - gbm["mjd"].min()) / 365.25
    bg = _bursts_from(gbm, "pflux_1024", 1.0 / (years_gbm * GBM_ETA), 10., 1000., gbm["pflux_64"].values)
    thr = _gbm_threshold_flux(bg)
    rate_gbm_above = float(np.sum(bg.weight[bg.flux_in_band(50., 300.) >= thr]))
    info = dict(n_gbm=bg.n, years_gbm=years_gbm, gbm_thr_50_300=thr, gbm_allsky_rate=rate_gbm_above)
    if bat3 is None or len(bat3) == 0:
        info["bat_used"] = False
        return bg, info
    years_bat = years_bat or (bat3["mjd"].max() - bat3["mjd"].min()) / 365.25
    bb = _bursts_from(bat3, "pflux_bat", 1.0, 15., 150.)
    fb = bb.flux_in_band(50., 300.)
    n_above = np.sum(fb >= thr)
    eta_b = n_above / (years_bat * rate_gbm_above)          # effective BAT exposure fraction
    faint = fb < thr
    bb.weight[:] = 1.0 / (years_bat * eta_b)
    bf = bb.subset(faint)
    info.update(bat_used=True, n_bat=bb.n, years_bat=years_bat, eta_bat_fit=float(eta_b),
                eta_bat_geom=BAT_SKY * 0.85, n_bat_faint=int(faint.sum()),
                faint_allsky_rate=float(np.sum(bf.weight)))
    return concat(bg.subset(bg.flux_in_band(50., 300.) >= thr), bf), info

def concat(a, b):
    out = object.__new__(core.Bursts)
    for k, v in a.__dict__.items():
        w = b.__dict__[k]
        out.__dict__[k] = np.concatenate([v, w]) if isinstance(v, np.ndarray) and v.ndim >= 1 and v.shape[0] == a.n else v
    out.n = a.n + b.n
    return out

# ------------------------------------------------------------------ 2. architecture matrix (Greiner)
def architecture_matrix(gr, years=None):
    g = gr if years is None else gr[gr["year"].isin(years)]
    span = max(g["year"].nunique(), 1)
    tab = g.groupby("arch_class").agg(n=("grb", "size"), x=("x", "mean"), o=("o", "mean"), r=("r", "mean"),
                                       z=("z", lambda s: np.isfinite(s).mean()))
    tab["per_year"] = tab["n"] / span
    tab["z_per_year"] = tab["z"] * tab["per_year"]
    return tab.sort_values("per_year", ascending=False)

# ------------------------------------------------------------------ 3. facility response (GCN)
FACILITIES = {   # name -> (regex on subject+first 400 chars of body, category)
    "Swift/XRT": (r"swift[-/ ]?xrt|\bxrt\b", "X-ray"), "EP/FXT": (r"\bfxt\b|ep[-/ ]fxt", "X-ray"),
    "SVOM/MXT": (r"\bmxt\b", "X-ray"), "SVOM/VT": (r"svom/vt|\bvt\b observation", "Optical"),
    "Swift/UVOT": (r"uvot", "Optical"), "GOTO": (r"\bgoto\b", "Optical wide-field"),
    "ZTF": (r"\bztf\b", "Optical wide-field"), "ATLAS": (r"\batlas\b", "Optical wide-field"),
    "MASTER": (r"\bmaster\b", "Optical robotic"), "LT": (r"liverpool telescope|\blt\b", "Optical robotic"),
    "NOT": (r"nordic optical|\bnot\b", "Optical 2-4 m"), "GTC": (r"\bgtc\b|10\.4", "Optical 8-10 m"),
    "VLT/X-shooter": (r"x-shooter|\bvlt\b", "Optical 8-10 m"), "Gemini": (r"gemini", "Optical 8-10 m"),
    "Keck": (r"\bkeck\b", "Optical 8-10 m"), "GROWTH/Kinder": (r"kinder|growth", "Optical robotic"),
    "COLIBRI/F-GFT": (r"colibri|f-gft", "Optical robotic"), "Kanata/MITSuME": (r"mitsume|kanata", "Optical robotic"),
    "MAGIC": (r"\bmagic\b", "VHE"), "LST/CTAO": (r"\blst-?1\b|ctao", "VHE"), "H.E.S.S.": (r"h\.e\.s\.s", "VHE"),
    "HAWC": (r"\bhawc\b", "VHE"), "LHAASO": (r"lhaaso", "VHE"),
    "VLA": (r"\bvla\b", "Radio"), "AMI-LA": (r"ami-la|\bami\b", "Radio"), "MeerKAT": (r"meerkat", "Radio"),
    "ATCA": (r"\batca\b", "Radio"), "IceCube": (r"icecube", "Neutrino"), "LVK": (r"ligo|virgo|kagra|\blvk\b", "GW"),
}
DET = re.compile(r"detection|afterglow|counterpart|candidate|redshift|spectroscop|confirmation|brightening|source detected", re.I)
UL = re.compile(r"upper limit|non-detection|no (?:new|significant|optical|x-ray|source)|not detected", re.I)

def facility_response(gcn, t0_by_grb):
    """Rows: (grb, facility, category, report_latency_h, obs_start_h or NaN, detection flag)."""
    rows = []
    sub = gcn.dropna(subset=["grb"])
    for _, c in sub.iterrows():
        t0 = t0_by_grb.get(c["grb"])
        if t0 is None:
            continue
        text = (str(c["subject"]) + " " + str(c["body"])[:400]).lower()
        for fac, (rx, cat) in FACILITIES.items():
            if re.search(rx, text):
                lat_h = (c["created_unix"] - t0) / 3600.0
                m = re.search(r"(\d+(?:\.\d+)?)\s*(s|sec|seconds|min|mins|minutes|hr|hrs|hours|h|days?)\s+after\s+the\s+"
                              r"(?:\w+\s+){0,3}(?:trigger|burst|detection)", str(c["body"]), re.I)
                obs_h = np.nan
                if m:
                    v, u = float(m.group(1)), m.group(2).lower()
                    obs_h = v / 3600 if u.startswith("s") else v / 60 if u.startswith("m") else v * 24 if u.startswith("d") else v
                det = bool(DET.search(c["subject"])) and not bool(UL.search(c["subject"]))
                rows.append(dict(grb=c["grb"], facility=fac, category=cat, report_latency_h=lat_h,
                                 obs_start_h=obs_h, detection=det, circular=c["id"]))
    df = pd.DataFrame(rows)
    return df[(df.report_latency_h > 0) & (df.report_latency_h < 24 * 60)] if len(df) else df

def facility_summary(fr):
    first = fr.sort_values("report_latency_h").groupby(["grb", "facility"]).first().reset_index()
    return first.groupby(["facility", "category"]).agg(
        n_grb=("grb", "nunique"), med_report_h=("report_latency_h", "median"),
        med_obs_start_h=("obs_start_h", "median"), det_frac=("detection", "mean")).reset_index().sort_values("n_grb", ascending=False)

# ------------------------------------------------------------------ 4. calibration
def calibrate_followup(p, gr=None, fsum=None, years=None):
    """Return (updated params, provenance). Only parameters with enough data are replaced."""
    q = dict(p); prov = {}
    if gr is not None:
        g = gr if years is None else gr[gr["year"].isin(years)]
        prompt = g[g["arch_class"].isin(["Coded mask", "Lobster-eye X-ray"])]
        if len(prompt) >= 30:
            q["p_xdet"] = float(prompt["x"].mean()); prov["p_xdet"] = f"Greiner, {len(prompt)} coded-mask/lobster GRBs"
            xd = prompt[prompt["x"]]
            if len(xd) >= 30:
                q["p_z"] = float(np.isfinite(xd["z"]).mean()); prov["p_z"] = f"Greiner, {len(xd)} X-ray-detected GRBs"
    if fsum is not None and len(fsum):
        rob = fsum[fsum["category"] == "Optical robotic"]
        v = rob["med_obs_start_h"].dropna()
        if len(v) >= 3:
            q["opt_react"] = float(np.clip(np.median(v) * 3600 * 0.25, 30, 600))
            prov["opt_react"] = "GCN obs-start median of robotic optical facilities x0.25 (first-quartile responder)"
        wf = fsum[fsum["category"] == "Optical wide-field"]["med_obs_start_h"].dropna()
        if len(wf) >= 2:
            q["wf_react"] = float(np.clip(np.median(wf) * 3600, 120, 7200)); prov["wf_react"] = "GCN obs-start median, wide-field optical"
    return q, prov
