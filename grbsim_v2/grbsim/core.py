"""
grbsim v2 core - stakeholder-driven follow-up yield simulator.

Pipeline per architecture (any burst set: real catalogue replay or synthetic sky):
  bursts (time, direction, spectrum, peak flux, class, rate weight)
    -> orbit phase draw per burst (circular orbit, J2 drift, absolute GMST & Sun)
    -> Earth occultation, IGRF-14 SAA blanking, operations duty
    -> instrument response (coded mask / scintillator ratios / timing nodes) -> SNR, trigger, r90
    -> alert chain (real SVOM VHF network contacts + link-budget packet time, or Iridium relay, or ISL)
    -> follow-up stakeholders (EP-FXT X-ray, redshift, CTAO-LST VHE, robotic optical, wide-field optical)
Rates are sum(weight * outcome); weight = per-burst all-sky rate contribution [1/yr].
"""
import numpy as np
from . import engineering as eng

RE, MU, J2, C_KM = 6378.137, 398600.4418, 1.08263e-3, 299792.458
YEAR = 365.25 * 86400.0
DEG = np.pi / 180.0
T_EPOCH = eng.mjd_to_j2000(61923.0)   # 2028-06-01, MATLAB suite mission epoch (synthetic mode)

DEFAULTS = dict(
    # population (synthetic mode) - calibrated to ECLAIRs' measured rate
    alpha=1.25, P_min=0.2, N_cal=45.0, f_short=0.15,
    # trigger
    g_long=1.4, t_long=20.0,
    # background [counts cm-2 s-1 in band]
    B_int=1.5, B_cxb_ref=1.5,
    # orbit & alert chain
    h_km=535.0, inc_deg=28.5, ops_duty=0.90,
    t_proc=3.0, t_gcn=2.0, latency_step=10.0, b_saa=eng.B_SAA_CRIT_NT,
    # follow-up (overwritten by real-data calibration when GCN/Greiner files exist)
    p_accept_x=0.5, p_xdet=0.95, p_z=0.38, xray_deadline=900.0, R_fxt_arcmin=19.0,
    vhe_y_swift=0.044, R_lst_deg=2.25, lst_tiles=7, lst_slew=30.0, lst_zmax=50.0,
    opt_mu=21.85, opt_sig=2.0, opt_alpha_mu=1.2, opt_alpha_sig=0.25,
    opt_R_arcmin=10.0, opt_mlim=20.0, opt_react=60.0, opt_early=300.0, opt_clear=0.7,
    wf_R_deg=3.57, wf_mlim=20.5, wf_react=300.0,
    # timing constellation
    sig_t8_ms=0.3, sig_t8_spread=0.4, clock_us=1.0,
)

# ------------------------------------------------------------------ helpers
def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)

def ang(a, b):
    return np.arccos(np.clip(np.sum(a * b, -1), -1, 1))

def iso_dirs(n, rng):
    z = rng.uniform(-1, 1, n); phi = rng.uniform(0, 2 * np.pi, n); s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(phi), s * np.sin(phi), z], -1)

# ------------------------------------------------------------------ spectra
EGRID = np.logspace(0, 3.6, 300)   # 1 keV - 4 MeV

def spectrum(E, model, a, b, Ep):
    """Photon spectrum shape N(E) for 'band', 'comp' (cut-off PL) or 'plaw' (index a)."""
    E = E[None, :]; a = a[:, None]; b = b[:, None]; Ep = Ep[:, None]
    a_ = np.where(np.isfinite(a), a, -1.0)
    b_ = np.where(np.isfinite(b), np.minimum(b, a_ - 0.05), -2.3)
    Ep_ = np.where(np.isfinite(Ep) & (Ep > 0), Ep, 200.0)
    E0 = Ep_ / np.maximum(2 + a_, 0.05)
    Eb = (a_ - b_) * E0
    band = np.where(E < Eb, (E / 100) ** a_ * np.exp(-E / E0),
                    (Eb / 100) ** (a_ - b_) * np.exp(b_ - a_) * (E / 100) ** b_)
    comp = (E / 100) ** a_ * np.exp(-E / E0)
    plaw = (E / 100) ** a_
    m = model[:, None]
    return np.where(m == "band", band, np.where(m == "comp", comp, plaw))

class Bursts:
    """A set of GRBs. flux_in_band(e1,e2) -> 1-s-equivalent peak photon flux [ph cm-2 s-1]."""
    def __init__(self, t, d, short, model, a, b, Ep, P_ref, e_ref, weight, P64_ref=None, name=None, meta=None):
        self.t, self.d, self.short = np.asarray(t, float), np.asarray(d, float), np.asarray(short, bool)
        self.n = self.t.size
        self.weight = np.broadcast_to(np.asarray(weight, float), (self.n,)).copy()
        self.name = name if name is not None else np.array([f"syn{i}" for i in range(self.n)])
        self.meta = meta or {}
        S = spectrum(EGRID, np.asarray(model), np.asarray(a, float), np.asarray(b, float), np.asarray(Ep, float))
        self._cum = np.concatenate([np.zeros((self.n, 1)),
                                    np.cumsum(0.5 * (S[:, 1:] + S[:, :-1]) * np.diff(EGRID), 1)], 1)
        e_ref = np.broadcast_to(np.asarray(e_ref, float), (self.n, 2))
        ref = self._integ(e_ref[:, 0], e_ref[:, 1])
        P1 = np.asarray(P_ref, float)
        if P64_ref is not None:     # short timescale: SNR ~ F_dt * sqrt(dt) -> 1-s equivalent
            P64 = np.where(np.isfinite(P64_ref), P64_ref, 0.0)
            P1 = np.maximum(P1, P64 * np.sqrt(0.064))
        self._norm = P1 / np.maximum(ref, 1e-30)

    def _integ(self, e1, e2):
        e1 = np.broadcast_to(e1, (self.n,)); e2 = np.broadcast_to(e2, (self.n,))
        i1 = np.interp(e1, EGRID, np.arange(EGRID.size)); i2 = np.interp(e2, EGRID, np.arange(EGRID.size))
        def at(i):
            k = np.floor(i).astype(int); fr = i - k; k2 = np.minimum(k + 1, EGRID.size - 1)
            r = np.arange(self.n)
            return self._cum[r, k] * (1 - fr) + self._cum[r, k2] * fr
        return at(i2) - at(i1)

    def flux_in_band(self, e1, e2):
        return self._norm * self._integ(e1, e2)

    def subset(self, m):
        b = object.__new__(Bursts)
        for k, v in self.__dict__.items():
            b.__dict__[k] = v[m] if isinstance(v, np.ndarray) and v.shape[:1] == (self.n,) else v
        b.n = int(np.sum(m)) if np.asarray(m).dtype == bool else len(m)
        return b

def synthetic_bursts(p, rng, years, R0):
    """Synthetic sky (v1 model): logN-logS in 15-150 keV, Band spectra, isotropic, uniform in time."""
    n = rng.poisson(R0 * years)
    short = rng.random(n) < p["f_short"]
    a = np.clip(rng.normal(-0.9, 0.3, n), -1.8, -0.1)
    b = np.minimum(np.clip(rng.normal(-2.3, 0.3, n), -4.0, None), a - 0.3)
    Ep = np.where(short, 10 ** rng.normal(np.log10(500), 0.3, n), 10 ** rng.normal(np.log10(160), 0.35, n))
    P = p["P_min"] * rng.random(n) ** (-1 / p["alpha"])
    t = T_EPOCH + rng.uniform(0, years * YEAR, n)
    return Bursts(t, iso_dirs(n, rng), short, np.full(n, "band"), a, b, Ep, P, (15.0, 150.0), 1.0 / years)

# ------------------------------------------------------------------ trigger
def trigger(snr1, short, thr, p, rng):
    snr20 = np.where(short, 0.0, snr1 * p["g_long"])
    fast = snr1 >= thr
    slow = ~fast & (snr20 >= thr)
    snr_eff = np.where(fast, np.maximum(snr1, snr20), snr20)
    delay = np.where(slow, p["t_long"] + rng.uniform(0, p["t_long"], snr1.size), 0.0)
    return fast | slow, snr_eff, delay

# ------------------------------------------------------------------ orbits
def sat_pos(dt, h, inc, raan0, u0):
    """ECI unit vector of a circular orbit, dt seconds after the phase (raan0,u0) epoch; J2 nodal drift."""
    a = RE + h; n = np.sqrt(MU / a ** 3)
    raan = raan0 - 1.5 * n * J2 * (RE / a) ** 2 * np.cos(inc) * dt
    u = u0 + n * dt
    x = np.cos(raan) * np.cos(u) - np.sin(raan) * np.sin(u) * np.cos(inc)
    y = np.sin(raan) * np.cos(u) + np.cos(raan) * np.sin(u) * np.cos(inc)
    z = np.sin(u) * np.sin(inc) * np.ones_like(x)
    return np.stack([x, y, z], -1), a

def subsat_latlon(r, t):
    lat = np.arcsin(np.clip(r[..., 2], -1, 1)) / DEG
    lon = (np.arctan2(r[..., 1], r[..., 0]) - eng.gmst(t)) / DEG
    return lat, (lon + 180) % 360 - 180

def in_saa(r, t, h, b_crit):
    lat, lon = subsat_latlon(r, t)
    return eng.saa_map(h, b_crit)(lat, lon)

def earth_free(d, r, h):
    rho = np.arcsin(RE / (RE + h))
    return np.sum(d * r, -1) > -np.cos(rho)

# ------------------------------------------------------------------ alert chain
_ST = {}
def network(kind):
    if kind not in _ST:
        _ST[kind] = eng.stations(kind)
    return _ST[kind]

def contact(r, a, t, st, min_el):
    lat, lon = st
    z = eng.site_zenith(lat[None, :], lon[None, :], np.asarray(t)[:, None])
    v = unit(r[:, None, :] * a - z * RE)
    el = np.pi / 2 - ang(v, z)
    return np.any(el >= min_el * DEG, 1)

def ground_latency(t, h, inc, raan, u0, st, step=10.0, tmax=4 * 3600, min_el=eng.VHF["min_el_deg"]):
    """Seconds from t until the first station contact (orbit phase given per burst)."""
    lat = np.full(t.size, np.inf); pending = np.ones(t.size, bool); dt = 0.0
    while pending.any() and dt <= tmax:
        i = np.where(pending)[0]
        r, a = sat_pos(dt, h, inc, raan[i], u0[i])
        ok = contact(r, a, t[i] + dt, st, min_el)
        lat[i[ok]] = dt; pending[i[ok]] = False
        dt += step
    return lat

def alert_latency(t, h, inc, raan, u0, p, route, rng):
    base = p["t_proc"] + p["t_gcn"]
    if route == "iridium":
        return p["t_proc"] + eng.iridium_latency(t.size, rng)
    if route == "isl":
        return np.full(t.size, 60.0)
    t_tx = eng.vhf_link_budget(h)["t_tx_s"]
    return base + t_tx + ground_latency(t, h, inc, raan, u0, network("vhf"), p["latency_step"])

# ------------------------------------------------------------------ instruments
class CodedMask:
    def __init__(self, A_det=1024., f=0.4, eps=0.85, E1=4., E2=120., m=9., p_pix=4.5, H=500., M=500., D=360.,
                 kappa=0.84, sys_arcmin=2.27, thr=6.5, name="Coded mask"):
        self.__dict__.update(locals()); del self.__dict__["self"]
        self.theta_res = np.arctan(np.hypot(m, p_pix) / H) / DEG * 60
        self.th_pc = np.arctan((M + D) / (2 * H)); self.th_fc = np.arctan(max(M - D, 0) / (2 * H))
        self.omega = 4 * np.arcsin(np.sin(self.th_pc) ** 2)
        self.cone = np.arccos(1 - self.omega / (2 * np.pi))
        self.mass_kg = float(eng.coded_mask_payload_kg(A_det))
    def response(self, th):
        k = self.cone / self.th_pc; fc, pc = self.th_fc * k, self.cone
        g = np.where(th <= fc, 1.0, np.clip(1 - (th - fc) / max(pc - fc, 1e-6), 0, 1))
        return np.cos(np.minimum(th, np.pi / 2)) * g * (th <= pc)
    def snr(self, F, resp, p):
        B = p["B_int"] + p["B_cxb_ref"] * self.omega / 2.05
        return F * self.eps * resp * np.sqrt(self.A_det * self.f * (1 - self.f) / B)
    def r90(self, snr):
        return np.hypot(self.kappa * self.theta_res / snr, self.sys_arcmin)

class RatioArray:
    def __init__(self, A=43., eps=0.7, E1=10., E2=1000., B=2.0, stat_deg8=5.0, sys_deg=6.1, thr=6.5, name="Count-rate ratios"):
        self.__dict__.update(locals()); del self.__dict__["self"]
    def snr(self, F, resp, p):
        return F * self.eps * resp * np.sqrt(self.A / self.B)
    def r90(self, snr):
        return np.hypot(self.stat_deg8 * 8 / snr, self.sys_deg) * 60

class TimingNodes:
    def __init__(self, N=12, planes=3, A=50., eps=0.7, E1=10., E2=1000., B=2.0, thr=5.0, min_nodes=4,
                 route="ground", name="Timing constellation"):
        self.__dict__.update(locals()); del self.__dict__["self"]
    def snr(self, F, p):
        return F * self.eps * np.sqrt(self.A / self.B)

def triangulate_r90(d, rpos, snrs, vis, p, rng):
    n, N, _ = rpos.shape
    r90 = np.full(n, np.inf)
    sig8 = p["sig_t8_ms"] * 1e-3 * 10 ** rng.normal(0, p["sig_t8_spread"], n)
    for i in range(n):
        idx = np.where(vis[i])[0]
        if idx.size < 4:
            continue
        ref = idx[np.argmax(snrs[i, idx])]; others = idx[idx != ref]; di = d[i]
        e1 = unit(np.cross(di, [0, 0, 1.0] if abs(di[2]) < 0.9 else [1.0, 0, 0])); e2 = np.cross(di, e1)
        base = rpos[i, others] - rpos[i, ref]
        g = np.stack([base @ e1, base @ e2], -1) / C_KM
        snr_pair = 1 / np.sqrt(1 / snrs[i, others] ** 2 + 1 / snrs[i, ref] ** 2)
        st = np.sqrt((sig8[i] * 8 / snr_pair) ** 2 + 2 * (p["clock_us"] * 1e-6) ** 2)
        J = (g / st[:, None] ** 2).T @ g
        try:
            C = np.linalg.inv(J)
        except np.linalg.LinAlgError:
            continue
        r90[i] = 2.146 * np.linalg.det(C) ** 0.25 / DEG * 60
    return r90

# ------------------------------------------------------------------ follow-up
SITES_OPT = [(28.76, -17.88), (-30.17, -70.81), (-31.27, 149.06), (-32.38, 20.81)]
SITE_LST = (28.76, -17.89)
SITES_WF = [(28.76, -17.88), (-31.27, 149.06)]

def contain(R, r90, rng):
    return rng.random(r90.size) < 1 - 0.1 ** ((R / np.maximum(r90, 1e-6)) ** 2)

def night_up(d, t, sites, sun_max, zmax):
    ok = np.zeros(t.size, bool); s = eng.sun_dir(t)
    for lat, lon in sites:
        z = eng.site_zenith(lat, lon, t)
        ok |= (90 - ang(s, z) / DEG < sun_max) & (ang(d, z) / DEG < zmax)
    return ok

def vhe_normalisation(p, rng, n=40000):
    t = T_EPOCH + rng.uniform(0, YEAR, n); d = iso_dirs(n, rng)
    ts = 22.0 + p["lst_slew"]
    vis = night_up(d, t + ts, [SITE_LST], -18.0, p["lst_zmax"])
    return p["vhe_y_swift"] / (vis.mean() * min(1.0, (ts / 60.0) ** -1.0))

def followup(d, t, r90f, latf, r90c, latc, short, p, rng, vn):
    n = t.size; out = {}
    fin = lambda x: np.where(np.isfinite(x), x, 1e7)
    latf, latc = fin(latf), fin(latc)
    xr = (latf <= p["xray_deadline"]) & contain(p["R_fxt_arcmin"], r90f, rng) & (rng.random(n) < p["p_accept_x"] * p["p_xdet"])
    out["xray"] = xr; out["redshift"] = xr & (rng.random(n) < p["p_z"])
    R = p["R_lst_deg"] * 60
    single = contain(R, r90c, rng); tiled = ~single & contain(R * np.sqrt(0.8 * p["lst_tiles"]), r90c, rng)
    ts = latc + p["lst_slew"] + np.where(tiled, 300.0, 0.0)
    vis = night_up(d, t + ts, [SITE_LST], -18.0, p["lst_zmax"])
    pv = vn * np.clip((ts / 60.0) ** -1.0, 0, 1) * (ts < 3600) * np.where(tiled, 0.5, 1.0)
    out["vhe"] = (single | tiled) & vis & (rng.random(n) < np.clip(pv, 0, 1))
    use_f = latf <= latc + 60
    r_o = np.where(use_f, r90f, r90c); to = np.where(use_f, latf, latc) + p["opt_react"]
    vis_o = night_up(d, t + to, SITES_OPT, -12.0, 60.0) & (rng.random(n) < p["opt_clear"])
    m1000 = rng.normal(p["opt_mu"], p["opt_sig"], n)
    al = np.clip(rng.normal(p["opt_alpha_mu"], p["opt_alpha_sig"], n), 0.5, 2.5)
    mt = m1000 + 2.5 * al * np.log10(np.maximum(to, 100.0) / 1e3)
    out["optical_early"] = contain(p["opt_R_arcmin"], r_o, rng) & vis_o & (mt <= p["opt_mlim"]) & (to <= p["opt_early"])
    tw = latc + p["wf_react"]
    vis_w = night_up(d, t + tw, SITES_WF, -12.0, 60.0) & (rng.random(n) < p["opt_clear"])
    mw = m1000 + 2.5 * al * np.log10(np.maximum(tw, 100.0) / 1e3)
    out["optical_wide"] = contain(p["wf_R_deg"] * 60, r90c, rng) & vis_w & (mw <= p["wf_mlim"])
    out["short"] = short.copy()
    return out

# ------------------------------------------------------------------ calibration (synthetic mode)
def calibrate_R0(p, rng, n=60000):
    ref = eclairs()
    pop = synthetic_bursts(dict(p), rng, 1.0, n)        # n bursts in "1 yr" -> shape only
    th = np.arccos(rng.uniform(np.cos(ref.cone), 1, pop.n))
    F = pop.flux_in_band(ref.E1, ref.E2)
    det, _, _ = trigger(ref.snr(F, ref.response(th), p), pop.short, ref.thr, p, rng)
    return p["N_cal"] / ((0.81 / (4 * np.pi)) * det.mean())

def eclairs():
    return CodedMask(A_det=1024, E1=4, E2=120, m=11.394, H=458.5, M=540, D=360, name="ECLAIRs-ref")

# ------------------------------------------------------------------ simulate
METRICS = ["detected", "tier2", "tier1", "xray", "redshift", "vhe", "optical_early", "optical_wide", "short"]

def simulate(arch, bursts, p, rng, vn=None, keep=False):
    """Replay a burst set through one architecture. Returns (metrics per yr, per-burst arrays)."""
    vn = vhe_normalisation(p, rng) if vn is None else vn
    n, t, d, w = bursts.n, bursts.t, bursts.d, bursts.weight
    h, inc = arch.get("h_km", p["h_km"]), arch.get("inc_deg", p["inc_deg"]) * DEG
    route = arch.get("route", "vhf")
    raan = rng.uniform(0, 2 * np.pi, n); u0 = rng.uniform(0, 2 * np.pi, n)
    kind = arch["kind"]
    if kind in ("mask", "ratio", "hybrid"):
        r, _ = sat_pos(0.0, h, inc, raan, u0)
        live = earth_free(d, r, h) & ~in_saa(r, t, h, p["b_saa"]) & (rng.random(n) < arch.get("ops_duty", p["ops_duty"]))
        th = ang(d, r)
        if kind in ("mask", "hybrid"):
            ins = arch["mask"]
            snr = ins.snr(bursts.flux_in_band(ins.E1, ins.E2), ins.response(th), p)
            dm, sm, dlm = trigger(snr, bursts.short, ins.thr, p, rng)
            det_m = live & dm; r90m = np.where(det_m, ins.r90(np.maximum(sm, 1e-3)), np.inf)
        if kind in ("ratio", "hybrid"):
            ins2 = arch["ratio"]
            snr2 = ins2.snr(bursts.flux_in_band(ins2.E1, ins2.E2), np.clip(np.cos(th * 0.5), 0, 1), p)
            dr, sr, dlr = trigger(snr2, bursts.short, ins2.thr, p, rng)
            det_r = live & dr; r90r = np.where(det_r, ins2.r90(np.maximum(sr, 1e-3)), np.inf)
        if kind == "mask":
            det, r90f, r90c, dly = det_m, r90m, r90m, dlm
        elif kind == "ratio":
            det, r90f, r90c, dly = det_r, r90r, r90r, dlr
        else:
            det = det_m | det_r; r90f = r90m; r90c = np.minimum(r90m, r90r); dly = np.where(det_m, dlm, dlr)
        lat = np.full(n, np.inf)
        if det.any():
            i = np.where(det)[0]
            lat[i] = dly[i] + alert_latency(t[i] + dly[i], h, inc,
                                            raan[i] - 0 * dly[i], u0[i] + np.sqrt(MU / (RE + h) ** 3) * dly[i],
                                            p, route, rng)
        latf = np.where(np.isfinite(r90f), lat, np.inf); latc = lat
    elif kind == "timing":
        ins = arch["nodes"]; N, P = ins.N, ins.planes
        raan_k = np.repeat(np.arange(P) * 2 * np.pi / P, N // P)
        u_k = np.concatenate([np.arange(N // P) * 2 * np.pi / (N // P) + k * 2 * np.pi / (N // P) / P for k in range(P)])
        F = bursts.flux_in_band(ins.E1, ins.E2)
        rpos = np.zeros((n, N, 3)); snrn = np.zeros((n, N))
        for j in range(N):
            rj, a = sat_pos(0.0, h, inc, raan + raan_k[j], u0 + u_k[j])
            rpos[:, j] = rj * a
            ok = earth_free(d, rj, h) & ~in_saa(rj, t, h, p["b_saa"])
            snrn[:, j] = ins.snr(F, p) * ok
        vis = snrn >= ins.thr
        det = vis.sum(1) >= 1
        cand = np.where(vis.sum(1) >= ins.min_nodes)[0]
        r90 = np.full(n, np.inf)
        r90[cand] = triangulate_r90(d[cand], rpos[cand], snrn[cand], vis[cand], p, rng)
        lat = np.full(n, np.inf)
        if ins.route == "isl":
            lat[cand] = 60.0
        elif cand.size:
            L = np.full((cand.size, N), np.inf)
            for j in range(N):
                sel = vis[cand, j]
                if sel.any():
                    c = cand[sel]
                    L[sel, j] = ground_latency(t[c], h, inc, raan[c] + raan_k[j], u0[c] + u_k[j], network("vhf"), 30.0)
            lat[cand] = np.sort(L, 1)[:, 3] + 120.0
        r90f = r90c = r90; latf = latc = lat
    else:
        raise ValueError(kind)
    fu = followup(d, t, r90f, latf, r90c, latc, bursts.short, p, rng, vn)
    tier2 = det & (r90f <= 16.7) & (latf <= 900)
    tier1 = det & (r90c <= 120.0) & (latc <= 60)
    flags = dict(detected=det, tier2=tier2, tier1=tier1, **{k: fu[k] & det for k in
                 ["xray", "redshift", "vhe", "optical_early", "optical_wide", "short"]})
    m = {k: float(np.sum(w * v)) for k, v in flags.items()}
    ok = det & np.isfinite(latc)
    m.update(lat_med=float(np.median(latc[ok])) if ok.any() else np.nan,
             f_lat30=float(np.mean(latc[ok] <= 30)) if ok.any() else np.nan,
             r90_med=float(np.median(r90f[det & np.isfinite(r90f)])) if (det & np.isfinite(r90f)).any() else np.nan)
    arrays = dict(det=det, r90_f=r90f, r90_c=r90c, lat_c=latc, lat_f=latf, flags=flags) if keep else None
    return m, arrays

def standard_architectures():
    cm = CodedMask(); ra = RatioArray()
    return {
        "A1 Coded-mask imager": dict(kind="mask", mask=cm),
        "A1 Coded-mask + Iridium": dict(kind="mask", mask=cm, route="iridium"),
        "A2 Timing constellation (ground)": dict(kind="timing", nodes=TimingNodes(route="ground")),
        "A2 Timing constellation (ISL)": dict(kind="timing", nodes=TimingNodes(route="isl")),
        "A3 Count-rate ratios": dict(kind="ratio", ratio=ra),
        "A4 Hybrid imager + ratio monitor": dict(kind="hybrid", mask=cm, ratio=ra),
    }
