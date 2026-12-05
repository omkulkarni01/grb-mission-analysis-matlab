"""
Engineering layer of grbsim v2 - pieces ported from the team's MATLAB v2.0 and Python
GRB_Mission_Simulation suites and wired into the follow-up simulator.

  * Time and ephemerides  : seconds since J2000 -> GMST, Sun direction (Astronomical Almanac low precision)
  * IGRF-14 SAA           : spherical-harmonic field (degree 13, epoch 2025.0 coefficients from
                            data/inputs/igrf14_2025.txt) and the MATLAB suite's calibrated blanking rule
                            |B| < 22 200 nT in the South Atlantic sector (build_geomagnetic_model.m)
  * Alert networks        : the 47 SVOM-heritage VHF stations + 5 TT&C stations (ground_stations.csv);
                            VHF link budget (137.5 MHz, 600 bit/s, 128-byte packet x2, EIRP 0 dBW,
                            G/T -17 dB/K, 2.5 dB losses, Eb/N0 req 9.6 dB) from ground_stations_config.m;
                            Iridium SBD relay (availability 0.992, log-normal 12 s median, sigma 0.45)
  * Eclipse               : cylindrical-shadow fraction vs beta angle
  * Payload mass          : coded-mask payload mass anchored on ECLAIRs (1024 cm2 -> 89.6 kg) instead of
                            the Python suite's area scaling (16 kg vs 89.6 kg in its own validation)
"""
from pathlib import Path
import numpy as np

DEG = np.pi / 180.0
RE = 6378.137
RE_IGRF = 6371.2
OMEGA_E = 7.2921159e-5
J2000_UNIX = 946728000.0          # 2000-01-01T12:00:00 UTC as unix seconds
DATA = Path(__file__).resolve().parent.parent / "data" / "inputs"


# ------------------------------------------------------------------ time & ephemerides
def unix_to_j2000(t_unix):
    return np.asarray(t_unix, float) - J2000_UNIX

def mjd_to_j2000(mjd):
    return (np.asarray(mjd, float) - 51544.5) * 86400.0

def gmst(t):
    """Greenwich mean sidereal angle [rad] for t = seconds since J2000 (UT1~UTC)."""
    d = np.asarray(t, float) / 86400.0
    return np.mod((280.46061837 + 360.98564736629 * d) * DEG, 2 * np.pi)

def sun_dir(t):
    """Unit Sun vector in ECI (J2000 equator), accuracy ~0.01 deg."""
    n = np.asarray(t, float) / 86400.0
    L = (280.460 + 0.9856474 * n) * DEG
    g = (357.528 + 0.9856003 * n) * DEG
    lam = L + (1.915 * np.sin(g) + 0.020 * np.sin(2 * g)) * DEG
    eps = (23.439 - 4e-7 * n) * DEG
    return np.stack([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)], -1)

def site_zenith(lat, lon, t):
    th = np.asarray(lon) * DEG + gmst(t)
    lat = np.asarray(lat) * DEG
    return np.stack([np.cos(lat) * np.cos(th), np.cos(lat) * np.sin(th), np.sin(lat) * np.ones_like(th)], -1)

def radec_to_vec(ra, dec):
    ra = np.asarray(ra, float) * DEG; dec = np.asarray(dec, float) * DEG
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


# ------------------------------------------------------------------ IGRF-14
def _load_igrf(path=DATA / "igrf14_2025.txt"):
    g = {}; h = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        k, n, m, v = line.split()[:4]
        (g if k == "g" else h)[(int(n), int(m))] = float(v)
    nmax = max(n for n, _ in g)
    return g, h, nmax

def _schmidt(nmax, theta):
    """Schmidt semi-normalised associated Legendre P[n][m](cos theta) and dP/dtheta (recursive)."""
    x, s = np.cos(theta), np.sin(theta)
    P = {(0, 0): np.ones_like(theta)}; dP = {(0, 0): np.zeros_like(theta)}
    for n in range(1, nmax + 1):
        # diagonal
        if n == 1:
            P[1, 1] = s; dP[1, 1] = x
        else:
            f = np.sqrt((2 * n - 1) / (2 * n))
            P[n, n] = f * s * P[n - 1, n - 1]
            dP[n, n] = f * (x * P[n - 1, n - 1] + s * dP[n - 1, n - 1])
        for m in range(0, n):
            a = (2 * n - 1) / np.sqrt(n * n - m * m)
            b = np.sqrt(((n - 1) ** 2 - m * m) / (n * n - m * m)) if n - 1 >= m else 0.0
            pm2 = P.get((n - 2, m), 0.0); dpm2 = dP.get((n - 2, m), 0.0)
            P[n, m] = a * x * P[n - 1, m] - b * pm2
            dP[n, m] = a * (x * dP[n - 1, m] - s * P[n - 1, m]) - b * dpm2
    return P, dP

def igrf_B(lat, lon, alt_km, coeffs=None):
    """|B| [nT] (geocentric approximation) at latitude/longitude [deg] and altitude [km]."""
    g, h, nmax = coeffs or _load_igrf()
    theta = (90.0 - np.asarray(lat, float)) * DEG
    phi = np.asarray(lon, float) * DEG
    r = RE_IGRF + np.asarray(alt_km, float)
    P, dP = _schmidt(nmax, np.clip(theta, 1e-6, np.pi - 1e-6))
    Br = Bt = Bp = 0.0
    st = np.sin(np.clip(theta, 1e-6, np.pi - 1e-6))
    for n in range(1, nmax + 1):
        ar = (RE_IGRF / r) ** (n + 2)
        for m in range(0, n + 1):
            gc = g.get((n, m), 0.0); hc = h.get((n, m), 0.0)
            cm, sm = np.cos(m * phi), np.sin(m * phi)
            t1 = gc * cm + hc * sm
            Br = Br + (n + 1) * ar * t1 * P[n, m]
            Bt = Bt - ar * t1 * dP[n, m]
            Bp = Bp + ar * m * (gc * sm - hc * cm) * P[n, m] / st
    return np.sqrt(Br ** 2 + Bt ** 2 + Bp ** 2)

B_SAA_CRIT_NT = 22200.0     # MATLAB suite calibration (Swift/Fermi/SVOM checks)

class SAAMap:
    """Boolean SAA map on a 1x1 deg grid at a given altitude, IGRF-14 based."""
    def __init__(self, alt_km, b_crit=B_SAA_CRIT_NT):
        self.alt = alt_km; self.b_crit = b_crit
        self.lat = np.arange(-90, 90.5, 1.0); self.lon = np.arange(-180, 180.5, 1.0)
        LA, LO = np.meshgrid(self.lat, self.lon, indexing="ij")
        self.B = igrf_B(LA, LO, alt_km)
        self.mask = (self.B < b_crit) & (LA < 12.0) & (LO > -115.0) & (LO < 45.0)
    def __call__(self, lat, lon):
        i = np.clip(np.rint(np.asarray(lat) + 90).astype(int), 0, self.lat.size - 1)
        j = np.clip(np.rint(np.asarray(lon) + 180).astype(int), 0, self.lon.size - 1)
        return self.mask[i, j]

_SAA_CACHE = {}
def saa_map(alt_km, b_crit=B_SAA_CRIT_NT):
    key = (round(float(alt_km)), b_crit)
    if key not in _SAA_CACHE:
        _SAA_CACHE[key] = SAAMap(*key)
    return _SAA_CACHE[key]


# ------------------------------------------------------------------ ground networks & links
def stations(network="vhf"):
    lat, lon = [], []
    for line in (DATA / "ground_stations.csv").read_text().splitlines()[1:]:
        f = line.split(",")
        if f[0] == network:
            lat.append(float(f[2])); lon.append(float(f[3]))
    return np.array(lat), np.array(lon)

VHF = dict(freq_Hz=137.5e6, eirp_dBW=0.0, bitrate_bps=600.0, packet_bytes=128, repeats=2,
           loss_dB=2.5, GT_dBK=-17.0, req_ebn0_dB=9.6, min_el_deg=5.0, margin_req_dB=3.0)
IRIDIUM = dict(availability=0.992, acq_median_s=12.0, acq_sigma=0.45, gcn_s=2.0, mass_kg=0.45, power_W=4.5)

def slant_range_km(h_km, el_deg):
    e = el_deg * DEG
    return -RE * np.sin(e) + np.sqrt((RE * np.sin(e)) ** 2 + 2 * RE * h_km + h_km ** 2)

def vhf_link_budget(h_km, el_deg=None, rf=VHF):
    el = rf["min_el_deg"] if el_deg is None else el_deg
    d = slant_range_km(h_km, el) * 1e3
    lam = 299792458.0 / rf["freq_Hz"]
    fspl = 20 * np.log10(4 * np.pi * d / lam)
    ebn0 = rf["eirp_dBW"] - fspl - rf["loss_dB"] + rf["GT_dBK"] + 228.6 - 10 * np.log10(rf["bitrate_bps"])
    return dict(slant_km=d / 1e3, fspl_dB=float(fspl), ebn0_dB=float(ebn0), margin_dB=float(ebn0 - rf["req_ebn0_dB"]),
                closes=bool(ebn0 - rf["req_ebn0_dB"] >= rf["margin_req_dB"]),
                t_tx_s=rf["packet_bytes"] * 8 * rf["repeats"] / rf["bitrate_bps"])

def iridium_latency(n, rng, rf=IRIDIUM):
    lat = rf["acq_median_s"] * np.exp(rng.normal(0, rf["acq_sigma"], n)) + rf["gcn_s"]
    lost = rng.random(n) > rf["availability"]
    return np.where(lost, np.inf, lat)


# ------------------------------------------------------------------ eclipse & mass
def eclipse_fraction(h_km, beta_deg):
    """Cylindrical-shadow eclipse fraction of a circular orbit vs beta angle."""
    a = RE + h_km
    bs = np.arcsin(RE / a)
    b = np.abs(np.asarray(beta_deg, float)) * DEG
    arg = np.sqrt(np.clip(h_km ** 2 + 2 * RE * h_km, 0, None)) / (a * np.cos(np.minimum(b, bs - 1e-9)))
    f = np.arccos(np.clip(arg, -1, 1)) / np.pi
    return np.where(b < bs, f, 0.0)

def coded_mask_payload_kg(A_det_cm2):
    """ECLAIRs-anchored scaling (1024 cm2 -> 89.6 kg). Exponent 0.85 is an assumption (mask and shield
    grow ~ with area, electronics sub-linearly); only one flight anchor is used, so treat off-anchor
    values as +/-30 %."""
    return 89.6 * (np.asarray(A_det_cm2, float) / 1024.0) ** 0.85
