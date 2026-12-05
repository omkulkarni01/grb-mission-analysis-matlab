"""
grbsim v2 driver: validation -> real-data analyses (if data/raw present) -> Monte Carlo over
uncertain inputs for all architectures -> design/orbit sweeps -> results/*.json, *.csv and
results/dashboard_data.json (consumed by the dashboard).

    python run_v2.py                 # auto: real-data mode if data/raw/ has the catalogues
    python run_v2.py --synthetic     # force synthetic sky
    python run_v2.py --draws 30 --years 4
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from grbsim import core as c, engineering as e
from grbsim.realdata import parse as rp, analysis as ra

UNC = dict(alpha=(1.0, 1.5), N_cal=(40, 52), opt_mu=(21.0, 22.7), p_accept_x=(0.3, 0.7), p_z=(0.30, 0.45),
           B_int=(1.0, 2.0), vhe_y_swift=(0.02, 0.06), sig_t8_ms=(0.1, 1.0), kappa=(0.84, 1.5), ops_duty=(0.8, 0.95))
REQ = dict(tier2=72, tier1=60)


def sample_draw(rr, real_cal):
    d = {}
    for k, (lo, hi) in UNC.items():
        if k in real_cal:            # parameters measured from real data are not sampled from priors
            continue
        d[k] = 10 ** rr.uniform(np.log10(lo), np.log10(hi)) if k == "sig_t8_ms" else rr.uniform(lo, hi)
    return d


def arch_set(kappa=0.84):
    a = c.standard_architectures()
    for v in a.values():
        if "mask" in v:
            v["mask"] = c.CodedMask(kappa=kappa)
    return a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--draws", type=int, default=24)
    ap.add_argument("--years", type=float, default=4.0)
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    raw = rp.RAW
    have = {k: any((raw / f).exists() for f in fs) for k, fs in dict(
        gbm=["fermigbrst.csv", "fermigbrst_w3.txt"], bat3=["batgrbcat.csv", "batgrbcat_w3.txt"],
        swift=["swiftgrb.csv", "swiftgrb_w3.txt"], grbweb=["grbweb_summary.txt"],
        gcn=["gcn_circulars.json.tar.gz"], greiner=["greiner_grbgen.html"]).items()}
    mode = "real" if (have["gbm"] and not a.synthetic) else "synthetic"
    print("data present:", have, "-> mode", mode)
    dash = dict(meta=dict(version="2.0", mode=mode, data_present=have, generated=time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()),
                          draws=a.draws, years=a.years, requirements=REQ))

    # ------------------------------------------------------------ real data
    p0 = dict(c.DEFAULTS); real_cal = {}; pop_real = None; info = {}
    if have["greiner"]:
        gr = rp.greiner()
        yrs = sorted(gr["year"].unique())[-3:]
        mat = ra.architecture_matrix(gr, years=yrs)
        mat.to_csv(OUT / "architecture_matrix_greiner.csv")
        dash["arch_matrix"] = dict(years=[int(y) for y in yrs], rows=mat.reset_index().round(3).to_dict("records"))
    else:
        gr = None
    if have["gcn"] and (have["grbweb"] or have["gbm"] or have["swift"]):
        gcn = rp.gcn_circulars()
        t0 = {}
        if have["grbweb"]:
            gw = rp.grbweb()
            t0.update({g: e.mjd_to_j2000(m) + e.J2000_UNIX for g, m in zip(gw["grb"], gw["mjd"]) if g and np.isfinite(m)})
        fr = ra.facility_response(gcn, t0)
        fs = ra.facility_summary(fr) if len(fr) else pd.DataFrame()
        fr.to_csv(OUT / "gcn_facility_reports.csv", index=False); fs.to_csv(OUT / "gcn_facility_summary.csv", index=False)
        dash["facilities"] = fs.round(3).head(40).to_dict("records")
        dash["gcn_n"] = int(len(gcn))
    else:
        fs = None
    if gr is not None or fs is not None:
        p0, prov = ra.calibrate_followup(p0, gr, fs, years=yrs if gr is not None else None)
        real_cal = {k: p0[k] for k in prov}
        dash["calibration"] = dict(values=real_cal, provenance=prov)
    if mode == "real":
        gbm = rp.gbm_catalogue()
        bat3 = rp.bat3_catalogue() if have["bat3"] else None
        pop_real, info = ra.build_population(gbm, bat3)
        dash["population"] = dict(info=info,
            log_pflux_hist=np.histogram(np.log10(gbm["pflux_1024"].clip(1e-2)), bins=30)[0].tolist(),
            log_pflux_edges=np.histogram(np.log10(gbm["pflux_1024"].clip(1e-2)), bins=30)[1].round(3).tolist(),
            epeak_hist=np.histogram(np.log10(gbm["epeak"].clip(5, 1e4)), bins=30)[0].tolist(),
            epeak_edges=np.histogram(np.log10(gbm["epeak"].clip(5, 1e4)), bins=30)[1].round(3).tolist(),
            short_frac=float((gbm["t90"] < 2).mean()), spec_fallback_frac=float(gbm["spec_fallback"].mean()))
        print("real population:", info)

    def bursts_for(p, rng, years, boot=True):
        if pop_real is not None:   # bootstrap the real catalogue -> sampling uncertainty enters the MC
            return pop_real.subset(rng.integers(0, pop_real.n, pop_real.n)) if boot else pop_real
        return c.synthetic_bursts(p, rng, years, c.calibrate_R0(p, rng))

    # ------------------------------------------------------------ engineering
    eng = {}
    hs = [400, 450, 500, 535, 550, 600, 650]; incs = [0, 5, 10, 15, 20, 25, 28.5, 30, 35, 40]
    rng = np.random.default_rng(7)
    saa = np.zeros((len(hs), len(incs)))
    for i, h in enumerate(hs):
        for j, inc in enumerate(incs):
            n = 60000; t = c.T_EPOCH + rng.uniform(0, c.YEAR, n)
            r, _ = c.sat_pos(0.0, h, inc * c.DEG, rng.uniform(0, 6.283, n), rng.uniform(0, 6.283, n))
            saa[i, j] = c.in_saa(r, t, h, e.B_SAA_CRIT_NT).mean()
    eng["saa"] = dict(h=hs, inc=incs, frac=saa.round(4).tolist())
    eng["vhf_link"] = [dict(h=h, **{k: (round(v, 2) if isinstance(v, float) else v) for k, v in e.vhf_link_budget(h).items()}) for h in hs]
    eng["eclipse"] = dict(beta=list(range(0, 81, 5)), frac_535=[round(float(e.eclipse_fraction(535, b)), 4) for b in range(0, 81, 5)])
    m = e.saa_map(535)
    eng["saa_map_535"] = dict(lat=m.lat[::3].tolist(), lon=m.lon[::3].tolist(), mask=m.mask[::3, ::3].astype(int).tolist(),
                             B=(m.B[::3, ::3] / 1000).round(1).tolist())
    lat_s, lon_s = e.stations("vhf"); eng["vhf_stations"] = [[float(x), float(y)] for x, y in zip(lat_s, lon_s)]
    dash["engineering"] = eng

    # ------------------------------------------------------------ validation
    val = {}
    for nm, h, inc, ref in [("Fermi", 565, 25.6, "14.6-17 % (Fermi/LAT team)"), ("Swift", 590, 20.6, "9-15 % (MATLAB suite check)")]:
        k = hs.index(min(hs, key=lambda x: abs(x - h)))
        n = 100000; t = c.T_EPOCH + rng.uniform(0, c.YEAR, n)
        r, _ = c.sat_pos(0.0, h, inc * c.DEG, rng.uniform(0, 6.283, n), rng.uniform(0, 6.283, n))
        val[f"{nm}_saa_frac"] = dict(model=round(float(c.in_saa(r, t, h, e.B_SAA_CRIT_NT).mean()), 3), published=ref)
    p = dict(p0)
    svom = dict(kind="mask", mask=c.eclairs(), h_km=625, inc_deg=30, ops_duty=0.55)
    rngv = np.random.default_rng(11)
    bv = bursts_for(p, rngv, 4.0)
    mv, arr = c.simulate(svom, bv, p, rngv, keep=True)
    val["svom_median_latency_s"] = dict(model=round(mv["lat_med"], 1), published=8.9)
    val["svom_frac_le_30s"] = dict(model=round(mv["f_lat30"], 3), published=0.628)
    val["eclairs_rate_per_yr"] = dict(model=round(mv["detected"] / 0.55 * 0.55, 1), published="40-52 (SVOM first-year)",
                                      note="synthetic mode: calibrated (N_cal); real mode: independent check")
    mg, _ = c.simulate(dict(kind="ratio", ratio=c.RatioArray(), h_km=565, inc_deg=25.6, ops_duty=1.0), bv, p, np.random.default_rng(12))
    val["gbm_like_rate_per_yr"] = dict(model=round(mg["detected"], 1), published=240)
    vhf_cov = []
    for _ in range(1):
        n = 5000; t = c.T_EPOCH + rng.uniform(0, c.YEAR, n)
        r, aa = c.sat_pos(0.0, 625, 30 * c.DEG, rng.uniform(0, 6.283, n), rng.uniform(0, 6.283, n))
        vhf_cov.append(c.contact(r, aa, t, c.network("vhf"), 5.0).mean())
    val["svom_vhf_instant_coverage"] = dict(model=round(float(np.mean(vhf_cov)), 3), published="~0.93 (SVOM VHF design)")
    dash["validation"] = val
    json.dump(val, open(OUT / "validation.json", "w"), indent=2, default=float)
    print("validation:", json.dumps(val, default=float))

    # ------------------------------------------------------------ Monte Carlo
    rows, draws = [], []
    names = list(arch_set())
    for k in range(a.draws):
        rr = np.random.default_rng(1000 + k)
        d = sample_draw(rr, real_cal); draws.append(d)
        p = dict(p0); p.update({kk: v for kk, v in d.items() if kk in p})
        rng_pop = np.random.default_rng(2000 + k)
        b = bursts_for(p, rng_pop, a.years)
        vn = c.vhe_normalisation(p, np.random.default_rng(3000 + k))
        for name, arch in arch_set(d.get("kappa", 0.84)).items():
            mm, _ = c.simulate(arch, b, p, np.random.default_rng(4000 + k), vn=vn)   # common random numbers
            rows.append(dict(arch=name, draw=k, **{kk: float(v) for kk, v in mm.items()}))
        print(f"MC draw {k+1}/{a.draws}  {time.time()-t_start:.0f}s", flush=True)
    mc = pd.DataFrame(rows); mc.to_csv(OUT / "montecarlo.csv", index=False)
    pd.DataFrame(draws).to_csv(OUT / "montecarlo_inputs.csv", index_label="draw")
    summ = {}
    for name in names:
        s = mc[mc.arch == name]
        summ[name] = {mt: [round(float(np.nanpercentile(s[mt], q)), 2) for q in (10, 50, 90)] for mt in c.METRICS + ["lat_med", "f_lat30", "r90_med"]}
        summ[name]["P_R01"] = round(float((s.tier2 >= REQ["tier2"]).mean()), 3)
        summ[name]["P_R02"] = round(float((s.tier1 >= REQ["tier1"]).mean()), 3)
        summ[name]["P_both"] = round(float(((s.tier2 >= REQ["tier2"]) & (s.tier1 >= REQ["tier1"])).mean()), 3)
        summ[name]["draws"] = s[["tier2", "tier1", "redshift"]].round(2).values.tolist()
    json.dump(summ, open(OUT / "summary.json", "w"), indent=2)
    dash["summary"] = summ

    # sensitivity (Spearman)
    def spear(x, y):
        rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y)); return float(np.corrcoef(rx, ry)[0, 1])
    sens = {}
    D = pd.DataFrame(draws)
    for name in ["A1 Coded-mask imager", "A2 Timing constellation (ISL)"]:
        s = mc[mc.arch == name].sort_values("draw")
        for mt in ["tier2", "redshift"]:
            sens[f"{name} | {mt}"] = {kk: round(spear(D[kk].values, s[mt].values), 3) for kk in D.columns if D[kk].std() > 0}
    dash["sensitivity"] = sens

    # nominal per-burst CDFs
    p = dict(p0); rng_n = np.random.default_rng(77); b = bursts_for(p, rng_n, a.years)
    cdf = {}
    for name, arch in arch_set().items():
        _, arr = c.simulate(arch, b, p, np.random.default_rng(78), keep=True)
        r = np.sort(arr["r90_f"][arr["det"] & np.isfinite(arr["r90_f"])] / 60.0)
        L = np.sort(arr["lat_c"][arr["det"] & np.isfinite(arr["lat_c"])])
        q = np.linspace(0, 1, 101)
        cdf[name] = dict(r90_deg=np.quantile(r, q).round(4).tolist() if r.size else [],
                         lat_s=np.quantile(L, q).round(2).tolist() if L.size else [], q=q.round(2).tolist())
    dash["cdf"] = cdf

    # ------------------------------------------------------------ sweeps
    p = dict(p0); sw = {}
    areas = [400, 600, 800, 1024, 1300, 1600]; Hs = [350, 425, 500, 600, 700]
    T2 = np.zeros((len(Hs), len(areas))); OM = []
    for i, H in enumerate(Hs):
        for j, A in enumerate(areas):
            Dm = 360 * np.sqrt(A / 1024)
            arch = dict(kind="mask", mask=c.CodedMask(A_det=A, H=H, M=Dm * 500 / 360, D=Dm))
            vals = [c.simulate(arch, bursts_for(p, np.random.default_rng(40 + s), 3), p, np.random.default_rng(50 + s))[0]["tier2"] for s in range(3)]
            T2[i, j] = np.mean(vals)
        OM.append(round(float(c.CodedMask(H=H).omega), 3))
    sw["mask"] = dict(areas=areas, H=Hs, omega=OM, tier2=T2.round(1).tolist(),
                      mass_kg=[round(float(e.coded_mask_payload_kg(A)), 1) for A in areas])
    hs2 = [450, 500, 535, 600, 650]; inc2 = [0, 10, 20, 28.5, 40]
    OT = np.zeros((len(hs2), len(inc2))); OL = np.zeros_like(OT)
    for i, h in enumerate(hs2):
        for j, inc in enumerate(inc2):
            arch = dict(kind="mask", mask=c.CodedMask(), h_km=h, inc_deg=inc)
            ms = [c.simulate(arch, bursts_for(p, np.random.default_rng(60 + s), 3), p, np.random.default_rng(70 + s))[0] for s in range(3)]
            OT[i, j] = np.mean([m_["tier2"] for m_ in ms]); OL[i, j] = np.mean([m_["lat_med"] for m_ in ms])
    sw["orbit"] = dict(h=hs2, inc=inc2, tier2=OT.round(1).tolist(), lat_med=OL.round(1).tolist())
    Ns = [6, 9, 12, 18, 24]; sig = [0.1, 0.3, 1.0]
    TT2 = np.zeros((len(sig), len(Ns))); TT1 = np.zeros_like(TT2)
    for i, s_ in enumerate(sig):
        for j, N in enumerate(Ns):
            pp = dict(p); pp["sig_t8_ms"] = s_
            arch = dict(kind="timing", nodes=c.TimingNodes(N=N, planes=3, route="isl"))
            ms = [c.simulate(arch, bursts_for(pp, np.random.default_rng(80 + s), 2), pp, np.random.default_rng(90 + s))[0] for s in range(2)]
            TT2[i, j] = np.mean([m_["tier2"] for m_ in ms]); TT1[i, j] = np.mean([m_["tier1"] for m_ in ms])
    sw["timing"] = dict(N=Ns, sig_ms=sig, tier2=TT2.round(1).tolist(), tier1=TT1.round(1).tolist())
    dash["sweeps"] = sw
    json.dump(dash, open(OUT / "dashboard_data.json", "w"), default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(f"done in {time.time()-t_start:.0f}s -> {OUT/'dashboard_data.json'}")


if __name__ == "__main__":
    main()
