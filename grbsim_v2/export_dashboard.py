"""Convert results/dashboard_data.json into dashboard dataset files: JSON {rows, meta}.
Each file carries the simulator code that produced it (meta), so the numbers can be checked and rerun.

    python export_dashboard.py results_dir out_dir
"""
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHORT = {"A1 Coded-mask imager": "A1 Imager (VHF)", "A1 Coded-mask + Iridium": "A1 Imager (Iridium)",
         "A2 Timing constellation (ground)": "A2 Timing (ground)", "A2 Timing constellation (ISL)": "A2 Timing (ISL)",
         "A3 Count-rate ratios": "A3 Ratios", "A4 Hybrid imager + ratio monitor": "A4 Hybrid"}


def main(res, out):
    res, out = Path(res), Path(out); out.mkdir(parents=True, exist_ok=True)
    D = json.load(open(res / "dashboard_data.json"))
    code = [{"label": f, "value": (HERE / f).read_text(), "type": "code", "lang": "python"}
            for f in ["run_v2.py", "grbsim/core.py", "grbsim/engineering.py", "grbsim/realdata/analysis.py"]]
    base_meta = [{"label": "Mode", "value": D["meta"]["mode"]}, {"label": "Generated", "value": D["meta"]["generated"]},
                 {"label": "Monte Carlo", "value": f'{D["meta"]["draws"]} draws x {D["meta"]["years"]} yr'}]

    def put(name, rows, extra=()):
        json.dump({"rows": rows, "meta": base_meta + list(extra) + code}, open(out / f"{name}.json", "w"))

    S = D["summary"]; mets = ["detected", "tier2", "tier1", "xray", "redshift", "vhe", "optical_early", "optical_wide", "short"]
    rows = []
    for a, s in S.items():
        r = {"arch": SHORT.get(a, a), "arch_full": a}
        for m in mets:
            key = "sgrb" if m == "short" else m
            r[f"{key}_p10"], r[f"{key}_p50"], r[f"{key}_p90"] = s[m]
        r["lat_med_s"] = s["lat_med"][1]; r["r90_med_arcmin"] = s["r90_med"][1]; r["f_lat30"] = s["f_lat30"][1]
        r["P_R01"], r["P_R02"], r["P_both"] = s["P_R01"], s["P_R02"], s["P_both"]
        rows.append(r)
    put("arch_summary", rows, [{"label": "Requirements", "value": "R-01 >= 72/yr (r90 <= 16.7', <= 15 min); R-02 >= 60/yr (<= 2 deg, <= 60 s)"}])
    put("mc_draws", [{"arch": SHORT.get(a, a), "draw": i, "tier2": d[0], "tier1": d[1], "redshift": d[2]}
                     for a, s in S.items() for i, d in enumerate(s["draws"])])
    rows = []
    for a, cd in D["cdf"].items():
        for q, r90, lat in zip(cd["q"], cd["r90_deg"] or [None] * len(cd["q"]), cd["lat_s"] or [None] * len(cd["q"])):
            rows.append({"arch": SHORT.get(a, a), "q": q, "r90_deg": r90, "lat_s": lat})
    put("cdf", rows)
    put("validation", [{"check": k, "model": v["model"], "published": str(v["published"])} for k, v in D["validation"].items()],
        [{"label": "References", "value": "SVOM latency/coverage: SVOM GCN & mission papers; Fermi SAA ~14.6-17 % (arXiv:0906.0991, 1209.4000); GBM ~240 GRB/yr (Fermi SSC)"}])
    E = D["engineering"]
    put("saa_orbit", [{"h_km": h, "inc_deg": inc, "saa_frac": E["saa"]["frac"][i][j]}
                      for i, h in enumerate(E["saa"]["h"]) for j, inc in enumerate(E["saa"]["inc"])],
        [{"label": "Model", "value": "IGRF-14 (2025.0) |B| < 22,200 nT in South Atlantic sector (MATLAB suite rule)"}])
    m = E["saa_map_535"]
    put("saa_map", [{"lat": la, "lon": lo, "saa": m["mask"][i][j], "B_uT": m["B"][i][j]}
                    for i, la in enumerate(m["lat"]) for j, lo in enumerate(m["lon"])])
    names = {}
    gs = HERE / "data" / "inputs" / "ground_stations.csv"
    if gs.exists():
        for ln in gs.read_text(encoding="utf-8").splitlines()[1:]:
            f = ln.split(",")
            if len(f) >= 4 and f[0] == "vhf":
                names[(round(float(f[2]), 2), round(float(f[3]), 2))] = f[1].replace("VHF-", "VHF ")
    put("vhf_stations", [{"lat": a_, "lon": b_, "name": names.get((round(a_, 2), round(b_, 2)), f"VHF station {k + 1}")}
                         for k, (a_, b_) in enumerate(E["vhf_stations"])],
        [{"label": "Input", "value": "ground_stations.csv (Python GRB_Mission_Simulation suite, 47 SVOM-heritage VHF stations)"}])
    put("link_budget", [{k: v for k, v in r.items()} for r in E["vhf_link"]])
    sw = D["sweeps"]
    put("sweep_mask", [{"H_mm": H, "area_cm2": A, "tier2": sw["mask"]["tier2"][i][j], "mass_kg": sw["mask"]["mass_kg"][j],
                        "omega_sr": sw["mask"]["omega"][i]} for i, H in enumerate(sw["mask"]["H"]) for j, A in enumerate(sw["mask"]["areas"])])
    put("sweep_orbit", [{"h_km": h, "inc_deg": inc, "tier2": sw["orbit"]["tier2"][i][j], "lat_med_s": sw["orbit"]["lat_med"][i][j]}
                        for i, h in enumerate(sw["orbit"]["h"]) for j, inc in enumerate(sw["orbit"]["inc"])])
    put("sweep_timing", [{"sig_ms": s_, "N": N, "tier2": sw["timing"]["tier2"][i][j], "tier1": sw["timing"]["tier1"][i][j]}
                         for i, s_ in enumerate(sw["timing"]["sig_ms"]) for j, N in enumerate(sw["timing"]["N"])])
    put("sensitivity", [{"case": k, "param": p, "rho": r} for k, v in D["sensitivity"].items() for p, r in v.items()])
    put("run_info", [{"key": "mode", "value": D["meta"]["mode"]}, {"key": "generated", "value": D["meta"]["generated"]},
                     {"key": "draws", "value": D["meta"]["draws"]}, {"key": "years", "value": D["meta"]["years"]}]
        + [{"key": f"data_{k}", "value": "yes" if v else "no"} for k, v in D["meta"]["data_present"].items()])
    if "arch_matrix" in D:
        put("arch_matrix", D["arch_matrix"]["rows"], [{"label": "Input", "value": f"Greiner GRB table, years {D['arch_matrix']['years']}"}])
    if "facilities" in D:
        put("facilities", D["facilities"], [{"label": "Input", "value": f"GCN Circulars archive ({D.get('gcn_n')} circulars) x GRBweb T0"}])
    if "population" in D:
        P = D["population"]
        put("population", [{"log_pflux": (P["log_pflux_edges"][i] + P["log_pflux_edges"][i + 1]) / 2, "n": n}
                           for i, n in enumerate(P["log_pflux_hist"])], [{"label": "Info", "value": json.dumps(P["info"])}])
    print("wrote", sorted(f.name for f in out.glob("*.json")))


if __name__ == "__main__":
    main(*sys.argv[1:3])
