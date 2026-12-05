# grbsim v2 — GRB Alert Mission Simulator & Mission-Control Dashboard

**A stakeholder-driven Monte Carlo simulator for a gamma-ray-burst (GRB) alert mission, plus a real-time mission-control dashboard.** The simulator asks how many *useful* alerts each candidate space architecture would deliver to the scientists who act on them. The dashboard shows the space observatories, the ground telescopes, the alert network and the simulated spacecraft on a live 3D Earth.

> Course project: *Space Mission Design*, TUM, Winter 2026/27.
> Mission phase: System Requirements Review (SRR): architecture trade and requirement verification by simulation.

![Mission-control overview](docs/screenshots/01_overview_globe.png)

---

## Contents

1. [Mission objective](#1-mission-objective)
2. [What the simulation is for](#2-what-the-simulation-is-for)
3. [Requirements under test](#3-requirements-under-test)
4. [Architectures compared](#4-architectures-compared)
5. [Stakeholders and the follow-up chain](#5-stakeholders-and-the-follow-up-chain)
6. [Simulation method](#6-simulation-method)
7. [Results](#7-results)
8. [Validation](#8-validation)
9. [Mission-control dashboard](#9-mission-control-dashboard)
10. [Quick start](#10-quick-start)
11. [Repository layout](#11-repository-layout)
12. [Data sources](#12-data-sources)
13. [Limitations](#13-limitations)
14. [Changes from v1](#14-changes-from-v1)

---

## 1. Mission objective

Gamma-ray bursts are the brightest explosions in the Universe. A GRB's prompt gamma-ray flash lasts from milliseconds to minutes. Its fading afterglow, seen in X-rays, optical and radio light and at very high energies, is where most of the science is: redshift and distance, jet physics, the host galaxy, links to gravitational waves and neutrinos. **The afterglow fades fast, so its science depends on how quickly and how precisely the burst's position reaches other telescopes.**

The mission's objective is to **detect GRBs, localise them on board, and send each position to the world's follow-up facilities within seconds to minutes.** The position must be good enough that an X-ray telescope, a robotic optical telescope or a Cherenkov telescope can put the burst in its field of view on the first pointing.

A GRB alert mission is therefore judged by the alerts it delivers, not by how many bursts it detects. **An alert counts only if it is both early enough and accurate enough for the stakeholder receiving it.**

## 2. What the simulation is for

grbsim v2 answers the design questions of the SRR with numbers that carry uncertainty bounds:

| Question | How the simulator answers it |
|---|---|
| Does the baseline design meet the alert requirements R-01 and R-02? | Monte Carlo yields per year, with the probability of meeting each requirement |
| Which architecture (imager, timing constellation, count-rate ratios, hybrid) is best? | The same burst sky, orbit and alert network replayed through every architecture |
| How much does each stakeholder get (X-ray, redshift, optical, VHE)? | The full follow-up chain is simulated burst by burst |
| Which orbit (altitude, inclination)? | Sweeps covering SAA dead time, Earth occultation and VHF ground-station contacts |
| How large a detector, and how much mass? | Coded-mask area and height sweep, with the payload mass anchored on ECLAIRs |
| Which uncertain inputs drive the answer? | Spearman sensitivity of the yield to each sampled input |
| Is the model credible? | Checks against Fermi, Swift and SVOM flight values |

## 3. Requirements under test

| ID | Requirement | Threshold |
|---|---|---|
| **R-01** | Refined alerts: 90% error radius **≤ 16.7′**, delivered **≤ 15 min** after trigger | **≥ 72 per year** |
| **R-02** | Rapid alerts: 90% error radius **≤ 2°**, delivered **≤ 60 s** after trigger | **≥ 60 per year** |

16.7′ is set by the Einstein Probe FXT field of view. A 2° error radius can be covered by a CTAO-LST tiling or a wide-field optical survey. Both thresholds come from the team's SRR requirement analysis.

## 4. Architectures compared

| Label | Architecture | Localisation | Alert route |
|---|---|---|---|
| **A1** | Coded-mask imager (baseline): 1024 cm², ECLAIRs-class, 535 km × 28.5° | Coded-mask PSF, arcmin | 47-station VHF network (SVOM heritage) |
| A1-Ir | Same imager | same | Iridium SBD relay |
| A2-gnd | Timing constellation: 12 small detectors in 3 planes | Arrival-time triangulation (Fisher matrix) | Ground stations |
| A2-ISL | Timing constellation | same | Inter-satellite links |
| A3 | Count-rate ratios: scintillator array | Rate-ratio method, degrees | VHF |
| A4 | Hybrid: A1 imager plus a ratio all-sky monitor | Best of both | VHF |

## 5. Stakeholders and the follow-up chain

Every simulated alert is passed through the real follow-up chain. For each burst the simulator checks whether a facility can still act on the alert in time, which turns raw alerts into *stakeholder yields*:

```mermaid
flowchart LR
  GRB[GRB prompt emission] --> SC[Spacecraft trigger<br/>+ on-board localisation]
  SC -->|VHF network / Iridium / ISL| GCN[NASA GCN<br/>alert distribution]
  GCN --> XR[Einstein Probe FXT<br/>X-ray afterglow &lt;15 min]
  GCN --> RO[Robotic optical<br/>early afterglow]
  GCN --> WF[Wide-field optical<br/>2° tiling]
  GCN --> VHE[CTAO-LST La Palma<br/>VHE, night and zenith]
  XR --> Z[VLT / X-shooter etc.<br/>redshift]
  RO --> Z
```

| Stakeholder | What they need | Simulated output |
|---|---|---|
| X-ray community (EP-FXT, Swift-XRT) | ≤ 16.7′ within 15 min | X-ray afterglow refinements per year |
| Redshift teams (VLT, GTC, Keck) | Arcsecond X-ray or optical position | Redshifts per year |
| Robotic optical (LCO, Liverpool, MASTER, GOTO…) | ≤ 10′ within minutes, dark sky | Early optical afterglows |
| Wide-field optical (ZTF, ATLAS, Rubin) | ≤ 3.6° | Wide-field detections |
| VHE gamma-ray (CTAO-LST) | ≤ 2.25° in ≤ 60 s, night, zenith ≤ 50° | VHE detections |
| Multi-messenger (LIGO/Virgo/KAGRA, IceCube) | Short GRBs, fast and public | Short-GRB alerts |
| Agencies and operations (ESA, DLR, CNES, CAS, NASA) | A feasible, verified design | Requirement compliance, mass, link margin |

## 6. Simulation method

```mermaid
flowchart TB
  A[Burst sky<br/>real GBM + BAT3 replay<br/>or synthetic logN-logS] --> B[Orbit phase per burst<br/>GMST + Sun at real UTC]
  B --> C[Earth occultation<br/>IGRF-14 SAA blanking<br/>ops duty]
  C --> D[Instrument response<br/>spectrum folded into band<br/>SNR, trigger, r90]
  D --> E[Alert chain<br/>47 VHF stations, link budget<br/>or Iridium / ISL]
  E --> F[Follow-up layer<br/>night, zenith, Sun, field of view,<br/>reaction times]
  F --> G[Yields per stakeholder<br/>per year]
  G --> H[Monte Carlo over<br/>10 uncertain inputs]
```

1. **Population.** In *real* mode each Fermi GBM burst is replayed at its own time, sky position, T90, peak flux and best-fit spectrum.
   - Each burst is weighted by 1/(T_GBM · η_GBM), with η = 0.85 SAA-free duty × 0.65 unocculted sky, which turns the detected set into an all-sky rate.
   - Swift BAT3 bursts fainter than GBM's completeness limit fill in the faint, soft end.
   - In *synthetic* mode a logN-logS population is calibrated to ECLAIRs' measured rate.
2. **Instrument.**
   - The spectrum is folded into each design's band to give a 1-s-equivalent flux.
   - From that flux the model computes the SNR, applies the trigger (short bursts use max(F₁.₀₂₄, F₆₄·√0.064)), and derives the 90% error radius r90 from the coded-mask PSF, the rate ratios or the timing triangulation.
3. **Orbit and environment.**
   - A circular orbit with J2 drift, evaluated at the burst's real UTC time.
   - Earth occultation.
   - **SAA blanking**: the trigger is off wherever the IGRF-14 field strength at orbit altitude is below 22 200 nT in the South Atlantic sector.
4. **Alert chain.**
   - Real contact geometry with the 47 VHF stations (5° elevation mask).
   - Packet time from the link budget: 128 B × 2 at 600 bit/s = 3.41 s.
   - Or an Iridium relay (availability 0.992, log-normal acquisition), or inter-satellite links.
5. **Follow-up.**
   - Real night, zenith and Sun geometry at La Palma and the optical sites.
   - X-ray detection probability and redshift fraction from Greiner's table.
   - Reaction times from GCN Circulars (when the real data are present).
6. **Uncertainty.** Each Monte Carlo draw resamples 10 uncertain inputs and bootstraps the catalogue:

   | Input | Range | Meaning |
   |---|---|---|
   | `alpha` | 1.0 to 1.5 | logN-logS slope |
   | `N_cal` | 40 to 52 /yr | ECLAIRs rate calibration |
   | `opt_mu` | 21.0 to 22.7 mag | Optical afterglow brightness |
   | `p_accept_x` | 0.3 to 0.7 | EP-FXT ToO acceptance |
   | `p_z` | 0.30 to 0.45 | Redshift success fraction |
   | `B_int` | 1.0 to 2.0 | Internal background |
   | `vhe_y_swift` | 0.02 to 0.06 | VHE detectability |
   | `sig_t8_ms` | 0.1 to 1.0 ms | Timing accuracy (A2) |
   | `kappa` | 0.84 to 1.5 | Coded-mask PSF factor |
   | `ops_duty` | 0.80 to 0.95 | Operations duty cycle |

## 7. Results

Run `python run_v2.py --draws 26 --years 4` (synthetic burst sky; generated 2026-12-05 11:35 UTC). The values are medians over the draws, with 10th–90th percentiles in brackets.

| Architecture | R-01 alerts/yr | R-02 alerts/yr | Redshifts/yr | Median latency (s) | Median r90 (′) | P(R-01) | P(R-02) | P(both) |
|---|---|---|---|---|---|---|---|---|
| **A1 Coded-mask imager** | **74.8** (66–84) | **69.4** (62–79) | 14.1 | 8.4 | 7.7 | 65% | 92% | 65% |
| A1 Coded-mask + Iridium | 74.1 (66–83) | 72.2 (64–81) | 12.9 | 20.8 | 7.7 | 62% | 96% | 62% |
| A2 Timing constellation (ground) | 109.0 (47–271) | 0.0 | 43.9 | 120.0 | 62.5 | 73% | 0% | 0% |
| A2 Timing constellation (ISL) | 109.0 (47–271) | 459.5 (315–640) | 43.9 | 60.0 | 62.5 | 73% | 100% | 73% |
| A3 Count-rate ratios | 0.0 | 0.0 | 0.2 | 8.4 | 419.4 | 0% | 0% | 0% |
| A4 Hybrid imager + ratio monitor | 74.8 (66–84) | 69.4 (62–79) | 13.5 | 8.4 | 7.7 | 65% | 92% | 65% |

Baseline A1, median yields per year at each stakeholder:

| Detected | R-01 | R-02 | X-ray refinements | Redshifts | Early optical | Wide-field optical | Short GRBs | VHE |
|---|---|---|---|---|---|---|---|---|
| 74.8 | 74.8 | 69.4 | 35.6 | 14.1 | 11.6 | 6.0 | 7.1 | 2.0 |

### Key findings

1. **The A1 imager meets both requirements at the median, but R-01 has little margin.**
   - R-01: 74.8 per year against 72 required. Only 65% of draws comply.
   - R-02: 69.4 per year against 60 required, with 92% of draws complying.
   - R-01 is therefore the design driver.
2. **The rate normalisation and the duty cycle dominate the uncertainty** (Spearman ρ = 0.61 for `N_cal` and 0.51 for `ops_duty`). The hardware parameters matter much less. Operations planning and better knowledge of the GRB rate improve the margin more than the instrument does.
3. **The Iridium relay makes R-02 more robust (96% vs 92%) but slows alerts**: median latency rises from 8.4 s to 20.8 s. It is a backup route, not a replacement for the VHF network.
4. **The timing constellation is only viable with inter-satellite links.**
   - Routed to the ground, its median latency (120 s) fails R-02 completely.
   - With inter-satellite links it has the best P(both) (73%), but its R-01 spread (47–271 per year) is the widest of all the designs. Clock and timing accuracy (`sig_t8_ms`) are the risk.
5. **Count-rate ratios alone cannot localise well enough** for either requirement (median r90 about 7°). A ratio monitor adds nothing to the requirements when hybridised with the imager (A4 = A1). Its value is only in all-sky detection.
6. **Detector design.** At a mask height of 500 mm, 1024 cm² gives about 75 R-01 alerts per year for an 89.6 kg payload. Lowering the mask to 350 mm widens the field of view and raises the yield to about 96 per year at the same mass. That makes the mask height the cheapest lever on the R-01 margin.
7. **Orbit.**
   - At 535 km × 28.5° the spacecraft spends **13.9% of its time in the SAA**, with the trigger off.
   - The R-01 yield is nearly flat with inclination up to 28.5°.
   - It falls by about 5 alerts per year going from 450 km to 650 km.
   - At 40° inclination the median VHF latency rises (15–33 s) as the ground track leaves the station belt.

| | |
|---|---|
| ![Yields](docs/screenshots/05_yields.png) | ![Requirements](docs/screenshots/06_requirements.png) |
| ![Latency and localisation](docs/screenshots/07_latency_localisation.png) | ![Orbit and SAA](docs/screenshots/08_orbit_saa.png) |

![Design sweeps](docs/screenshots/09_design_sweeps.png)

## 8. Validation

The engineering models are checked against flight values before any architecture is run:

| Check | Model | Published |
|---|---|---|
| Fermi time in SAA | 15.0% | 14.6–17% (Fermi/LAT team) |
| Swift time in SAA | 15.9% | 9–15% (MATLAB suite check) |
| SVOM median VHF alert latency | 8.4 s | 8.9 s |
| SVOM alerts within 30 s | 71.5% | 62.8% |
| ECLAIRs GRB rate | 48.2 /yr | 40–52 /yr (SVOM first year) |
| GBM-like GRB rate | 252.5 /yr | 240 /yr |
| SVOM VHF instantaneous coverage | 95.1% | ~93% (SVOM VHF design) |

**VHF link budget** (137.5 MHz, 600 bit/s, EIRP 0 dBW, G/T −17 dB/K, Eb/N0 required 9.6 dB): the margin at 5° elevation is **+29.8 dB at 535 km**. It closes at every altitude from 400 km to 650 km.

![Validation and link budget](docs/screenshots/10_validation_link.png)

## 9. Mission-control dashboard

`python serve_dashboard.py` opens a local mission-control page (`dashboard/mission_control.html`) at <http://localhost:8765>. It connects three things:

- **The real sky now.** Twelve space observatories are propagated with SGP4 from live CelesTrak orbital elements and updated every second: SVOM, Einstein Probe, Fermi, ISS (MAXI/CALET), NuSTAR, AstroSat, Insight-HXMT, IXPE, XRISM, INTEGRAL, XMM-Newton and Chandra.
- **The mission's ground layer.**
  - 12 stakeholders: TUM, MPE, ESO, ESA ESOC/ESTEC, DLR, NASA GSFC/GCN, Swift MOC, CNES, CAS NSSC, CTAO, CSG Kourou.
  - 30 observatory sites with 49 facilities: optical/NIR, VHE gamma-ray, radio, GW and neutrino.
  - The 47 VHF alert stations.
- **The simulator.** The analytics panels read `dashboard_data/` and reload by themselves when a new run finishes. **Run simulation** starts `run_v2.py` and `export_dashboard.py` from the browser.

### Reading the globe

| Colour / symbol | Meaning |
|---|---|
| **Red shaded region** | **South Atlantic Anomaly (SAA).** Where the geomagnetic field at 535 km is weak (IGRF-14, \|B\| < 22 200 nT), trapped protons hit the detector. The simulator switches the trigger off inside it, so no GRBs are detected or alerted there. It is the simulator's own SAA mask, not a decoration. |
| Red line and red circle | A1 spacecraft (simulated): solid = next orbit, dashed = last half orbit, circle = the footprint it can see |
| Green lines from A1 | Live VHF contacts: stations seeing A1 above 5° elevation, so an alert would be downlinked now |
| Dark area | Night side; the yellow dot is the subsolar point |
| White satellites | Real observatories at their current positions (live orbital elements) |
| Squares / triangles / diamonds | Stakeholders / ground observatories (colour = type) / VHF stations |

The right-hand panel shows the A1 state (VHF contact, inside the SAA or not, eclipse) and a live event log of AOS/LOS, SAA entry/exit and sunrise/eclipse. Clicking any site shows its instruments, the local sun altitude (night or day) and whether A1 is currently above its horizon.

| Map view with ground tracks | A1 followed, VHF coverage circles on |
|---|---|
| ![Map](docs/screenshots/02_map_view.png) | ![VHF coverage](docs/screenshots/03_vhf_coverage_a1.png) |

![Site selection: La Palma](docs/screenshots/04_site_selection.png)

### URL options

You can link straight to any view, for example `http://localhost:8765/?view=map&tab=orbit`:

| Option | Effect |
|---|---|
| `view=globe\|map` | Projection |
| `tab=yields\|req\|lat\|orbit\|design\|valid` | Analytics tab |
| `select=<name>` | Select an asset, for example `select=SVOM` |
| `follow=1`, `tracks=1`, `spin=0` | Follow A1, draw all ground tracks, stop the rotation |
| `layers=vhfcov` | Switch on extra layers |
| `lon=`, `lat=`, `zoom=` | Initial view |
| `only=analytics` | Analytics only (used for the report screenshots) |

## 10. Quick start

Requirements: Python ≥ 3.10, `numpy`, `pandas`. The dashboard needs a modern browser and internet access for jsDelivr (d3, satellite.js, coastlines) and CelesTrak (orbital elements).

```bash
pip install numpy pandas

# 1. (optional, once) download the public GRB catalogues, ~40 MB -> data/raw/; enables "real" mode
python fetch_real_data.py

# 2. run the simulator (about 13 min for 24 draws x 4 yr on a laptop)
python run_v2.py --draws 24 --years 4        # add --synthetic to force the synthetic sky

# 3. export the datasets the dashboard reads
python export_dashboard.py results dashboard_data

# 4. start mission control (opens http://localhost:8765)
python serve_dashboard.py
```

Server API (stdlib only, port 8765):

| Endpoint | Purpose |
|---|---|
| `GET /api/status` | Run state plus the `generated` stamp of the current datasets |
| `GET /api/tle` | Live orbital elements, cached 6 h in `dashboard_data/tle_cache.json` |
| `POST /api/run` `{"draws":24,"years":4,"synthetic":false}` | Starts a simulation run in the background |

## 11. Repository layout

```
grbsim_v2/
├── run_v2.py                 # driver: validation -> real-data analyses -> Monte Carlo -> sweeps -> results/
├── export_dashboard.py       # results/dashboard_data.json -> dashboard_data/*.json ({rows, meta})
├── serve_dashboard.py        # local server: static files, /api/status, /api/tle, /api/run
├── fetch_real_data.py        # downloads Fermi GBM, Swift BAT3, GRBweb, GCN, Greiner (stdlib)
├── grbsim/
│   ├── core.py               # bursts, orbit, SAA, instruments, alert chain, follow-up, simulate()
│   ├── engineering.py        # GMST/Sun, IGRF-14, VHF network + link budget, Iridium, eclipse, mass
│   └── realdata/             # catalogue parsers and calibration (population, GCN response, Greiner)
├── data/inputs/              # IGRF-14 coefficients, 47 VHF + 5 TT&C stations, ECLAIRs public events
├── results/                  # summary.json, montecarlo*.csv, validation.json, dashboard_data.json
├── dashboard_data/           # datasets read by the dashboard (regenerated by export_dashboard.py)
├── dashboard/
│   ├── mission_control.html  # the mission-control dashboard (globe + analytics)
│   └── index.html            # earlier analysis page (artifact format)
└── docs/screenshots/         # images used in this README
```

## 12. Data sources

| Data | Content | Source | Used for |
|---|---|---|---|
| Fermi GBM burst catalogue | about 240 GRB/yr: T0, position, T90, peak flux, fluence, spectral fits (Poolakkil et al. 2021) | HEASARC `fermigbrst` | Bright population and spectra |
| Swift BAT3 + Swift GRB table | Positions, XRT detection, redshift (Lien et al. 2016) | HEASARC `batgrbcat`, `swiftgrb` | Faint and soft population |
| GRBweb (IceCube) | Merged per-burst T0 | grbweb_summary.txt | GCN timing |
| GCN Circulars | Every follow-up report | gcn_circulars.json.tar.gz | Facility response times |
| Greiner GRB table | X/O/R afterglow flags, z | greiner_grbgen.html | p_xdet, p_z calibration |
| IGRF-14 (2025.0) | Geomagnetic field coefficients | data/inputs/igrf14_2025.txt | SAA |
| SVOM VHF network | 47 station positions | data/inputs/ground_stations.csv | Alert latency and coverage |
| CelesTrak GP | Current orbital elements | celestrak.org | Live dashboard orbits |

## 13. Limitations

- **The results above use the synthetic burst sky** because the public catalogues were not downloaded. Run `fetch_real_data.py` to switch to real-catalogue replay. That also makes the ECLAIRs rate an independent check instead of a calibration.
- GBM spectral fits are missing for some bursts. The fallback is a Comptonized spectrum (α = −1; Epeak 200 keV for long bursts, 500 keV for short), and the run reports how many bursts use it.
- Coded-mask PSF, background and trigger gain are parametric and were calibrated on ECLAIRs and SVOM. A full shadowgram reconstruction (`shadow.py` in the Python suite) could replace `CodedMask.r90`.
- GCN report latency is an upper bound on the facilities' response times.
- The payload mass scaling has a single flight anchor (±30% away from 1024 cm²).
- **Dashboard.**
  - The A1 spacecraft has the design altitude and inclination, but its position along the orbit is notional.
  - Swift is not drawn when CelesTrak has no current elements for it.
  - The SAA overlay is the simulator's 535 km mask, also shown for the other spacecraft as a guide.

## 14. Changes from v1

| Item | v1 | v2 |
|---|---|---|
| Burst sky | Synthetic logN-logS | **Real GBM + BAT3 replay** (synthetic fallback) |
| SAA | Ellipse | **IGRF-14 field, 22 200 nT rule** (Fermi 15% reproduced) |
| Alert network | Idealised equatorial ring | **47 real SVOM VHF stations**, 5° mask |
| Alert link | 1.7 s fixed | **Link budget**: 3.41 s packet, margin per altitude |
| Relay option | None | **Iridium SBD** |
| Time and geometry | Idealised | **GMST and Sun ephemeris at real UTC** |
| Follow-up parameters | Literature priors | **Calibrated from Greiner and GCN** when present |
| Payload mass | Linear in area | **ECLAIRs-anchored** (1024 cm² → 89.6 kg) |
| Output | PNG figures | **Live mission-control dashboard** plus JSON and CSV |

grbsim v2 merges the team's earlier tools: grbsim v1 (follow-up layer, R-01/R-02), the MATLAB v2.0 suite (IGRF-14 SAA rule, VHF link budget, Iridium relay) and the Python GRB_Mission_Simulation suite (47-station VHF network, ECLAIRs public events).

---

*Model references in the code: Fermi SAA fraction (arXiv:0906.0991, arXiv:1209.4000); GBM spectral catalogue (Poolakkil et al. 2021, arXiv:2103.13528); Swift BAT3 (Lien et al. 2016); SVOM VHF latency and ECLAIRs first-year rate (SVOM mission papers and GCN).*
