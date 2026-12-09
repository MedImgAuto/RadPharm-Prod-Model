# Radiopharmaceutical Batch Activity Demand Estimator & DES Simulation Demo

Browser-based companion tools for our study ***“A prediction model for radiopharmaceutical batch activity demand: Development, validation and discrete-event simulation”***.

- **Batch Activity Demand Calculator (`calculator.html` / `index.html`):** https://wzx.mengxiangxi.info/
- **Two-Stage Discrete-Event Simulation Demo (`simulation.html`):** https://wzx.mengxiangxi.info/simulation.html

No installation, no build step, and no backend server are required: each page is a self-contained single HTML file (interface, decay physics, calibration/simulation curves, and SVG visualizations) that runs entirely in the browser and works offline.

---

## 1. Batch Activity Demand Calculator (`calculator.html`)

For a single radiopharmaceutical loading batch (e.g., $^{18}\mathrm{F}$-FDG), the calculator recommends the total activity to load at reference time $t_0$:

```
recommended loading = ε̄(0) + η₀ × base estimate
```

where the **base estimate** $\sum_{i=1}^{N} \hat{Q}_{p,s}^{i}(0)$ is the sum of per-patient prescribed activities decay-corrected back to the loading time $t_0$ via $e^{\lambda t_i}$, $\eta_0$ is the calibrated base safety factor, and $\bar{\varepsilon}(0)$ is the mean batch quality-control (QC) loss.

### Estimation Strategies (A–D)

Four estimation strategies are provided according to the information available prior to batch loading:

| Strategy | Required Inputs | Method & Typical Use Case |
| :--- | :--- | :--- |
| **A · Precise** | Per-patient injection time + body weight (kg) | Uses exact $t_i$ and weight-based dose ($c \times w_i$); full schedule and weights known in advance |
| **B · Mean activity** | Per-patient injection time | Uses exact $t_i$ and cohort mean dose $\bar{Q}_p$; appointment times known, patient weights unmeasured |
| **C · Mean timing** | Per-patient body weight (kg) + total duration $T$ | Uses weight-based dose and an evenly spaced time grid over $[0, T]$; weights known, exact timing approximated |
| **D · Rough estimate** | Patient count $N$ + total duration $T$ | Uses cohort mean dose $\bar{Q}_p$ and an evenly spaced time grid over $[0, T]$; census-only planning |

### Key Features

- **CSV Template & File Upload (Strategies A–C)** — Download ready-to-fill CSV templates (`Strategy_A_template.csv`, `Strategy_B_template.csv`, `Strategy_C_template.csv`), upload `.csv`/`.txt` files, drag-and-drop files onto the input box, or paste multi-column tables directly from Excel (header rows are detected and skipped automatically).
- **Coverage Target Calibration** — Switch between **99%** (primary analysis: $\eta_{0,A\text{–}D} = 1.00, 1.07, 1.15, 1.22$), **95%** (sensitivity analysis: $\eta_{0,A\text{–}D} = 1.00, 1.06, 1.12, 1.13$), or any **custom target (50%–100%)**. The built-in $\eta_0$ is automatically searched as the smallest factor achieving the target coverage across the calibration cohort ($K = 138$ batches).
- **Interactive Trade-Off Curve** — Displays median relative residual (%, upper panel, left axis) and uncovered batches ($n$, lower panel, right axis) across $\eta_0 \in [1.00, 2.00]$ alongside calibration ($K = 138$) and temporal validation ($n = 52$) performance. Click anywhere on the curve to test a custom $\eta_0$.
- **Per-Patient Decay Table & Export** — Lists each patient's scheduled/planned time, injected dose, decay multiplier $e^{\lambda t_i}$, and loading-time equivalent activity, with one-click summary copy and CSV export.
- **Flexible Nuclides & Units** — Supports $^{18}\mathrm{F}$, $^{68}\mathrm{Ga}$, $^{11}\mathrm{C}$, $^{99\mathrm{m}}\mathrm{Tc}$, $^{177}\mathrm{Lu}$, and 30+ preset radionuclides (or custom half-life) across `mCi`, `MBq`, `GBq`, `Bq`, `kBq`, `TBq`, `μCi`, and `Ci`.

---

## 2. Two-Stage Discrete-Event Simulation Demo (`simulation.html`)

An interactive plan-versus-execution simulator that illustrates how random patient arrival deviations and injection service duration fluctuations propagate through a single-station queue and amplify batch activity demand via radioactive decay.

### Workflow & Interactive Controls

1. **Batch Parameters & Sampling Distributions (Stage 1)**
   - **Patient Count ($N$) & Planned Interval ($\bar{\tau}$):** Sampled from historical empirical pools ($N \in [21, 40]$, $\bar{\tau} = 12.0\ \mathrm{min}$) or customized interactively, with live visualization of sex-stratified body-weight distributions ($n = 5,057$ historical pool vs. current sampled batch).
   - **Arrival Punctuality ($\beta$):** Adjust $\beta \in [3.0, 8.0]$ (step $0.5$) in the arrival deviation model $\delta_i = -30 + 90 X_i$, $X_i \sim \mathrm{Beta}(\alpha=2, \beta)$. As $\beta$ increases from $3.0$ to $8.0$, the late-arrival probability $P(\delta > 0)$ drops from $59.3\%$ to $14.3\%$ and the 5,000-batch median injection delay drops from $23.6\ \mathrm{min}$ to $5.7\ \mathrm{min}$.
2. **Pre-Loading Activity Setup & Dynamic $\beta$ Trade-Off Curve (Stage 2)**
   - **Dynamic Safety Factor Calibration:** Adjusting $\beta$ automatically updates the 5,000-batch Monte Carlo trade-off curve and the recommended execution safety factor $\eta_s$ (e.g., from $\eta_s = 1.76$ at $\beta = 3.0$ to $\eta_s = 1.66$ at standard $\beta = 5.0$, and $\eta_s = 1.60$ at $\beta = 8.0$ under a 99% coverage target).
   - **Custom Loading Exploration:** Click anywhere on the 5,000-batch trade-off curve, edit $\eta$ or loaded activity directly, or compare the recommended margin against an unbuffered on-time plan ($\eta = 1.00$).
3. **Animated Clinical Scene & Per-Patient Gantt Chart**
   - **Clinical Scene:** Tracks pending arrivals (highlighting overdue patients), waiting-room queue (prioritized by planned order), active injection progress, a 4-row completed patient grid (up to 40 patients in execution order; if the vial runs out, subsequent patients continue executing with red shortfall badges), and a live vial activity gauge showing both real-time remaining activity and its value calibrated to $t_0$ (`07:30`).
   - **Plan-vs-Actual Gantt Chart:** Compares each patient's planned time, actual arrival, waiting line, and actual injection bar with per-patient delay annotations.
   - **Batch Execution Summary:** Revealed upon batch completion, comparing actual execution demand against the on-time plan, loaded activity versus actual demand at $t_0$, and final remaining vial activity at finish (with decay-corrected activity at $t_0$).

---

## Repository Layout

```text
calculator.html       Online batch activity demand calculator (Strategies A–D)
simulation.html       Interactive two-stage discrete-event simulation demo
build_web_data.py     (Optional build script) Serializes study summary tables into the HTML files
CNAME                 GitHub Pages custom domain configuration
README.md             Documentation
```

> **Note on GitHub Pages deployment:** If deploying to the root of a GitHub Pages domain (such as `https://wzx.mengxiangxi.info/`), you can either keep a copy of `calculator.html` named `index.html` or rename `calculator.html` to `index.html` so the root URL `/` loads the calculator directly while `/simulation.html` loads the simulation demo.

Each HTML file contains an embedded data block between `/* >>>WEB_DATA */` and `/* <<<WEB_DATA */` holding only aggregate curves and anonymized empirical distribution pools (no patient-identifiable records):
- **Calibration & validation trade-off curves (`calculator.html`):** Median relative residual (%) and uncovered batch counts across $\eta_0 \in [1.00, 2.00]$ for Strategies A–D ($K = 138$ calibration batches, $n = 52$ validation batches) and frozen calibration constants ($c = 4.07\ \mathrm{MBq/kg}$, $\bar{Q}_p = 269.29\ \mathrm{MBq}$, $\bar{\varepsilon}(0) = 105.38\ \mathrm{MBq}$, $T_{1/2} = 109.77\ \mathrm{min}$).
- **DES empirical pools & $\beta$-sensitivity trade-off curves (`simulation.html`):** Sex-stratified 201-point body-weight quantile tables and histogram bins ($n = 5,057$), batch size pool ($29$ batches), service duration pool ($400$ injections), dose bias pool ($504$ injections), QC loss pool ($158$ batches), and 5,000-batch trade-off curves across all 11 levels of $\beta \in [3.0, 8.0]$.

## Implementation Notes

- **Zero dependencies:** Vanilla JavaScript (ES5 IIFE) and hand-crafted inline SVG charts; no external CSS/JS libraries, fonts, or network requests.
- **Privacy & client-side execution:** All calculations and CSV file parsing occur locally in the browser (`FileReader`); no data is transmitted over the network.
- **Responsive layout:** Adapts from desktop two-column layouts down to tablet and mobile screens.

## Disclaimer

These tools are provided for academic research, workflow illustration, and estimation reference only, and do not constitute medical advice. Actual radiopharmaceutical ordering and loading must follow your institution's clinical protocols and physician prescriptions.
