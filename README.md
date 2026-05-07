# Hantavirus SEIR Model

A deterministic SEIR compartmental model of hantavirus transmission dynamics, parameterised for Seoul orthohantavirus (SEOV)-like epidemiology.  Includes a self-contained Java2D chart renderer and a companion LaTeX preprint.

This repository now also includes a v2 analysis path with:
- stochastic ensemble simulation,
- lagged rainfall covariate support,
- uncertainty interval outputs (P05/P50/P95).

**Author:** Dr. Trevor M. Tomesh — `realdrtt@protonmail.com`

---

## ⚠️ Disclaimer

This is a **preliminary, scenario-based modelling exercise**, not a forecast.  The default parameters assume a worst-case situation in which hantavirus behaved like a directly-transmitted pathogen with sustained human-to-human spread — something that has **not** been observed in current outbreaks.  The model predicts self-limiting dynamics (R₀ ≈ 0.96) and should not be interpreted as a public-health warning.

---

## Files

| Path | Description |
|---|---|
| `src/HantavirusSEIR.java` | Core SEIR model — ODE system, Euler & RK4 integrators, CLI output |
| `src/SEIRGraphicsUtility.java` | Generates PNG charts and a CSV time-series from simulation output |
| `src/SEIRAdvancedAnalysisUtility.java` | Stochastic + climate-lag analysis with quantile outputs |
| `manuscript/Hantavirus_Preliminary_Note.tex` | LaTeX preprint source |
| `manuscript/Hantavirus_Preliminary_Note.pdf` | Compiled PDF of the preprint |
| `output/graphics/` | Generated output charts + CSV |
| `output/analysis/` | Stochastic quantile outputs + uncertainty-band chart |
| `data/rainfall_index.csv` | Example lagged rainfall index file |
| `build/classes/` | Compiled Java class files |

---

## Model Overview

The SEIR system divides the population into four compartments:

```
S → E → I → R
```

| Compartment | Meaning |
|---|---|
| **S** Susceptible | Not yet exposed; can acquire infection |
| **E** Exposed | Infected but not yet infectious (latent period) |
| **I** Infectious | Actively infectious and symptomatic |
| **R** Recovered | Immune; removed from transmission chain |

### Governing ODEs

```
dS/dt = -β·S·I / N
dE/dt =  β·S·I / N  −  σ·E
dI/dt =  σ·E        −  γ·I
dR/dt =  γ·I
```

### Default Parameters

| Symbol | Value | Meaning | Source |
|---|---|---|---|
| β | 0.08 day⁻¹ | Transmission rate | Calibrated: R₀ < 1 |
| σ | 1/18 day⁻¹ | Progression rate (1/incubation period) | Vaheri et al. 2013 |
| γ | 1/12 day⁻¹ | Recovery rate (1/infectious period) | Jonsson et al. 2010 |
| N | 157,000,000 | Population (Japan, primary SEOV country) | — |
| I₀ | 1 | Initial infectious individuals | Seed |
| E₀ | 10 | Initial exposed individuals | Seed |
| dt | 0.1 days | Integration time step | — |
| Horizon | 365 days | Simulation duration | — |

**R₀ = β / γ ≈ 0.96** — below 1, so the model predicts the outbreak self-limits.

---

## Numerical Integration

Two integrators are implemented for comparison:

| Method | Order | Notes |
|---|---|---|
| **Euler** | 1st | Simple, accumulates error. Retained for pedagogical comparison only. |
| **RK4** | 4th | Default. Error scales as O(dt⁴); negligible at dt = 0.1 day. |

RK4 evaluates the ODE derivatives at four points per time step and combines them with weights (1, 2, 2, 1)/6 — much more accurate than Euler for the same computational cost.

---

## Requirements

- Java 17+ (tested on OpenJDK 23)
- No third-party runtime dependencies
- LaTeX compilation: [Tectonic](https://tectonic-typesetting.github.io/) (recommended) or pdflatex + standard packages

---

## Building & Running

### Compile

```bash
mkdir -p build/classes
javac -d build/classes src/HantavirusSEIR.java src/SEIRGraphicsUtility.java
javac -d build/classes src/HantavirusSEIR.java src/SEIRAdvancedAnalysisUtility.java
```

### Run the simulation (prints CSV to stdout)

```bash
java -cp build/classes HantavirusSEIR
```

Sample output:
```
R0 = 0.96
Integrator = RK4
Day, Susceptible, Exposed, Infectious, Recovered
0, 156999989, 10, 1, 0
...
Peak infectious: ~XX people around day YYY
Total recovered at end: ~XX (X.XX% of population)
```

### Generate charts and CSV

```bash
java -cp build/classes SEIRGraphicsUtility
```

This writes four files to `output/graphics/` by default:

| File | Description |
|---|---|
| `seir_compartments.png` | All four compartments on one plot |
| `infectious_incidence.png` | Prevalence (left axis) + daily incidence (right axis) |
| `eir_zoomed.png` | E, I, R only — S removed to show small-count dynamics |
| `seir_timeseries.csv` | Raw daily data (importable into R / Python / Excel) |

#### Optional CLI arguments

```bash
java -cp build/classes SEIRGraphicsUtility [outputDir [days [dt [method]]]]

# Examples:
java -cp build/classes SEIRGraphicsUtility out/ 730 0.05 RK4
java -cp build/classes SEIRGraphicsUtility output/graphics 365 0.1 EULER
```

### Run advanced stochastic + climate analysis (v2)

```bash
java -cp build/classes SEIRAdvancedAnalysisUtility
```

Default arguments:

```text
outputDir = output/analysis
days = 180
runs = 5000
lagDays = 56
climateSensitivity = 0.20
seed = 20260507
rainfallPath = data/rainfall_index.csv
```

Custom run:

```bash
java -cp build/classes SEIRAdvancedAnalysisUtility output/analysis 365 10000 56 0.25 20260507 data/rainfall_index.csv
```

Outputs:

| File | Description |
|---|---|
| `stochastic_infectious_quantiles.csv` | Day-wise P05/P50/P95/mean infectious trajectories |
| `stochastic_infectious_band.png` | Uncertainty band chart (P05-P95), P50 line, deterministic comparators |
| `stochastic_summary.txt` | Fade-out probability + peak/final recovered quantiles |

### Compile the LaTeX preprint

```bash
tectonic manuscript/Hantavirus_Preliminary_Note.tex
```

---

## Output Charts

### `seir_compartments.png`
All four SEIR compartments over 365 days. The Susceptible series dominates the scale; see the zoomed chart for E/I/R detail.

### `infectious_incidence.png`
Dual-axis chart: infectious prevalence (left) overlaid with daily new infections approximated as the day-over-day decrease in S.

### `eir_zoomed.png`
Exposed, Infectious, and Recovered compartments with the Susceptible series removed, allowing the y-axis to scale to the actual epidemic peak.

---

## Modifying Parameters

All epidemiological parameters are defined as constants at the top of `src/HantavirusSEIR.java`:

```java
private static final double BETA  = 0.08;      // transmission rate
private static final double SIGMA = 1.0 / 18;  // 1 / incubation days
private static final double GAMMA = 1.0 / 12;  // 1 / infectious days
private static final long   N     = 157_000_000L;
```

A commented-out higher-transmission scenario (β = 0.30, σ = 1/21, γ = 1/14) is also included in the source for comparison.

## Climate Covariate Notes

`HantavirusSEIR.simulateWithClimate(...)` applies rainfall as a lagged, linear scaling of beta:

```text
beta_eff(day) = max(0, beta0 * (1 + climateSensitivity * rainfallIndex[day - lagDays]))
```

Interpretation:
- `rainfallIndex` should be centered around 0 (anomaly/z-score style).
- `lagDays` captures trophic-cascade delay between rainfall and spillover pressure.
- `climateSensitivity` controls how strongly rainfall perturbs transmission.

Rainfall data file format (`data/rainfall_index.csv`):

```text
day,index
0,-0.20
1,-0.18
...
```

You may also provide a single numeric value per line; lines are then treated as day 0, day 1, day 2, etc.

---

## References

- Jonsson, C.B., Figueiredo, L.T.M., & Vapalahti, O. (2010). A global perspective on hantavirus ecology, epidemiology, and disease. *Lancet Infectious Diseases*, 10(9), 664–675.
- Vaheri, A., et al. (2013). Hantavirus infections in Europe and their impact on public health. *Reviews in Medical Virology*, 23(1), 35–49.
- WHO (2026). Hantavirus situation reports.
- CDC (2024). Hantavirus — information for the public.

---

## License

This code and manuscript are released for academic and educational use.  Not intended for clinical decision-making.
