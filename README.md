<div align="center">

# Clonalyzer 2

### From raw CSV to publication-ready kinetics — in seconds, entirely in your browser

<br>

**[→ Open the live app](https://ebalderasr.github.io/Clonalyzer-2/)**

<br>

[![Stack](https://img.shields.io/badge/Stack-Pyodide_·_Pandas_·_Plotly-4A90D9?style=for-the-badge)]()
[![Focus](https://img.shields.io/badge/Focus-Fed--batch_Kinetics_·_CHO-34C759?style=for-the-badge)]()
[![License](https://img.shields.io/badge/License-MIT-blue?style=for-the-badge)](./LICENSE)
[![Part of](https://img.shields.io/badge/Part_of-HostCell_Lab_Suite-5856D6?style=for-the-badge)](https://github.com/ebalderasr)

</div>

---

## What is Clonalyzer 2?

Clonalyzer 2 is a **browser-based kinetics analysis tool** for CHO fed-batch cultures. Drop a raw measurement CSV and it computes over 20 kinetic parameters — specific rates, metabolic yields, integral cell counts — then renders interactive charts and packages everything into a downloadable ZIP or a PDF report ready to paste into your lab notebook.

It runs entirely in the browser through [Pyodide](https://pyodide.org), the full scientific Python stack compiled to WebAssembly. **No installation. No scripts. No data ever leaves your machine.**

---

## Why it matters

After each fed-batch run, extracting kinetic parameters from viability counter and metabolite analyzer data typically means hours of manual spreadsheet work — repeated for every clone and replicate. Without a dedicated tool:

- Specific rates must be calculated interval by interval from raw concentration and volume data
- Feed events require manual correction to avoid confounding dilution with cellular activity
- Clone comparisons and replicate statistics are assembled by hand from separate files

Clonalyzer 2 automates the entire pipeline in a single CSV drop. What used to take an afternoon now takes under a minute.

---

## How it works

Four steps. No command line. No configuration files.

<br>

**Step 1 — Upload your data**

Drag your CSV onto the drop zone or click to browse. The app accepts European decimal commas and automatically detects the column layout.

<img src="Fig/step1.png" alt="Step 1 – Upload CSV" width="700"/>

<br>

**Step 2 — Choose culture mode**

Select **Batch** for concentration-based calculations or **Fed-batch** for the hybrid mass-balance approach.
Fed-batch detects feeding onset automatically from the first `is_post_feed = TRUE`
sample in each Clone × Replicate. There is no manual onset field in the interface.
Only Fed-batch displays the volume recording convention. Phase windows are independent.

<br>

**Step 3 — Optionally enable cytometry**

The cytometry selector starts collapsed, with processing off. Enable it and choose the channels to
include. Disabled or unselected channels are excluded before numeric validation and do not contribute
plots, correlations or summaries. The selected channels are retained when collapsing the selector.

<br>

**Step 4 — Analyze and explore**

Click **Analyze data**. In seconds you get six families of interactive charts — scatter, mean ± SD, exponential and stationary bars, a two-phase percent-change heatmap, and pairwise correlations. Z-score remains available. Download everything as a ZIP or generate a compact PDF report for your lab notebook.

Choose the exponential and stationary summary windows inside their bar tabs after analysis.
The initial exponential window is 0–96 h; changing a bar window does not change the feeding correction.

<img src="Fig/step4.png" alt="Step 4 – Results and charts" width="700"/>

<br>

---

## Methods

The [complete calculation method](docs/calculos.md) documents units, sampling,
mixed windows, screening limits and CSV audit columns. Phase rates now use the
**SFH integral estimator**; phase yields are ratios of paired totals.

Fed-batch normally uses **measured post-feed concentrations**, collected after
mixing. Clonalyzer uses supplied values and does not reconstruct missing post-feed
measurements. The calculated post-feed values in the SFH example are a
dataset-specific exception whose assumptions must accompany that dataset.

Clonalyzer 2 computes specific rates interval by interval between consecutive timepoints using a trapezoidal approximation. Two scenarios are supported depending on whether culture volume data are available.

### Specific growth rate

μ is always calculated from viable cell density, regardless of mode:

$$\mu = \frac{\ln(VCD_2 / VCD_1)}{\Delta t} \quad \text{[h}^{-1}\text{]}$$

> Using total cell counts (TC = VCD × V) for μ would produce artefactual negative values whenever volume drops during sampling. VCD is the correct basis.

---

### Lote mode — concentration-based (default)

All intervals use the **Integral Viable Cell Density (IVCD)** as normalizer. No volume data are needed.

$$\Delta IVCD = \frac{VCD_1 + VCD_2}{2} \cdot \Delta t \quad \left[\frac{\text{cells} \cdot \text{h}}{\text{mL}}\right]$$

$$q_i = \frac{\Delta C_i}{\Delta IVCD} \quad \text{[pg or pmol / cell / day]}$$

The displayed units require conversion factors: with concentrations in g/L,
multiply ΔC/ΔIVCD by 24 × 10⁹ and divide by molecular weight for pmol/cell/day;
for mmol/L or mg/L, multiply by 24 × 10⁶ for pmol or pg/cell/day, respectively.

| Parameter | Numerator | Sign convention |
|---|---|---|
| qGlc | $Glc_1 - Glc_2$ | + consumed, reported as pmol/cell/day |
| qLac | $Lac_2 - Lac_1$ | + produced, reported as pmol/cell/day |
| qP | $rP_2 - rP_1$ | + produced |
| qGln | $Gln_1 - Gln_2$ | + consumed, reported as pmol/cell/day |
| qGlu | $Glu_2 - Glu_1$ | + produced, reported as pmol/cell/day |

Metabolic yields are the ratio of concentration changes:

$$Y_{Lac/Glc} = \frac{Lac_2 - Lac_1}{Glc_1 - Glc_2} \quad Y_{Glu/Gln} = \frac{Glu_2 - Glu_1}{Gln_1 - Gln_2}$$

---

### Lote alimentado mode — hybrid (concentration → mass balance)

Requires `Vol_mL` and `is_post_feed`. The engine applies a **two-phase strategy per Clone × Replicate**, detected automatically from `is_post_feed`:

**Phase 1 — batch phase (before first feed event)**

Before the first row where `is_post_feed = TRUE`, the culture has not yet received any feed addition. Volume only decreases due to sampling, so concentration changes are a faithful proxy for cellular activity. **Concentration-based calculations are used** — identical to Lote mode.

**Phase 2 — fed-batch phase (from first feed event onwards)**

Once feeding begins, adding a bolus of concentrated medium dilutes metabolites and increases the working volume. A raw concentration drop in glucose could reflect cellular consumption, feed dilution, or both. To isolate the biological signal, all calculations switch to **total masses and total cell counts** inside the reactor.

**Total viable cells and ITVC:**

$$TC = VCD \times V \quad \text{[cells]}$$

$$\Delta ITVC = \frac{TC_1 + TC_2}{2} \cdot \Delta t \quad \text{[cells} \cdot \text{h]}$$

**Total metabolite mass and specific rates:**

$$M_i = C_i \times \frac{V}{1000} \quad \text{[g or mmol]}$$

$$q_i = \frac{\Delta M_i}{\Delta ITVC} \quad \text{[pg or pmol / cell / day]}$$

For amounts in g, multiply ΔM/ΔITVC by 24 × 10¹² and divide by molecular weight
for pmol/cell/day; for mmol or mg, multiply by 24 × 10⁹ for pmol or pg/cell/day.

| Parameter | Numerator | Sign convention |
|---|---|---|
| qGlc | $M_{Glc,1} - M_{Glc,2}$ | + consumed, reported as pmol/cell/day |
| qLac | $M_{Lac,2} - M_{Lac,1}$ | + produced, reported as pmol/cell/day |
| qP | $M_{rP,2} - M_{rP,1}$ | + produced |
| qGln | $M_{Gln,1} - M_{Gln,2}$ | + consumed, reported as pmol/cell/day |
| qGlu | $M_{Glu,2} - M_{Glu,1}$ | + produced, reported as pmol/cell/day |

Metabolic yields use mass changes in the same way:

$$Y_{Lac/Glc} = \frac{M_{Lac,2} - M_{Lac,1}}{M_{Glc,1} - M_{Glc,2}} \quad Y_{Glu/Gln} = \frac{M_{Glu,2} - M_{Glu,1}}{M_{Gln,1} - M_{Gln,2}}$$

**Feed events are always excluded:** intervals ending at `is_post_feed = TRUE` are skipped entirely. The apparent concentration change at those points reflects medium addition, not cellular metabolism.

### Phase rates, yields and small denominators

Each independent culture contributes one estimate from complete intervals within
the chosen exponential or stationary window:

$$q_{\mathrm{phase}} = K\frac{\sum_i \Delta A_i}{\sum_i E_i}$$

Each metabolite uses only intervals with its balance measured and a positive cell
integral. Batch uses concentration changes and E = 1000 × IVCD (cells·h/L).
Fed-batch uses amounts and ITVC (cells·h), including its initial concentration
period converted with the interval mean volume. K includes the unit conversions
above. μ and fluorescence derivatives retain duration weighting.

**You can choose the estimator.** *Phase rates* in the settings panel, or
`phase_method` in the API, selects between `integral` (the default, described
above) and `duration_weighted`, the mean of the interval values weighted by
interval duration, which is how Clonalyzer worked up to December 2026. It is kept
so earlier results can be reproduced and compared, not because it is equivalent.

Only the integral method closes the balance: rate × phase cell exposure returns
the substrate actually consumed. On the SFH dataset the closure error is
0.000000 % for `integral` and up to 7.56 % for `duration_weighted`, and the choice
moves phase rates by up to 16 %.

The selector is offered in **both culture modes**, not only fed-batch. The two
methods diverge whenever cell exposure per hour changes between intervals, which
happens in any growing culture: on the SFH data the discrepancy reaches 10.2 % in
batch mode and 16.4 % in fed-batch mode. Each `*_estimator` column in the
phase summary CSVs records which method produced that parameter.

Phase yields divide **paired product and substrate totals**, including signed
changes; they never average interval yields. Lac/Glc remains g/g and Glu/Gln
remains mol/mol. Configurable minimum consumptions start at **0.1 g/L glucose**
and **0.05 mM glutamine** per interval equivalent, following SFH. Net consumption
must strictly exceed the accumulated limit: minimum × number of paired intervals
× mean phase volume in L for fed-batch (volume factor 1 for Batch). These are
screening defaults, not instrument precision specifications. They do not filter q.

Set the limits before analysis in **Rendimientos: consumo mínimo**. Window changes
recalculate balances, bars, the heatmap and enabled tests. Exports include balances,
cell integrals, paired yield totals, thresholds and coverage. Reanalyze older data
to update previous phase values and p-values. See [the method](docs/calculos.md)
for the exact handling of missing data, cell yields and mixed windows.

---

## Features

| | |
|---|---|
| **Zero installation** | Runs fully client-side via Pyodide — no Python, no pip, no server |
| **20+ kinetic parameters** | µ, qGlc, qLac, qP, qGln, qGlu, yields, IVCD/ITVC, fluorescence kinetics |
| **Batch & fed-batch modes** | Concentration-based (Lote) or hybrid mass-balance (Lote alimentado) with automatic phase detection |
| **6 interactive plot families** | Scatter · Mean ± SD · Exponential and stationary bars · Z heatmap · Correlations |
| **Configurable phase window** | Set exponential phase start and end independently |
| **Custom correlations** | Build any pairwise plot on demand, segmented by clone and phase |
| **PDF reports** | Full report (A4 landscape, one chart per page) or compact report (Letter portrait, 8 charts per page) with the Clonalyzer logo — ready to paste into a lab notebook |
| **ZIP download** | All CSVs and PNGs packaged in one click |
| **No data upload** | Everything runs locally in your browser — your experimental data never leaves your machine |

---

## Input format

### Columns

Only `t_hr`, `Clone`, `Rep` and `VCD` are mandatory. Other measurements may be omitted or left blank; rates require measurements at both ends of an interval. `is_post_feed` defaults to false when omitted. Clone and replicate identifiers are preserved as text, including leading zeros.

| Column | Description | Units |
|---|---|---|
| `t_hr` | Culture time | h |
| `Clone` | Clone identifier | — |
| `Rep` | Biological replicate identifier (text or number) | — |
| `is_post_feed` | `TRUE` if sampled after a feed event | boolean |
| `VCD` | Viable cell density | cells/mL |
| `DCD` | Dead cell density | cells/mL |
| `Viab_pct` | Viability | % |
| `rP_mg_L` | Recombinant protein titer | mg/L |
| `Glc_g_L` | Glucose | g/L |
| `Lac_g_L` | Lactate | g/L |
| `Gln_mM` | Glutamine | mM |
| `Glu_mM` | Glutamate | mM |

Two CSV layouts are accepted:

**With metadata row** *(detected automatically)*
```
Culture time (h),  Clone ID,  Biological replicate, ...   ← ignored
t_hr,              Clone,     Rep,                  ...   ← column names
0,                 Control,   1,                    ...   ← data
```

**Without metadata row** *(detected automatically)*
```
t_hr,  Clone,  Rep,  ...   ← column names
0,     Control,  1,  ...   ← data
```

> Comma, semicolon and tab separators are detected automatically. Decimal commas (`1,5`) are accepted in semicolon/tab files or quoted CSV fields. Invalid numbers and ambiguous duplicate samples are reported instead of silently discarded. Pre/post pairs at the same time are ordered automatically.

### Optional columns

If present, the corresponding features are enabled automatically.
Process variables (`OsM`, `pH`, `O2`, `CO2`) are also available in the time-series, custom-correlation, and multi-axis views.

| Column | Description |
|---|---|
| `OsM` | Osmolarity (mOsm/kg) |
| `pH` | pH value |
| `O2` | Oxygen value as exported by the instrument |
| `CO2` | CO2 value as exported by the instrument |
| `Vol_mL` | Culture volume (mL) — required for Lote alimentado mass-balance mode |
| `Vol_Removed_mL` | Volume withdrawn at that sample (mL); select whether `Vol_mL` was recorded before or after withdrawal |
| `GFP_mean` / `GFP_std` | GFP fluorescence intensity (A.U.) |
| `TMRM_mean` / `TMRM_std` | TMRM fluorescence intensity (A.U.) |
| `Bodipy_mean` / `Bodipy_std` | BODIPY fluorescence intensity (A.U.) |
| `CellROX_mean` / `CellROX_std` | CellROX fluorescence intensity (A.U.) |

---

## Calculation and plotting improvements

See the [change log](CHANGELOG.md) for the consolidated history, validation and implementation commits.

- **SFH figure style:** serif typography, black axes and outward ticks, no grid, black outlines and white replicate points on bars. Known SFH clones keep their colors across subsets. The same style is used in custom views and PNG/PDF exports. Other palettes and individual overrides remain available.
- **Compact upload settings:** cytometry is collapsed and opt-in; growth-phase windows are configured in bar tabs. Only Fed-batch shows the volume convention and an automatic feed detection note.
- **Automatic feeding onset:** the interface uses `is_post_feed` independently for each culture. The Python API retains its optional manual onset parameter for compatibility.

- **Exponential and stationary bars:** independent editable windows recalculate automatically from the loaded data. Optional Welch + Holm or ANOVA + Tukey tests compare independent cultures. Growth summaries also offer log-linear regression with an independent window.
- **Shared comparison settings:** selecting a control, enabling statistics or changing α in any comparison tab updates all three. Any clone can be selected as control. It moves first and starts gray, with its color editable afterwards. No clone name is assumed. The dataset summary cards have been removed.
- **Heatmaps:** percent change against the selected control, showing both phases with a ±100% color scale and hatched cells for unavailable references. Z-score remains available. Both use culture-level statistics with the selected test.
- **Cell integrals:** biological intervals by default, with a measured-sample integral available in Figure options. Both are exported without changing rate normalization.
- [Reproduction of the SFH results](docs/reproduccion-sfh.md) includes a rerunnable audit of rates, growth regression, Tukey comparisons and heatmap values.
- **Prism palettes:** automatic clone colors from eight ggprism schemes, plus individual color overrides. Windows and statistical settings survive palette changes.
- [Window comparisons, statistical methods, palettes and exports](docs/comparaciones.md) are documented in detail.

- Plotly 2.35.2 is bundled in `vendor/`, with its licenses. A blocked Plotly CDN no longer prevents plotting. Loading checks offer fallback sources and a retry button. Pyodide and other external libraries still need internet on first load.
- Time-series axes scale to the full experiment, including times beyond 270 h. Missing mean values break lines instead of drawing through gaps. Hover labels show replicate IDs or the number of measured replicates.
- Each standard chart has a **Customize chart** panel for title, axis labels, limits, linear/log scales, marker size, line width and SD bars. Edits survive clone color changes and are used by ZIP/PDF exports.
- Sampling corrections exclude withdrawn material from biological mass changes. With volumes recorded **after** withdrawal (the default), the interval starts at the recorded start volume and ends at `Vol_mL + Vol_Removed_mL`. With volumes recorded **before** withdrawal, the start is `Vol_mL − Vol_Removed_mL` and the end is the recorded end volume. Select the convention matching your records.
- Phase summaries use integral balances for q and ratios of paired totals for yields, separately per culture. μ and cytometry derivatives remain duration weighted. Configurable glucose/glutamine consumption limits prevent unstable yield denominators. CSV exports include balances, integrals, thresholds, interval counts and coverage hours for each parameter. See [the calculation method](docs/calculos.md).
- Measurements are never forward-filled. Missing protein does not block growth/metabolic analysis. Glutamate after feeding is not reconstructed without feed composition, so qGlu coverage can be limited. Results show these limitations.
- Carbon metrics cover the glucose, glutamine and lactate measured in the dataset. If an included component is missing, the interval carbon is unknown. Cumulative carbon stays unknown after an unknown biological interval. These metrics do not represent every carbon source in the medium.
- The ZIP includes calculation notes and chart settings as JSON alongside CSVs and figures.

## Local validation

Serve the directory with `python3 -m http.server 8000`, then open `http://localhost:8000`.
The app is static; calculations run through the existing Pyodide runtime.
For native Python regression tests, install NumPy, pandas and SciPy in a virtual environment and run:

```sh
python -m unittest discover -s tests -v
node --check app.js
```

The tests check unit conversions, sampling without metabolism, feed dilution exclusion,
integral balance closure with changing density, mixed concentration/amount windows,
paired yield totals, configurable screening limits, unequal interval durations, incomplete windows, missing measurements, CSV validation,
shared comparison settings, numeric positions for significance marks, cytometry selection
and automatic/manual feeding onset.
The five function-based tests in `tests/test_clonalyzer.py` additionally require pytest;
with pytest installed, `python -m pytest -q` runs both suites.
See [the project review](docs/revision.md) for findings and remaining work.

---

## Tech stack

**Analysis (in-browser via WebAssembly)**

![Pyodide](https://img.shields.io/badge/Pyodide-3776AB?style=flat-square&logo=python&logoColor=white)
![Pandas](https://img.shields.io/badge/Pandas-150458?style=flat-square&logo=pandas&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-013243?style=flat-square&logo=numpy&logoColor=white)
![Plotly](https://img.shields.io/badge/Plotly-3F4F75?style=flat-square&logo=plotly&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-8CAAE6?style=flat-square&logo=scipy&logoColor=white)

**Frontend**

![HTML5](https://img.shields.io/badge/HTML5-E34F26?style=flat-square&logo=html5&logoColor=white)
![CSS3](https://img.shields.io/badge/CSS3-1572B6?style=flat-square&logo=css3&logoColor=white)
![JavaScript](https://img.shields.io/badge/JavaScript-F7DF1E?style=flat-square&logo=javascript&logoColor=black)

**Packaging & export**

![JSZip](https://img.shields.io/badge/JSZip-555555?style=flat-square)
![FileSaver](https://img.shields.io/badge/FileSaver.js-555555?style=flat-square)
![jsPDF](https://img.shields.io/badge/jsPDF-555555?style=flat-square)

---

## Project structure

```
Clonalyzer-2/
├── index.html          ← markup and UI
├── style.css           ← Material Design 3 custom styles
├── app.js              ← Pyodide init, UI logic, ZIP/PDF generation
├── clonalyzer.py       ← analysis pipeline (runs in-browser via Pyodide)
├── vendor/             ← local Plotly bundle and licenses
├── tests/              ← numerical and import regression tests
└── Fig/                ← screenshot assets for this README
```

---

## Author

**Emiliano Balderas Ramírez**
Bioengineer · PhD Candidate in Biochemical Sciences
Instituto de Biotecnología (IBt), UNAM

[![LinkedIn](https://img.shields.io/badge/LinkedIn-emilianobalderas-0A66C2?style=flat-square&logo=linkedin&logoColor=white)](https://www.linkedin.com/in/emilianobalderas/)
[![Email](https://img.shields.io/badge/Email-ebalderas%40live.com.mx-D14836?style=flat-square&logo=gmail&logoColor=white)](mailto:ebalderas@live.com.mx)

---

## Related

[**CellSplit**](https://github.com/ebalderasr/CellSplit) — Neubauer cell counting and passage planning for CHO cultures.

[**CellBlock**](https://github.com/ebalderasr/CellBlock) — shared biosafety cabinet scheduling for cell culture research groups.

---

<div align="center"><i>Clonalyzer 2 — drop a CSV, get your kinetics.</i></div>
