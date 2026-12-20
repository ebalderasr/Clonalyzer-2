<div align="center">

<img src="assets/brand/clonalyzer-mark.svg" alt="Clonalyzer logo" width="88" height="88" />

# Clonalyzer 2

### Culture kinetics. Clear comparisons. Local analysis.

Turn one measurement CSV into interactive charts, phase summaries and reports.

**[Open Clonalyzer](https://ebalderasr.github.io/Clonalyzer-2/)** ·
[Try the synthetic example](examples/synthetic-demo.csv) ·
[Calculation reference](docs/calculos.md) ·
[Cite the software](#cite-clonalyzer)

**Runs in your browser** &nbsp; · &nbsp; **No account or installation** &nbsp; · &nbsp; **MIT licensed**

</div>

<img src="docs/screenshots/02-overview.png" alt="Clonalyzer running the synthetic demonstration: controls, mean and standard deviation charts for cell density and viability" width="1440" />

*Actual application screenshots, captured in Chromium after running the analysis
through Pyodide. Every value shown comes from the [synthetic example](examples/README.md);
no experimental measurements or results from previous projects are included.*

---

## Product guide

[Get started](#1-open-your-workspace) · [Prepare a CSV](#2-load-a-csv) ·
[Choose a method](#3-choose-your-analysis) · [Explore](#4-explore-your-results) ·
[Compare](#5-compare-groups-and-windows) · [Export](#7-export-your-work)

Clonalyzer analyzes CHO cell culture time series in Batch and Fed-batch modes.
It calculates specific rates, yields and cell integrals, then lets you compare
independent cultures and export the figures and their underlying tables.

| Bring | Explore | Take away |
|---|---|---|
| One CSV with groups, replicates and timepoints | Interactive time series and phase summaries | Processed CSVs and per-culture summaries |
| Optional volume, process and fluorescence measurements | Editable windows, controls, statistics and heatmaps | PNG figures, a ZIP bundle and PDF reports |

## 1. Open your workspace

Open **[the live app](https://ebalderasr.github.io/Clonalyzer-2/)** in a desktop
browser. The analysis engine loads in the background while you choose your file;
the first visit takes longer.

Your file is processed in your browser: no upload, no account. An internet
connection is needed to download the libraries.

New to specific rates? **What is Clonalyzer?** and **How it works**, in the header,
introduce the idea and the calculation.

For a first walkthrough, load
[synthetic-demo.csv](examples/synthetic-demo.csv) (use GitHub’s **Download raw file**): three arbitrary groups, three
replicates each and nine timepoints, generated from simple arithmetic.

## 2. Load a CSV

Drop your file onto **Data**, or click to choose it. If a required
column is missing, Clonalyzer names it before you run the analysis. **Download
template** gives you a CSV with every supported header; **Column names and units**
explains them.

<img src="docs/screenshots/01-upload.png" alt="Setup screen with synthetic-demo.csv loaded and Batch mode selected" width="1440" />

Only four columns are required:

| Column | What to put in it | Units |
|---|---|---|
| `t_hr` | Sample time | h |
| `Clone` | Group or clone identifier | text |
| `Rep` | Independent culture identifier | text |
| `VCD` | Viable cell density | cells/mL |

Headers can be on row 1, or row 2 after a descriptive row. The app detects comma,
semicolon and tab separators. Decimal commas are accepted in semicolon/tab files
or quoted CSV fields. Identifiers retain leading zeros.

<details>
<summary><strong>Optional columns and units</strong></summary>

| Columns | Meaning | Units |
|---|---|---|
| `DCD`, `Viab_pct` | Dead cell density; viability | cells/mL; % |
| `is_post_feed` | Post-feed marker; false when omitted | boolean |
| `Vol_mL`, `Vol_Removed_mL` | Recorded culture volume; volume withdrawn at this sample | mL |
| `Glc_g_L`, `Lac_g_L` | Glucose; lactate | g/L |
| `Gln_mM`, `Glu_mM` | Glutamine; glutamate | mmol/L |
| `rP_mg_L` | Product concentration | mg/L |
| `OsM` | Osmolarity | mOsm/kg |
| `pH`, `O2`, `CO2` | Process measurements | instrument output |
| `GFP_mean`, `TMRM_mean`, `Bodipy_mean`, `CellROX_mean` | Fluorescence channel means | A.U. |
| Corresponding `*_std` columns | Fluorescence standard deviations | A.U. |

Unmeasured values may be blank. A rate needs values at both ends of an interval.
Invalid numbers and ambiguous duplicate samples are reported rather than silently
discarded. One pre/post pair at the same time is allowed and ordered automatically.

</details>

## 3. Choose your analysis

Match **Culture mode** to your CSV. A notice appears if the file does not fit the mode:

| Mode | Calculation | Additional input |
|---|---|---|
| **Batch** | Concentration changes normalized by integral viable cell density | No volume required |
| **Fed-batch** | Concentration changes before feeding, then amount balances normalized by total cell exposure | `Vol_mL`, `is_post_feed` and measured pre/post-feed samples |

In Fed-batch, choose whether `Vol_mL` was recorded **before or after withdrawing
the sample**. `Vol_Removed_mL` enables correction for withdrawn material. Feeding
onset is detected separately for each group and replicate.

**Flow cytometry** starts off. Turn it on and choose the channels to include.

**Advanced** holds two settings most analyses can leave alone:

- **Phase rates.** Keep *Integral balance*, based on total balances and matching cell
  exposure. *Duration-weighted mean* reproduces earlier behavior; the two can differ.
- **Minimum consumption.** Yields below it are not reported. The defaults are software
  screening limits, not instrument precision.

Click **Analyze**. You can return to **Setup** at any time, change a setting and run
the same file again.

## 4. Explore your results

Use the side menu to move between views. Hover over a chart for values and its toolbar
(zoom, reset, save image); click legend entries to show or hide a group.

| View | Use it to |
|---|---|
| **Mean ± SD** | Follow each group’s average trajectory and variability |
| **Replicates** | Inspect individual replicate measurements over time |
| **Exponential / Stationary** | Summarize complete intervals within independent windows |
| **Heatmap** | Compare changes against a control across both windows, or switch to Z-score |
| **Correlations** | Explore pairwise relationships between available variables |
| **Custom plot / Multi-axis** | Build a selected-variable plot or inspect multiple scales |

Read **Calculation notes** for missing measurements, coverage and calculation
assumptions. The names Exponential and Stationary label your chosen windows;
they do not establish physiological phases automatically. Correlation views are
exploratory and do not establish causality.

## 5. Compare groups and windows

In **Exponential** or **Stationary**, set the start and end times. Only complete
intervals inside the window contribute. Changes update the figures and exports.
The example starts with 0–96 h and 96–192 h.

Choose any group as **Control** in the top bar. To add comparisons, enable **Test vs control**
and select **Welch + Holm** or **ANOVA + Tukey**, with the desired α. Each
independent culture contributes one phase estimate; timepoints do not become
independent replicates for these tests.

<img src="docs/screenshots/03-phase-comparison.png" alt="Actual exponential-window comparison for synthetic inputs: 0 to 96 hours, Reference control, Welch plus Holm, replicate points and bars" width="1440" />

Open **Heatmap** to see both windows together. The default view shows percent
change relative to your control; the color scale saturates at ±100%, while labels
retain the actual percentage. Hatched cells indicate missing or unstable references.
Switch **Show** to Z-score for standardization across group means.

<img src="docs/screenshots/04-heatmap.png" alt="Actual percent-change heatmap for the synthetic example, with exponential and stationary windows side by side" width="1440" />

The synthetic differences and significance marks illustrate the interface;
they are not experimental findings. See the [comparison guide](docs/comparaciones.md)
for statistical families, reference screening and coverage rules.

## 6. Make the figures yours

Open **Figure options** to select a palette, edit individual colors or choose the
descriptive cell-integral view. Click the pencil on a chart to
change its title, labels, axis limits, log scales, marker size, line width and
SD bars. These settings are used in ZIP and PDF exports.

<details>
<summary><strong>See the chart editor</strong></summary>

<img src="docs/screenshots/05-chart-editor.png" alt="Actual chart editor below the synthetic cell-density plot, with title, axis, marker and error-bar settings" width="680" />

</details>

## 7. Export your work

Use **Download ZIP** for the figures and their source tables, or **PDF report**
to select charts and a report layout.

| Export | What you get |
|---|---|
| **ZIP** | Processed kinetics, current per-culture window summaries, statistics, heatmap values, PNGs and JSON calculation/chart settings |
| **PDF · Full** | A4 landscape report with a cover and one selected chart per page |
| **PDF · Compact** | Letter portrait report with up to eight selected charts per page |

<img src="docs/screenshots/06-export.png" alt="PDF report selector with grouped chart checkboxes and the Compact and Full layouts" width="1440" />

Exports use the current windows, control and figure settings. Fix invalid windows
before exporting; stale results are blocked. To start again, select **New analysis**.

## Help and calculation notes

| If you see… | Check… |
|---|---|
| A loading error | Your connection and access to external libraries, then **Retry** |
| A CSV error | Exact headers, numeric values and duplicate group/replicate/time rows |
| A missing rate or yield | Measurements at both interval endpoints, coverage notes and yield consumption thresholds |
| A feeding warning | Whether Batch or Fed-batch matches the data and whether post-feed markers are correct |
| A hatched heatmap cell | Whether the control is measured and stable enough for that parameter |

Missing measurements stay missing. Clonalyzer does not reconstruct post-feed
concentrations; estimated inputs require their own provenance and assumptions.
Carbon metrics cover the included measured components, not every carbon source.
The software checks verify numerical behavior and do not establish experimental
validity for a particular dataset.

**Technical references:** [Calculation method](docs/calculos.md) ·
[Windows and comparisons](docs/comparaciones.md) ·
[Assumptions and limitations](docs/revision.md) ·
[Software checks](docs/software-checks.md) · [Changelog](CHANGELOG.md)

## Cite Clonalyzer

Balderas Ramírez, E. *Clonalyzer 2: browser-based kinetics analysis for CHO cell culture*
[Computer software]. https://github.com/ebalderasr/Clonalyzer-2

[CITATION.cff](CITATION.cff) contains machine-readable metadata. Record the exact
commit or published release used for reproducibility. No release DOI is currently
declared in the citation metadata.

<details>
<summary><strong>Run locally and contribute</strong></summary>

Serve the repository with `python3 -m http.server 8000`, then open
`http://localhost:8000`. Calculations run through Pyodide. Plotly 2.35.2 is bundled
with its licenses; other frontend dependencies download on initial load.

For native Python checks:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-dev.txt
.venv/bin/python -m pytest -q
node --check app.js
```

The [software-check guide](docs/software-checks.md) describes test scope.
[Capture instructions](docs/screenshots/README.md) reproduce the screenshots with
Chromium and the synthetic example. No experimental data or external project is
needed.

| Path | Purpose |
|---|---|
| `index.html`, `style.css` | Interface and method help |
| `app.js` | Browser runtime, chart controls and exports |
| `clonalyzer.py` | Calculations and Plotly specifications |
| `assets/brand/` | Logo and the shared HostCell header, footer and styles |
| [`DESIGN.md`](DESIGN.md) | Visual system and how to apply it to other HostCell programs |
| `examples/`, `scripts/` | Synthetic walkthrough and screenshot reproduction |
| `docs/`, `tests/` | Technical references and synthetic software checks |
| `vendor/` | Plotly and its license notices |

[Report an issue](https://github.com/ebalderasr/Clonalyzer-2/issues).

</details>

---

**Emiliano Balderas Ramírez** · Instituto de Biotecnología, UNAM.
Distributed under the [MIT license](LICENSE). Third-party code retains its
accompanying license notices.
