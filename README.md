# Clonalyzer 2

Browser-based kinetics analysis for CHO cell culture.

**[Open the app](https://ebalderasr.github.io/Clonalyzer-2/)** ·
[Calculation method](docs/calculos.md) ·
[Comparisons and exports](docs/comparaciones.md) ·
[MIT license](LICENSE)

Clonalyzer 2 processes a measurement CSV into interval kinetics, phase summaries
and interactive charts. Python calculations run in the browser through Pyodide;
input files are processed locally. The initial page load downloads external
libraries, so an internet connection is required.

This repository distributes software and synthetic software tests. It does not
distribute experimental datasets, derived experimental results or figures of
experimental measurements. The tests check software behavior and numerical
identities; they do not establish experimental validity for a particular use.

## Use

1. Upload a CSV. Headers and separators are detected automatically.
2. Choose **Batch** or **Fed-batch**. Fed-batch requires volume and post-feed markers;
   choose whether volumes were recorded before or after sampling.
3. Optionally enable cytometry and select channels. It is disabled initially.
4. Analyze, then choose summary windows in the exponential and stationary bar tabs.
5. Explore charts, select a control and optionally enable statistical comparisons.
   Export current results as CSV/PNG in a ZIP or as a PDF report.

The initial exponential window is 0–96 h. Window names are user-selected summary
labels, not automatic physiological classifications. Feeding onset is detected
independently from `is_post_feed` for each `Clone × Rep`.

## Calculations and limitations

- μ uses `ln(VCD₂ / VCD₁) / Δt` and excludes feeding jumps.
- Batch rates use concentration changes normalized by trapezoidal IVCD.
- Fed-batch uses concentration changes before feeding and amount changes normalized
  by ITVC afterwards, with sampling corrections when withdrawn volumes are supplied.
- Integral phase rates divide the sum of measured balances by the matching cell
  exposure. Phase yields divide paired totals. The optional `duration_weighted`
  method reproduces the earlier interval-averaging behavior and can give different
  results. μ and fluorescence derivatives remain duration weighted by default.
- Optional growth regression fits `ln(VCD)` against time in its own window.
- Yield denominator screening starts at 0.1 g/L glucose and 0.05 mM glutamine per
  equivalent interval. These are configurable software defaults, not instrument
  precision specifications. Rates q are not filtered by these limits.
- Missing measurements remain missing. The software does not reconstruct post-feed
  concentrations. Estimated inputs require their own provenance and assumptions.
- Carbon metrics cover only the included measured components, not all medium carbon.
- Optional Welch + Holm or ANOVA + Tukey comparisons use one phase estimate per
  independent culture. Timepoints are not independent replicates for those tests.

The [calculation reference](docs/calculos.md) defines units, signs, mixed windows,
screening thresholds, coverage and audit columns. The
[comparison guide](docs/comparaciones.md) explains control selection, heatmaps,
statistical families and exports. [Known limitations](docs/revision.md) describe
input assumptions and areas for future work.

## Input format

Only `t_hr`, `Clone`, `Rep` and `VCD` are mandatory. Identifiers are preserved as
text, including leading zeros. Optional measurements can be omitted or left blank;
rates require measurements at both ends of an interval.

| Column | Meaning | Units |
|---|---|---|
| `t_hr` | Sample time | h |
| `Clone` | Group or clone identifier | text |
| `Rep` | Independent culture identifier | text |
| `VCD` | Viable cell density | cells/mL |
| `DCD` | Dead cell density | cells/mL |
| `Viab_pct` | Viability | % |
| `is_post_feed` | Post-feed sample marker; defaults to false | boolean |
| `Vol_mL` | Culture volume; required for Fed-batch | mL |
| `Vol_Removed_mL` | Volume withdrawn at this sample | mL |
| `rP_mg_L` | Product concentration | mg/L |
| `Glc_g_L`, `Lac_g_L` | Glucose, lactate | g/L |
| `Gln_mM`, `Glu_mM` | Glutamine, glutamate | mmol/L |
| `OsM`, `pH`, `O2`, `CO2` | Optional process measurements | instrument units |
| `GFP_mean`, `TMRM_mean`, `Bodipy_mean`, `CellROX_mean` | Optional fluorescence channels | A.U. |
| Corresponding `*_std` columns | Fluorescence standard deviations | A.U. |

Headers may be on row 1 or row 2 after a descriptive row. Comma, semicolon and tab
separators are detected. Decimal commas are accepted in semicolon/tab files or
quoted CSV fields. Invalid numbers and ambiguous duplicate samples produce errors.
Pre/post pairs at the same time are ordered automatically.

## Local development and checks

Serve the repository with `python3 -m http.server 8000`, then open
`http://localhost:8000`. The app is static and uses Pyodide for calculations.

For native Python checks:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-dev.txt
.venv/bin/python -m pytest -q
node --check app.js
```

See [software checks](docs/software-checks.md) for test scope and provenance.
Plotly 2.35.2 and its licenses are bundled in `vendor/`. Pyodide and other frontend
libraries load from external sources; the app provides loading errors and retries.

## Cite the software

Balderas Ramírez, E. *Clonalyzer 2: browser-based kinetics analysis for CHO cell culture*
[Computer software]. https://github.com/ebalderasr/Clonalyzer-2

Machine-readable metadata is available in [CITATION.cff](CITATION.cff), following
the [GitHub citation file convention](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files).
For reproducibility, record the exact commit or published release used. This
repository does not currently declare a release DOI in its citation metadata.

## Project structure

```text
Clonalyzer-2/
├── index.html            # UI and method help
├── style.css             # UI styles
├── app.js                # Pyodide initialization, charts and ZIP/PDF export
├── clonalyzer.py         # Analysis and Plotly specification builders
├── CITATION.cff          # Software citation metadata
├── requirements-dev.txt  # Native Python check dependencies
├── docs/                 # Methods, comparisons and software checks
├── tests/                # Synthetic numerical and software tests
└── vendor/               # Plotly bundle and licenses
```

## Author and license

**Emiliano Balderas Ramírez** · Instituto de Biotecnología, UNAM.

Clonalyzer 2 is distributed under the [MIT license](LICENSE). Bundled third-party
code retains its accompanying license notices.
