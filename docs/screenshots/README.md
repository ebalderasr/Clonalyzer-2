# Product manual screenshots

These are unretouched Chromium screenshots of Clonalyzer running its actual
Pyodide calculation pipeline. The application, controls and charts are real;
**all input numbers are synthetic**. No experimental data or previous projects
are used, and no analysis response or chart is mocked.

## Reproduce

Use Node.js with Playwright and its Chromium browser installed. The screenshot
script imports the standard `playwright` package. For an isolated temporary setup:

```sh
npm install --prefix /tmp/clonalyzer-capture playwright
/tmp/clonalyzer-capture/node_modules/.bin/playwright install chromium
python3 scripts/generate_demo.py
python3 -m http.server 8765 --bind 127.0.0.1
```

In another terminal, from the repository root:

```sh
NODE_PATH=/tmp/clonalyzer-capture/node_modules node scripts/capture-manual.cjs
```

The capture requires internet access for the app's external libraries. It loads
`examples/synthetic-demo.csv` through the upload UI and clicks **Analyze data**.
The walkthrough uses Batch mode, Integral balance, cytometry off, the default
0–96 h and 96–192 h windows, and Reference as the control. Comparison captures
enable Welch + Holm at α = 0.05. Desktop captures are 1440 px wide; the mobile
check uses 390 × 844 px. Screenshot heights follow the relevant UI section.

The script also verifies ZIP and both PDF export paths. These temporary outputs
are saved outside the repository and are not distributed with the manual.
It renders the shared SVG to create the touch icon and a brand-only social card.

An optional URL argument selects another running instance. `--verify-only`
checks the workflow without replacing screenshots or brand assets:

```sh
NODE_PATH=/tmp/clonalyzer-capture/node_modules node scripts/capture-manual.cjs https://ebalderasr.github.io/Clonalyzer-2/ --verify-only
```

`BROWSER_EXECUTABLE` can select an installed Chromium-compatible executable.

## Images

| File | Real UI state |
|---|---|
| `01-upload.png` | Synthetic CSV selected; Batch and Integral balance |
| `02-overview.png` | Mean ± SD time series after analysis |
| `03-phase-comparison.png` | Exponential window and control comparisons |
| `04-heatmap.png` | Percent change in both windows |
| `05-chart-editor.png` | Open editor under the first mean ± SD chart |
| `06-export.png` | PDF chart selector and export buttons |
| `07-mobile.png` | Results and header at a mobile viewport |

The generating formulas and provenance are in [examples](../../examples/README.md).
These images demonstrate the product; displayed values and significance marks
are not experimental findings or validation evidence.
