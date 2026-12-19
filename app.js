/* ============================================================
   Clonalyzer-2  –  app.js
   Manages Pyodide initialization, file handling, UI state,
   interactive Plotly chart rendering, and ZIP download.
   ============================================================ */

"use strict";

// ── State ──────────────────────────────────────────────────────────────────────
let pyodide = null;
let results = null;
let selectedFile = null;
let fileInfo = null;         // what the selected CSV contains, read before the analysis
let enginePromise = null;    // resolves when Python and the analysis code are ready
let postFeedVisible = true;
const chartEdits = new Map();
let plotlyLoadPromise = null;
let windowSession = 0;
let windowQueue = Promise.resolve();
const comparisonTask = {version: 0, timer: null};
const dirtyWindowViews = new Set();
const WINDOW_GALLERIES = {exp: "tab-bars", stat: "tab-stationary", heatmap: "tab-heatmap"};
const WINDOW_FAMILIES = {exp: "bars", stat: "stationary", heatmap: "heatmap"};

// RGB entries from ggprism, data-raw/colour-palettes.yml (Prism colour schemes).
// Source: https://github.com/csdaw/ggprism/blob/master/data-raw/colour-palettes.yml
const CLONE_PALETTES = {
  "clonalyzer": {
    "name": "Clonalyzer",
    "colors": ["#8f8d87", "#048f91", "#511992", "#b983fa",
      "#42627a", "#b46a43", "#7a8b48", "#b15b7a"]
  },
  "clonalyzer_original": {
    "name": "Clonalyzer (original)",
    "colors": [
      "#000000",
      "#FF0066",
      "#107F80",
      "#F0E442",
      "#0072B2",
      "#D55E00",
      "#CC79A7",
      "#999999"
    ]
  },
  "prism_colors": {
    "name": "Prism · Colors",
    "colors": [
      "#0000FF",
      "#FF0000",
      "#00C000",
      "#AD07E3",
      "#FF8000",
      "#000000",
      "#94641F",
      "#000080",
      "#610051",
      "#A00000",
      "#056943",
      "#F2B77C",
      "#00FF00",
      "#90BFF9",
      "#C0C0FF",
      "#606060",
      "#FFFF00",
      "#C06000",
      "#D4D4D4",
      "#C0C000"
    ]
  },
  "prism_colorblind_safe": {
    "name": "Prism · Colorblind Safe",
    "colors": [
      "#000000",
      "#FF0066",
      "#107F80",
      "#40007F",
      "#AA66FF",
      "#66CCFE"
    ]
  },
  "prism_floral": {
    "name": "Prism · Floral",
    "colors": [
      "#285291",
      "#4F2B8E",
      "#91188E",
      "#539027",
      "#0D405B",
      "#34274D",
      "#91181D",
      "#2C3324",
      "#022240",
      "#21063F",
      "#3D0620",
      "#022013"
    ]
  },
  "prism_waves": {
    "name": "Prism · Waves",
    "colors": [
      "#031431",
      "#6F5A35",
      "#63615D",
      "#33565F",
      "#27292B"
    ]
  },
  "prism_starry": {
    "name": "Prism · Starry",
    "colors": [
      "#000000",
      "#042E3D",
      "#765A22",
      "#44726D",
      "#9A9343"
    ]
  },
  "prism_pearl": {
    "name": "Prism · Pearl",
    "colors": [
      "#000000",
      "#4D402F",
      "#22456F",
      "#B63530",
      "#85827A",
      "#705443"
    ]
  },
  "prism_shades_of_gray": {
    "name": "Prism · Shades of Gray",
    "colors": [
      "#000000",
      "#A0A0A4",
      "#808080",
      "#A0A0A4",
      "#606060",
      "#A0A0A4",
      "#606060",
      "#A0A0A4",
      "#A0A0A4"
    ]
  },
  "prism_prism_light": {
    "name": "Prism · Prism Light",
    "colors": [
      "#2C1453",
      "#114CE8",
      "#0E6F7C",
      "#FB4F06",
      "#FB0005",
      "#A48AD3",
      "#1CC5FE",
      "#6FC7CF",
      "#FBA27D",
      "#FB7D80"
    ]
  }
};

const CONTROL_COLOR = "#8f8d87";

function selectedControl() {
    return results?.info.comparison_settings?.control || results?.window_views.exp.config.control;
}

function controlPalette(base, controlColor = CONTROL_COLOR) {
    const palette = {...base};
    const control = selectedControl();
    if (!(control in palette)) return palette;
    const original = palette[control];
    palette[control] = controlColor;
    const alternatives = [original, ...CLONE_PALETTES.clonalyzer.colors];
    for (const clone of Object.keys(palette)) {
        if (clone !== control && palette[clone].toLowerCase() === CONTROL_COLOR) {
            palette[clone] = alternatives.find(color => color.toLowerCase() !== CONTROL_COLOR && !Object.values(palette).includes(color)) || original;
        }
    }
    return palette;
}

// ── DOM refs (populated after DOMContentLoaded) ────────────────────────────────
let elInitBar, elInitMsg, elInitSection;
let elUploadSection, elDropZone, elFileInput, elAnalyzeBtn, elAnalyzeHint;
let elProcessSection, elProcessBar, elProcessMsg;
let elResultsSection;
let elFluorGFP, elFluorTMRM, elFluorBODIPY, elFluorCellROX;

// ── Plotly config used for all interactive charts ──────────────────────────────
const PLOTLY_CONFIG = {
    responsive:              true,
    displayModeBar:          "hover",
    modeBarButtonsToRemove:  ["select2d", "lasso2d"],
    displaylogo:             false,
    toImageButtonOptions:    { format: "png", width: 900, height: 500, scale: 2 },
};

// ── Init ───────────────────────────────────────────────────────────────────────
document.addEventListener("DOMContentLoaded", () => {
    elInitBar        = document.getElementById("init-bar");
    elInitMsg        = document.getElementById("init-msg");
    elInitSection    = document.getElementById("init-section");
    elUploadSection  = document.getElementById("upload-section");
    elDropZone       = document.getElementById("drop-zone");
    elFileInput      = document.getElementById("file-input");
    elAnalyzeBtn     = document.getElementById("analyze-btn");
    elAnalyzeHint    = document.getElementById("analyze-hint");
    elProcessSection = document.getElementById("process-section");
    elProcessBar     = document.getElementById("process-bar");
    elProcessMsg     = document.getElementById("process-msg");
    elResultsSection     = document.getElementById("results-section");
    elFluorGFP           = document.getElementById("fluor-gfp");

    // Culture mode radio cards — update visual selection state on change
    document.querySelectorAll('input[name="culture-mode"]').forEach(radio => {
        radio.addEventListener("change", () => {
            document.querySelectorAll(".culture-mode-card").forEach(card => card.classList.remove("selected"));
            radio.closest(".culture-mode-card").classList.add("selected");
            updateFedbatchSettings();
            updateModeAdvice();
        });
    });
    elFluorTMRM          = document.getElementById("fluor-tmrm");
    elFluorBODIPY        = document.getElementById("fluor-bodipy");
    elFluorCellROX       = document.getElementById("fluor-cellrox");
    document.getElementById("process-cytometry").addEventListener("change", updateCytometrySettings);
    document.querySelectorAll(".fluor-check").forEach(input => input.addEventListener("change", updateCytometrySettings));
    document.getElementById("phase-method").addEventListener("change", updatePhaseMethodHint);
    updateFedbatchSettings();
    updateCytometrySettings();
    updatePhaseMethodHint();

    elAnalyzeBtn.addEventListener("click", () => {
        if (selectedFile) handleFile(selectedFile);
    });

    document.getElementById("step-setup").addEventListener("click", () => showView("setup"));
    document.getElementById("step-results").addEventListener("click", () => showView("results"));
    document.getElementById("batch-postfeed-warning-action").addEventListener("click", () => showView("setup"));
    document.getElementById("btn-example").addEventListener("click", loadExample);
    document.getElementById("btn-template").addEventListener("click", downloadTemplate);
    document.getElementById("mode-advice-switch").addEventListener("click", event => {
        document.getElementById(event.currentTarget.dataset.mode).click();
    });
    document.getElementById("btn-retry-init").addEventListener("click", () => {
        // A blocked <script> cannot be fetched again without reloading the page.
        if (typeof loadPyodide === "undefined") location.reload();
        else startEngine();
    });
    document.getElementById("btn-figure-options").addEventListener("click", event => {
        const hidden = document.getElementById("clone-colors-section").classList.toggle("d-none");
        event.currentTarget.setAttribute("aria-expanded", String(!hidden));
    });
    const pdfModal = document.getElementById("pdf-modal");
    pdfModal.addEventListener("click", event => { if (event.target === pdfModal) closePdfModal(); });
    pdfModal.addEventListener("close", () => document.body.append(document.getElementById("toasts")));
    document.getElementById("pdf-chart-list").addEventListener("change", event => {
        const group = event.target.dataset.toggleGroup;
        if (group) pdfCheckboxes(group).forEach(box => { box.checked = event.target.checked; });
        updatePdfSelection();
    });

    setupDropZone();
    setupTabResizeListener();
    startEngine();
});

/** Switch between setup, processing and results without discarding any of them. */
function showView(view) {
    elUploadSection.classList.toggle("d-none", view !== "setup");
    elProcessSection.classList.toggle("d-none", view !== "processing");
    elResultsSection.classList.toggle("d-none", view !== "results");
    const setup = document.getElementById("step-setup"), done = document.getElementById("step-results");
    setup.disabled = view === "processing";
    done.disabled = view === "processing" || !results;
    setup.toggleAttribute("aria-current", view !== "results");
    done.toggleAttribute("aria-current", view === "results");
    if (view !== "results") setup.setAttribute("aria-current", "step");
    else done.setAttribute("aria-current", "step");
    window.scrollTo(0, 0);
    if (view === "results") resizeActiveCharts();
}

/** The window may have changed size while the results were hidden. */
function resizeActiveCharts() {
    requestAnimationFrame(() => requestAnimationFrame(() => {
        document.querySelectorAll(".tab-pane.active .js-plotly-plot").forEach(div => {
            if (div.offsetParent && div._fullLayout) Promise.resolve(Plotly.Plots.resize(div)).then(() => fitRelativeHeatmap(div));
        });
    }));
}

function updateFedbatchSettings() {
    const fedbatch = document.getElementById("mode-fedbatch").checked;
    const settings = document.getElementById("fedbatch-settings");
    settings.classList.toggle("d-none", !fedbatch);
    settings.querySelectorAll("input, select").forEach(input => { input.disabled = !fedbatch; });
}

const PHASE_METHOD_HINTS = {
    integral: "Measured balance ÷ cell exposure.",
    duration_weighted: "Only to reproduce analyses made before December 2026.",
};

function updatePhaseMethodHint() {
    const select = document.getElementById("phase-method");
    document.getElementById("phase-method-hint").textContent = PHASE_METHOD_HINTS[select.value] || "";
}

function updateCytometrySettings() {
    const enabled = document.getElementById("process-cytometry").checked;
    const channels = document.getElementById("cytometry-channels");
    channels.disabled = !enabled;
    channels.classList.toggle("d-none", !enabled);
    const count = document.querySelectorAll(".fluor-check:checked").length;
    document.getElementById("cytometry-status").textContent = enabled
        ? `${count} ${count === 1 ? "channel" : "channels"}`
        : fileInfo?.columns.some(([label]) => label === "Cytometry") ? "Found in your file" : "";
}

// ── Pyodide initialization ─────────────────────────────────────────────────────
function startEngine() {
    enginePromise = initPyodide();
    enginePromise.catch(() => {});  // reported in the status line; handleFile awaits it again
}

async function initPyodide() {
    try {
        hide(document.getElementById("btn-retry-init"));
        elInitSection.classList.remove("is-error");
        show(elInitSection);
        setInitProgress("Loading analysis engine…", 10);
        await ensurePlotly();
        if (typeof loadPyodide === "undefined") throw new Error("check your connection");
        pyodide ??= await loadPyodide();
        setInitProgress("Loading analysis engine…", 40);
        await pyodide.loadPackage(["pandas", "numpy", "scipy"]);
        setInitProgress("Loading analysis engine…", 80);
        const resp = await fetch("clonalyzer.py?v=" + Date.now());
        if (!resp.ok) throw new Error("could not load clonalyzer.py");
        await pyodide.runPythonAsync(await resp.text());
        hide(elInitSection);
        document.body.dataset.engine = "ready";
    } catch (err) {
        console.error(err);
        elInitMsg.textContent = "The analysis engine did not load: " + err.message;
        elInitSection.classList.add("is-error");
        show(document.getElementById("btn-retry-init"));
        throw new Error("The analysis engine did not load. Use Retry below.");
    }
}

async function ensurePlotly() {
    if (window.Plotly?.newPlot) return;
    if (plotlyLoadPromise) return plotlyLoadPromise;
    plotlyLoadPromise = (async () => {
        const sources = ["vendor/plotly-2.35.2.min.js",
            "https://cdn.plot.ly/plotly-2.35.2.min.js",
            "https://cdn.jsdelivr.net/npm/plotly.js-dist@2.35.2/plotly.min.js"];
        for (const src of sources) {
            try {
                await new Promise((resolve, reject) => {
                    const script = document.createElement("script");
                    const timer = setTimeout(() => {
                        script.remove();
                        reject(new Error("Timeout"));
                    }, 12000);
                    script.src = src;
                    script.onload = () => { clearTimeout(timer); resolve(); };
                    script.onerror = () => { clearTimeout(timer); script.remove(); reject(new Error(src)); };
                    document.head.appendChild(script);
                });
                if (window.Plotly?.newPlot) return;
            } catch (err) { console.warn("Could not load Plotly:", src); }
        }
        throw new Error("Could not load Plotly to draw the charts. Retry loading; " +
            "if you publish the app, ship the vendor folder next to index.html.");
    })();
    try { await plotlyLoadPromise; }
    finally { plotlyLoadPromise = null; }
}

function setInitProgress(msg, pct) {
    elInitMsg.textContent       = msg;
    elInitBar.style.width       = pct + "%";
    elInitBar.setAttribute("aria-valuenow", pct);
    // Analyze can be pressed before the engine is ready: show the same wait there.
    if (!elProcessSection.classList.contains("d-none")) setProcessProgress(msg, pct);
}

// ── Drop zone ──────────────────────────────────────────────────────────────────
function setupDropZone() {
    elDropZone.addEventListener("dragover", e => {
        e.preventDefault();
        elDropZone.classList.add("drag-over");
    });
    elDropZone.addEventListener("dragleave", () => {
        elDropZone.classList.remove("drag-over");
    });
    elDropZone.addEventListener("drop", e => {
        e.preventDefault();
        elDropZone.classList.remove("drag-over");
        const file = e.dataTransfer.files[0];
        if (file) selectFile(file);
    });
    const browse = () => {
        elFileInput.value = "";  // picking the same file again must reload its edits
        elFileInput.click();
    };
    elDropZone.addEventListener("click", browse);
    elDropZone.addEventListener("keydown", e => {
        if (e.target === elDropZone && (e.key === "Enter" || e.key === " ")) {
            e.preventDefault();
            browse();
        }
    });
    elFileInput.addEventListener("change", e => {
        if (e.target.files[0]) selectFile(e.target.files[0]);
    });
}

const REQUIRED_COLUMNS = ["t_hr", "Clone", "Rep", "VCD"];
// [label, columns]: what the file summary reports as available.
const COLUMN_LABELS = [
    ["VCD", ["VCD"]], ["Dead cells", ["DCD"]], ["Viability", ["Viab_pct"]], ["Glucose", ["Glc_g_L"]],
    ["Lactate", ["Lac_g_L"]], ["Glutamine", ["Gln_mM"]], ["Glutamate", ["Glu_mM"]], ["Product", ["rP_mg_L"]],
    ["Osmolarity", ["OsM"]], ["pH", ["pH"]], ["O2", ["O2"]], ["CO2", ["CO2"]], ["Volume", ["Vol_mL"]],
    ["Cytometry", ["GFP_mean", "TMRM_mean", "Bodipy_mean", "CellROX_mean"]],
];
const TEMPLATE_COLUMNS = ["t_hr", "Clone", "Rep", "VCD", "DCD", "Viab_pct", "is_post_feed", "Vol_mL", "Vol_Removed_mL",
    "Glc_g_L", "Lac_g_L", "Gln_mM", "Glu_mM", "rP_mg_L", "OsM", "pH", "O2", "CO2", "GFP_mean", "GFP_std",
    "TMRM_mean", "TMRM_std", "Bodipy_mean", "Bodipy_std", "CellROX_mean", "CellROX_std"];

/** Split CSV text into rows of trimmed cells, honoring quoted fields. */
function parseCsv(text, delimiter, limit = Infinity) {
    const rows = [];
    let row = [], cell = "", quoted = false;
    const endRow = () => { row.push(cell.trim()); rows.push(row); row = []; cell = ""; };
    for (let i = 0; i < text.length && rows.length < limit; i++) {
        const ch = text[i];
        if (quoted) {
            if (ch !== '"') cell += ch;
            else if (text[i + 1] === '"') { cell += '"'; i++; }
            else quoted = false;
        } else if (ch === '"') quoted = true;
        else if (ch === delimiter) { row.push(cell.trim()); cell = ""; }
        else if (ch === "\n" || ch === "\r") { if (ch === "\r" && text[i + 1] === "\n") i++; endRow(); }
        else cell += ch;
    }
    if ((cell || row.length) && rows.length < limit) endRow();
    return rows;
}

/** Describe a CSV for the setup screen. The Python loader stays the authority on validity. */
function inspectCsv(rawText) {
    const text = rawText.replace(/^\uFEFF/, "");
    let best = {found: [], delimiter: ",", headerRow: 0, names: []};
    for (const delimiter of [",", ";", "\t"]) {
        parseCsv(text, delimiter, 2).forEach((names, headerRow) => {
            const found = REQUIRED_COLUMNS.filter(name => names.includes(name));
            if (found.length > best.found.length) best = {found, delimiter, headerRow, names};
        });
    }
    const missing = REQUIRED_COLUMNS.filter(name => !best.found.includes(name));
    if (missing.length) return {missing, columns: []};
    const rows = parseCsv(text, best.delimiter).slice(best.headerRow + 1).filter(row => row.some(Boolean));
    const column = name => {
        const index = best.names.indexOf(name);
        return index < 0 ? [] : rows.map(row => row[index] || "");
    };
    const clones = column("Clone"), reps = column("Rep");
    const times = column("t_hr").filter(Boolean).map(value => Number(value.replace(",", "."))).filter(Number.isFinite);
    return {
        missing, samples: rows.length,
        clones: new Set(clones.filter(Boolean)).size,
        cultures: new Set(clones.map((clone, i) => JSON.stringify([clone, reps[i]]))).size,
        start: times.reduce((a, b) => Math.min(a, b), Infinity),
        end: times.reduce((a, b) => Math.max(a, b), -Infinity),
        columns: COLUMN_LABELS.filter(([, names]) => names.some(name => column(name).some(Boolean))),
        hasVolume: best.names.includes("Vol_mL"),
        hasPostFeed: column("is_post_feed").some(value => ["true", "1", "si", "sí", "yes"].includes(value.toLowerCase())),
    };
}

async function selectFile(file) {
    if (!file.name.toLowerCase().endsWith(".csv")) {
        notify("Choose a CSV file.", "error");
        return;
    }
    selectedFile = file;
    let info;
    try { info = inspectCsv(await file.text()); }
    catch (err) { console.error(err); info = {missing: [], columns: [], error: "This file could not be read."}; }
    if (selectedFile !== file) return;  // another file was chosen meanwhile
    fileInfo = info;

    elDropZone.querySelector(".dz-default-state").classList.add("d-none");
    const fileState = elDropZone.querySelector(".dz-file-state");
    fileState.classList.remove("d-none");
    fileState.querySelector(".dz-filename").textContent = file.name;
    elDropZone.classList.add("dz-ready");
    hide(document.getElementById("analysis-error"));

    const problem = info.error
        || (info.missing.length ? `Missing columns: ${info.missing.join(", ")}. Names must match exactly, in row 1 or 2.` : "")
        || (!info.samples ? "This file has headers but no samples." : "");
    const error = document.getElementById("file-error");
    error.textContent = problem;
    error.classList.toggle("d-none", !problem);
    if (info.missing.length) document.getElementById("csv-spec").open = true;

    document.getElementById("file-summary").classList.toggle("d-none", Boolean(problem));
    if (!problem) {
        for (const [id, value] of [["clones", info.clones], ["cultures", info.cultures], ["samples", info.samples],
            ["time", Number.isFinite(info.start) ? `${info.start}–${info.end}` : "—"]]) {
            document.getElementById(`stat-${id}`).textContent = value;
        }
        document.getElementById("file-columns").replaceChildren(...info.columns.map(([label]) => {
            const chip = document.createElement("li"); chip.textContent = label; return chip;
        }));
    }
    updateModeAdvice();
    updateCytometrySettings();
    setAnalyzeReady(!problem, problem ? "Fix the file to continue" : "");
}

function setAnalyzeReady(ready, hint) {
    elAnalyzeBtn.disabled = !ready;
    elAnalyzeHint.textContent = hint;
}

/** Point out a culture mode that does not match the file; the choice stays with the user. */
function updateModeAdvice() {
    const fedbatch = document.getElementById("mode-fedbatch").checked;
    const advice = document.getElementById("mode-advice");
    const button = document.getElementById("mode-advice-switch");
    let text = "";
    if (fileInfo?.samples) {
        const lacks = [!fileInfo.hasVolume && "Vol_mL", !fileInfo.hasPostFeed && "post-feed samples"].filter(Boolean);
        if (!fedbatch && !lacks.length) text = "This file has feeds and volumes.";
        if (fedbatch && lacks.length) text = `This file has no ${lacks.join(" or ")}.`;
    }
    document.getElementById("mode-advice-text").textContent = text;
    button.textContent = fedbatch ? "Use Batch" : "Use Fed-batch";
    button.dataset.mode = fedbatch ? "mode-batch" : "mode-fedbatch";
    advice.classList.toggle("d-none", !text);
}

async function loadExample() {
    try {
        const response = await fetch("examples/synthetic-demo.csv");
        if (!response.ok) throw new Error(`HTTP ${response.status}`);
        await selectFile(new File([await response.blob()], "synthetic-demo.csv", {type: "text/csv"}));
    } catch (err) {
        console.error(err);
        notify("The example could not be loaded.", "error");
    }
}

function downloadTemplate() {
    saveAs(new Blob([TEMPLATE_COLUMNS.join(",") + "\n"], {type: "text/csv;charset=utf-8"}), "clonalyzer-template.csv");
}

// ── Resize Plotly charts when a tab becomes visible ───────────────────────────
function setupTabResizeListener() {
    document.getElementById("plot-tabs")?.addEventListener("shown.bs.tab", e => {
        const paneId = e.target.getAttribute("data-bs-target");
        const pane = document.querySelector(paneId);
        const workspace = document.querySelector(".figure-workspace");
        const offset = getComputedStyle(document.querySelector(".md-action-bar")).position === "sticky" ? 80 : 0;
        const top = workspace.getBoundingClientRect().top - offset;
        if (top < 0) window.scrollBy(0, top);
        e.target.scrollIntoView({block: "nearest", inline: "nearest"});
        pane?.querySelectorAll(".js-plotly-plot").forEach(div => {
            Promise.resolve(Plotly.Plots.resize(div)).then(() => fitRelativeHeatmap(div));
        });
    });
    window.addEventListener("resize", () => {
        document.querySelectorAll('.tab-pane.active .js-plotly-plot').forEach(plot => {
            requestAnimationFrame(() => fitRelativeHeatmap(plot));
        });
    });
}

async function fitRelativeHeatmap(plot) {
    if (!plot?._fullLayout || !plot.data || plot.layout?.meta?.window?.kind !== "relative_heatmap") return;
    const right = plot._fullLayout.xaxis.domain[1];
    const index = plot.data.findIndex(trace => trace.type === "heatmap" && trace.showscale);
    if (index >= 0) await Plotly.restyle(plot, {"colorbar.x": right + .025}, [index]);
}

// ── File processing ────────────────────────────────────────────────────────────
async function handleFile(file) {
    // A pending window update belongs to the previous results.
    windowSession++;
    clearTimeout(comparisonTask.timer);
    showView("processing");
    setProcessProgress("Reading file…", 2);

    try {
        elAnalyzeBtn.disabled = true;
        hide(document.getElementById("analysis-error"));
        const csvText       = await file.text().catch(() => {
            throw new Error("The file changed on disk. Choose it again.");
        });
        const selectedMode  = document.querySelector('input[name="culture-mode"]:checked')?.value ?? "batch";
        const useVolume     = selectedMode === "fedbatch";
        const yieldLimits = ["min-delta-glucose", "min-delta-glutamine"].map(id => {
            const raw = document.getElementById(id).value.trim();
            const value = Number(raw);
            if (!raw || !Number.isFinite(value) || value < 0) {
                throw new Error("Minimum consumption must be a number ≥ 0.");
            }
            return value;
        });

        // Build comma-separated list of enabled fluorescence channels
        const fluorParts = [];
        const processCytometry = document.getElementById("process-cytometry").checked;
        if (processCytometry) {
            if (elFluorGFP?.checked)     fluorParts.push("GFP");
            if (elFluorTMRM?.checked)    fluorParts.push("TMRM");
            if (elFluorBODIPY?.checked)  fluorParts.push("BODIPY");
            if (elFluorCellROX?.checked) fluorParts.push("CellROX");
            if (!fluorParts.length) throw new Error("Choose at least one cytometry channel, or turn cytometry off.");
        }
        const fluorChannels = fluorParts.length ? fluorParts.join(",") : "";

        await enginePromise;
        pyodide.globals.set("_progress_cb",    (msg, pct) => setProcessProgress(msg, pct));
        pyodide.globals.set("_csv_text",        csvText);
        pyodide.globals.set("_volume_after_sampling", document.getElementById("volume-basis").value === "after");
        pyodide.globals.set("_use_volume",      useVolume);
        pyodide.globals.set("_phase_method",    document.getElementById("phase-method").value);
        pyodide.globals.set("_fluor_channels",  fluorChannels);
        pyodide.globals.set("_min_delta_glucose", yieldLimits[0]);
        pyodide.globals.set("_min_delta_glutamine", yieldLimits[1]);

        const pyResult = await pyodide.runPythonAsync(
            `run_analysis(_csv_text, progress_cb=_progress_cb, use_volume=_use_volume, fluor_channels=_fluor_channels, volume_after_sampling=_volume_after_sampling, min_delta_glucose=_min_delta_glucose, min_delta_glutamine=_min_delta_glutamine, phase_method=_phase_method)`
        );

        results = deepConvert(pyResult);
        pyResult.destroy();
        chartEdits.clear();

        // Show the section first: Plotly needs a laid-out container to size charts.
        showView("results");
        displayResults(results);

    } catch (err) {
        console.error(err);
        results = null;  // the engine no longer holds the previous analysis
        showView("setup");
        const error = document.getElementById("analysis-error");
        // Pyodide prefixes the message with a Python traceback.
        error.textContent = String(err.message).trim().split("\n").pop().replace(/^\w*Error: /, "");
        show(error);
    } finally {
        elAnalyzeBtn.disabled = false;
    }
}

function setProcessProgress(msg, pct) {
    elProcessMsg.textContent     = msg;
    elProcessBar.style.width     = pct + "%";
    elProcessBar.setAttribute("aria-valuenow", pct);
}

// ── Results rendering ──────────────────────────────────────────────────────────
function displayResults(r) {
    document.getElementById("results-file").textContent = selectedFile?.name || "";
    document.getElementById("results-file").title = selectedFile?.name || "";
    const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;
    document.getElementById("results-meta").textContent = [
        r.info.scenario === "variable_volume" ? "Fed-batch" : "Batch",
        plural(r.info.clones.length, "clone"), plural(fileInfo.cultures, "culture")].join(" · ");
    const control = document.getElementById("analysis-control");
    control.replaceChildren(...r.info.clones.map(clone => new Option(clone, clone)));
    control.value = selectedControl();
    const integral = document.getElementById("ivcd-basis");
    integral.value = r.info.comparison_settings.ivcd_basis || "biological";
    integral.onchange = () => scheduleWindowUpdate("exp");
    control.onchange = () => scheduleWindowUpdate("exp");
    const notes = document.getElementById("data-quality-notes");
    notes.replaceChildren();
    for (const message of r.info.warnings || []) {
        const li = document.createElement("li");
        li.textContent = message;
        notes.appendChild(li);
    }
    document.getElementById("data-quality").classList.toggle("d-none", !notes.children.length);
    document.getElementById("data-quality-count").textContent = String(notes.children.length);
    renderColorPickers(r.info.clones, r.info.palette || {});
    setupPaletteSelector();

    // Show/hide mode warnings
    const batchWarn     = document.getElementById("batch-postfeed-warning");
    const batchWarnTitle = document.getElementById("batch-postfeed-warning-title");
    const batchWarnText = document.getElementById("batch-postfeed-warning-text");
    const modeWarnings = r.info.mode_warnings || [];
    if (modeWarnings.length > 0) {
        batchWarnTitle.textContent = "Analyzed as Batch";
        batchWarnText.textContent = "The Fed-batch correction needs Vol_mL and post-feed samples (is_post_feed = TRUE).";
        batchWarn?.classList.remove("d-none");
    } else if (r.info.batch_postfeed_warning) {
        const n = r.info.n_postfeed_rows || 0;
        batchWarnTitle.textContent = `${n} post-feed sample${n !== 1 ? "s" : ""} analyzed in Batch mode`;
        batchWarnText.textContent = "Rates are not corrected for feed dilution. Fed-batch mode corrects it.";
        batchWarn?.classList.remove("d-none");
    } else {
        batchWarn?.classList.add("d-none");
    }

    // Show post-feed toggle for fed-batch datasets OR batch datasets with post-feed rows
    postFeedVisible = true;
    const pfBtn = document.getElementById("btn-toggle-postfeed");
    pfBtn.textContent = "Hide post-feed";
    if (r.info.scenario === "variable_volume" || r.info.batch_postfeed_warning) {
        pfBtn.classList.remove("d-none");
    } else {
        pfBtn.classList.add("d-none");
    }
    renderPlotTab("tab-scatter",      r.plots.scatter);
    renderPlotTab("tab-lines",        r.plots.lines);
    setupWindowViews(r.window_views);
    renderPlotTab("tab-correlations", r.plots.correlations);
    document.querySelector("#plot-tabs .nav-link")?.click();
    populateCustomCorrSelects(r.avail_cols || []);
    populateMultiAxisTool(r.info.clones || [], r.avail_cols || []);
    document.getElementById("custom-corr-gallery").innerHTML = "";
    document.getElementById("multi-axis-gallery").innerHTML = "";
    resizeActiveCharts();
}

// ── Clone color pickers ────────────────────────────────────────────────────────
function renderColorPickers(clones, palette) {
    const container = document.getElementById("clone-color-pickers");
    container.replaceChildren();
    clones.forEach((c, i) => {
        const chip = document.createElement("label");
        chip.className = "clone-color-chip";

        const input = document.createElement("input");
        input.type = "color";
        input.id = `clone-color-${i}`;
        input.value = palette[c] || "#000000";
        input.className = "clone-color-input";
        input.title = `Color for ${c}`;
        input.addEventListener("input", () => {
            document.getElementById("palette-select").value = "custom";
            document.getElementById("btn-apply-colors").disabled = false;
        });

        const label = document.createElement("span");
        label.className = "clone-name";
        label.textContent = c;

        chip.append(input, label);
        container.appendChild(chip);
    });
    document.getElementById("btn-apply-colors").disabled = true;
}

function setupPaletteSelector() {
    const select = document.getElementById("palette-select");
    select.replaceChildren(...Object.entries(CLONE_PALETTES).map(([key, palette]) => new Option(palette.name, key)));
    select.appendChild(new Option("Custom colors", "custom"));
    select.value = results.info.palette_scheme || "clonalyzer";
    select.onchange = applySelectedPalette;
}

async function applySelectedPalette() {
    const select = document.getElementById("palette-select");
    const palette = CLONE_PALETTES[select.value];
    if (!palette) return;
    try { assertWindowViewsCurrent(); }
    catch (error) { select.value = results.info.palette_scheme || "clonalyzer"; notify(error.message, "error"); return; }
    let colorIndex = 0;
    const colors = palette.colors.filter(color => color.toLowerCase() !== CONTROL_COLOR);
    const base = {};
    results.info.clones.forEach(clone => {
        base[clone] = select.value === "clonalyzer" ? results.info.default_palette[clone]
            : clone === selectedControl() ? CONTROL_COLOR : colors[colorIndex++ % colors.length];
    });
    results.info.base_palette = base;
    const effective = controlPalette(base);
    results.info.clones.forEach((clone, i) => { document.getElementById(`clone-color-${i}`).value = effective[clone]; });
    select.disabled = true;
    try { await applyCloneColors(); }
    finally { select.disabled = false; }
}

async function applyCloneColors() {
    const btn = document.getElementById("btn-apply-colors");
    btn.disabled = true;
    btn.textContent = "Applying…";
    try {
        assertWindowViewsCurrent();
        const clones = results.info.clones;
        const base = {...results.info.base_palette};
        clones.forEach((c, i) => {
            const el = document.getElementById(`clone-color-${i}`);
            if (el) base[c] = el.value;
        });
        const palette = controlPalette(base, base[selectedControl()] || CONTROL_COLOR);

        pyodide.globals.set("_palette_json", JSON.stringify(base));
        const pyResult = await pyodide.runPythonAsync("regenerate_plots(_palette_json)");
        const newPlots = deepConvert(pyResult);
        pyResult.destroy();

        results.plots = newPlots;
        results.info.palette = palette;
        results.info.base_palette = base;
        results.info.palette_scheme = document.getElementById("palette-select").value;
        renderPlotTab("tab-scatter",      newPlots.scatter);
        renderPlotTab("tab-lines",        newPlots.lines);
        renderPlotTab("tab-bars",         newPlots.bars);
        renderPlotTab("tab-stationary",   newPlots.stationary);
        renderPlotTab("tab-heatmap",      newPlots.heatmap);
        renderPlotTab("tab-correlations", newPlots.correlations);

        btn.disabled = true;
        resizeActiveCharts();
        // Clear custom correlations (they'll be regenerated with new colors on demand)
        document.getElementById("custom-corr-gallery").innerHTML = "";
        document.getElementById("multi-axis-gallery").innerHTML = "";
    } catch (err) {
        notify("Colors not applied: " + err.message, "error");
        btn.disabled = false;
        console.error(err);
    } finally {
        btn.textContent = "Apply colors";
    }
}

// Readable names for the chart stems produced by clonalyzer.py.
const CHART_NAMES = {
    VCD: "Viable cell density", Glc: "Glucose", Lac: "Lactate", Gln: "Glutamine", Glu: "Glutamate",
    Product: "Product titer", Vol: "Volume", Mu: "Growth rate (µ)", qGlc: "Glucose uptake (qGlc)",
    qLac: "Lactate production (qLac)", qGln: "Glutamine uptake (qGln)", qGlu: "Glutamate production (qGlu)",
    qC: "Carbon uptake (qC)", qP: "Specific productivity (qP)", YLacGlc: "Lactate / glucose yield",
    YGluGln: "Glutamate / glutamine yield", YCellsGlc: "Cells / glucose yield", YCellsGlu: "Cells / glutamate yield",
    IVCD: "Viable cell integral (IVCD)", ITVC: "Total viable cell integral (ITVC)",
    CumulativeCarbon: "Cumulative carbon", TotalCarbon: "Total carbon", Bodipy: "BODIPY", CellRox: "CellROX",
};
const SHORT_NAMES = {mu: "µ", YLacGlc: "Y Lac/Glc", YGluGln: "Y Glu/Gln", Bodipy: "BODIPY", CellRox: "CellROX"};

/** Reserve each chart's own height: Plotly measures its container when it redraws. */
function chartHeight(spec) {
    return spec?.layout.height ? ` style="height:${Number(spec.layout.height)}px"` : "";
}

function chartTitle(fname) {
    const stem = fname.replace(/^\d+[a-z]?_/, "").replace(/_(Exp|Stat)$/, "");
    if (stem.includes("_vs_")) return stem.split("_vs_").map(part => SHORT_NAMES[part] || part).join(" vs ");
    const rate = stem.match(/^d(\w+)_dt$/);
    if (rate) return `${CHART_NAMES[rate[1]] || rate[1]} rate of change`;
    return CHART_NAMES[stem] || stem.replace(/_/g, " ");
}

/**
 * Render a tab of Plotly charts.
 * Keys starting with "__section__" are treated as section headers, not plots.
 * @param {string} tabId  - id of the inner <div> inside the tab pane
 * @param {Object} plotsData - { fname: { traces, layout } | null }
 */
function renderPlotTab(tabId, plotsData) {
    const container = document.getElementById(tabId);
    if (!container) return;
    container.querySelectorAll(".js-plotly-plot").forEach(div => Plotly.purge(div));

    const entries = Object.entries(plotsData || {}).filter(([k]) => !k.startsWith("__section__"));
    if (entries.length === 0) {
        container.innerHTML = `<p class="empty-view">Your file has no data for this view.</p>`;
        return;
    }

    // Build card grid, inserting section headers for __section__ sentinels
    const allEntries = Object.entries(plotsData || {});
    const sections = allEntries.filter(([k]) => k.startsWith("__section__")).map(([k]) => k.slice("__section__".length));
    const jump = sections.length < 2 ? "" : `<div class="col-12"><nav class="chips section-jump" aria-label="Sections">${
        sections.map((title, i) => `<a href="#${tabId}-section-${i}">${escapeHtml(title)}</a>`).join("")}</nav></div>`;
    container.innerHTML = jump + allEntries.map(([fname, spec]) => {
        if (fname.startsWith("__section__")) {
            const title = fname.slice("__section__".length);
            return `<div class="col-12"><h2 class="plots-section-header" id="${tabId}-section-${sections.indexOf(title)}">${escapeHtml(title)}</h2></div>`;
        }
        const heatmap = tabId === "tab-heatmap";
        return `
        <div class="col-12 ${heatmap ? "" : "col-lg-6"} mb-3">
            <div class="card ${heatmap ? "heatmap-card" : ""} h-100">
                <div class="card-header"><h3>${escapeHtml(heatmap ? "Heatmap" : chartTitle(fname))}</h3></div>
                <div class="card-body">
                    <div id="plot-${tabId}-${fname}" class="plotly-chart"${chartHeight(spec)}></div>
                </div>
            </div>
        </div>`;
    }).join("");

    // Render each Plotly chart (skip sentinels)
    for (const [fname, spec] of allEntries) {
        if (!fname.startsWith("__section__") && spec) {
            const plotId = `plot-${tabId}-${fname}`;
            const edit = chartEdits.get(plotId);
            if (edit) applyChartEdit(spec, edit);
            Plotly.newPlot(plotId, spec.traces, spec.layout, PLOTLY_CONFIG).then(fitRelativeHeatmap);
            if (tabId !== "tab-heatmap") attachChartEditor(document.getElementById(plotId), spec);
        }
    }
}

function escapeHtml(value) {
    return String(value).replace(/[&<>"']/g, c =>
        ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
}

function applyChartEdit(spec, edit) {
    spec.layout.title = {...spec.layout.title, text: edit.title};
    spec.layout.margin = {...spec.layout.margin, t: Math.max(spec.layout.margin?.t || 20, edit.title ? 55 : 20)};
    for (const axis of ["xaxis", "yaxis"]) {
        if (axis === "xaxis" && spec.layout.meta?.clone_axis) {
            spec.layout[axis].title = edit[axis].title;
        } else {
            spec.layout[axis] = {...spec.layout[axis], ...edit[axis]};
        }
    }
    for (const trace of spec.traces) {
        if (trace.type === "scatter") {
            trace.marker = {...trace.marker, size: edit.markerSize};
            trace.line = {...trace.line, width: edit.lineWidth};
        }
        if (trace.error_y) trace.error_y.visible = edit.errors;
    }
}

function attachChartEditor(plot, spec) {
    const editor = document.createElement("form");
    editor.className = "chart-editor d-none";
    editor.id = `editor-${plot.id}`;
    const toggle = document.createElement("button");
    toggle.type = "button";
    toggle.className = "icon-btn chart-edit-btn";
    toggle.title = "Edit chart";
    toggle.setAttribute("aria-label", "Edit chart");
    toggle.setAttribute("aria-expanded", "false");
    toggle.setAttribute("aria-controls", editor.id);
    toggle.innerHTML = `<svg class="icon" aria-hidden="true"><use href="#i-edit"/></svg>`;
    toggle.addEventListener("click", () => {
        toggle.setAttribute("aria-expanded", String(!editor.classList.toggle("d-none")));
    });
    const titleText = v => typeof v === "string" ? v : v?.text || "";
    const field = (name, label, value, type = "text") => `<label>${label}
        <input class="form-control" name="${name}" type="${type}"
               ${type === "number" ? 'step="any"' : ''} value="${escapeHtml(value ?? "")}"></label>`;
    const axisFields = (axis, prefix) => {
        const cfg = spec.layout[axis] || {};
        const numeric = cfg.type !== "category" && !(axis === "xaxis" && spec.layout.meta?.clone_axis);
        const bounds = cfg.autorange ? [] : (cfg.range || []);
        const raw = value => value == null ? "" : cfg.type === "log" ? 10 ** value : value;
        return field(`${prefix}label`, `${prefix.toUpperCase()} label`, titleText(cfg.title)) +
            (numeric ? field(`${prefix}min`, `${prefix.toUpperCase()} min (auto)`, raw(bounds[0]), "number") +
             field(`${prefix}max`, `${prefix.toUpperCase()} max (auto)`, raw(bounds[1]), "number") +
             `<label class="check"><input type="checkbox" name="${prefix}log" ${cfg.type === "log" ? 'checked' : ''}> ${prefix.toUpperCase()} log scale</label>` : "");
    };
    editor.innerHTML = `<div class="chart-editor-fields">
        ${field("title", "Title", titleText(spec.layout.title))}
        ${axisFields("xaxis", "x")}${axisFields("yaxis", "y")}
        ${field("markerSize", "Marker size", spec.traces.find(t => t.marker?.size)?.marker.size || 8, "number")}
        ${field("lineWidth", "Line width", spec.traces.find(t => t.line?.width)?.line.width || 2, "number")}
        <label class="check"><input type="checkbox" name="errors" ${spec.traces.some(t => t.error_y?.visible) ? 'checked' : ''}> Error bars (SD)</label>
        </div><button class="btn-md-outlined" type="submit">Apply</button>
        <span class="chart-editor-status" role="status"></span>`;
    editor.addEventListener("submit", async event => {
        event.preventDefault();
        const form = event.currentTarget;
        const data = new FormData(form);
        const status = editor.querySelector(".chart-editor-status");
        try {
            const edit = {title: data.get("title"), errors: data.has("errors")};
            for (const [name, max] of [["markerSize", 40], ["lineWidth", 12]]) {
                const value = Number(data.get(name));
                if (!Number.isFinite(value) || value <= 0 || value > max) throw new Error(`${name === "markerSize" ? "Marker size" : "Line width"}: use a value > 0 and ≤ ${max}.`);
                edit[name] = value;
            }
            for (const [axis, prefix] of [["xaxis", "x"], ["yaxis", "y"]]) {
                const category = spec.layout[axis]?.type === "category";
                const log = data.has(`${prefix}log`);
                const bounds = ["min", "max"].map(key => {
                    const raw = data.get(prefix + key);
                    if (raw == null || raw.trim() === "") return null;
                    const value = Number(raw);
                    if (!Number.isFinite(value) || (log && value <= 0)) throw new Error("Log limits must be positive; all limits must be finite.");
                    return value;
                });
                if (bounds.every(v => v !== null) && bounds[0] >= bounds[1]) throw new Error("Minimum must be less than maximum.");
                edit[axis] = {title: {text: data.get(prefix + "label")},
                    type: category ? "category" : log ? "log" : "linear",
                    autorange: bounds.every(v => v === null),
                    range: bounds.map(v => v === null ? null : log ? Math.log10(v) : v)};
            }
            applyChartEdit(spec, edit);
            await Plotly.react(plot, spec.traces, spec.layout, PLOTLY_CONFIG);
            chartEdits.set(plot.id, edit);
            status.textContent = "Applied";
        } catch (err) { status.textContent = err.message; }
    });
    plot.closest(".card").querySelector(".card-header").append(toggle);
    plot.parentElement.appendChild(editor);
}

// ── Recalculable phase summaries ───────────────────────────────────────────────
function setupWindowViews(views) {
    windowSession++;
    dirtyWindowViews.clear();
    clearTimeout(comparisonTask.timer);
    comparisonTask.version++;
    for (const slot of ["exp", "stat", "heatmap"]) {
        const panel = document.getElementById(`window-controls-${slot}`);
        const config = views[slot].config;
        const number = (name, label, value) => `<label>${label}<input id="${slot}-${name.includes("-") ? name : `window-${name}`}" name="${name}" type="number" min="0" step="any" class="form-control" value="${value}"></label>`;
        panel.innerHTML = `<div class="window-fields">
            ${slot === "heatmap" ? `<label>Show<select name="heatmap-mode" class="form-select"><option value="relative">Change vs control (%)</option><option value="zscore">Z-score</option></select></label><label data-role="phase-selector">Phase<select name="phase" class="form-select"><option value="exp">Exponential</option><option value="stat">Stationary</option></select></label><div class="window-output">Window<output data-role="window"></output></div>` :
              number("start", "From (h)", config.start) + number("end", "To (h)", config.end)}
            <label class="window-stats-toggle"><input id="${slot}-stats" name="stats" type="checkbox"> Test vs control</label>
            <label data-role="stats-field">Test<select name="test_method" class="form-select"><option value="welch_holm">Welch + Holm</option><option value="anova_tukey">ANOVA + Tukey</option></select></label>
            <label data-role="stats-field">α<select name="alpha" class="form-select"><option value="0.05">0.05</option><option value="0.01">0.01</option><option value="0.001">0.001</option></select></label></div>
            <div class="window-footer"><span class="window-status" data-role="status" role="status" aria-live="polite"></span>
            ${slot !== "heatmap" ? `<details class="growth-options window-details"><summary>Growth rate estimate</summary>
              <div class="window-fields">
              <label>Method<select id="${slot}-growth-method" name="growth-method" class="form-select"><option value="duration_weighted">Interval mean</option><option value="log_linear">Log-linear regression</option></select></label>
              ${number("growth-start", "From (h)", config.growth_start ?? config.start)}${number("growth-end", "To (h)", config.growth_end ?? config.end)}</div></details>` : ""}
            <details class="window-coverage window-details"><summary>Coverage notes</summary><ul class="window-notes" data-role="notes"></ul></details>
            <details class="window-comparisons window-details d-none"><summary>Comparisons</summary>
              <div class="table-responsive"><table class="table table-sm"><thead><tr><th>Parameter</th><th>Clone</th><th>Control</th><th>n clone</th><th>n control</th><th>Difference</th><th>p</th><th>p adjusted</th><th>Status</th></tr></thead><tbody></tbody></table></div>
            </details></div>`;
        panel.querySelector('[name="stats"]').checked = config.stats_enabled;
        panel.querySelector('[name="alpha"]').value = String(config.alpha);
        showStatsFields(panel);
        panel.querySelector('[name="test_method"]').value = config.test_method || "welch_holm";
        if (slot === "heatmap") {
            panel.querySelector('[name="phase"]').value = config.phase === "stat" ? "stat" : "exp";
            panel.querySelector('[name="heatmap-mode"]').value = config.kind === "relative_heatmap" ? "relative" : "zscore";
            panel.querySelector('[data-role="phase-selector"]').classList.toggle("d-none", config.kind === "relative_heatmap");
        } else {
            panel.querySelector('[name="growth-method"]').value = config.growth_method || "duration_weighted";
            panel.querySelectorAll('[name="growth-start"], [name="growth-end"]').forEach(input => { input.disabled = config.growth_method !== "log_linear"; });
        }
        panel.querySelectorAll("input, select").forEach(input => {
            input.addEventListener("change", () => {
                if (["stats", "alpha", "test_method"].includes(input.name)) {
                    for (const other of document.querySelectorAll(`.window-controls [name="${input.name}"]`)) {
                        if (input.type === "checkbox") other.checked = input.checked;
                        else other.value = input.value;
                    }
                }
                if (input.name === "growth-method") panel.querySelectorAll('[name="growth-start"], [name="growth-end"]').forEach(el => { el.disabled = input.value !== "log_linear"; });
                if (input.name === "heatmap-mode") panel.querySelector('[data-role="phase-selector"]').classList.toggle("d-none", input.value === "relative");
                scheduleWindowUpdate(slot);
            });
            if (input.type === "number") input.addEventListener("input", () => scheduleWindowUpdate(slot, 350));
        });
        applyWindowView(slot, views[slot]);
    }
}

/** The test and α only matter while comparisons are on. */
function showStatsFields(panel) {
    const enabled = panel.querySelector('[name="stats"]').checked;
    panel.querySelectorAll('[data-role="stats-field"]').forEach(field => field.classList.toggle("d-none", !enabled));
}

function setWindowStatus(slot, text, isError = false) {
    const status = document.querySelector(`#window-controls-${slot} [data-role="status"]`);
    status.textContent = text;
    status.classList.toggle("is-error", isError);
}

function scheduleWindowUpdate(slot, delay = 0) {
    comparisonTask.version++;
    clearTimeout(comparisonTask.timer);
    for (const viewSlot of Object.keys(WINDOW_GALLERIES)) {
        dirtyWindowViews.add(viewSlot);
        document.getElementById(WINDOW_GALLERIES[viewSlot]).classList.add("view-stale");
        const panel = document.getElementById(`window-controls-${viewSlot}`);
        setWindowStatus(viewSlot, "Updating…");
        showStatsFields(panel);
    }
    const version = comparisonTask.version, session = windowSession;
    comparisonTask.timer = setTimeout(() => {
        windowQueue = windowQueue.catch(() => {}).then(async () => {
            if (session !== windowSession || version !== comparisonTask.version) return;
            try {
                const panel = document.getElementById(`window-controls-${slot}`);
                const settings = {stats_enabled: panel.querySelector('[name="stats"]').checked,
                    control: document.getElementById("analysis-control").value,
                    alpha: Number(panel.querySelector('[name="alpha"]').value),
                    test_method: panel.querySelector('[name="test_method"]').value,
                    ivcd_basis: document.getElementById("ivcd-basis").value};
                const windows = {};
                for (const phase of ["exp", "stat"]) {
                    const controls = document.getElementById(`window-controls-${phase}`);
                    const rawStart = controls.querySelector('[name="start"]').value;
                    const rawEnd = controls.querySelector('[name="end"]').value;
                    const start = Number(rawStart), end = Number(rawEnd);
                    if (!rawStart || !rawEnd || !Number.isFinite(start) || !Number.isFinite(end) || start < 0 || start >= end) {
                        throw new Error(`the ${phase === "exp" ? "exponential" : "stationary"} window needs 0 ≤ from < to, in hours.`);
                    }
                    const growthMethod = controls.querySelector('[name="growth-method"]').value;
                    const growthStart = growthMethod === "log_linear" ? controls.querySelector('[name="growth-start"]').value.trim() : String(start);
                    const growthEnd = growthMethod === "log_linear" ? controls.querySelector('[name="growth-end"]').value.trim() : String(end);
                    if (!growthStart || !growthEnd) throw new Error("enter both growth window limits.");
                    windows[phase] = {start, end, growth_method: growthMethod, growth_start: Number(growthStart), growth_end: Number(growthEnd)};
                }
                windows.heatmap = {phase: document.querySelector('#window-controls-heatmap [name="phase"]').value,
                    mode: document.querySelector('#window-controls-heatmap [name="heatmap-mode"]').value};
                pyodide.globals.set("_comparison_request_json", JSON.stringify({settings, windows, clone_order: results.info.clones}));
                const proxy = await pyodide.runPythonAsync("update_comparison_views_json(_comparison_request_json)");
                let response;
                try { response = deepConvert(proxy); } finally { proxy.destroy(); }
                if (session !== windowSession || version !== comparisonTask.version) return;
                applyComparisonViews(response);
            } catch (error) {
                if (session === windowSession && version === comparisonTask.version) {
                    for (const viewSlot of Object.keys(WINDOW_GALLERIES)) {
                        setWindowStatus(viewSlot, `Not updated: ${error.message}`, true);
                    }
                }
            }
        });
    }, delay);
}

function applyComparisonViews(response) {
    const oldClones = results.info.clones;
    const changed = JSON.stringify(oldClones) !== JSON.stringify(response.clones);
    const paletteChanged = response.clones.some(clone => results.info.palette[clone] !== response.palette[clone]);
    results.info.clones = response.clones;
    results.info.comparison_settings = response.settings;
    results.info.palette = response.palette;
    results.info.base_palette = response.base_palette;
    document.getElementById("analysis-control").value = response.settings.control;
    results.comparison_settings = response.settings;
    Object.assign(results.plots, response.plots);
    for (const slot of Object.keys(WINDOW_GALLERIES)) applyWindowView(slot, response.window_views[slot]);
    for (const [family, tab] of [["scatter", "tab-scatter"], ["lines", "tab-lines"], ["correlations", "tab-correlations"]]) {
        if (response.plots[family]) renderPlotTab(tab, response.plots[family]);
    }
    if (changed || paletteChanged) renderColorPickers(response.clones, response.palette);
    if (changed) {
        const rank = clone => response.clones.indexOf(clone);
        for (const select of document.querySelectorAll('#analysis-control, #multi-clone')) {
            const selected = select.value;
            const options = [...select.options].sort((a, b) => rank(a.value) - rank(b.value));
            select.replaceChildren(...options);
            select.value = selected;
        }
        document.querySelectorAll('#custom-corr-gallery .js-plotly-plot, #multi-axis-gallery .js-plotly-plot').forEach(plot => {
            const traces = [...plot.data].sort((a, b) => rank(a.meta?.clone) - rank(b.meta?.clone));
            if (plot.closest('#custom-corr-gallery')) {
                for (const trace of traces) {
                    const color = response.palette[trace.meta?.clone];
                    if (color && trace.marker) trace.marker.color = color;
                    if (color && trace.line) trace.line.color = color;
                }
            }
            Plotly.react(plot, traces, plot.layout, PLOTLY_CONFIG);
        });
    }
}

function applyWindowView(slot, view) {
    results.window_views[slot] = view;
    results.plots[WINDOW_FAMILIES[slot]] = view.plots;
    if (slot === "exp") results.summary_csv = view.summary_csv;
    const panel = document.getElementById(`window-controls-${slot}`);
    const config = view.config;
    setWindowStatus(slot, `${config.phase === "both" ? "Both phases" : `${config.start} to ${config.end} h`} · ${config.stats_enabled ? `${config.test} · α=${config.alpha}` : "no statistical test"}`);
    const output = panel.querySelector('[data-role="window"]');
    if (output) output.textContent = config.phase === "both"
        ? `${config.exp_window.start} to ${config.exp_window.end} h / ${config.stat_window.start} to ${config.stat_window.end} h`
        : `${config.start} to ${config.end} h`;
    if (slot !== "heatmap") {
        panel.querySelector('[name="growth-start"]').value = config.growth_start;
        panel.querySelector('[name="growth-end"]').value = config.growth_end;
    }
    panel.querySelector(".window-comparisons summary").textContent = `Comparisons · ${config.test}`;
    const notes = panel.querySelector('[data-role="notes"]');
    notes.replaceChildren(...view.notes.map(note => {
        const li = document.createElement("li"); li.textContent = note; return li;
    }));
    panel.querySelector(".window-coverage").classList.toggle("d-none", !view.notes.length);
    const table = panel.querySelector("tbody");
    const statuses = {ok: "Calculated", insufficient_replicates: "Needs ≥2 cultures per group", zero_variance: "Zero variance", undefined_test: "Unavailable"};
    table.replaceChildren(...view.statistics.map(row => {
        const tr = document.createElement("tr");
        const format = value => value == null ? "N/A" : Number(value).toPrecision(4);
        for (const value of [row.label, row.clone, row.control, row.n_clone, row.n_control,
            format(row.difference), format(row.p_value), format(row.p_adjusted), statuses[row.status] || row.status]) {
            const td = document.createElement("td"); td.textContent = value; tr.appendChild(td);
        }
        return tr;
    }));
    panel.querySelector(".window-comparisons").classList.toggle("d-none", !config.stats_enabled);
    dirtyWindowViews.delete(slot);
    const gallery = document.getElementById(WINDOW_GALLERIES[slot]);
    gallery.classList.remove("view-stale");
    renderPlotTab(WINDOW_GALLERIES[slot], view.plots);
}

function assertWindowViewsCurrent() {
    if (dirtyWindowViews.size) throw new Error("Phase windows are updating or invalid. Check them and try again.");
}

// ── ZIP download ───────────────────────────────────────────────────────────────
async function downloadZip() {
    if (!results) return;

    const btn = document.getElementById("btn-download");
    const label = btn.innerHTML;
    btn.disabled = true;

    try {
        assertWindowViewsCurrent();
        const zip = new JSZip();
        zip.file("data_kinetics_processed.csv", results.processed_csv);
        zip.file("data_exp_phase_summary.csv",  results.summary_csv);
        zip.file("analysis_notes.json", JSON.stringify(results.info, null, 2));
        zip.file("chart_settings.json", JSON.stringify(Object.fromEntries(chartEdits), null, 2));
        for (const [slot, view] of Object.entries(results.window_views)) {
            zip.file(`windows/${slot}_replicate_summary.csv`, view.summary_csv);
            zip.file(`windows/${slot}_statistics.csv`, view.statistics_csv);
            zip.file(`windows/${slot}_settings.json`, JSON.stringify({config: view.config, notes: view.notes}, null, 2));
            if (view.heatmap_csv) zip.file(`windows/${slot}_${view.config.kind === "relative_heatmap" ? "percent_change" : "z_values"}.csv`, view.heatmap_csv);
        }

        const folders = {
            "plots/01_scatter":        results.plots.scatter,
            "plots/02_lines":          results.plots.lines,
            "plots/03_bars_exp_phase": results.plots.bars,
            "plots/04_correlations":   results.plots.correlations,
            "plots/05_bars_stationary": results.plots.stationary,
            "plots/06_heatmap": results.plots.heatmap,
        };

        // Count total plots for progress display (exclude section sentinel keys)
        let total = 0;
        for (const plots of Object.values(folders))
            total += Object.keys(plots || {}).filter(k => !k.startsWith("__section__")).length;
        let done = 0;

        for (const [folder, plots] of Object.entries(folders)) {
            for (const [name, spec] of Object.entries(plots || {})) {
                if (name.startsWith("__section__")) continue;
                btn.textContent = `Exporting ${++done}/${total}…`;
                const b64 = await specToPng(spec);
                if (b64) zip.file(`${folder}/${name}.png`, b64, { base64: true });
            }
        }

        btn.textContent = "Compressing…";
        const blob = await zip.generateAsync({ type: "blob", compression: "DEFLATE" });
        saveAs(blob, "clonalyzer_results.zip");

    } catch (err) {
        notify("ZIP not created: " + err.message, "error");
        console.error(err);
    } finally {
        btn.disabled    = false;
        btn.innerHTML = label;
    }
}

/**
 * Render a Plotly spec in an off-screen temporary div and return a base64 PNG string.
 */
async function specToPng(spec, width = 900, height = 500) {
    const tempDiv = document.createElement("div");
    tempDiv.style.cssText = `position:fixed;left:-9999px;top:0;width:${width}px;height:${height}px;`;
    document.body.appendChild(tempDiv);
    try {
        const exportLayout = { ...spec.layout, width, height, autosize: false };
        await Plotly.newPlot(tempDiv, spec.traces, exportLayout, { staticPlot: true });
        await fitRelativeHeatmap(tempDiv);
        const dataUrl = await Plotly.toImage(tempDiv, { format: "png", width, height });
        return dataUrl.replace("data:image/png;base64,", "");
    } finally {
        Plotly.purge(tempDiv);
        document.body.removeChild(tempDiv);
    }
}

// ── PDF report ────────────────────────────────────────────────────────────────

let reportLogoPromise = null;

/** Rasterize the shared SVG mark for full and compact PDF reports. */
async function logoDataUrl(size = 80) {
    if (!reportLogoPromise) {
        const logo = new Image();
        logo.src = "assets/brand/clonalyzer-mark.svg";
        reportLogoPromise = logo.decode().then(() => logo).catch(error => {
            reportLogoPromise = null;
            throw new Error("Could not load the report logo: " + error.message);
        });
    }
    const logo = await reportLogoPromise;
    const canvas = document.createElement("canvas");
    canvas.width = canvas.height = size;
    const ctx = canvas.getContext("2d");
    ctx.drawImage(logo, 0, 0, size, size);
    return canvas.toDataURL("image/png");
}

const PDF_GROUPS = [
    { key: "lines",        label: "Mean ± SD" },
    { key: "scatter",      label: "Replicates" },
    { key: "bars",         label: "Exponential phase" },
    { key: "stationary",   label: "Stationary phase" },
    { key: "heatmap",      label: "Heatmap" },
    { key: "correlations", label: "Correlations" },
];

function openPdfModal() {
    if (!results) return;
    try { assertWindowViewsCurrent(); } catch (error) { notify(error.message, "error"); return; }

    document.getElementById("pdf-chart-list").innerHTML = PDF_GROUPS.map(({key, label}) => {
        const names = Object.keys(results.plots[key] || {}).filter(name => !name.startsWith("__section__"));
        if (!names.length) return "";
        return `<div class="pdf-chart-group">
            <label class="pdf-chart-group-title"><input type="checkbox" data-toggle-group="${key}">${label}</label>
            <div class="pdf-chart-items">${names.map(name => `<label class="pdf-chart-item">
                <input type="checkbox" data-group="${key}" data-fname="${escapeHtml(name)}" checked>
                ${escapeHtml(key === "heatmap" ? "Heatmap" : chartTitle(name))}</label>`).join("")}</div></div>`;
    }).join("");
    updatePdfSelection();
    document.getElementById("pdf-modal").showModal();
}

function closePdfModal() {
    document.getElementById("pdf-modal").close();
}

function pdfCheckboxes(group) {
    return [...document.querySelectorAll(`#pdf-chart-list input[data-group${group ? `="${group}"` : ""}]`)];
}

function updatePdfSelection() {
    const boxes = pdfCheckboxes(), selected = boxes.filter(box => box.checked).length;
    document.getElementById("pdf-count").textContent = `${selected} of ${boxes.length} charts`;
    for (const id of ["btn-generate-pdf", "btn-generate-compact"]) document.getElementById(id).disabled = !selected;
    document.querySelectorAll("#pdf-chart-list [data-toggle-group]").forEach(toggle => {
        const group = pdfCheckboxes(toggle.dataset.toggleGroup), on = group.filter(box => box.checked).length;
        toggle.checked = on === group.length;
        toggle.indeterminate = on > 0 && on < group.length;
    });
}

function pdfSelectAll() {
    pdfCheckboxes().forEach(box => { box.checked = true; });
    updatePdfSelection();
}

function pdfSelectNone() {
    pdfCheckboxes().forEach(box => { box.checked = false; });
    updatePdfSelection();
}

async function generatePdf() {
    const { jsPDF } = window.jspdf;
    const checked = pdfCheckboxes().filter(box => box.checked);
    if (!checked.length) return;

    const btn = document.getElementById("btn-generate-pdf");
    btn.disabled = true;

    try {
        assertWindowViewsCurrent();
        // A4 landscape: 297 × 210 mm
        const doc  = new jsPDF({ orientation: "landscape", unit: "mm", format: "a4" });
        const W = 297, H = 210;
        const mX = 14, mTop = 22;
        const imgW = W - 2 * mX;
        const imgH = imgW * (500 / 900);   // preserve 900:500 aspect ratio

        const logo = await logoDataUrl(240);
        const info = results?.info ?? {};
        const date = new Date().toLocaleDateString("en-GB", { dateStyle: "long" });
        const modeLabel = info.scenario === "variable_volume" ? "Fed-batch" : "Batch";
        const cloneList = (info.clones ?? []).join(", ") || "—";

        // ── Title page ─────────────────────────────────────────────────────────
        doc.setFillColor(240, 246, 255);
        doc.rect(0, 0, W, H, "F");

        // Logo centered
        const logoMm = 22;
        doc.addImage(logo, "PNG", (W - logoMm) / 2, 38, logoMm, logoMm);

        doc.setFontSize(28);
        doc.setTextColor(26, 115, 232);
        doc.text("Clonalyzer", W / 2, 72, { align: "center" });
        doc.setFontSize(13);
        doc.setTextColor(80, 80, 80);
        doc.text("Cell culture kinetics report", W / 2, 82, { align: "center" });

        doc.setFontSize(11);
        const meta = [
            `Date: ${date}`,
            `Clones: ${cloneList}`,
            `Replicates: ${info.n_reps ?? "—"}   ·   Timepoints: ${info.n_timepoints ?? "—"}`,
            `Culture mode: ${modeLabel}`,
        ];
        meta.forEach((line, i) => doc.text(line, W / 2, 97 + i * 8, { align: "center" }));

        doc.setFontSize(9);
        doc.setTextColor(160, 160, 160);
        doc.text("Generated with Clonalyzer 2 · github.com/ebalderasr/Clonalyzer-2", W / 2, H - 8, { align: "center" });

        // ── Chart pages ────────────────────────────────────────────────────────
        let done = 0;
        for (const chk of checked) {
            const group = chk.dataset.group;
            const fname = chk.dataset.fname;
            const spec  = results.plots[group]?.[fname];
            if (!spec) continue;

            done++;
            btn.textContent = `Generating ${done}/${checked.length}…`;

            const b64 = await specToPng(spec, 900, 500);
            doc.addPage();

            // Header band
            doc.setFillColor(240, 246, 255);
            doc.rect(0, 0, W, 20, "F");

            // Small logo in header
            const hLogoMm = 10;
            doc.addImage(logo, "PNG", mX, 5, hLogoMm, hLogoMm);

            const groupLabel = PDF_GROUPS.find(g => g.key === group)?.label ?? group;
            const chartLabel = chartTitle(fname);
            doc.setFontSize(8);
            doc.setTextColor(26, 115, 232);
            doc.text(groupLabel.toUpperCase(), mX + hLogoMm + 3, 8);
            doc.setFontSize(12);
            doc.setTextColor(40, 40, 40);
            doc.text(chartLabel, mX + hLogoMm + 3, 16);

            // Chart image — center vertically in remaining space
            const availH = H - mTop - 10;
            const finalH = Math.min(imgH, availH);
            const finalW = finalH * (900 / 500);
            const imgX   = (W - finalW) / 2;
            doc.addImage(`data:image/png;base64,${b64}`, "PNG", imgX, mTop, finalW, finalH);

            // Footer
            doc.setFontSize(8);
            doc.setTextColor(180, 180, 180);
            doc.text(`${done} / ${checked.length}`, W - mX, H - 5, { align: "right" });
        }

        doc.save("clonalyzer_report.pdf");
        closePdfModal();

    } catch (err) {
        notify("PDF not created: " + err.message, "error");
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.textContent = "Full · 1 per page";
    }
}

async function generateCompactPdf() {
    const { jsPDF } = window.jspdf;
    const checked = pdfCheckboxes().filter(box => box.checked);
    if (!checked.length) return;

    const btn = document.getElementById("btn-generate-compact");
    btn.disabled = true;

    try {
        assertWindowViewsCurrent();
        // Letter portrait: 215.9 × 279.4 mm  —  2 columns × 4 rows = 8 charts/page
        const doc  = new jsPDF({ orientation: "portrait", unit: "mm", format: "letter" });
        const PW = 215.9, PH = 279.4;
        const COLS = 2, ROWS = 4;
        const mX = 8, mTop = 8, mBot = 8;
        const hdrH    = 16;    // header band height (logo + text + separator)
        const labelH  = 4;     // chart title above each image
        const gapX    = 4;     // horizontal gap between columns
        const gapY    = 3;     // vertical gap between rows
        const startY  = mTop + hdrH;

        const chartW  = (PW - 2 * mX - gapX) / COLS;                 // ≈ 97.95 mm
        const chartH  = chartW / (900 / 500);                          // ≈ 54.42 mm
        const cellH   = labelH + chartH;                               // ≈ 58.42 mm

        const logo = await logoDataUrl(240);
        const info = results?.info ?? {};
        const cloneList  = (info.clones ?? []).join(", ") || "—";
        const modeLabel  = info.scenario === "variable_volume" ? "Fed-batch" : "Batch";
        const date       = new Date().toLocaleDateString("en-GB", { dateStyle: "long" });

        // Collect all selected chart specs in order
        const allCharts = [];
        for (const chk of checked) {
            const group = chk.dataset.group;
            const fname = chk.dataset.fname;
            const spec  = results.plots[group]?.[fname];
            if (!spec) continue;
            const label      = chartTitle(fname);
            const groupLabel = PDF_GROUPS.find(g => g.key === group)?.label ?? group;
            allCharts.push({ spec, label, groupLabel });
        }

        const perPage   = COLS * ROWS;
        const totalPages = Math.ceil(allCharts.length / perPage);
        let done = 0;

        for (let pg = 0; pg < totalPages; pg++) {
            if (pg > 0) doc.addPage();

            // ── Page header ────────────────────────────────────────────────────
            doc.setFillColor(240, 246, 255);
            doc.rect(0, 0, PW, mTop + hdrH - 1, "F");

            // Logo
            const hLogoMm = 10;
            doc.addImage(logo, "PNG", mX, mTop + 2, hLogoMm, hLogoMm);

            // "Clonalyzer" title
            doc.setFontSize(10);
            doc.setTextColor(26, 115, 232);
            doc.text("Clonalyzer", mX + hLogoMm + 2.5, mTop + 7);

            // Dataset info
            doc.setFontSize(7);
            doc.setTextColor(100, 100, 100);
            doc.text(`Clones: ${cloneList}  ·  ${modeLabel}  ·  ${date}`,
                     mX + hLogoMm + 2.5, mTop + 12.5);

            // Page number (right)
            doc.setFontSize(7.5);
            doc.setTextColor(26, 115, 232);
            doc.text(`${pg + 1} / ${totalPages}`, PW - mX, mTop + 7, { align: "right" });

            // Separator line
            doc.setDrawColor(197, 217, 251);
            doc.setLineWidth(0.4);
            doc.line(mX, mTop + hdrH - 1, PW - mX, mTop + hdrH - 1);

            // ── Charts grid ────────────────────────────────────────────────────
            const slice = allCharts.slice(pg * perPage, (pg + 1) * perPage);

            for (let i = 0; i < slice.length; i++) {
                const { spec, label } = slice[i];
                const col = i % COLS;
                const row = Math.floor(i / COLS);
                const x   = mX + col * (chartW + gapX);
                const y   = startY + row * (cellH + gapY);

                done++;
                btn.textContent = `Generating ${done}/${allCharts.length}…`;

                // Chart label
                doc.setFontSize(6.5);
                doc.setTextColor(60, 60, 60);
                doc.text(label, x + chartW / 2, y + 3.5,
                         { align: "center", maxWidth: chartW });

                // Chart image
                const b64 = await specToPng(spec, 900, 500);
                doc.addImage(`data:image/png;base64,${b64}`, "PNG",
                             x, y + labelH, chartW, chartH);
            }

            // Bottom credit
            doc.setFontSize(6);
            doc.setTextColor(200, 200, 200);
            doc.text("Clonalyzer · github.com/ebalderasr/Clonalyzer-2",
                     PW / 2, PH - 3, { align: "center" });
        }

        doc.save("clonalyzer_compact.pdf");
        closePdfModal();

    } catch (err) {
        notify("PDF not created: " + err.message, "error");
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.textContent = "Compact · 8 per page";
    }
}

// ── Analyze another file ───────────────────────────────────────────────────────
function analyzeAnother() {
    windowSession++;
    clearTimeout(comparisonTask.timer);
    comparisonTask.version++;
    dirtyWindowViews.clear();
    // Destroy existing Plotly charts to free memory
    document.querySelectorAll(".js-plotly-plot").forEach(div => Plotly.purge(div));
    results = null;
    selectedFile = null;
    fileInfo = null;
    elFileInput.value = "";

    // Reset drop zone to default (no-file) state
    elDropZone.querySelector(".dz-default-state").classList.remove("d-none");
    elDropZone.querySelector(".dz-file-state").classList.add("d-none");
    elDropZone.querySelector(".dz-filename").textContent = "";
    elDropZone.classList.remove("dz-ready");

    hide(document.getElementById("file-summary"));
    hide(document.getElementById("file-error"));
    setAnalyzeReady(false, "Add a CSV to start");
    updateModeAdvice();
    updateCytometrySettings();

    document.getElementById("btn-toggle-postfeed").classList.add("d-none");
    document.getElementById("batch-postfeed-warning")?.classList.add("d-none");
    postFeedVisible = true;
    document.getElementById("custom-corr-gallery").innerHTML = "";
    document.getElementById("multi-axis-gallery").innerHTML = "";
    showView("setup");
}

// ── Custom correlations ────────────────────────────────────────────────────────
function populateCustomCorrSelects(availCols) {
    const xSel = document.getElementById("custom-x");
    const ySel = document.getElementById("custom-y");
    xSel.innerHTML = "";
    ySel.innerHTML = "";
    for (const [label, col] of availCols) {
        const makeOpt = sel => {
            const o = document.createElement("option");
            o.value = col;
            o.textContent = label;
            sel.appendChild(o);
        };
        makeOpt(xSel);
        makeOpt(ySel);
    }
    if (xSel.options.length > 0) xSel.selectedIndex = 0;
    if (ySel.options.length > 1) ySel.selectedIndex = 1;
}

async function generateCustomCorr() {
    const xSel   = document.getElementById("custom-x");
    const ySel   = document.getElementById("custom-y");
    const btn    = document.getElementById("btn-custom-corr");
    const xcol   = xSel.value;
    const ycol   = ySel.value;
    const xlabel = xSel.options[xSel.selectedIndex].text;
    const ylabel = ySel.options[ySel.selectedIndex].text;

    if (!xcol || !ycol) return;

    btn.disabled    = true;
    btn.textContent = "Adding…";

    try {
        pyodide.globals.set("_xcol", xcol);
        pyodide.globals.set("_ycol", ycol);
        const pyResult = await pyodide.runPythonAsync(
            `make_custom_correlation(_xcol, _ycol)`
        );
        const spec = deepConvert(pyResult);
        if (spec) addCustomCorrPlot(xlabel, ylabel, spec);
        else notify("Not enough data for this combination.", "error");
    } catch (err) {
        notify("Plot not created: " + err.message, "error");
        console.error(err);
    } finally {
        btn.disabled    = false;
        btn.textContent = "Add plot";
    }
}

function addCustomCorrPlot(xlabel, ylabel, spec) {
    const gallery   = document.getElementById("custom-corr-gallery");
    const id        = `cc-${Date.now()}`;
    const plotDivId = `plot-${id}`;

    addPlotCard(gallery, id, "col-12 col-lg-6 mb-3", `${xlabel} vs ${ylabel}`, plotDivId, spec);
}

/** Add a user-built plot, newest first, with a button to remove it. */
function addPlotCard(gallery, id, className, title, plotDivId, spec) {
    const div = document.createElement("div");
    div.className = className;
    div.id = id;
    div.innerHTML = `<div class="card h-100">
        <div class="card-header"><h3>${escapeHtml(title)}</h3>
            <button type="button" class="icon-btn" title="Remove" aria-label="Remove plot"><svg class="icon" aria-hidden="true"><use href="#i-close"/></svg></button></div>
        <div class="card-body"><div id="${plotDivId}" class="plotly-chart"${chartHeight(spec)}></div></div></div>`;
    div.querySelector("button").addEventListener("click", () => { Plotly.purge(plotDivId); div.remove(); });
    gallery.prepend(div);
    Plotly.newPlot(plotDivId, spec.traces, spec.layout, PLOTLY_CONFIG);
}

// ── Multi-axis time comparison ────────────────────────────────────────────────
function populateMultiAxisTool(clones, availCols) {
    const cloneSel = document.getElementById("multi-clone");
    const sels = [
        document.getElementById("multi-y1"),
        document.getElementById("multi-y2"),
        document.getElementById("multi-y3"),
    ];

    cloneSel.innerHTML = "";
    {
        const opt = document.createElement("option");
        opt.value = "__all__";
        opt.textContent = "All clones";
        cloneSel.appendChild(opt);
    }
    for (const clone of clones) {
        const opt = document.createElement("option");
        opt.value = clone;
        opt.textContent = clone;
        cloneSel.appendChild(opt);
    }

    for (const sel of sels) sel.innerHTML = "";
    for (const [label, col] of availCols) {
        for (const sel of sels) {
            const opt = document.createElement("option");
            opt.value = col;
            opt.textContent = label;
            sel.appendChild(opt);
        }
    }

    const blankOpt = document.createElement("option");
    blankOpt.value = "";
    blankOpt.textContent = "None";
    sels[2].prepend(blankOpt);

    if (sels[0].options.length > 0) sels[0].selectedIndex = 0;
    if (sels[1].options.length > 1) sels[1].selectedIndex = 1;
    sels[2].selectedIndex = 0;

    ["multi-y1", "multi-y2", "multi-y3"].forEach(id => {
        document.getElementById(id)?.addEventListener("change", updateMultiAxisLabels);
    });
    updateMultiAxisLabels();
}

function updateMultiAxisLabels() {
    const pairs = [
        ["multi-y1", "multi-y1-label"],
        ["multi-y2", "multi-y2-label"],
        ["multi-y3", "multi-y3-label"],
    ];
    for (const [selId, labelId] of pairs) {
        const sel = document.getElementById(selId);
        const label = document.getElementById(labelId);
        if (!sel || !label) continue;
        label.textContent = sel.value
            ? (sel.options[sel.selectedIndex]?.text || "Axis")
            : "Unused axis";
    }
}

function readAxisRange(prefix) {
    const minEl = document.getElementById(`${prefix}-min`);
    const maxEl = document.getElementById(`${prefix}-max`);
    const min = minEl?.value?.trim() ? parseFloat(minEl.value) : null;
    const max = maxEl?.value?.trim() ? parseFloat(maxEl.value) : null;
    return [Number.isFinite(min) ? min : null, Number.isFinite(max) ? max : null];
}

async function generateMultiAxisPlot() {
    const btn = document.getElementById("btn-multi-axis");
    const clone = document.getElementById("multi-clone")?.value;
    const cols = [
        document.getElementById("multi-y1")?.value,
        document.getElementById("multi-y2")?.value,
        document.getElementById("multi-y3")?.value,
    ].filter(Boolean);

    const uniqueCols = [...new Set(cols)];
    if (!clone || uniqueCols.length < 2) {
        notify("Choose at least two different variables.", "error");
        return;
    }

    const ranges = [
        readAxisRange("multi-y1"),
        readAxisRange("multi-y2"),
        readAxisRange("multi-y3"),
    ];

    btn.disabled = true;
    btn.textContent = "Adding…";

    try {
        pyodide.globals.set("_multi_clone", clone);
        pyodide.globals.set("_multi_cols_json", JSON.stringify(uniqueCols));
        pyodide.globals.set("_multi_ranges_json", JSON.stringify(ranges));
        const pyResult = await pyodide.runPythonAsync(
            `make_multi_axis_timeseries(_multi_clone, _multi_cols_json, _multi_ranges_json)`
        );
        const spec = deepConvert(pyResult);
        if (spec) {
            addMultiAxisPlot(clone, uniqueCols, spec);
        } else {
            notify("Not enough data for this combination.", "error");
        }
    } catch (err) {
        notify("Plot not created: " + err.message, "error");
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.textContent = "Add plot";
    }
}

function addMultiAxisPlot(clone, cols, spec) {
    const gallery = document.getElementById("multi-axis-gallery");
    const id = `ma-${Date.now()}`;
    const plotDivId = `plot-${id}`;
    const cloneLabel = clone === "__all__" ? "All clones" : clone;

    const title = `${cloneLabel} · ${(spec.traces || []).map(t => t.name).join(" · ")}`;
    addPlotCard(gallery, id, "col-12 mb-3", title, plotDivId, spec);
}

// ── Post-feed visibility toggle ───────────────────────────────────────────────
function togglePostFeed() {
    postFeedVisible = !postFeedVisible;
    const btn = document.getElementById("btn-toggle-postfeed");
    btn.textContent = postFeedVisible ? "Hide post-feed" : "Show post-feed";

    document.querySelectorAll(".js-plotly-plot").forEach(div => {
        if (!div.data) return;
        const indices = div.data
            .map((t, i) => (t.name || "").includes("(post-feed)") ? i : -1)
            .filter(i => i >= 0);
        if (indices.length > 0)
            Plotly.restyle(div, { visible: postFeedVisible }, indices);
    });
}

// ── Citation ───────────────────────────────────────────────────────────────────
async function copyCitation(btn) {
    const text = document.getElementById("cite-text").textContent.replace(/\s+/g, " ").trim();
    const original = btn.textContent;
    try {
        await navigator.clipboard.writeText(text);
        btn.textContent = "Copied";
    } catch {
        // Clipboard access needs a secure context; select the text instead.
        const range = document.createRange();
        range.selectNodeContents(document.getElementById("cite-text"));
        const selection = getSelection();
        selection.removeAllRanges();
        selection.addRange(range);
        btn.textContent = "Press Ctrl+C";
    }
    setTimeout(() => { btn.textContent = original; }, 2500);
}

// ── Utilities ──────────────────────────────────────────────────────────────────
function show(el) { el?.classList.remove("d-none"); }
function hide(el) { el?.classList.add("d-none"); }

/** Non-blocking message. An open modal dialog makes the rest of the page inert, so it goes inside. */
function notify(message, type = "info") {
    const region = document.getElementById("toasts");
    (document.querySelector("dialog[open]") || document.body).append(region);
    const toast = document.createElement("div");
    toast.className = `toast-msg${type === "error" ? " is-error" : ""}`;
    const text = document.createElement("span");
    text.textContent = message;
    const close = document.createElement("button");
    close.type = "button";
    close.className = "icon-btn";
    close.setAttribute("aria-label", "Dismiss");
    close.innerHTML = `<svg class="icon" aria-hidden="true"><use href="#i-close"/></svg>`;
    close.addEventListener("click", () => toast.remove());
    toast.append(text, close);
    region.append(toast);
    setTimeout(() => toast.remove(), 6000);
}

// ── MathJax re-render when Methods modal opens ─────────────────────────────────
document.addEventListener("DOMContentLoaded", () => {
    document.getElementById("methodsModal")?.addEventListener("shown.bs.modal", () => {
        if (window.MathJax) MathJax.typesetPromise();
    });
});

/** Recursively convert Pyodide Map/PyProxy objects to plain JS objects/arrays. */
function deepConvert(obj) {
    if (obj && typeof obj.toJs === "function") {
        return deepConvert(obj.toJs({ dict_converter: Object.fromEntries }));
    }
    if (obj instanceof Map) {
        const out = {};
        for (const [k, v] of obj) out[k] = deepConvert(v);
        return out;
    }
    if (Array.isArray(obj)) return obj.map(deepConvert);
    if (obj !== null && typeof obj === "object") {
        const out = {};
        for (const [k, v] of Object.entries(obj)) out[k] = deepConvert(v);
        return out;
    }
    return obj;
}
