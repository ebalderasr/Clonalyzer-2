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
    displayModeBar:          true,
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

    setupDropZone();
    setupTabResizeListener();
    initPyodide();
});

function updateFedbatchSettings() {
    const fedbatch = document.getElementById("mode-fedbatch").checked;
    const settings = document.getElementById("fedbatch-settings");
    settings.classList.toggle("d-none", !fedbatch);
    settings.querySelectorAll("input, select").forEach(input => { input.disabled = !fedbatch; });
}

const PHASE_METHOD_HINTS = {
    integral: "Each rate is its own measured balance divided by the matching cell exposure; " +
        "each yield is a ratio of paired totals.",
    duration_weighted: "Each parameter is the mean of its interval values, weighted by interval " +
        "duration. Kept to reproduce analyses made before December 2026.",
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
        ? `On · ${count} ${count === 1 ? "channel" : "channels"}` : "Off";
}

// ── Pyodide initialization ─────────────────────────────────────────────────────
async function initPyodide() {
    try {
        hide(document.getElementById("btn-retry-init"));
        elInitMsg.style.color = "var(--md-text)";
        await ensurePlotly();
        setInitProgress("Preparing workspace…", 15);
        setInitStep(1, "active");
        pyodide = await loadPyodide();

        setInitProgress("Loading analysis tools…", 40);
        setInitStep(1, "done");
        setInitStep(2, "active");
        await pyodide.loadPackage(["pandas", "numpy", "scipy"]);

        setInitProgress("Almost ready…", 80);
        setInitStep(2, "done");
        setInitStep(3, "active");
        const resp = await fetch("clonalyzer.py?v=" + Date.now());
        if (!resp.ok) throw new Error("Could not load clonalyzer.py");
        const code = await resp.text();
        await pyodide.runPythonAsync(code);

        setInitProgress("Ready!", 100);
        setInitStep(3, "done");
        await sleep(500);
        show(elUploadSection);
        hide(elInitSection);
    } catch (err) {
        elInitMsg.textContent = "Error loading application: " + err.message;
        elInitMsg.style.color = "var(--md-error)";
        console.error(err);
        let retry = document.getElementById("btn-retry-init");
        if (!retry) {
            retry = document.createElement("button");
            retry.id = "btn-retry-init";
            retry.className = "btn-md-outlined";
            retry.textContent = "Retry loading";
            retry.onclick = initPyodide;
            elInitSection.appendChild(retry);
        }
        show(retry);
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

function setInitStep(n, state) {
    const step = document.getElementById(`init-step-${n}`);
    if (!step) return;
    step.classList.remove("active", "done");
    step.classList.add(state);
    const dot = step.querySelector(".init-step-dot");
    if (dot && state === "done") dot.textContent = "✓";
}

function setInitProgress(msg, pct) {
    elInitMsg.textContent       = msg;
    elInitBar.style.width       = pct + "%";
    elInitBar.setAttribute("aria-valuenow", pct);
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
    elDropZone.addEventListener("click", () => elFileInput.click());
    elDropZone.addEventListener("keydown", e => {
        if (e.target === elDropZone && (e.key === "Enter" || e.key === " ")) {
            e.preventDefault();
            elFileInput.click();
        }
    });
    elFileInput.addEventListener("change", e => {
        if (e.target.files[0]) selectFile(e.target.files[0]);
    });
}

function selectFile(file) {
    if (!file.name.toLowerCase().endsWith(".csv")) {
        alert("Please select a CSV file.");
        return;
    }
    selectedFile = file;

    // Update drop zone to file-selected state
    elDropZone.querySelector(".dz-default-state").classList.add("d-none");
    const fileState = elDropZone.querySelector(".dz-file-state");
    fileState.classList.remove("d-none");
    fileState.querySelector(".dz-filename").textContent = file.name;
    elDropZone.classList.add("dz-ready");

    // Enable Analyze button
    elAnalyzeBtn.disabled = false;
    elAnalyzeBtn.classList.add("is-ready");
    elAnalyzeHint.textContent = "File ready. Choose a method, then analyze.";
    elAnalyzeHint.classList.add("analyze-hint-ready");
}

// ── Resize Plotly charts when a tab becomes visible ───────────────────────────
function setupTabResizeListener() {
    document.getElementById("plot-tabs")?.addEventListener("shown.bs.tab", e => {
        const paneId = e.target.getAttribute("data-bs-target");
        const pane = document.querySelector(paneId);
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
    if (!file.name.toLowerCase().endsWith(".csv")) {
        alert("Please select a CSV file.");
        return;
    }

    hide(elUploadSection);
    hide(elResultsSection);
    show(elProcessSection);
    setProcessProgress("Reading file…", 2);

    try {
        elAnalyzeBtn.disabled = true;
        hide(document.getElementById("analysis-error"));
        await ensurePlotly();
        const csvText       = await file.text();
        const selectedMode  = document.querySelector('input[name="culture-mode"]:checked')?.value ?? "batch";
        const useVolume     = selectedMode === "fedbatch";
        const yieldLimits = ["min-delta-glucose", "min-delta-glutamine"].map(id => {
            const raw = document.getElementById(id).value.trim();
            const value = Number(raw);
            if (!raw || !Number.isFinite(value) || value < 0) {
                throw new Error("Yield consumption thresholds must be finite numbers ≥ 0.");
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
            if (!fluorParts.length) throw new Error("Select at least one cytometry channel, or turn cytometry off.");
        }
        const fluorChannels = fluorParts.length ? fluorParts.join(",") : "";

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
        hide(elProcessSection);
        show(elResultsSection);
        displayResults(results);
        elResultsSection.scrollIntoView({ behavior: "smooth" });

    } catch (err) {
        console.error(err);
        hide(elProcessSection);
        hide(elResultsSection);
        show(elUploadSection);
        let error = document.getElementById("analysis-error");
        if (!error) {
            error = document.createElement("div");
            error.id = "analysis-error";
            error.className = "alert alert-danger";
            error.setAttribute("role", "alert");
            elUploadSection.prepend(error);
        }
        error.textContent = "Error: " + err.message;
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
    const control = document.getElementById("analysis-control");
    control.replaceChildren(...r.info.clones.map(clone => new Option(clone, clone)));
    control.value = selectedControl();
    const integral = document.getElementById("ivcd-basis");
    integral.value = r.info.comparison_settings.ivcd_basis || "biological";
    integral.onchange = () => scheduleWindowUpdate("exp");
    control.onchange = () => {
        document.querySelectorAll('.window-controls [name="control"]').forEach(select => { select.value = control.value; });
        scheduleWindowUpdate("exp");
    };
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
    const batchWarnNote = document.getElementById("batch-postfeed-warning-note");
    const modeWarnings = r.info.mode_warnings || [];
    if (modeWarnings.length > 0) {
        batchWarnTitle.textContent = "Fed-batch requested, but the correction could not be applied";
        batchWarnText.textContent = modeWarnings.join(" ");
        batchWarnNote.innerHTML =
            `Results were produced in <strong>Batch</strong> mode. ` +
            `Add <code>Vol_mL</code> and a valid <code>is_post_feed</code> column ` +
            `to enable the feed correction.`;
        batchWarn?.classList.remove("d-none");
    } else if (r.info.batch_postfeed_warning) {
        const n = r.info.n_postfeed_rows || 0;
        batchWarnTitle.textContent = "Post-feed rows detected while running in Batch mode";
        batchWarnText.textContent =
            `${n} row${n !== 1 ? "s" : ""} with is_post_feed = TRUE were found in the CSV, ` +
            `but the analysis ran in Batch mode. Rates were computed from concentrations, ` +
            `without correcting for dilution by the feed.`;
        batchWarnNote.innerHTML =
            `To correct for dilution by the feed, consider <strong>Fed-batch</strong> mode, ` +
            `which applies mass balances from the first feed event onwards.`;
        batchWarn?.classList.remove("d-none");
    } else {
        batchWarn?.classList.add("d-none");
    }

    // Show post-feed toggle for fed-batch datasets OR batch datasets with post-feed rows
    postFeedVisible = true;
    const pfBtn = document.getElementById("btn-toggle-postfeed");
    pfBtn.innerHTML = `<span class="material-icons" style="font-size:16px;vertical-align:middle;">visibility_off</span> Hide post-feed`;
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
    // Resize first-tab charts after the browser has finished layout
    requestAnimationFrame(() => requestAnimationFrame(() => {
        document.querySelectorAll(".tab-pane.active .js-plotly-plot")
            .forEach(div => Plotly.Plots.resize(div));
    }));
}

// ── Clone color pickers ────────────────────────────────────────────────────────
function renderColorPickers(clones, palette) {
    const container = document.getElementById("clone-color-pickers");
    container.replaceChildren();
    clones.forEach((c, i) => {
        const chip = document.createElement("div");
        chip.className = "clone-color-chip";

        const input = document.createElement("input");
        input.type = "color";
        input.id = `clone-color-${i}`;
        input.value = palette[c] || "#000000";
        input.className = "clone-color-input";
        input.title = `Color for ${c}`;
        input.addEventListener("input", () => {
            document.getElementById("palette-select").value = "custom";
            showPalettePreview();
        });

        const label = document.createElement("span");
        label.className = "clone-name";
        label.textContent = c;

        chip.append(input, label);
        container.appendChild(chip);
    });
    show(document.getElementById("clone-colors-section"));
}

function setupPaletteSelector() {
    const select = document.getElementById("palette-select");
    select.replaceChildren(...Object.entries(CLONE_PALETTES).map(([key, palette]) => new Option(palette.name, key)));
    select.appendChild(new Option("Custom colors", "custom"));
    select.value = results.info.palette_scheme || "clonalyzer";
    select.onchange = applySelectedPalette;
    showPalettePreview();
}

function showPalettePreview() {
    const colors = results.info.clones.map((_, i) => document.getElementById(`clone-color-${i}`).value);
    const preview = document.getElementById("palette-swatches");
    preview.replaceChildren(...colors.map(color => {
        const swatch = document.createElement("span");
        swatch.style.backgroundColor = color; swatch.title = color;
        return swatch;
    }));
    document.getElementById("palette-note").textContent = "Control starts gray. All colors are editable.";
}

async function applySelectedPalette() {
    const select = document.getElementById("palette-select");
    const palette = CLONE_PALETTES[select.value];
    if (!palette) { showPalettePreview(); return; }
    try { assertWindowViewsCurrent(); }
    catch (error) { select.value = results.info.palette_scheme || "clonalyzer"; alert(error.message); return; }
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
    showPalettePreview();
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

        // Restore active tab resize
        const activeBtn = document.querySelector("#plot-tabs .nav-link.active");
        if (activeBtn) {
            const paneId = activeBtn.getAttribute("data-bs-target");
            document.querySelector(paneId)
                ?.querySelectorAll(".js-plotly-plot")
                .forEach(div => Plotly.Plots.resize(div));
        }
        // Clear custom correlations (they'll be regenerated with new colors on demand)
        document.getElementById("custom-corr-gallery").innerHTML = "";
        document.getElementById("multi-axis-gallery").innerHTML = "";
    } catch (err) {
        alert("Error applying colors: " + err.message);
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.textContent = "Apply to all charts";
    }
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
        container.innerHTML = `<p class="text-muted text-center py-4">No plots available for this category.</p>`;
        return;
    }

    // Build card grid, inserting section headers for __section__ sentinels
    const allEntries = Object.entries(plotsData || {});
    let panelIndex = 0;
    container.innerHTML = allEntries.map(([fname, spec]) => {
        if (fname.startsWith("__section__")) {
            const title = fname.slice("__section__".length);
            return `<div class="col-12"><div class="plots-section-header">${escapeHtml(title)}</div></div>`;
        }
        const panel = ++panelIndex;
        return `
        <div class="col-12 ${tabId === "tab-heatmap" ? "" : "col-lg-6"} mb-4">
            <div class="card ${tabId === "tab-heatmap" ? "heatmap-card" : ""} shadow-sm h-100">
                <div class="card-header py-2 px-3 small text-muted">
                    <span class="figure-panel-label">${panel <= 26 ? String.fromCharCode(96 + panel) : panel}</span>
                    <span>${escapeHtml(fname.replace(/^\d+_/, "").replace(/_/g, " "))}</span>
                </div>
                <div class="card-body p-1">
                    <div id="plot-${tabId}-${fname}" class="plotly-chart"></div>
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
    const details = document.createElement("details");
    details.className = "chart-editor p-3 border-top";
    const titleText = v => typeof v === "string" ? v : v?.text || "";
    const field = (name, label, value, type = "text") => `<label class="small">${label}
        <input class="form-control form-control-sm" name="${name}" type="${type}"
               ${type === "number" ? 'step="any"' : ''} value="${escapeHtml(value ?? "")}"></label>`;
    const axisFields = (axis, prefix) => {
        const cfg = spec.layout[axis] || {};
        const numeric = cfg.type !== "category" && !(axis === "xaxis" && spec.layout.meta?.clone_axis);
        const bounds = cfg.autorange ? [] : (cfg.range || []);
        const raw = value => value == null ? "" : cfg.type === "log" ? 10 ** value : value;
        return field(`${prefix}label`, `${prefix.toUpperCase()} label`, titleText(cfg.title)) +
            (numeric ? field(`${prefix}min`, `${prefix.toUpperCase()} minimum`, raw(bounds[0]), "number") +
             field(`${prefix}max`, `${prefix.toUpperCase()} maximum`, raw(bounds[1]), "number") +
             `<label class="small"><input type="checkbox" name="${prefix}log" ${cfg.type === "log" ? 'checked' : ''}> Log scale</label>` : "");
    };
    details.innerHTML = `<summary class="small">Customize chart</summary><form class="mt-2">
        <div class="chart-editor-fields">
        ${field("title", "Title", titleText(spec.layout.title))}
        ${axisFields("xaxis", "x")}${axisFields("yaxis", "y")}
        ${field("markerSize", "Marker size", spec.traces.find(t => t.marker?.size)?.marker.size || 8, "number")}
        ${field("lineWidth", "Line width", spec.traces.find(t => t.line?.width)?.line.width || 2, "number")}
        <label class="small"><input type="checkbox" name="errors" ${spec.traces.some(t => t.error_y?.visible) ? 'checked' : ''}> Error bars (SD)</label>
        </div><p class="small text-muted mt-2 mb-2">Blank limits use automatic scaling. Changes are included in ZIP and PDF exports.</p>
        <button class="btn-md-outlined" type="submit">Apply</button>
        <span class="chart-editor-status small ms-2" role="status"></span></form>`;
    details.querySelector("form").addEventListener("submit", async event => {
        event.preventDefault();
        const form = event.currentTarget;
        const data = new FormData(form);
        const status = details.querySelector(".chart-editor-status");
        try {
            const edit = {title: data.get("title"), errors: data.has("errors")};
            for (const [name, max] of [["markerSize", 40], ["lineWidth", 12]]) {
                const value = Number(data.get(name));
                if (!Number.isFinite(value) || value <= 0 || value > max) throw new Error(`${name}: use a value > 0 and ≤ ${max}.`);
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
    plot.parentElement.appendChild(details);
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
        const phaseLabel = slot === "exp" ? "Exponential" : "Stationary";
        panel.innerHTML = `<h3 class="md-section-title">${slot === "heatmap" ? "Heatmap" : `${phaseLabel} window`}</h3>
            <p class="small text-muted">${slot === "heatmap" ? "Compare both phases against your control." : "Change the window to update your figures."}</p>
            <div class="window-fields">
            ${slot === "heatmap" ? `<label>View<select name="heatmap-mode" class="form-select form-select-sm"><option value="relative">Change vs control (%)</option><option value="zscore">Z-score</option></select></label><label data-role="phase-selector">Phase<select name="phase" class="form-select form-select-sm"><option value="exp">Exponential</option><option value="stat">Stationary</option></select></label><div>Window: <output data-role="window"></output></div>` :
              `<label>Start (h)<input id="${slot}-window-start" name="start" type="number" min="0" step="any" class="form-control form-control-sm" value="${config.start}"></label>
               <label>End (h)<input id="${slot}-window-end" name="end" type="number" min="0" step="any" class="form-control form-control-sm" value="${config.end}"></label>`}
            <label class="window-stats-toggle"><input id="${slot}-stats" name="stats" type="checkbox"> Compare to control</label>
            <label>Control<select id="${slot}-control" name="control" class="form-select form-select-sm"></select></label>
            <label>Test<select name="test_method" class="form-select form-select-sm"><option value="welch_holm">Welch + Holm</option><option value="anova_tukey">ANOVA + Tukey</option></select></label>
            <label>α<select name="alpha" class="form-select form-select-sm"><option value="0.05">0.05</option><option value="0.01">0.01</option><option value="0.001">0.001</option></select></label>
            <button class="btn-md-outlined" type="button" data-action="recalculate">Update</button></div>
            ${slot !== "heatmap" ? `<details class="growth-options mt-3"><summary>Growth rate estimate</summary>
              <div class="window-fields mt-2">
              <label>Method<select id="${slot}-growth-method" name="growth-method" class="form-select form-select-sm"><option value="duration_weighted">Interval mean</option><option value="log_linear">Log-linear regression</option></select></label>
              <label>Start (h)<input id="${slot}-growth-start" name="growth-start" type="number" min="0" step="any" class="form-control form-control-sm" value="${config.growth_start ?? config.start}"></label>
              <label>End (h)<input id="${slot}-growth-end" name="growth-end" type="number" min="0" step="any" class="form-control form-control-sm" value="${config.growth_end ?? config.end}"></label></div></details>` : ""}
            <p class="small mt-2 mb-1" data-role="status" role="status" aria-live="polite"></p>
            <details class="window-coverage"><summary>Coverage notes</summary><ul class="small window-notes" data-role="notes"></ul></details>
            <details class="window-comparisons d-none"><summary>Comparisons</summary>
              <div class="table-responsive mt-2"><table class="table table-sm small"><thead><tr><th>Parameter</th><th>Clone</th><th>Control</th><th>n clone</th><th>n control</th><th>Difference</th><th>p</th><th>p adjusted</th><th>Status</th></tr></thead><tbody></tbody></table></div>
            </details>`;
        const control = panel.querySelector('[name="control"]');
        for (const clone of results.info.clones) control.appendChild(new Option(clone, clone));
        control.value = config.control || results.info.clones[0];
        panel.querySelector('[name="stats"]').checked = config.stats_enabled;
        panel.querySelector('[name="alpha"]').value = String(config.alpha);
        panel.querySelector('[name="alpha"]').disabled = !config.stats_enabled;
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
                if (["control", "stats", "alpha", "test_method"].includes(input.name)) {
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
        panel.querySelector('[data-action="recalculate"]').onclick = () => scheduleWindowUpdate(slot);
        applyWindowView(slot, views[slot]);
    }
}

function scheduleWindowUpdate(slot, delay = 0) {
    comparisonTask.version++;
    clearTimeout(comparisonTask.timer);
    for (const viewSlot of Object.keys(WINDOW_GALLERIES)) {
        dirtyWindowViews.add(viewSlot);
        document.getElementById(WINDOW_GALLERIES[viewSlot]).classList.add("view-stale");
        const panel = document.getElementById(`window-controls-${viewSlot}`);
        panel.querySelector('[data-role="status"]').textContent = "Updating figures…";
        panel.querySelector('[name="alpha"]').disabled = !panel.querySelector('[name="stats"]').checked;
    }
    const version = comparisonTask.version, session = windowSession;
    comparisonTask.timer = setTimeout(() => {
        windowQueue = windowQueue.catch(() => {}).then(async () => {
            if (session !== windowSession || version !== comparisonTask.version) return;
            try {
                const panel = document.getElementById(`window-controls-${slot}`);
                const settings = {stats_enabled: panel.querySelector('[name="stats"]').checked,
                    control: panel.querySelector('[name="control"]').value,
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
                        throw new Error(`The ${phase === "exp" ? "exponential" : "stationary"} window requires 0 ≤ start < end, in hours`);
                    }
                    const growthMethod = controls.querySelector('[name="growth-method"]').value;
                    const growthStart = growthMethod === "log_linear" ? controls.querySelector('[name="growth-start"]').value.trim() : String(start);
                    const growthEnd = growthMethod === "log_linear" ? controls.querySelector('[name="growth-end"]').value.trim() : String(end);
                    if (!growthStart || !growthEnd) throw new Error("Enter both growth window limits.");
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
                        document.querySelector(`#window-controls-${viewSlot} [data-role="status"]`).textContent =
                            `Update failed: ${error.message}. Previous results shown.`;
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
        for (const select of document.querySelectorAll('.window-controls [name="control"], #multi-clone')) {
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
    panel.querySelector('[data-role="status"]').textContent =
        `${config.phase === "both" ? "Both phases" : `${config.start} to ${config.end} h`} · ${config.stats_enabled ? `${config.test} · α=${config.alpha}` : "Statistics off"}`;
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
    if (dirtyWindowViews.size) throw new Error("Check the phase windows before exporting or changing colors.");
}

// ── ZIP download ───────────────────────────────────────────────────────────────
async function downloadZip() {
    if (!results) return;

    const btn = document.getElementById("btn-download");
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
        alert("Error generating ZIP: " + err.message);
        console.error(err);
    } finally {
        btn.disabled    = false;
        btn.textContent = "Download ZIP";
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

/**
 * Render the Clonalyzer logo (⚗ on blue-tinted rounded square) into a
 * canvas and return a PNG data URL.  Reused across full and compact PDFs.
 */
function logoDataUrl(size = 80) {
    const canvas = document.createElement("canvas");
    canvas.width = canvas.height = size;
    const ctx = canvas.getContext("2d");
    const r = size * 0.26;
    // Background
    ctx.fillStyle = "#e8f0fe";
    if (ctx.roundRect) {
        ctx.beginPath(); ctx.roundRect(1, 1, size - 2, size - 2, r); ctx.fill();
        ctx.strokeStyle = "#c5d9fb"; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.roundRect(1, 1, size - 2, size - 2, r); ctx.stroke();
    } else {
        ctx.fillRect(0, 0, size, size);
    }
    // Glyph
    ctx.font = `${Math.round(size * 0.50)}px serif`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillStyle = "#1a73e8";
    ctx.fillText("⚗", size / 2, size / 2 + size * 0.02);
    return canvas.toDataURL("image/png");
}

const PDF_GROUPS = [
    { key: "scatter",      label: "Scatter (per-replicate values)",  icon: "scatter_plot" },
    { key: "lines",        label: "Time trends (mean ± SD)",        icon: "show_chart"   },
    { key: "bars",         label: "Exponential phase summary",       icon: "bar_chart"    },
    { key: "stationary",   label: "Stationary phase summary",        icon: "bar_chart"    },
    { key: "heatmap",      label: "Heatmap",                         icon: "grid_on"      },
    { key: "correlations", label: "Correlations",                    icon: "hub"          },
];

function openPdfModal() {
    if (!results) return;
    try { assertWindowViewsCurrent(); } catch (error) { alert(error.message); return; }

    const listEl = document.getElementById("pdf-chart-list");
    listEl.innerHTML = "";

    for (const group of PDF_GROUPS) {
        const plots = results.plots[group.key] || {};
        const entries = Object.entries(plots).filter(([k]) => !k.startsWith("__section__"));
        if (entries.length === 0) continue;

        const groupEl = document.createElement("div");
        groupEl.className = "pdf-chart-group";
        groupEl.innerHTML = `<div class="pdf-chart-group-title">${group.label}</div>`;

        for (const [fname] of entries) {
            const id = `pdf-chk-${group.key}-${fname}`;
            // Strip leading sort-prefix numbers (e.g. "00a_VCD" → "VCD")
            const label = fname.replace(/^\d+[a-z]?_/, "").replace(/_/g, " ");
            const item = document.createElement("label");
            item.className = "pdf-chart-item";
            item.innerHTML = `
                <input type="checkbox" id="${id}"
                       data-group="${group.key}" data-fname="${fname}" checked />
                <span class="material-icons pdf-chart-icon">${group.icon}</span>
                <span class="pdf-chart-label">${label}</span>`;
            groupEl.appendChild(item);
        }

        listEl.appendChild(groupEl);
    }

    document.getElementById("pdf-modal").removeAttribute("hidden");
}

function closePdfModal() {
    document.getElementById("pdf-modal").setAttribute("hidden", "");
}

function pdfSelectAll() {
    document.querySelectorAll('#pdf-chart-list input[type="checkbox"]')
        .forEach(chk => { chk.checked = true; });
}

function pdfSelectNone() {
    document.querySelectorAll('#pdf-chart-list input[type="checkbox"]')
        .forEach(chk => { chk.checked = false; });
}

async function generatePdf() {
    const { jsPDF } = window.jspdf;
    const checked = [...document.querySelectorAll('#pdf-chart-list input[type="checkbox"]:checked')];

    if (checked.length === 0) {
        alert("Select at least one chart.");
        return;
    }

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

        const logo = logoDataUrl(120);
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
            const chartLabel = fname.replace(/^\d+[a-z]?_/, "").replace(/_/g, " ");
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
        alert("Error generating PDF: " + err.message);
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.innerHTML = `<span class="material-icons" style="font-size:18px;">picture_as_pdf</span> Full PDF`;
    }
}

async function generateCompactPdf() {
    const { jsPDF } = window.jspdf;
    const checked = [...document.querySelectorAll('#pdf-chart-list input[type="checkbox"]:checked')];

    if (checked.length === 0) {
        alert("Select at least one chart.");
        return;
    }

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

        const logo = logoDataUrl(120);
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
            const label      = fname.replace(/^\d+[a-z]?_/, "").replace(/_/g, " ");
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
        alert("Error generating the compact PDF: " + err.message);
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.innerHTML = `<span class="material-icons" style="font-size:18px;">auto_stories</span> Compact PDF`;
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
    elFileInput.value = "";

    // Reset drop zone to default (no-file) state
    elDropZone.querySelector(".dz-default-state").classList.remove("d-none");
    elDropZone.querySelector(".dz-file-state").classList.add("d-none");
    elDropZone.querySelector(".dz-filename").textContent = "";
    elDropZone.classList.remove("dz-ready");

    // Return to the initial upload instruction.
    elAnalyzeBtn.disabled = true;
    elAnalyzeBtn.classList.remove("is-ready");
    elAnalyzeHint.textContent = "Upload a CSV to continue.";
    elAnalyzeHint.classList.remove("analyze-hint-ready");

    hide(elResultsSection);
    hide(document.getElementById("clone-colors-section"));
    document.getElementById("btn-toggle-postfeed").classList.add("d-none");
    document.getElementById("batch-postfeed-warning")?.classList.add("d-none");
    postFeedVisible = true;
    document.getElementById("custom-corr-gallery").innerHTML = "";
    document.getElementById("multi-axis-gallery").innerHTML = "";
    show(elUploadSection);
    elUploadSection.scrollIntoView({ behavior: "smooth" });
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
    btn.textContent = "Generating…";

    try {
        pyodide.globals.set("_xcol", xcol);
        pyodide.globals.set("_ycol", ycol);
        const pyResult = await pyodide.runPythonAsync(
            `make_custom_correlation(_xcol, _ycol)`
        );
        const spec = deepConvert(pyResult);
        if (spec) addCustomCorrPlot(xlabel, ylabel, spec);
        else alert("Not enough data for this combination.");
    } catch (err) {
        alert("Error: " + err.message);
        console.error(err);
    } finally {
        btn.disabled    = false;
        btn.textContent = "Generate plot";
    }
}

function addCustomCorrPlot(xlabel, ylabel, spec) {
    const gallery   = document.getElementById("custom-corr-gallery");
    const id        = `cc-${Date.now()}`;
    const plotDivId = `plot-${id}`;

    const div = document.createElement("div");
    div.className = "col-12 col-lg-6 mb-4";
    div.id = id;
    div.innerHTML = `
        <div class="card shadow-sm h-100">
            <div class="card-header py-2 px-3 d-flex justify-content-between align-items-center">
                <span class="small text-muted fw-semibold">${xlabel} vs ${ylabel}</span>
                <button class="btn btn-sm btn-outline-danger py-0 px-2 lh-1"
                        onclick="Plotly.purge('${plotDivId}'); document.getElementById('${id}').remove()"
                        title="Remove">✕</button>
            </div>
            <div class="card-body p-1">
                <div id="${plotDivId}" class="plotly-chart"></div>
            </div>
        </div>`;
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
        alert("Choose one clone and at least two different variables.");
        return;
    }

    const ranges = [
        readAxisRange("multi-y1"),
        readAxisRange("multi-y2"),
        readAxisRange("multi-y3"),
    ];

    btn.disabled = true;
    btn.textContent = "Generating…";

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
            alert("Not enough data for this multi-axis combination.");
        }
    } catch (err) {
        alert("Error: " + err.message);
        console.error(err);
    } finally {
        btn.disabled = false;
        btn.textContent = "Generate plot";
    }
}

function addMultiAxisPlot(clone, cols, spec) {
    const gallery = document.getElementById("multi-axis-gallery");
    const id = `ma-${Date.now()}`;
    const plotDivId = `plot-${id}`;
    const cloneLabel = clone === "__all__" ? "All clones" : clone;

    const div = document.createElement("div");
    div.className = "col-12 mb-4";
    div.id = id;
    const card = document.createElement("div");
    card.className = "card shadow-sm h-100";
    const header = document.createElement("div");
    header.className = "card-header py-2 px-3 d-flex justify-content-between align-items-center";
    const title = document.createElement("span");
    title.className = "small text-muted fw-semibold";
    title.textContent = `${cloneLabel} · ${(spec.traces || []).map(t => t.name).join(" · ")}`;
    const btn = document.createElement("button");
    btn.className = "btn btn-sm btn-outline-danger py-0 px-2 lh-1";
    btn.title = "Remove";
    btn.textContent = "✕";
    btn.addEventListener("click", () => {
        Plotly.purge(plotDivId);
        document.getElementById(id)?.remove();
    });
    header.append(title, btn);
    const body = document.createElement("div");
    body.className = "card-body p-1";
    const plotDiv = document.createElement("div");
    plotDiv.id = plotDivId;
    plotDiv.className = "plotly-chart";
    body.appendChild(plotDiv);
    card.append(header, body);
    div.appendChild(card);
    gallery.prepend(div);

    Plotly.newPlot(plotDivId, spec.traces, spec.layout, PLOTLY_CONFIG);
}

// ── Post-feed visibility toggle ───────────────────────────────────────────────
function togglePostFeed() {
    postFeedVisible = !postFeedVisible;
    const btn = document.getElementById("btn-toggle-postfeed");
    btn.innerHTML = postFeedVisible
        ? `<span class="material-icons" style="font-size:16px;vertical-align:middle;">visibility_off</span> Hide post-feed`
        : `<span class="material-icons" style="font-size:16px;vertical-align:middle;">visibility</span> Show post-feed`;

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
function sleep(ms) { return new Promise(r => setTimeout(r, ms)); }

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
