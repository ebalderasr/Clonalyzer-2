/* Real Chromium captures of the application with the generated synthetic CSV.
 * Requires Playwright: see docs/screenshots/README.md. No analysis is mocked.
 */
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const os = require("node:os");
const path = require("node:path");

const root = path.resolve(__dirname, "..");
const base = (process.argv.find(arg => /^https?:/.test(arg)) || "http://127.0.0.1:8765/").replace(/\/?$/, "/");
const verifyOnly = process.argv.includes("--verify-only");
const images = path.join(root, "docs/screenshots");

async function main() {
    const browser = await chromium.launch({
        headless: true,
        ...(process.env.BROWSER_EXECUTABLE ? {executablePath: process.env.BROWSER_EXECUTABLE} : {}),
        args: ["--no-sandbox"],
    });
    const context = await browser.newContext({
        viewport: {width: 1440, height: 1120}, deviceScaleFactor: 1,
        reducedMotion: "reduce", acceptDownloads: true,
    });
    const errors = [];
    const page = await context.newPage();
    page.on("pageerror", error => errors.push(error.message));
    page.setDefaultTimeout(60000);
    const downloads = await fs.mkdtemp(path.join(os.tmpdir(), "clonalyzer-manual-"));
    try {
        await fs.mkdir(images, {recursive: true});
        await page.goto(base, {waitUntil: "domcontentloaded"});
        await page.waitForFunction(() => document.body.dataset.engine === "ready", null, {timeout: 180000});
        await page.evaluate(() => document.fonts.ready);
        assert(await page.locator(".hc-logo img").evaluate(img => img.complete && img.naturalWidth > 0));
        console.log("Application initialized; shared SVG logo loaded.");

        async function capture(name, scrollTarget = null, bottomSelector = null) {
            if (verifyOnly) return;
            if (scrollTarget) {
                await page.locator(scrollTarget).evaluate(el => window.scrollTo(0, el.getBoundingClientRect().top + window.scrollY - 88));
            } else {
                await page.evaluate(() => window.scrollTo(0, 0));
            }
            await page.waitForTimeout(450);
            if (bottomSelector) {
                const box = await page.locator(bottomSelector).first().boundingBox();
                await page.setViewportSize({width: 1440, height: Math.ceil(box.y + box.height + 18)});
                await page.waitForTimeout(300);
            }
            await page.screenshot({path: path.join(images, name), animations: "disabled"});
            await page.setViewportSize({width: 1440, height: 1120});
            console.log(`Captured ${name}`);
        }

        await page.locator("#file-input").setInputFiles(path.join(root, "examples/synthetic-demo.csv"));
        await page.locator("#analyze-btn:enabled").waitFor();
        await capture("01-upload.png", null, "#analyze-btn");
        await page.locator("#analyze-btn").click();
        await page.waitForFunction(() => !document.getElementById("results-section").classList.contains("d-none")
            && document.querySelector("#tab-scatter .js-plotly-plot")?._fullLayout, null, {timeout: 180000});
        const info = await page.evaluate(() => ({clones: results.info.clones,
            scenario: results.info.scenario, phase: results.info.phase_method}));
        assert.deepEqual(info.clones, ["Reference", "Sample A", "Sample B"]);
        assert.equal(info.scenario, "constant_volume");
        assert.equal(info.phase, "integral");
        console.log("Synthetic CSV analyzed through Pyodide:", JSON.stringify(info));

        await page.locator("#nav-tab-lines-pane").click();
        await page.waitForFunction(() => document.querySelector("#tab-lines-pane").classList.contains("active"));
        await capture("02-overview.png", null, "#tab-lines .card");

        await page.locator("#nav-tab-bars-pane").click();
        await page.locator("#exp-stats").check();
        await page.waitForFunction(() => dirtyWindowViews.size === 0 && results.info.comparison_settings.stats_enabled);
        await capture("03-phase-comparison.png", ".figure-workspace", "#tab-bars .card");

        await page.locator("#nav-tab-heatmap-pane").click();
        await page.waitForFunction(() => document.querySelector("#tab-heatmap .js-plotly-plot")?._fullLayout);
        await capture("04-heatmap.png", ".figure-workspace", "#tab-heatmap .card");

        await page.locator("#nav-tab-lines-pane").click();
        const firstEditor = page.locator("#tab-lines .chart-edit-btn").first();
        await firstEditor.click();
        if (!verifyOnly) {
            await page.locator("#tab-lines .card").first().screenshot({path: path.join(images, "05-chart-editor.png"), animations: "disabled"});
            console.log("Captured 05-chart-editor.png");
        }
        await firstEditor.click();

        await page.locator("#btn-pdf").click();
        await capture("06-export.png", "#results-section");
        for (const [button, filename] of [["#btn-generate-pdf", "full-report.pdf"], ["#btn-generate-compact", "compact-report.pdf"]]) {
            await page.evaluate(() => {
                pdfSelectNone();
                const selected = [...document.querySelectorAll('#pdf-chart-list input[data-group="lines"]')].slice(0, 4);
                selected.forEach(input => { input.checked = true; });
                updatePdfSelection();
            });
            const downloadEvent = page.waitForEvent("download");
            await page.locator(button).click();
            const download = await downloadEvent;
            await download.saveAs(path.join(downloads, filename));
            const pdf = await fs.readFile(path.join(downloads, filename));
            assert.equal(pdf.subarray(0, 5).toString(), "%PDF-");
            console.log(`Verified ${filename} (${pdf.length} bytes).`);
            if (button === "#btn-generate-pdf") await page.locator("#btn-pdf").click();
        }
        const zipEvent = page.waitForEvent("download");
        await page.locator("#btn-download").click();
        const zip = await zipEvent;
        await zip.saveAs(path.join(downloads, "results.zip"));
        const zipBytes = await fs.readFile(path.join(downloads, "results.zip"));
        assert.equal(zipBytes.subarray(0, 2).toString(), "PK");
        console.log(`Verified ZIP (${zipBytes.length} bytes).`);

        await page.setViewportSize({width: 390, height: 844});
        await page.evaluate(() => window.scrollTo(0, 0));
        assert(await page.locator(".hc-logo img").isVisible());
        // Plotly redraws shortly after the viewport changes; a chart that never fits fails here.
        await page.waitForFunction(() => [...document.querySelectorAll(".tab-pane.active .js-plotly-plot")]
            .every(plot => plot.querySelector(".main-svg").getBoundingClientRect().width <= plot.clientWidth + 1));
        assert(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth));
        if (!verifyOnly) await page.screenshot({path: path.join(images, "07-mobile.png"), animations: "disabled"});
        console.log("Mobile header and page width verified at 390 px.");

        if (!verifyOnly) {
            const brand = await context.newPage();
            await brand.setViewportSize({width: 1200, height: 630});
            await brand.setContent(`<!doctype html><html><head><style>
                *{box-sizing:border-box}body{margin:0;background:#f4f7fd;color:#202124;font-family:Arial,sans-serif}
                main{height:630px;padding:80px 95px;border-top:9px solid #1a73e8;display:flex;flex-direction:column;justify-content:center}
                .brand{display:flex;align-items:center;gap:24px}img{width:124px;height:124px}h1{font:600 82px Georgia,serif;margin:0;letter-spacing:-4px}
                sup{font:25px Arial,sans-serif;color:#1a73e8;margin-left:8px;vertical-align:super}
                p{font-size:33px;line-height:1.4;margin:25px 0 38px;max-width:850px}.meta{font-size:18px;color:#5f6368;letter-spacing:.4px}
                </style></head><body><main><div class="brand"><img src="${base}assets/brand/clonalyzer-mark.svg" alt=""><h1>Clonalyzer<sup>2</sup></h1></div>
                <p>Culture kinetics.<br>Clear comparisons. Local analysis.</p><div class="meta">CSV → interactive charts → reports</div></main></body></html>`);
            await brand.locator("img").evaluate(img => img.decode());
            await brand.screenshot({path: path.join(root, "assets/brand/clonalyzer-social.png")});
            await brand.setViewportSize({width: 180, height: 180});
            await brand.setContent(`<html><body style="margin:0;background:white"><img src="${base}assets/brand/clonalyzer-mark.svg" width="180" height="180" alt=""></body></html>`);
            await brand.locator("img").evaluate(img => img.decode());
            await brand.screenshot({path: path.join(root, "assets/brand/clonalyzer-icon-180.png")});
            await brand.close();
        }
        assert.deepEqual(errors, [], "Uncaught browser errors");
        console.log(`Browser checks passed. Temporary export artifacts: ${downloads}`);
    } finally {
        await browser.close();
    }
}

main().catch(error => { console.error(error); process.exitCode = 1; });
