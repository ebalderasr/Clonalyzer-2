/* HostCell signature animation: three culture curves become rates, then integrals and yields.
 * Fills [data-sig-plots] and runs Cite and Copy. Source of truth: Clonalyzer-2, see DESIGN.md.
 */
(() => {
    "use strict";

    // Three illustrative cultures. Curves and bars come from the same simulation.
    // mu: 1/h · cap: 1e6 cells/mL · qGlc, qLac: per 1e6 cells and hour, arbitrary mass units
    const CULTURES = [
        {color: "#a3b3b8", mu: .034, cap: 7.0, qGlc: .0082, qLac: .0050},
        {color: "#5cd6e9", mu: .041, cap: 8.6, qGlc: .0070, qLac: .0031},
        {color: "#b68cf5", mu: .030, cap: 5.6, qGlc: .0098, qLac: .0072},
    ];
    const HOURS = 192, X0 = .3, GLC0 = 8.5, POINTS = 48;

    const results = CULTURES.map(c => {
        const dt = HOURS / POINTS, vcd = [], glc = [], lac = [];
        let ivcd = 0;
        for (let i = 0; i <= POINTS; i++) {
            vcd.push(c.cap / (1 + (c.cap / X0 - 1) * Math.exp(-c.mu * i * dt)));
            if (i) ivcd += (vcd[i] + vcd[i - 1]) / 2 * dt;
            glc.push(GLC0 - c.qGlc * ivcd);
            lac.push(c.qLac * ivcd);
        }
        const used = GLC0 - glc[POINTS];
        return {vcd, glc, lac, mu: c.mu, qGlc: c.qGlc, qLac: c.qLac, ivcd,
            yXGlc: (vcd[POINTS] - X0) / used, yLacGlc: c.qLac / c.qGlc};
    });

    // Each chart: one curve, then two sets of bars.
    const CHARTS = [
        {curve: "vcd", bars: ["mu", "ivcd"], labels: ["Xv", "µ", "IVCD"]},
        {curve: "glc", bars: ["qGlc", "yXGlc"], labels: ["Glucose", "q<sub>Glc</sub>", "Y<sub>Xv/Glc</sub>"]},
        {curve: "lac", bars: ["qLac", "yLacGlc"], labels: ["Lactate", "q<sub>Lac</sub>", "Y<sub>Lac/Glc</sub>"]},
    ];

    // Seconds at which each movement starts and ends within one cycle.
    const DRAW = [0, 1.8], TO_RATES = [4.2, 5.3], TO_YIELDS = [8, 8.9], CLEAR = [11.6, 12.2], CYCLE = 12.5;
    const STAGGER = .14, STILL = 3.4;  // STILL: the frame shown when motion is off

    const LEFT = 6, RIGHT = 154, TOP = 8, BASE = 84, BAR = 30, GAP = 14;
    const ease = t => t < .5 ? 4 * t ** 3 : 1 - (2 - 2 * t) ** 3 / 2;
    const progress = (t, [from, to]) => ease(Math.min(1, Math.max(0, (t - from) / (to - from))));
    const mix = (a, b, t) => a + (b - a) * t;

    const shapes = CHARTS.map(chart => {
        const top = key => Math.max(...results.flatMap(r => r[key])) * 1.04;
        const curveMax = top(chart.curve), barMax = chart.bars.map(top);
        return results.map((r, culture) => {
            const line = r[chart.curve].map((value, i) => [mix(LEFT, RIGHT, i / POINTS), mix(BASE, TOP, value / curveMax)]);
            // Offset along the normal keeps the stroke even on steep stretches.
            const normals = line.map((_, i) => {
                const a = line[Math.max(0, i - 1)], b = line[Math.min(POINTS, i + 1)];
                const dx = b[0] - a[0], dy = b[1] - a[1], length = Math.hypot(dx, dy);
                return [-dy / length * 1.1, dx / length * 1.1];
            });
            return {line, normals, x: LEFT + 15 + culture * (BAR + GAP),
                tops: chart.bars.map((key, i) => mix(BASE, TOP, r[key] / barMax[i]))};
        });
    });

    /** Outline of one culture at time t: a thin ribbon along the curve, or a bar. */
    function outline({line, normals, x, tops}, t) {
        const drawn = progress(t, DRAW), bar = progress(t, TO_RATES);
        const top = mix(mix(tops[0], tops[1], progress(t, TO_YIELDS)), BASE, progress(t, CLEAR));
        const upper = [], lower = [];
        for (let i = 0; i <= POINTS; i++) {
            const at = Math.min(i, drawn * POINTS), k = Math.floor(at), next = Math.min(POINTS, k + 1), f = at - k;
            const px = mix(line[k][0], line[next][0], f), py = mix(line[k][1], line[next][1], f);
            const [nx, ny] = normals[k], bx = x + BAR * i / POINTS;
            upper.push(`${mix(px - nx, bx, bar).toFixed(2)},${mix(py - ny, top, bar).toFixed(2)}`);
            lower.push(`${mix(px + nx, bx, bar).toFixed(2)},${mix(py + ny, BASE, bar).toFixed(2)}`);
        }
        return upper.concat(lower.reverse()).join(" ");
    }

    function mount(host) {
        host.innerHTML = CHARTS.map(({labels}) => `<div class="sig-plot">
            <div class="sig-plot-labels">${labels.map(label => `<span>${label}</span>`).join("")}</div>
            <svg viewBox="0 0 160 88"><path d="M${LEFT - 2} ${TOP - 4}V${BASE + 1}H${RIGHT + 2}"/>${
                CULTURES.map(c => `<polygon fill="${c.color}"/>`).join("")}</svg></div>`).join("");
        const plots = [...host.children].map(plot => ({
            labels: [...plot.querySelectorAll("span")], polygons: [...plot.querySelectorAll("polygon")]}));

        function render(time) {
            plots.forEach(({labels, polygons}, i) => {
                const t = Math.max(0, time - i * STAGGER);
                const rates = progress(t, TO_RATES), yields = progress(t, TO_YIELDS), clear = progress(t, CLEAR);
                const shown = [progress(t, [0, .6]) * Math.max(0, 1 - 2 * rates),
                    Math.max(0, 2 * rates - 1) * Math.max(0, 1 - 2 * yields), Math.max(0, 2 * yields - 1) * (1 - clear)];
                labels.forEach((label, k) => { label.style.opacity = shown[k].toFixed(3); });
                polygons.forEach((polygon, k) => polygon.setAttribute("points", outline(shapes[i][k], t)));
            });
        }

        const reduced = matchMedia("(prefers-reduced-motion: reduce)");
        const button = host.parentElement.querySelector("[data-sig-toggle]");
        let time = 0, last = null, frame = 0, visible = false, paused = false;
        function tick(now) {
            // A long gap means the tab was hidden: resume where it stopped.
            if (last !== null) time = (time + Math.min(.1, (now - last) / 1000)) % CYCLE;
            last = now;
            render(time);
            frame = requestAnimationFrame(tick);
        }
        function update() {
            cancelAnimationFrame(frame);
            last = null;
            button.hidden = reduced.matches;
            button.setAttribute("aria-label", paused ? "Play animation" : "Pause animation");
            button.classList.toggle("is-paused", paused);
            if (reduced.matches) render(STILL);
            else if (visible && !paused) frame = requestAnimationFrame(tick);
        }
        button.addEventListener("click", () => { paused = !paused; update(); });
        reduced.addEventListener("change", update);
        new IntersectionObserver(([entry]) => { visible = entry.isIntersecting; update(); }).observe(host);
        render(reduced.matches ? STILL : 0);
        update();
    }

    async function copyCitation(button) {
        const text = button.parentElement.querySelector("p");
        try {
            await navigator.clipboard.writeText(text.textContent.replace(/\s+/g, " ").trim());
            button.textContent = "Copied";
        } catch {
            // Clipboard access needs a secure context; select the text instead.
            getSelection().selectAllChildren(text);
            button.textContent = "Press Ctrl+C";
        }
        setTimeout(() => { button.textContent = "Copy"; }, 2500);
    }

    document.querySelectorAll("[data-sig-plots]").forEach(mount);
    document.querySelector("[data-sig-cite]")?.addEventListener("click", event => {
        const hidden = document.getElementById("sig-citation").toggleAttribute("hidden");
        event.currentTarget.setAttribute("aria-expanded", String(!hidden));
    });
    document.querySelector("[data-sig-copy]")?.addEventListener("click", event => copyCitation(event.currentTarget));
})();
