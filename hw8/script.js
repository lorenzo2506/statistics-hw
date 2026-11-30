"use strict";

/* ====================================================================
   Correlation and the two regression lines
   ==================================================================== */

function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const gauss = (rng) => Math.sqrt(-2 * Math.log(1 - rng())) * Math.cos(2 * Math.PI * rng());

// ---------- datasets ----------
const ANS_X = [10, 8, 13, 9, 11, 14, 6, 4, 12, 7, 5];
const ANSCOMBE = {
  I: [ANS_X, [8.04, 6.95, 7.58, 8.81, 8.33, 9.96, 7.24, 4.26, 10.84, 4.82, 5.68]],
  II: [ANS_X, [9.14, 8.14, 8.74, 8.77, 9.26, 8.10, 6.13, 3.10, 9.13, 7.26, 4.74]],
  III: [ANS_X, [7.46, 6.77, 12.74, 7.11, 7.81, 8.84, 6.08, 5.39, 8.15, 6.42, 5.73]],
  IV: [[8, 8, 8, 8, 8, 8, 8, 19, 8, 8, 8], [6.58, 5.76, 7.71, 8.84, 8.47, 7.04, 5.25, 12.50, 5.56, 7.91, 6.89]]
};
function toText(xs, ys) { return xs.map((x, i) => `${x},${ys[i]}`).join("\n"); }
function simText(n, seed, gen) {
  const rng = mulberry32(seed), xs = [], ys = [];
  for (let i = 0; i < n; i++) { const [x, y] = gen(rng); xs.push(+x.toFixed(3)); ys.push(+y.toFixed(3)); }
  return toText(xs, ys);
}
const DATASETS = {
  linear: () => simText(40, 5, (r) => { const x = 10 * r(); return [x, 2 + 1.5 * x + 3 * gauss(r)]; }),
  independent: () => simText(60, 8, (r) => [gauss(r), gauss(r)]),
  quadratic: () => simText(100, 3, (r) => { const x = 2 * r() - 1; return [x, x * x]; }),
  anscombe1: () => toText(...ANSCOMBE.I),
  anscombe2: () => toText(...ANSCOMBE.II),
  anscombe3: () => toText(...ANSCOMBE.III),
  anscombe4: () => toText(...ANSCOMBE.IV)
};

function parse(text) {
  const pts = [];
  for (const line of text.split(/\r?\n/)) {
    const p = line.trim().split(/[,;\t ]+/).map(Number);
    if (p.length >= 2 && isFinite(p[0]) && isFinite(p[1])) pts.push({ x: p[0], y: p[1] });
  }
  return pts;
}

// ---------- statistics ----------
function regress(pts) {
  const n = pts.length;
  let sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
  for (const { x, y } of pts) { sx += x; sy += y; sxx += x * x; sxy += x * y; syy += y * y; }
  const mx = sx / n, my = sy / n;
  let cxx = 0, cyy = 0, cxy = 0;
  for (const { x, y } of pts) { cxx += (x - mx) ** 2; cyy += (y - my) ** 2; cxy += (x - mx) * (y - my); }
  const vx = cxx / (n - 1), vy = cyy / (n - 1), cov = cxy / (n - 1);
  if (vx === 0 || vy === 0) return { error: "One of the two variables is constant: correlation and regression are undefined." };
  const r = cov / Math.sqrt(vx * vy);
  // regression of y on x:  y = a + b x
  const b = cov / vx, a = my - b * mx;
  // regression of x on y:  x = a2 + b2 y
  const b2 = cov / vy, a2 = mx - b2 * my;
  // the normal equations  [n, sx; sx, sxx] [a, b] = [sy, sxy]  solved by Cramer's rule
  const det = n * sxx - sx * sx;
  const bN = (n * sxy - sx * sy) / det, aN = (sy * sxx - sx * sxy) / det;
  let sse = 0, sse2 = 0;
  for (const { x, y } of pts) { sse += (y - a - b * x) ** 2; sse2 += (x - a2 - b2 * y) ** 2; }
  return { n, mx, my, vx, vy, cov, r, a, b, a2, b2, aN, bN, sse, sse2, sst: cyy, geo: Math.sign(cov) * Math.sqrt(b * b2) };
}

// ---------- plot ----------
function plotSvg(pts, s) {
  const W = 520, H = 340, L = 44, R = 12, T = 12, B = 30;
  const xs = pts.map((p) => p.x), ys = pts.map((p) => p.y);
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const px = 0.06 * (x1 - x0 || 1), py = 0.06 * (y1 - y0 || 1);
  x0 -= px; x1 += px; y0 -= py; y1 += py;
  const X = (x) => L + (x - x0) / (x1 - x0) * (W - L - R), Y = (y) => H - B - (y - y0) / (y1 - y0) * (H - B - T);
  const f = (v) => String(Number(v.toPrecision(3)));
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Scatter plot with the two regression lines"><defs><clipPath id="clip"><rect x="${L}" y="${T}" width="${W - L - R}" height="${H - B - T}"/></clipPath></defs>`;
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/><line class="axis" x1="${L}" y1="${T}" x2="${L}" y2="${H - B}"/>`;
  svg += `<text x="${L}" y="${H - 14}">${f(x0)}</text><text x="${W - R}" y="${H - 14}" text-anchor="end">${f(x1)}</text><text x="${(L + W - R) / 2}" y="${H - 2}" text-anchor="middle">x</text>`;
  svg += `<text x="${L - 4}" y="${H - B}" text-anchor="end">${f(y0)}</text><text x="${L - 4}" y="${T + 8}" text-anchor="end">${f(y1)}</text><text x="8" y="${(T + H - B) / 2}">y</text>`;
  svg += `<g clip-path="url(#clip)">`;
  pts.forEach((p) => { svg += `<circle cx="${X(p.x).toFixed(1)}" cy="${Y(p.y).toFixed(1)}" r="3" style="fill:var(--mut);opacity:.75"/>`; });
  // y on x: y = a + b x
  svg += `<line x1="${X(x0)}" y1="${Y(s.a + s.b * x0)}" x2="${X(x1)}" y2="${Y(s.a + s.b * x1)}" style="stroke:var(--acc);stroke-width:2"/>`;
  // x on y: x = a2 + b2 y  (drawn in the same plane)
  svg += `<line x1="${X(s.a2 + s.b2 * y0)}" y1="${Y(y0)}" x2="${X(s.a2 + s.b2 * y1)}" y2="${Y(y1)}" style="stroke:hsl(210,70%,55%);stroke-width:2"/>`;
  svg += `<circle cx="${X(s.mx)}" cy="${Y(s.my)}" r="5" style="fill:none;stroke:var(--fg);stroke-width:1.5"/></g>`;
  svg += `<text x="${L + 8}" y="${T + 10}" style="fill:var(--acc)">orange: y on x</text><text x="${L + 100}" y="${T + 10}" style="fill:hsl(210,70%,55%)">blue: x on y</text><text x="${L + 190}" y="${T + 10}">circle: (x̄, ȳ)</text>`;
  return svg + "</svg>";
}

// ---------- user interface ----------
const g = (v, d = 5) => (isFinite(v) ? String(Number(v.toFixed(d))) : "–");
const tableHtml = (head, rows) => "<tr>" + head.map((h) => `<th>${h}</th>`).join("") + "</tr>" +
  rows.map((r) => "<tr>" + r.map((c) => `<td>${c}</td>`).join("") + "</tr>").join("");

function initUI() {
  const $ = (id) => document.getElementById(id);

  function run() {
    const pts = parse($("data").value);
    if (pts.length < 3) { $("out").hidden = true; $("status").textContent = "Enter at least 3 rows 'x,y'."; return; }
    const s = regress(pts);
    if (s.error) { $("out").hidden = true; $("status").textContent = s.error; return; }
    $("out").hidden = false;
    $("status").textContent = `${s.n} points.`;
    $("plot").innerHTML = plotSvg(pts, s);

    $("tSum").innerHTML = tableHtml(["quantity", "value"], [
      ["means x̄, ȳ", `${g(s.mx)}, ${g(s.my)}`],
      ["variances s²<sub>x</sub>, s²<sub>y</sub> (divisor n−1)", `${g(s.vx)}, ${g(s.vy)}`],
      ["covariance s<sub>xy</sub>", g(s.cov)],
      ["correlation r = s<sub>xy</sub>/(s<sub>x</sub> s<sub>y</sub>)", `<b>${g(s.r)}</b>`],
      ["determination coefficient r²", g(s.r * s.r)]]);
    $("tLines").innerHTML = tableHtml(["line", "equation", "coefficients"], [
      ["y on x (minimizes vertical distances)", `ŷ = a + b·x = ${g(s.a)} + ${g(s.b)}·x`, `b = s<sub>xy</sub>/s²<sub>x</sub> = ${g(s.b)}, a = ȳ − b·x̄ = ${g(s.a)}`],
      ["x on y (minimizes horizontal distances)", `x̂ = a′ + b′·y = ${g(s.a2)} + ${g(s.b2)}·y`, `b′ = s<sub>xy</sub>/s²<sub>y</sub> = ${g(s.b2)}, a′ = x̄ − b′·ȳ = ${g(s.a2)}`]]);

    const tol = 1e-9, ok = (d) => (Math.abs(d) < tol ? "✓" : "✗");
    const atMean1 = s.a + s.b * s.mx - s.my, atMean2 = s.a2 + s.b2 * s.my - s.mx;
    $("tCheck").innerHTML = tableHtml(["check", "left side", "right side", "difference", ""], [
      ["r² = b·b′", g(s.r * s.r, 8), g(s.b * s.b2, 8), sciD(s.r * s.r - s.b * s.b2), ok(s.r * s.r - s.b * s.b2)],
      ["r = sign(s<sub>xy</sub>)·√(b·b′)  (geometric mean)", g(s.r, 8), g(s.geo, 8), sciD(s.r - s.geo), ok(s.r - s.geo)],
      ["b = r·s<sub>y</sub>/s<sub>x</sub>", g(s.b, 8), g(s.r * Math.sqrt(s.vy / s.vx), 8), sciD(s.b - s.r * Math.sqrt(s.vy / s.vx)), ok(s.b - s.r * Math.sqrt(s.vy / s.vx))],
      ["a, b from the formulas vs the normal equations (Cramer)", `${g(s.a, 8)}, ${g(s.b, 8)}`, `${g(s.aN, 8)}, ${g(s.bN, 8)}`, sciD(Math.abs(s.a - s.aN) + Math.abs(s.b - s.bN)), ok(Math.abs(s.a - s.aN) + Math.abs(s.b - s.bN))],
      ["line y on x passes through (x̄, ȳ): ŷ(x̄) − ȳ", "0", g(atMean1, 8), sciD(atMean1), ok(atMean1)],
      ["line x on y passes through (x̄, ȳ): x̂(ȳ) − x̄", "0", g(atMean2, 8), sciD(atMean2), ok(atMean2)],
      ["SSE of y on x = (1 − r²)·Σ(y − ȳ)²", g(s.sse, 6), g((1 - s.r * s.r) * s.sst, 6), sciD(s.sse - (1 - s.r * s.r) * s.sst), ok((s.sse - (1 - s.r * s.r) * s.sst) / (s.sst || 1))]]);

    const d0 = Math.abs(Math.atan(s.b) - Math.atan2(1, s.b2)) % Math.PI, angle = Math.min(d0, Math.PI - d0) * 180 / Math.PI;
    const dir = s.r > 0 ? "positive" : s.r < 0 ? "negative" : "no linear";
    const str = Math.abs(s.r) > 0.8 ? "strong" : Math.abs(s.r) > 0.5 ? "moderate" : Math.abs(s.r) > 0.2 ? "weak" : "very weak or null";
    $("verdict").innerHTML = `<p>r = ${g(s.r, 4)}: a <b>${str}, ${dir}</b> linear association. About ${(100 * s.r * s.r).toFixed(1)}% of the variance of y is explained by the line on x (r² = ${g(s.r * s.r, 4)}).
      The two lines ${Math.abs(s.r) > 0.9999 ? "coincide (|r| = 1: the points are exactly on a line)" : `are different (they only coincide when |r| = 1); here the angle between them is ${angle.toFixed(1)}°, and it grows as |r| decreases`}.
      Remember that r only measures <i>linear</i> association: compare with the plot (see the Anscombe and y = x² examples).</p>`;
  }
  const sciD = (d) => (d === 0 ? "0" : Math.abs(d) < 1e-15 ? "<1e-15" : d.toExponential(1));

  $("ds").onchange = () => { const k = $("ds").value; if (k !== "custom") { $("data").value = DATASETS[k](); run(); } };
  $("go").onclick = run;
  $("data").value = DATASETS.linear();
  run();
}

if (typeof document !== "undefined") initUI();