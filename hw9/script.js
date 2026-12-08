"use strict";

/* ====================================================================
   Ex. 1: Poisson process     Ex. 2: parabolic regression and R²
   Ex. 1.B: Cauchy-Schwarz and Hölder (numerical checks)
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
const mean = (a) => { let s = 0; for (const v of a) s += v; return s / a.length; };
const variance = (a) => { const m = mean(a); let s = 0; for (const v of a) s += (v - m) ** 2; return s / (a.length - 1); };
function ksDistance(values, cdf) {
  const v = Float64Array.from(values).sort(), n = v.length;
  let d = 0;
  for (let i = 0; i < n; i++) { const f = cdf(v[i]); d = Math.max(d, Math.abs((i + 1) / n - f), Math.abs(i / n - f)); }
  return d;
}
function fmt(x) {
  if (x === 0) return "0";
  if (!isFinite(x)) return "∞";
  const a = Math.abs(x);
  return a >= 1e5 || a < 1e-3 ? x.toExponential(2) : String(Number(x.toPrecision(4)));
}
const tableHtml = (head, rows) => "<tr>" + head.map((h) => `<th>${h}</th>`).join("") + "</tr>" +
  rows.map((r) => "<tr>" + r.map((c) => `<td>${c}</td>`).join("") + "</tr>").join("");

// ====================== Exercise 1: Poisson process ======================

// Each run: interarrival times T_i = -ln(U)/lambda are i.i.d. Exp(lambda); arrival times S_k = T_1 + ... + T_k.
// We keep the first K gaps of every run (no censoring, hence unbiased), S_1, S_5, S_20, and N(T) = #{k : S_k <= T}.
function simulatePoisson(lambda, T, m, seed) {
  const rng = mulberry32(seed), K = 20, gaps = [], S = { 1: [], 5: [], 20: [] }, counts = [], paths = [];
  for (let run = 0; run < m; run++) {
    let s = 0, k = 0, cnt = 0;
    const arr = [];
    while (s <= T || k < K) {
      const g = -Math.log(1 - rng()) / lambda;
      s += g; k++;
      if (k <= K) gaps.push(g);
      if (k === 1 || k === 5 || k === 20) S[k].push(s);
      if (s <= T) { cnt++; if (run < 5) arr.push(s); }
    }
    counts.push(cnt);
    if (run < 5) paths.push(arr);
  }
  return { gaps, S, counts, paths, K };
}
const expCdf = (lambda) => (t) => (t <= 0 ? 0 : 1 - Math.exp(-lambda * t));
function erlangCdf(n, lambda) { // P(S_n <= t) = 1 - e^(-lt) sum_{k<n} (lt)^k / k!
  return (t) => {
    if (t <= 0) return 0;
    let term = 1, sum = 1;
    for (let k = 1; k < n; k++) { term *= lambda * t / k; sum += term; }
    return 1 - Math.exp(-lambda * t) * sum;
  };
}
const erlangPdf = (n, lambda) => (t) => {
  if (t <= 0) return 0;
  let lf = 0; for (let k = 2; k < n; k++) lf += Math.log(k);
  return Math.exp(n * Math.log(lambda) + (n - 1) * Math.log(t) - lambda * t - lf);
};
function poissonPmf(mu, kmax) {
  const p = [Math.exp(-mu)];
  for (let k = 1; k <= kmax; k++) p.push(p[k - 1] * mu / k);
  return p;
}

// histogram of a continuous sample with a theoretical density curve
function histogramSvg(values, lo, hi, bins, pdf, caption) {
  const W = 260, H = 140, L = 8, R = 8, T = 14, B = 22, bw = (hi - lo) / bins, counts = new Array(bins).fill(0);
  for (const v of values) { const b = Math.floor((v - lo) / bw); if (b >= 0 && b < bins) counts[b]++; }
  const dens = counts.map((c) => c / (values.length * bw));
  const curve = Array.from({ length: 121 }, (_, i) => pdf(lo + (hi - lo) * i / 120));
  const ymax = 1.1 * Math.max(...dens, ...curve.filter(isFinite));
  const X = (x) => L + (x - lo) / (hi - lo) * (W - L - R), Y = (y) => H - B - Math.min(y, ymax) / ymax * (H - B - T);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${caption}"><text x="${L}" y="10">${caption}</text>`;
  dens.forEach((d, i) => {
    const x0 = X(lo + i * bw), x1 = X(lo + (i + 1) * bw);
    svg += `<rect class="bar" x="${x0.toFixed(1)}" y="${Y(d).toFixed(1)}" width="${Math.max(0.6, x1 - x0 - 0.4).toFixed(1)}" height="${(H - B - Y(d)).toFixed(1)}"/>`;
  });
  svg += `<path class="curve" d="${curve.map((v, i) => (i ? "L" : "M") + X(lo + (hi - lo) * i / 120).toFixed(1) + " " + Y(v).toFixed(1)).join("")}"/>`;
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/>`;
  [lo, (lo + hi) / 2, hi].forEach((v, i) => { svg += `<text x="${X(v)}" y="${H - 8}" text-anchor="${i === 0 ? "start" : i === 2 ? "end" : "middle"}">${fmt(v)}</text>`; });
  return svg + "</svg>";
}
// bars of the empirical frequencies of the counts and dots for the Poisson pmf
function countsSvg(counts, mu) {
  const sd = Math.sqrt(mu), lo = Math.max(0, Math.floor(mu - 4 * sd - 1)), hi = Math.ceil(mu + 4 * sd + 1), pmf = poissonPmf(mu, hi);
  const W = 520, H = 160, L = 10, R = 10, T = 14, B = 22, n = hi - lo + 1, bw = (W - L - R) / n;
  const freq = new Array(n).fill(0);
  for (const c of counts) if (c >= lo && c <= hi) freq[c - lo]++;
  const fr = freq.map((f) => f / counts.length), ymax = 1.15 * Math.max(...fr, ...pmf.slice(lo));
  const Y = (y) => H - B - y / ymax * (H - B - T);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Distribution of N(T)"><text x="${L}" y="10">N(T): empirical frequencies (bars) and Poisson(λT) pmf (dots)</text>`;
  fr.forEach((f, i) => { svg += `<rect class="bar" x="${(L + i * bw + 1).toFixed(1)}" y="${Y(f).toFixed(1)}" width="${Math.max(1, bw - 2).toFixed(1)}" height="${(H - B - Y(f)).toFixed(1)}"/>`; });
  pmf.slice(lo, hi + 1).forEach((p, i) => { svg += `<circle cx="${(L + (i + 0.5) * bw).toFixed(1)}" cy="${Y(p).toFixed(1)}" r="3" style="fill:var(--fg)"/>`; });
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/>`;
  for (let k = lo; k <= hi; k += Math.max(1, Math.ceil(n / 12))) svg += `<text x="${(L + (k - lo + 0.5) * bw).toFixed(1)}" y="${H - 8}" text-anchor="middle">${k}</text>`;
  return svg + "</svg>";
}
// sample paths of the counting process N(t)
function pathsSvg(paths, lambda, T) {
  const W = 520, H = 200, L = 36, R = 10, T0 = 14, B = 24;
  const nmax = Math.max(lambda * T * 1.3, ...paths.map((p) => p.length)) + 1;
  const X = (t) => L + t / T * (W - L - R), Y = (n) => H - B - n / nmax * (H - B - T0);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Sample paths of N(t)"><text x="${L}" y="10">5 sample paths of N(t); dashed line: E[N(t)] = λt</text>`;
  svg += `<line class="meanline" x1="${X(0)}" y1="${Y(0)}" x2="${X(T)}" y2="${Y(lambda * T)}"/>`;
  paths.forEach((arr, i) => {
    let d = `M${X(0)} ${Y(0)}`;
    arr.forEach((s, k) => { d += `L${X(s).toFixed(1)} ${Y(k).toFixed(1)}L${X(s).toFixed(1)} ${Y(k + 1).toFixed(1)}`; });
    d += `L${X(T).toFixed(1)} ${Y(arr.length).toFixed(1)}`;
    svg += `<path d="${d}" fill="none" stroke="hsl(${i * 70},70%,50%)" stroke-width="1.2"/>`;
  });
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/><line class="axis" x1="${L}" y1="${T0}" x2="${L}" y2="${H - B}"/>`;
  svg += `<text x="${L}" y="${H - 10}">0</text><text x="${W - R}" y="${H - 10}" text-anchor="end">t = ${T}</text><text x="${L - 3}" y="${T0 + 8}" text-anchor="end">${Math.round(nmax)}</text><text x="${W - R}" y="${H - 1}" text-anchor="end">time</text>`;
  return svg + "</svg>";
}

// ====================== Exercise 2: parabola ======================
function lgamma(x) {
  const g = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
  let y = x, t = x + 5.5; t -= (x + 0.5) * Math.log(t);
  let s = 1.000000000190015; for (const v of g) s += v / ++y;
  return -t + Math.log(2.5066282746310005 * s / x);
}
function betacf(a, b, x) {
  const FP = 1e-300; let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
  if (Math.abs(d) < FP) d = FP; d = 1 / d; let h = d;
  for (let m = 1; m <= 300; m++) {
    const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FP) d = FP; c = 1 + aa / c; if (Math.abs(c) < FP) c = FP; d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FP) d = FP; c = 1 + aa / c; if (Math.abs(c) < FP) c = FP; d = 1 / d;
    const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-14) break;
  }
  return h;
}
function betaInc(x, a, b) { // regularized incomplete beta function
  if (x <= 0) return 0; if (x >= 1) return 1;
  const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
}
const fPValue = (F, d2) => betaInc(d2 / (d2 + F), d2 / 2, 0.5); // P(F_{1,d2} > F)

function solve(A, b) { // Gaussian elimination with partial pivoting
  const n = b.length, M = A.map((r, i) => r.concat([b[i]]));
  for (let i = 0; i < n; i++) {
    let p = i; for (let r = i + 1; r < n; r++) if (Math.abs(M[r][i]) > Math.abs(M[p][i])) p = r;
    [M[i], M[p]] = [M[p], M[i]];
    for (let r = i + 1; r < n; r++) { const f = M[r][i] / M[i][i]; for (let c = i; c <= n; c++) M[r][c] -= f * M[i][c]; }
  }
  const x = new Array(n).fill(0);
  for (let i = n - 1; i >= 0; i--) { let s = M[i][n]; for (let c = i + 1; c < n; c++) s -= M[i][c] * x[c]; x[i] = s / M[i][i]; }
  return x;
}
// least-squares polynomial of degree deg: normal equations (X^T X) beta = X^T y, with x centred and scaled for stability
function polyFit(pts, deg) {
  const n = pts.length, m = mean(pts.map((p) => p.x)), sc = Math.sqrt(variance(pts.map((p) => p.x))) || 1, k = deg + 1;
  const A = Array.from({ length: k }, () => new Array(k).fill(0)), b = new Array(k).fill(0);
  for (const { x, y } of pts) {
    const u = (x - m) / sc;
    for (let i = 0; i < k; i++) { b[i] += Math.pow(u, i) * y; for (let j = 0; j < k; j++) A[i][j] += Math.pow(u, i + j); }
  }
  const be = solve(A, b);
  let a0, a1, a2 = 0;
  if (deg === 1) { a1 = be[1] / sc; a0 = be[0] - be[1] * m / sc; }
  else { a2 = be[2] / (sc * sc); a1 = be[1] / sc - 2 * be[2] * m / (sc * sc); a0 = be[0] - be[1] * m / sc + be[2] * m * m / (sc * sc); }
  return { a: a0, b: a1, c: a2 };
}
function corr(u, v) {
  const mu = mean(u), mv = mean(v); let suv = 0, suu = 0, svv = 0;
  for (let i = 0; i < u.length; i++) { suv += (u[i] - mu) * (v[i] - mv); suu += (u[i] - mu) ** 2; svv += (v[i] - mv) ** 2; }
  return suv / Math.sqrt(suu * svv);
}
function analysePoly(pts) {
  const n = pts.length, xs = pts.map((p) => p.x), ys = pts.map((p) => p.y), my = mean(ys);
  const lin = polyFit(pts, 1), par = polyFit(pts, 2);
  const fl = xs.map((x) => lin.a + lin.b * x), fp = xs.map((x) => par.a + par.b * x + par.c * x * x);
  const sst = ys.reduce((s, y) => s + (y - my) ** 2, 0);
  const sse = (f) => ys.reduce((s, y, i) => s + (y - f[i]) ** 2, 0);
  const sseL = sse(fl), sseP = sse(fp), r2L = 1 - sseL / sst, r2P = 1 - sseP / sst;
  const x2 = xs.map((x) => x * x);
  const ey = ys.map((y, i) => y - fl[i]), lx2 = polyFit(xs.map((x, i) => ({ x, y: x2[i] })), 1), e2 = xs.map((x, i) => x2[i] - lx2.a - lx2.b * x);
  const rp = corr(ey, e2); // partial correlation of y and x^2 given x
  const rxy = corr(xs, ys), d2 = n - 3;
  const F = (sseL - sseP) / (sseP / d2);
  return { n, lin, par, fl, fp, sst, sseL, sseP, r2L, r2P, adjL: 1 - (1 - r2L) * (n - 1) / (n - 2), adjP: 1 - (1 - r2P) * (n - 1) / (n - 3),
    rxy, ryyhat: corr(ys, fp), rx2: corr(xs, x2), ry2: corr(ys, x2), rp, F, p: sseP < 1e-12 * sst ? 0 : fPValue(F, d2) };
}

// datasets
const AX = [10, 8, 13, 9, 11, 14, 6, 4, 12, 7, 5], AY2 = [9.14, 8.14, 8.74, 8.77, 9.26, 8.10, 6.13, 3.10, 9.13, 7.26, 4.74];
const toText = (xs, ys) => xs.map((x, i) => `${x},${ys[i]}`).join("\n");
function sim(n, seed, gen) { const r = mulberry32(seed), X = [], Y = []; for (let i = 0; i < n; i++) { const [x, y] = gen(r); X.push(+x.toFixed(3)); Y.push(+y.toFixed(3)); } return toText(X, Y); }
const DATASETS = {
  parabola: () => sim(40, 4, (r) => { const x = 8 * r(); return [x, 1 + 2 * x - 0.4 * x * x + 0.8 * gauss(r)]; }),
  linear: () => sim(40, 6, (r) => { const x = 10 * r(); return [x, 2 + 1.2 * x + 2 * gauss(r)]; }),
  symmetric: () => sim(60, 25, (r) => { const x = 2 * r() - 1; return [x, x * x + 0.03 * gauss(r)]; }),
  anscombe2: () => toText(AX, AY2)
};
function parse(text) {
  const pts = [];
  for (const line of text.split(/\r?\n/)) { const p = line.trim().split(/[,;\t ]+/).map(Number); if (p.length >= 2 && isFinite(p[0]) && isFinite(p[1])) pts.push({ x: p[0], y: p[1] }); }
  return pts;
}
function plotSvg(pts, s) {
  const W = 520, H = 320, L = 44, R = 12, T = 12, B = 30, xs = pts.map((p) => p.x), ys = pts.map((p) => p.y);
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const px = 0.05 * (x1 - x0 || 1), py = 0.08 * (y1 - y0 || 1); x0 -= px; x1 += px; y0 -= py; y1 += py;
  const X = (x) => L + (x - x0) / (x1 - x0) * (W - L - R), Y = (y) => H - B - (y - y0) / (y1 - y0) * (H - B - T);
  const f = (v) => String(Number(v.toPrecision(3)));
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Scatter plot with line and parabola"><defs><clipPath id="cp"><rect x="${L}" y="${T}" width="${W - L - R}" height="${H - B - T}"/></clipPath></defs>`;
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/><line class="axis" x1="${L}" y1="${T}" x2="${L}" y2="${H - B}"/>`;
  svg += `<text x="${L}" y="${H - 14}">${f(x0)}</text><text x="${W - R}" y="${H - 14}" text-anchor="end">${f(x1)}</text><text x="${L - 4}" y="${H - B}" text-anchor="end">${f(y0)}</text><text x="${L - 4}" y="${T + 8}" text-anchor="end">${f(y1)}</text>`;
  svg += `<g clip-path="url(#cp)">` + pts.map((p) => `<circle cx="${X(p.x).toFixed(1)}" cy="${Y(p.y).toFixed(1)}" r="3" style="fill:var(--mut);opacity:.75"/>`).join("");
  svg += `<line x1="${X(x0)}" y1="${Y(s.lin.a + s.lin.b * x0)}" x2="${X(x1)}" y2="${Y(s.lin.a + s.lin.b * x1)}" style="stroke:hsl(210,70%,55%);stroke-width:2"/>`;
  svg += `<polyline fill="none" style="stroke:var(--acc);stroke-width:2.2" points="${Array.from({ length: 121 }, (_, i) => { const x = x0 + (x1 - x0) * i / 120; return `${X(x).toFixed(1)},${Y(s.par.a + s.par.b * x + s.par.c * x * x).toFixed(1)}`; }).join(" ")}"/></g>`;
  svg += `<text x="${L + 8}" y="${T + 10}" style="fill:hsl(210,70%,55%)">blue: straight line</text><text x="${L + 120}" y="${T + 10}" style="fill:var(--acc)">orange: parabola</text>`;
  return svg + "</svg>";
}

// ====================== Exercise 1.B: Cauchy-Schwarz and Hölder ======================
const dot = (x, y) => x.reduce((s, v, i) => s + v * y[i], 0);
const norm = (x, p = 2) => Math.pow(x.reduce((s, v) => s + Math.pow(Math.abs(v), p), 0), 1 / p);
function inequalityRows(d, seed) {
  const rng = mulberry32(seed), x = Array.from({ length: d }, () => gauss(rng)), y = Array.from({ length: d }, () => gauss(rng));
  const rows = [];
  const add = (name, lhs, rhs) => rows.push([name, fmt(lhs), fmt(rhs), fmt(lhs / rhs), lhs <= rhs * (1 + 1e-12) ? "✓" : "✗"]);
  add("Cauchy–Schwarz, random vectors: |x·y| ≤ ‖x‖‖y‖", Math.abs(dot(x, y)), norm(x) * norm(y));
  const z = x.map((v) => -2.5 * v);
  add("Cauchy–Schwarz, collinear vectors y = −2.5x (equality)", Math.abs(dot(x, z)), norm(x) * norm(z));
  let lagr = 0; for (let i = 0; i < d; i++) for (let j = i + 1; j < d; j++) lagr += (x[i] * y[j] - x[j] * y[i]) ** 2;
  rows.push(["Lagrange identity: ‖x‖²‖y‖² − (x·y)² = Σ<sub>i&lt;j</sub>(x<sub>i</sub>y<sub>j</sub> − x<sub>j</sub>y<sub>i</sub>)²", fmt(norm(x) ** 2 * norm(y) ** 2 - dot(x, y) ** 2), fmt(lagr), "–",
    Math.abs(norm(x) ** 2 * norm(y) ** 2 - dot(x, y) ** 2 - lagr) < 1e-9 * (1 + lagr) ? "✓" : "✗"]);
  for (const p of [1.5, 2, 3, 5]) {
    const q = p / (p - 1);
    add(`Hölder p = ${p}, q = ${fmt(q)}: Σ|x<sub>i</sub>y<sub>i</sub>| ≤ ‖x‖<sub>p</sub>‖y‖<sub>q</sub>`, x.reduce((s, v, i) => s + Math.abs(v * y[i]), 0), norm(x, p) * norm(y, q));
  }
  return rows;
}

// ====================== user interface ======================
function initUI() {
  const $ = (id) => document.getElementById(id);
  const num = (id, d) => { const v = parseFloat($(id).value); return isNaN(v) ? d : v; };

  function runPoisson() {
    const lambda = Math.max(0.1, Math.min(20, num("lambda", 2))), T = Math.max(1, Math.min(200, num("T", 10)));
    const m = Math.max(200, Math.min(10000, Math.round(num("m", 2000)))), seed = Math.round(num("seed", 7));
    const mu = Math.min(500, lambda * T);
    const r = simulatePoisson(lambda, T, m, seed), N = r.gaps.length, ks = (v) => ksDistance(v, expCdf(lambda));
    const s = 1 / lambda, big = r.gaps.filter((g) => g > s), memo = big.filter((g) => g > 2 * s).length / big.length;
    $("tGap").innerHTML = tableHtml(["interarrival times T<sub>i</sub>", "empirical", "theory Exp(λ)"], [
      ["sample size (first 20 gaps of each of m runs)", N, "–"], ["mean", fmt(mean(r.gaps)), fmt(1 / lambda)], ["variance", fmt(variance(r.gaps)), fmt(1 / (lambda * lambda))],
      ["median", fmt(Float64Array.from(r.gaps).sort()[Math.floor(N / 2)]), fmt(Math.LN2 / lambda)],
      ["P(T > 1/λ)", fmt(r.gaps.filter((g) => g > s).length / N), fmt(Math.exp(-1))],
      ["memorylessness: P(T > 2/λ | T > 1/λ)", fmt(memo), fmt(Math.exp(-1))],
      ["Kolmogorov–Smirnov distance to Exp(λ) (5% noise level 1.36/√N)", `${fmt(ks(r.gaps))} (${fmt(1.358 / Math.sqrt(N))})`, "–"]]);
    const hi = 5 / lambda;
    $("hGap").innerHTML = histogramSvg(r.gaps, 0, hi, 40, (t) => lambda * Math.exp(-lambda * t), "interarrival times vs λe^(−λt)");
    const idx = r.gaps.map((g, i) => [g, i]).filter(([, i]) => i % 20 !== 19), a = idx.map(([g]) => g), b = idx.map(([, i]) => r.gaps[i + 1]);
    $("nGap").textContent = `Independence: correlation between consecutive gaps T_i and T_(i+1) = ${fmt(corr(a, b))} (theory 0; noise about ${fmt(1 / Math.sqrt(a.length))}).`;
    const rows = [1, 5, 20].map((n) => [`S<sub>${n}</sub>`, fmt(mean(r.S[n])), fmt(n / lambda), fmt(variance(r.S[n])), fmt(n / (lambda * lambda)), fmt(ksDistance(r.S[n], erlangCdf(n, lambda)))]);
    $("tArr").innerHTML = tableHtml(["arrival time", "mean", "theory n/λ", "variance", "theory n/λ²", "KS distance to Erlang(n, λ)"], rows);
    $("hArr").innerHTML = [1, 5, 20].map((n) => histogramSvg(r.S[n], 0, (n + 5 * Math.sqrt(n)) / lambda, 40, erlangPdf(n, lambda), `S_${n} vs Gamma(${n}, λ) density`)).join("");
    const cm = mean(r.counts), cv = variance(r.counts);
    $("tCnt").innerHTML = tableHtml(["counts N(T), T = " + T, "empirical", "theory Poisson(λT)"], [["mean", fmt(cm), fmt(lambda * T)], ["variance", fmt(cv), fmt(lambda * T)], ["variance / mean (dispersion index)", fmt(cv / cm), "1"]]);
    $("cnt").innerHTML = countsSvg(r.counts, mu);
    $("pathsP").innerHTML = pathsSvg(r.paths, lambda, T);
  }
  $("runP").onclick = runPoisson;

  function runPoly() {
    const pts = parse($("data2").value);
    if (pts.length < 5) { $("out2").hidden = true; $("status2").textContent = "Enter at least 5 rows 'x,y'."; return; }
    const s = analysePoly(pts);
    if (!isFinite(s.r2P)) { $("out2").hidden = true; $("status2").textContent = "The fit is degenerate (e.g. x takes fewer than 3 distinct values)."; return; }
    $("out2").hidden = false; $("status2").textContent = `${s.n} points.`;
    $("plot2").innerHTML = plotSvg(pts, s);
    const g = (v, d = 5) => String(Number(v.toFixed(d)));
    $("tCoef").innerHTML = tableHtml(["model", "equation", "R²", "adjusted R²"], [
      ["straight line", `ŷ = ${g(s.lin.a)} + ${g(s.lin.b)}·x`, g(s.r2L), g(s.adjL)],
      ["parabola", `ŷ = ${g(s.par.a)} + ${g(s.par.b)}·x + ${g(s.par.c)}·x²`, g(s.r2P), g(s.adjP)]]);
    const ok = (d) => (Math.abs(d) < 1e-9 ? "✓" : "✗");
    const dec = s.r2L + (1 - s.r2L) * s.rp * s.rp;
    $("tChk").innerHTML = tableHtml(["check", "left side", "right side", ""], [
      ["Pearson r² (x, y)", g(s.rxy * s.rxy, 8), `R² of the line = ${g(s.r2L, 8)}`, ok(s.rxy * s.rxy - s.r2L)],
      ["R² of the parabola", g(s.r2P, 8), `corr(y, ŷ)² = ${g(s.ryyhat * s.ryyhat, 8)}`, ok(s.r2P - s.ryyhat * s.ryyhat)],
      ["R² of the parabola = r² + (1 − r²)·r²<sub>y,x²·x</sub> (partial correlation ${g(s.rp, 4)})", g(s.r2P, 8), g(dec, 8), ok(s.r2P - dec)],
      ["R² parabola − r²(x, y)  (0 only if the x² term adds nothing)", g(s.r2P - s.rxy * s.rxy, 8), "0", "–"],
      ["corr(x, x²) = " + g(s.rx2, 4) + ": if ≈ 0 then R²<sub>parabola</sub> ≈ r²<sub>y,x</sub> + r²<sub>y,x²</sub>", g(s.r2P, 6), g(s.rxy * s.rxy + s.ry2 * s.ry2, 6), Math.abs(s.rx2) < 0.1 ? (Math.abs(s.r2P - s.rxy * s.rxy - s.ry2 * s.ry2) < 0.02 ? "✓" : "≈?") : "n/a"]]);
    const better = s.r2P >= s.r2L - 1e-12;
    $("verdict2").innerHTML = `<p>The parabola explains ${(100 * s.r2P).toFixed(1)}% of the variance of y against ${(100 * s.r2L).toFixed(1)}% for the line (r² = ${g(s.rxy * s.rxy, 4)}). R² cannot decrease when a term is added (${better ? "✓" : "✗"}), so it is not enough to judge the extra term:
      the adjusted R² goes from ${g(s.adjL, 4)} to ${g(s.adjP, 4)}, and the F test for the x² term (1 and ${s.n - 3} degrees of freedom) gives F = ${fmt(s.F)}, p = ${s.p < 1e-4 ? s.p.toExponential(2) : s.p.toFixed(4)}:
      ${s.p < 0.05 ? "the curvature is statistically significant" : "no evidence that the curvature is needed: the straight line is enough"}.
      ${Math.abs(s.r2P - s.rxy * s.rxy) < 0.005 ? "Here R² of the parabola practically coincides with r², because the best parabola is almost a line (c ≈ 0)." : "Here R² of the parabola is clearly different from r²: r only measures the linear part of the association."}</p>`;
  }
  $("ds2").onchange = () => { const k = $("ds2").value; if (k !== "custom") { $("data2").value = DATASETS[k](); runPoly(); } };
  $("go2").onclick = runPoly;

  $("goC").onclick = () => {
    const d = Math.max(2, Math.min(200, Math.round(num("dim", 6))));
    $("tCS").innerHTML = tableHtml(["inequality", "left side", "right side", "ratio", ""], inequalityRows(d, Math.round(num("seedC", 3))));
  };

  $("data2").value = DATASETS.parabola();
  runPoisson(); runPoly(); $("goC").onclick();
}

if (typeof document !== "undefined") initUI();