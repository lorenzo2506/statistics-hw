"use strict";

/* ====================================================================
   Part 1: GBM and Ornstein-Uhlenbeck trajectories
   Part 2: Multinomial -> independent Poisson
   Part 3: Markov and Chebyshev inequalities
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
function fmt(x) {
  if (x === 0) return "0";
  if (!isFinite(x)) return "∞";
  const a = Math.abs(x);
  return a >= 1e6 || a < 1e-3 ? x.toExponential(2) : String(Number(x.toPrecision(4)));
}
const tableHtml = (head, rows) => "<tr>" + head.map((h) => `<th>${h}</th>`).join("") + "</tr>" +
  rows.map((r) => "<tr>" + r.map((c) => `<td>${c}</td>`).join("") + "</tr>").join("");

// ====================== Part 1 ======================

// All three processes use the same time grid. GBM and OU are driven by the SAME Gaussian noise (path by path),
// both with the exact one-step transitions, so there is no discretization error.
//   random walk -> Brownian motion: W_(k+1) = W_k + xi*sqrt(dt), xi = +-1 (Rademacher, as in the earlier simulation)
//   GBM:  S_(k+1) = S_k exp((mu - sigma²/2) dt + sigma sqrt(dt) Z)
//   OU:   X_(k+1) = m + (X_k - m) e^(-theta dt) + sigma sqrt((1 - e^(-2 theta dt)) / (2 theta)) Z
function simulateProcesses(P, seed) {
  const rng = mulberry32(seed), { T, N, M } = P, dt = T / N;
  const drift = (P.mu - P.sigma * P.sigma / 2) * dt, vol = P.sigma * Math.sqrt(dt);
  const a = Math.exp(-P.theta * dt), s = P.sigmaOU * Math.sqrt((1 - a * a) / (2 * P.theta)), rs = Math.sqrt(dt);
  const checks = [N / 4, N / 2, (3 * N) / 4, N].map(Math.round);
  const vals = { bm: [], gbm: [], ou: [] }, paths = { bm: [], gbm: [], ou: [] };
  for (const k of Object.keys(vals)) for (let c = 0; c < checks.length; c++) vals[k].push(new Float64Array(M));
  for (let j = 0; j < M; j++) {
    const keep = j < 6;
    const pb = keep ? new Float64Array(N + 1) : null, pg = keep ? new Float64Array(N + 1) : null, po = keep ? new Float64Array(N + 1) : null;
    let w = 0, g = P.S0, x = P.x0, c = 0;
    if (keep) { pg[0] = g; po[0] = x; }
    for (let i = 1; i <= N; i++) {
      const z = gauss(rng);
      w += (rng() < 0.5 ? -1 : 1) * rs;
      g *= Math.exp(drift + vol * z);
      x = P.m + (x - P.m) * a + s * z;
      if (keep) { pb[i] = w; pg[i] = g; po[i] = x; }
      if (i === checks[c]) { vals.bm[c][j] = w; vals.gbm[c][j] = g; vals.ou[c][j] = x; c++; }
    }
    if (keep) { paths.bm.push(pb); paths.gbm.push(pg); paths.ou.push(po); }
  }
  return { vals, paths, checks, dt };
}
// theoretical moments at time t
const theory = {
  bm: (P, t) => ({ mean: 0, variance: t }),
  gbm: (P, t) => ({ mean: P.S0 * Math.exp(P.mu * t), variance: P.S0 * P.S0 * Math.exp(2 * P.mu * t) * (Math.exp(P.sigma * P.sigma * t) - 1) }),
  ou: (P, t) => ({ mean: P.m + (P.x0 - P.m) * Math.exp(-P.theta * t), variance: P.sigmaOU * P.sigmaOU / (2 * P.theta) * (1 - Math.exp(-2 * P.theta * t)) })
};
// 95% band of each process at time t (log-normal quantiles for GBM, normal otherwise)
function band(kind, P, t) {
  if (kind === "gbm") { const mu = Math.log(P.S0) + (P.mu - P.sigma * P.sigma / 2) * t, sd = P.sigma * Math.sqrt(t); return [Math.exp(mu - 1.96 * sd), Math.exp(mu + 1.96 * sd)]; }
  const th = theory[kind](P, t), sd = Math.sqrt(th.variance);
  return [th.mean - 1.96 * sd, th.mean + 1.96 * sd];
}
function pdfOf(kind, P, t) {
  if (kind === "gbm") {
    const mu = Math.log(P.S0) + (P.mu - P.sigma * P.sigma / 2) * t, sd = P.sigma * Math.sqrt(t);
    return (x) => (x <= 0 ? 0 : Math.exp(-((Math.log(x) - mu) ** 2) / (2 * sd * sd)) / (x * sd * Math.sqrt(2 * Math.PI)));
  }
  const th = theory[kind](P, t);
  return (x) => Math.exp(-((x - th.mean) ** 2) / (2 * th.variance)) / Math.sqrt(2 * Math.PI * th.variance);
}

function pathsSvg(paths, kind, P, title) {
  const W = 340, H = 220, L = 42, R = 8, T0 = 16, B = 24, N = paths[0].length - 1, T = P.T;
  const bands = Array.from({ length: 41 }, (_, i) => { const t = Math.max(1e-9, T * i / 40); return [T * i / 40, ...band(kind, P, t)]; });
  bands[0] = [0, kind === "gbm" ? P.S0 : kind === "ou" ? P.x0 : 0, kind === "gbm" ? P.S0 : kind === "ou" ? P.x0 : 0];
  let ymin = Infinity, ymax = -Infinity;
  for (const p of paths) for (const v of p) { ymin = Math.min(ymin, v); ymax = Math.max(ymax, v); }
  for (const b of bands) { ymin = Math.min(ymin, b[1]); ymax = Math.max(ymax, b[2]); }
  const pad = 0.04 * (ymax - ymin || 1); ymin -= pad; ymax += pad;
  const X = (t) => L + t / T * (W - L - R), Y = (y) => H - B - (y - ymin) / (ymax - ymin) * (H - B - T0);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${title}"><text x="${L}" y="11">${title}</text>`;
  svg += `<polygon class="band" points="${bands.map((b) => `${X(b[0]).toFixed(1)},${Y(b[1]).toFixed(1)}`).join(" ")} ${bands.slice().reverse().map((b) => `${X(b[0]).toFixed(1)},${Y(b[2]).toFixed(1)}`).join(" ")}"/>`;
  svg += `<polyline class="meanline" points="${bands.map((b) => `${X(b[0]).toFixed(1)},${Y(kind === "gbm" ? theory.gbm(P, b[0]).mean : theory[kind](P, b[0]).mean).toFixed(1)}`).join(" ")}"/>`;
  const stride = Math.max(1, Math.floor(N / 250));
  paths.forEach((p, i) => {
    let pts = "";
    for (let k = 0; k <= N; k += stride) pts += `${X(k * T / N).toFixed(1)},${Y(p[k]).toFixed(1)} `;
    svg += `<polyline fill="none" stroke="hsl(${i * 60},70%,50%)" stroke-width="1.1" points="${pts}"/>`;
  });
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/><line class="axis" x1="${L}" y1="${T0}" x2="${L}" y2="${H - B}"/>`;
  svg += `<text x="${L}" y="${H - 10}">0</text><text x="${W - R}" y="${H - 10}" text-anchor="end">t = ${T}</text><text x="${L - 3}" y="${Y(ymin + pad) + 3}" text-anchor="end">${fmt(ymin + pad)}</text><text x="${L - 3}" y="${Y(ymax - pad) + 3}" text-anchor="end">${fmt(ymax - pad)}</text>`;
  return svg + "</svg>";
}
function histogramSvg(values, pdf, caption, lo, hi) {
  const W = 340, H = 160, L = 8, R = 8, T0 = 14, B = 22, bins = 40, bw = (hi - lo) / bins, c = new Array(bins).fill(0);
  for (const v of values) { const b = Math.floor((v - lo) / bw); if (b >= 0 && b < bins) c[b]++; }
  const dens = c.map((k) => k / (values.length * bw)), curve = Array.from({ length: 121 }, (_, i) => pdf(lo + (hi - lo) * i / 120));
  const ymax = 1.1 * Math.max(...dens, ...curve);
  const X = (x) => L + (x - lo) / (hi - lo) * (W - L - R), Y = (y) => H - B - y / ymax * (H - B - T0);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${caption}"><text x="${L}" y="10">${caption}</text>`;
  dens.forEach((d, i) => { svg += `<rect class="bar" x="${X(lo + i * bw).toFixed(1)}" y="${Y(d).toFixed(1)}" width="${Math.max(0.6, X(lo + (i + 1) * bw) - X(lo + i * bw) - 0.4).toFixed(1)}" height="${(H - B - Y(d)).toFixed(1)}"/>`; });
  svg += `<path class="curve" d="${curve.map((v, i) => (i ? "L" : "M") + X(lo + (hi - lo) * i / 120).toFixed(1) + " " + Y(v).toFixed(1)).join("")}"/><line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/>`;
  [lo, (lo + hi) / 2, hi].forEach((v, i) => { svg += `<text x="${X(v)}" y="${H - 8}" text-anchor="${i === 0 ? "start" : i === 2 ? "end" : "middle"}">${fmt(v)}</text>`; });
  return svg + "</svg>";
}

// ====================== Part 2: multinomial -> Poisson ======================
function lgamma(x) { // Lanczos
  const g = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
  let y = x, t = x + 5.5; t -= (x + 0.5) * Math.log(t);
  let s = 1.000000000190015; for (const v of g) s += v / ++y;
  return -t + Math.log(2.5066282746310005 * s / x);
}
const lfact = (n) => (n < 2 ? 0 : lgamma(n + 1));
// Multinomial(n; p_1..p_k, p_(k+1) = 1 - sum) counts of the first k categories against independent Poisson(lambda_i), p_i = lambda_i / n
function multinomialVsPoisson(lambdas, n) {
  const k = lambdas.length, p = lambdas.map((l) => l / n), rest = 1 - p.reduce((a, b) => a + b, 0);
  if (rest <= 0) return null;
  const xmax = Math.ceil(Math.max(...lambdas) + 7 * Math.sqrt(Math.max(...lambdas)) + 4);
  let sumP = 0, sumQ = 0, l1 = 0;
  const x = new Array(k).fill(0);
  (function rec(i, s, lp, lq) {
    if (i === k) {
      if (s > n) return;
      const lP = lfact(n) - lfact(n - s) + lp + (n - s) * Math.log(rest), P = Math.exp(lP), Q = Math.exp(lq);
      sumP += P; sumQ += Q; l1 += Math.abs(P - Q);
      return;
    }
    for (let v = 0; v <= xmax; v++) {
      x[i] = v;
      rec(i + 1, s + v, lp - lfact(v) + v * Math.log(p[i]), lq - lfact(v) - lambdas[i] + v * Math.log(lambdas[i]));
    }
  })(0, 0, 0, 0);
  // the mass outside the truncation box is added as a (small) tail term
  const tv = 0.5 * (l1 + Math.abs((1 - sumP) - (1 - sumQ)));
  const L = lambdas.reduce((a, b) => a + b, 0);
  return { tv, covariance: -n * p[0] * (k > 1 ? p[1] : p[0]), corr: -Math.sqrt((p[0] * (k > 1 ? p[1] : p[0])) / ((1 - p[0]) * (1 - (k > 1 ? p[1] : p[0])))), tail: 1 - sumP, margBound: lambdas[0] * lambdas[0] / n, L };
}
function binomPoissonTV(lambda, n) { // exact total variation between Binomial(n, lambda/n) and Poisson(lambda)
  const p = lambda / n, kmax = Math.ceil(lambda + 10 * Math.sqrt(lambda) + 20);
  let tv = 0, sB = 0, sP = 0;
  for (let x = 0; x <= kmax; x++) {
    const b = x <= n ? Math.exp(lfact(n) - lfact(x) - lfact(n - x) + x * Math.log(p) + (n - x) * Math.log(1 - p)) : 0, q = Math.exp(-lambda + x * Math.log(lambda) - lfact(x));
    tv += Math.abs(b - q); sB += b; sP += q;
  }
  return 0.5 * (tv + Math.abs(sB - sP));
}
function pmfSvg(lambda, n) {
  const W = 340, H = 150, L = 10, R = 10, T0 = 14, B = 22, kmax = Math.ceil(lambda + 5 * Math.sqrt(lambda) + 3), p = lambda / n, bw = (W - L - R) / (kmax + 1);
  const bin = (x) => (x <= n ? Math.exp(lfact(n) - lfact(x) - lfact(n - x) + x * Math.log(p) + (n - x) * Math.log(1 - p)) : 0), poi = (x) => Math.exp(-lambda + x * Math.log(lambda) - lfact(x));
  const ymax = 1.15 * Math.max(...Array.from({ length: kmax + 1 }, (_, x) => Math.max(bin(x), poi(x)))), Y = (y) => H - B - y / ymax * (H - B - T0);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Binomial and Poisson pmf"><text x="${L}" y="10">Binomial(${n}, λ/${n}) (bars) vs Poisson(λ) (dots), λ = ${lambda}</text>`;
  for (let x = 0; x <= kmax; x++) {
    svg += `<rect class="bar" x="${(L + x * bw + 1).toFixed(1)}" y="${Y(bin(x)).toFixed(1)}" width="${Math.max(1, bw - 2).toFixed(1)}" height="${(H - B - Y(bin(x))).toFixed(1)}"/><circle cx="${(L + (x + 0.5) * bw).toFixed(1)}" cy="${Y(poi(x)).toFixed(1)}" r="3" style="fill:var(--fg)"/>`;
    if (x % 2 === 0) svg += `<text x="${(L + (x + 0.5) * bw).toFixed(1)}" y="${H - 8}" text-anchor="middle">${x}</text>`;
  }
  return svg + `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/></svg>`;
}

// ====================== Part 3: Markov and Chebyshev ======================
const DISTS = {
  exp: { name: "Exponential(1)", mu: 1, s2: 1, nonneg: true, draw: (r) => -Math.log(1 - r()) },
  unif: { name: "Uniform(0, 1)", mu: 0.5, s2: 1 / 12, nonneg: true, draw: (r) => r() },
  binom: { name: "Binomial(10, 0.3)", mu: 3, s2: 2.1, nonneg: true, draw: (r) => { let s = 0; for (let i = 0; i < 10; i++) s += r() < 0.3 ? 1 : 0; return s; } },
  pareto: { name: "Pareto(α = 3, x<sub>m</sub> = 1) heavy tail", mu: 1.5, s2: 0.75, nonneg: true, draw: (r) => Math.pow(1 - r(), -1 / 3) },
  normal: { name: "Normal(0, 1)", mu: 0, s2: 1, nonneg: false, draw: gauss }
};
function inequalityTables(key, seed, N) {
  const d = DISTS[key], rng = mulberry32(seed), x = Array.from({ length: N }, () => d.draw(rng)), sd = Math.sqrt(d.s2);
  const markov = d.nonneg ? [1, 2, 3, 5].map((c) => {
    const a = c * d.mu, p = x.filter((v) => v >= a).length / N, b = d.mu / a;
    return [`${c}·E[X] = ${fmt(a)}`, fmt(p), fmt(b), p <= b + 3 / Math.sqrt(N) ? "✓" : "✗"];
  }) : null;
  const cheb = [1.5, 2, 3, 4].map((k) => {
    const p = x.filter((v) => Math.abs(v - d.mu) >= k * sd).length / N, b = Math.min(1, 1 / (k * k));
    return [`k = ${k}`, fmt(p), fmt(b), p <= b + 3 / Math.sqrt(N) ? "✓" : "✗"];
  });
  return { markov, cheb, sampleMean: mean(x), sampleVar: variance(x) };
}

// ====================== user interface ======================
function initUI() {
  const $ = (id) => document.getElementById(id);
  const num = (id, d) => { const v = parseFloat($(id).value); return isNaN(v) ? d : v; };

  function run1() {
    const P = { S0: num("S0", 100), mu: num("mu", 0.08), sigma: Math.max(0.01, num("sigma", 0.3)), x0: num("x0", 120), m: num("mOU", 100), theta: Math.max(0.01, num("theta", 2)),
      sigmaOU: Math.max(0.01, num("sigOU", 15)), T: Math.max(0.1, num("T", 2)), N: Math.max(40, Math.min(2000, Math.round(num("N", 400)))), M: Math.max(200, Math.min(5000, Math.round(num("M", 2000)))) };
    P.S0 = Math.max(0.01, P.S0);
    const r = simulateProcesses(P, Math.round(num("seed", 11)));
    $("pBM").innerHTML = pathsSvg(r.paths.bm, "bm", P, "Brownian motion (scaled random walk)");
    $("pGBM").innerHTML = pathsSvg(r.paths.gbm, "gbm", P, "Geometric Brownian motion");
    $("pOU").innerHTML = pathsSvg(r.paths.ou, "ou", P, "Ornstein–Uhlenbeck");
    const rows = [];
    for (const [kind, name] of [["bm", "random walk / BM"], ["gbm", "GBM"], ["ou", "OU"]])
      r.checks.forEach((c, i) => {
        const t = c * r.dt, th = theory[kind](P, t), v = r.vals[kind][i];
        rows.push([name, fmt(t), fmt(mean(v)), fmt(th.mean), fmt(variance(v)), fmt(th.variance)]);
      });
    $("tMom").innerHTML = tableHtml(["process", "time t", "mean (empirical)", "mean (theory)", "variance (empirical)", "variance (theory)"], rows);
    const last = r.checks.length - 1, hi = (kind) => { const b = band(kind, P, P.T); return [Math.max(kind === "gbm" ? 0 : -1e9, b[0] - (b[1] - b[0]) * 0.4), b[1] + (b[1] - b[0]) * 0.4]; };
    $("hist").innerHTML = ["bm", "gbm", "ou"].map((k) => { const [lo, up] = hi(k); return histogramSvg(r.vals[k][last], pdfOf(k, P, P.T), `${k === "bm" ? "random walk" : k.toUpperCase()} at t = ${P.T}: histogram vs ${k === "gbm" ? "log-normal" : "normal"} density`, lo, up); }).join("");
    $("sOU").textContent = `OU stationary law: N(${fmt(P.m)}, σ²/(2θ) = ${fmt(P.sigmaOU * P.sigmaOU / (2 * P.theta))}), standard deviation ${fmt(P.sigmaOU / Math.sqrt(2 * P.theta))}; half-life of the deviation from the mean ln2/θ = ${fmt(Math.LN2 / P.theta)}. GBM: E[S_t] = S₀e^(μt), and ln S_t ~ N(ln S₀ + (μ − σ²/2)t, σ²t).`;
  }
  $("run1").onclick = run1;

  function run2() {
    const lambdas = $("lams").value.split(",").map(Number).filter((v) => v > 0).slice(0, 4), L = lambdas.reduce((a, b) => a + b, 0);
    if (!lambdas.length) return;
    const ns = [...new Set($("nsM").value.split(",").map((s) => parseInt(s.trim(), 10)).filter((v) => v > L))].sort((a, b) => a - b).slice(0, 7);
    $("tMulti").innerHTML = tableHtml(["n", "p<sub>i</sub> = λ<sub>i</sub>/n", "total variation: joint law of (X<sub>1</sub>…X<sub>k</sub>) vs ∏ Poisson(λ<sub>i</sub>)", "Binomial(n, λ<sub>1</sub>/n) vs Poisson(λ<sub>1</sub>): TV (bound λ₁²/n)", "Cov(X<sub>1</sub>, X<sub>2</sub>) = −n·p<sub>1</sub>p<sub>2</sub>"],
      ns.map((n) => { const r = multinomialVsPoisson(lambdas, n); return r ? [n, lambdas.map((l) => fmt(l / n)).join(", "), fmt(r.tv), `${fmt(binomPoissonTV(lambdas[0], n))} (${fmt(lambdas[0] ** 2 / n)})`, lambdas.length > 1 ? fmt(r.covariance) : "–"] : [n, "–", "n must exceed Σλ", "–", "–"]; }));
    $("pmfs").innerHTML = ns.length ? [ns[0], ns[Math.floor(ns.length / 2)], ns[ns.length - 1]].map((n) => pmfSvg(lambdas[0], n)).join("") : "";
  }
  $("run2").onclick = run2;

  function run3() {
    const key = $("dist").value, t = inequalityTables(key, 5, 200000), d = DISTS[key];
    $("tMark").innerHTML = t.markov ? tableHtml(["a", "P(X ≥ a) (simulated)", "Markov bound E[X]/a", "bound holds"], t.markov) : "";
    $("nMark").innerHTML = t.markov ? "" : "Markov’s inequality needs X ≥ 0: not applicable to this distribution (apply it to |X| or to (X − μ)², which is how Chebyshev is obtained).";
    $("tCheb").innerHTML = tableHtml(["k", "P(|X − μ| ≥ kσ) (simulated)", "Chebyshev bound 1/k²", "bound holds"], t.cheb);
    $("nCheb").innerHTML = `${d.name}: μ = ${fmt(d.mu)}, σ² = ${fmt(d.s2)}; sample mean ${fmt(t.sampleMean)}, sample variance ${fmt(t.sampleVar)} (200000 draws). The bounds are valid but usually far from the true probabilities, because they hold for <i>every</i> distribution with that mean and variance.`;
  }
  $("dist").onchange = run3;
  $("dist").innerHTML = Object.keys(DISTS).map((k) => `<option value="${k}">${DISTS[k].name}</option>`).join("");

  run1(); run2(); run3();
}

if (typeof document !== "undefined") initUI();