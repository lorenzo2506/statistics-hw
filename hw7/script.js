"use strict";

/* ====================================================================
   Part A: modes of convergence (demos)     Part B: Bayes' theorem (demos)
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
const gauss = (rng) => Math.sqrt(-2 * Math.log(1 - rng())) * Math.cos(2 * Math.PI * rng()); // Box-Muller

function fmt(x) {
  if (x === 0) return "0";
  if (!isFinite(x)) return "–";
  const a = Math.abs(x);
  return a >= 1e5 || a < 1e-3 ? x.toExponential(2) : String(Number(x.toPrecision(4)));
}
function tableHtml(head, rows) {
  return "<tr>" + head.map((h) => `<th>${h}</th>`).join("") + "</tr>" +
    rows.map((r) => "<tr>" + r.map((c) => `<td>${c}</td>`).join("") + "</tr>").join("");
}

// ====================== Part A ======================

// "typewriter" sequence: block k has the k intervals [j/k, (j+1)/k]; X_n = 1 on the n-th interval.
// For a fixed omega, X_n(omega) = 1 exactly once in every block, so it is 1 infinitely often.
function typewriterRows(omega, blocks) {
  return blocks.map((k) => {
    const j = Math.min(k - 1, Math.floor(omega * k));
    return [k, `${k * (k - 1) / 2 + 1} … ${k * (k + 1) / 2}`, fmt(1 / k), k * (k - 1) / 2 + j + 1];
  });
}

// X_n = n * 1{U < 1/n^2}: converges to 0 almost surely (and in probability) but E[X_n^2] = 1 for every n
function almostSureRows(m, seed) {
  const rng = mulberry32(seed), u = Array.from({ length: m }, rng);
  const rowsN = [5, 10, 30].map((n) => {
    const hits = u.filter((v) => v < 1 / (n * n)).length;
    return [n, fmt(1 / (n * n)), "1", fmt(n * n * hits / m), fmt(1 / n)];
  });
  const rowsTail = [2, 5, 10, 30].map((n0) => [n0, fmt(1 / (n0 * n0)), fmt(u.filter((v) => v < 1 / (n0 * n0)).length / m)]);
  return { rowsN, rowsTail };
}

// variance scaling: iid unit-variance increments versus equicorrelated increments (correlation rho)
function varianceExperiment(ns, m, rho, seed) {
  const rng = mulberry32(seed), nmax = ns[ns.length - 1], r3 = Math.sqrt(3);
  const S = ns.map(() => new Float64Array(m)), Zs = new Float64Array(m), paths = [];
  for (let j = 0; j < m; j++) {
    const keep = j < 5 ? new Float64Array(nmax + 1) : null;
    let s = 0, c = 0;
    Zs[j] = gauss(rng);
    for (let i = 1; i <= nmax; i++) {
      s += (2 * rng() - 1) * r3;                      // uniform on (-sqrt3, sqrt3): mean 0, variance 1
      if (keep) keep[i] = s;
      if (i === ns[c]) { S[c][j] = s; c++; }
    }
    if (keep) paths.push(keep);
  }
  const variance = (a) => { let mu = 0; for (const v of a) mu += v; mu /= a.length; let q = 0; for (const v of a) q += (v - mu) ** 2; return q / (a.length - 1); };
  const rows = ns.map((n, idx) => {
    const ind = S[idx], dep = ind.map((s, j) => Math.sqrt(rho) * n * Zs[j] + Math.sqrt(1 - rho) * s); // equicorrelated sum
    const vd = 1 + (n - 1) * rho;
    return { n, vi: variance(ind), vd: variance(dep), vdTheory: n * vd };
  });
  // dependent paths: S_k = sqrt(rho) k Z + sqrt(1-rho) S_k^iid
  const depPaths = paths.map((p, j) => p.map((s, k) => Math.sqrt(rho) * k * Zs[j] + Math.sqrt(1 - rho) * s));
  return { rows, paths, depPaths, nmax };
}

function logSpaced(kmax, count) {
  const set = new Set([1, kmax]);
  for (let i = 0; i <= count; i++) set.add(Math.max(1, Math.round(Math.pow(10, Math.log10(kmax) * i / count))));
  return [...set].sort((a, b) => a - b);
}
function pathsSvg(paths, ks, f, title, ref) {
  const W = 300, H = 180, L = 38, R = 8, T = 16, B = 24;
  let ymin = Infinity, ymax = -Infinity;
  for (const p of paths) for (const k of ks) { const y = f(k, p[k]); ymin = Math.min(ymin, y); ymax = Math.max(ymax, y); }
  ymin = Math.min(ymin, ref); ymax = Math.max(ymax, ref);
  const pad = 0.05 * (ymax - ymin || 1); ymin -= pad; ymax += pad;
  const lg = Math.log10(ks[ks.length - 1]);
  const X = (k) => L + Math.log10(k) / lg * (W - L - R), Y = (y) => H - B - (y - ymin) / (ymax - ymin) * (H - B - T);
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${title}"><text x="${L}" y="11">${title}</text>`;
  svg += `<line class="meanline" x1="${L}" x2="${W - R}" y1="${Y(ref)}" y2="${Y(ref)}"/>`;
  paths.forEach((p, i) => { svg += `<polyline fill="none" stroke="hsl(${i * 70},70%,50%)" stroke-width="1.1" points="${ks.map((k) => `${X(k).toFixed(1)},${Y(f(k, p[k])).toFixed(1)}`).join(" ")}"/>`; });
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/><line class="axis" x1="${L}" y1="${T}" x2="${L}" y2="${H - B}"/>`;
  for (let j = 0; j <= Math.floor(lg + 1e-9); j++) svg += `<text x="${X(Math.pow(10, j))}" y="${H - 10}" text-anchor="middle">${Math.pow(10, j)}</text>`;
  svg += `<text x="${W - R}" y="${H - 1}" text-anchor="end">k (log scale)</text>`;
  [ymin + pad, ymax - pad].forEach((v) => { svg += `<text x="${L - 3}" y="${Y(v) + 3}" text-anchor="end">${fmt(v)}</text>`; });
  return svg + "</svg>";
}

// ====================== Part B ======================

// Beta(a, b) prior, binomial data (k successes in n trials). Everything on a grid of theta.
function betaGrid(a, b, k, n, G = 2000) {
  const th = Array.from({ length: G }, (_, i) => (i + 0.5) / G);
  const dens = (lf) => { const mx = Math.max(...lf), e = lf.map((v) => Math.exp(v - mx)), s = e.reduce((x, y) => x + y, 0); return e.map((v) => v * G / s); };
  const prior = dens(th.map((t) => (a - 1) * Math.log(t) + (b - 1) * Math.log(1 - t)));
  const lik = dens(th.map((t) => k * Math.log(t) + (n - k) * Math.log(1 - t)));
  const post = dens(th.map((t) => (a + k - 1) * Math.log(t) + (b + n - k - 1) * Math.log(1 - t)));
  return { th, prior, lik, post };
}
function summary(g) {
  const G = g.th.length; let cum = 0, lo = null, hi = null, mean = 0, mode = 0;
  g.post.forEach((d, i) => {
    cum += d / G; mean += g.th[i] * d / G;
    if (lo === null && cum >= 0.025) lo = g.th[i];
    if (hi === null && cum >= 0.975) hi = g.th[i];
    if (d > g.post[mode]) mode = i;
  });
  return { mean, mode: g.th[mode], lo, hi };
}
function bayesSvg(g) {
  const W = 520, H = 230, L = 36, R = 10, T = 14, B = 26, G = g.th.length;
  const ymax = 1.15 * Math.max(...g.post, ...g.lik);
  const X = (t) => L + t * (W - L - R), Y = (y) => H - B - Math.min(y, ymax) / ymax * (H - B - T);
  const line = (arr, style) => `<polyline fill="none" style="${style}" points="${arr.filter((_, i) => i % 4 === 0).map((d, i) => `${X(g.th[i * 4]).toFixed(1)},${Y(d).toFixed(1)}`).join(" ")}"/>`;
  let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Prior, likelihood and posterior">`;
  svg += line(g.prior, "stroke:var(--mut);stroke-width:1.6;stroke-dasharray:5 4");
  svg += line(g.lik, "stroke:var(--fg);stroke-width:1.2");
  svg += line(g.post, "stroke:var(--acc);stroke-width:2.4");
  svg += `<line class="axis" x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}"/>`;
  for (let t = 0; t <= 10; t += 2) svg += `<text x="${X(t / 10)}" y="${H - 12}" text-anchor="middle">${t / 10}</text>`;
  svg += `<text x="${W - R}" y="${H - 1}" text-anchor="end">θ (success probability)</text>`;
  svg += `<text x="${L + 6}" y="${T + 6}" style="fill:var(--mut)">dashed: prior</text><text x="${L + 90}" y="${T + 6}" style="fill:var(--fg)">thin: likelihood (normalized)</text><text x="${L + 250}" y="${T + 6}" style="fill:var(--acc)">thick: posterior</text>`;
  return svg + "</svg>";
}

// ====================== user interface ======================
function initUI() {
  const $ = (id) => document.getElementById(id);
  const num = (id, d) => { const v = parseFloat($(id).value); return isNaN(v) ? d : v; };

  // ----- Part A -----
  function runA() {
    const omega = num("omega", 0.37);
    $("tType").innerHTML = tableHtml(["block k", "indices n of the block", "P(X<sub>n</sub> = 1) = 1/k", `n at which X<sub>n</sub>(ω = ${omega}) = 1`],
      typewriterRows(Math.min(0.999, Math.max(0, omega)), [1, 2, 3, 4, 5, 10, 100, 1000]));
    const as = almostSureRows(20000, 99);
    $("tAS").innerHTML = tableHtml(["n", "P(X<sub>n</sub> ≠ 0) = 1/n²", "E[X<sub>n</sub>²] (theory)", "E[X<sub>n</sub>²] (simulation)", "E|X<sub>n</sub>| = 1/n"], as.rowsN);
    $("tAS2").innerHTML = tableHtml(["N", "P(some X<sub>n</sub> ≠ 0 for n ≥ N) = 1/N² (theory)", "simulation (20000 paths)"], as.rowsTail);

    const ns = [...new Set($("ns").value.split(",").map((s) => parseInt(s.trim(), 10)).filter((v) => v >= 2 && v <= 20000))].sort((a, b) => a - b).slice(0, 6);
    const rho = Math.min(0.9, Math.max(0.01, num("rho", 0.2)));
    const m = 1500, ex = varianceExperiment(ns.length ? ns : [10, 100, 1000, 10000], m, rho, 2025);
    $("tVar").innerHTML = tableHtml(["n", "iid: Var(S<sub>n</sub>) (theory n)", "iid: Var(S<sub>n</sub>/√n) (theory 1)", "iid: Var(S<sub>n</sub>/n) (theory 1/n)",
      `correlated ρ = ${rho}: Var(S<sub>n</sub>/√n) (theory 1+(n−1)ρ)`, `correlated: Var(S<sub>n</sub>/n) (theory → ρ = ${rho})`],
      ex.rows.map((r) => [r.n, fmt(r.vi), fmt(r.vi / r.n), fmt(r.vi / (r.n * r.n)), `${fmt(r.vd / r.n)} (${fmt(r.vdTheory / r.n)})`, `${fmt(r.vd / (r.n * r.n))} (${fmt((1 + (r.n - 1) * rho) / r.n)})`]));
    const ks = logSpaced(ex.nmax, 160);
    $("plots").innerHTML =
      pathsSvg(ex.paths, ks, (k, s) => s / k, "iid: S_k/k → 0 (a.s.)", 0) +
      pathsSvg(ex.paths, ks, (k, s) => s / Math.sqrt(k), "iid: S_k/√k keeps fluctuating", 0) +
      pathsSvg(ex.depPaths, ks, (k, s) => s / k, `correlated: S_k/k → random limit (√ρ·Z)`, 0);
  }
  $("goA").onclick = runA;

  // ----- Part B: diagnostic / detection example -----
  function runDiag() {
    const p = num("prev", 1) / 100, s = num("sens", 95) / 100, f = num("fpr", 5) / 100, N = 10000;
    const pos = s * p + f * (1 - p), post1 = s * p / pos;
    const post2 = s * post1 / (s * post1 + f * (1 - post1)), post3 = s * post2 / (s * post2 + f * (1 - post2));
    const tp = N * p * s, fp = N * (1 - p) * f;
    $("diag").innerHTML =
      `<p>P(alert) = P(alert|attack)P(attack) + P(alert|no attack)P(no attack) = ${fmt(pos)}.<br>
       Bayes: P(attack | alert) = ${fmt(s)}·${fmt(p)} / ${fmt(pos)} = <b>${(100 * post1).toFixed(1)}%</b> (prior ${(100 * p).toFixed(1)}%).</p>
       <p>Natural frequencies, out of ${N} systems: ${fmt(N * p)} are attacked, ${fmt(tp)} of them raise an alert; ${fmt(N * (1 - p))} are clean, ${fmt(fp)} of them raise a false alert.
       Of the ${fmt(tp + fp)} alerts only ${fmt(tp)} are real attacks (${(100 * tp / (tp + fp)).toFixed(1)}%).</p>
       <p>Updating: the posterior becomes the prior for the next independent alert: after a 2nd alert <b>${(100 * post2).toFixed(1)}%</b>, after a 3rd <b>${(100 * post3).toFixed(1)}%</b>.</p>`;
  }
  ["prev", "sens", "fpr"].forEach((id) => { $(id).oninput = runDiag; });

  // ----- Part B: Beta-binomial -----
  const PRIORS = [["Uniform Beta(1,1)", 1, 1], ["Jeffreys Beta(0.5,0.5)", 0.5, 0.5], ["Skeptical Beta(2,18), mean 0.10", 2, 18], ["Informative Beta(30,70), mean 0.30", 30, 70]];
  function runBeta() {
    const a = Math.max(0.1, num("a", 1)), b = Math.max(0.1, num("b", 1)), n = Math.max(1, Math.round(num("n", 10))), k = Math.min(n, Math.max(0, Math.round(num("k", 3))));
    const g = betaGrid(a, b, k, n), sm = summary(g), w = (a + b) / (a + b + n);
    $("beta").innerHTML = bayesSvg(g);
    $("betaStats").innerHTML = tableHtml(["prior mean a/(a+b)", "MLE k/n", "posterior mean (a+k)/(a+b+n)", "posterior mode", "95% credible interval", "weight of the prior"],
      [[fmt(a / (a + b)), fmt(k / n), fmt((a + k) / (a + b + n)), fmt(sm.mode), `[${fmt(sm.lo)}, ${fmt(sm.hi)}]`, fmt(w)]]);
    const rows = PRIORS.map(([name, pa, pb]) => [name].concat([1, 10, 100].map((f) => {
      const kk = k * f, nn = n * f, s = summary(betaGrid(pa, pb, kk, nn));
      return `${fmt((pa + kk) / (pa + pb + nn))} [${fmt(s.lo)}, ${fmt(s.hi)}]`;
    })));
    $("tInf").innerHTML = tableHtml(["prior", `data ${k}/${n}`, `data ${k * 10}/${n * 10}`, `data ${k * 100}/${n * 100}`], rows);
  }
  $("goB").onclick = runBeta;
  $("preset").onchange = () => { const p = PRIORS[parseInt($("preset").value, 10)]; $("a").value = p[1]; $("b").value = p[2]; runBeta(); };
  $("preset").innerHTML = PRIORS.map((p, i) => `<option value="${i}">${p[0]}</option>`).join("");

  runA(); runDiag(); runBeta();
}

if (typeof document !== "undefined") initUI();