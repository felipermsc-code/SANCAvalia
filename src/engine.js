/* SANCAvalia: motor estatístico. Puro, sem DOM; roda no navegador e no Node. */
const Engine = (() => {
  'use strict';
  /* ---------- distribuições ---------- */
  const LG = [676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  function lgamma(x) {
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1; let a = 0.99999999999980993; const t = x + 7.5;
    for (let i = 0; i < 8; i++) a += LG[i] / (x + i + 1);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }
  function betacf(a, b, x) {
    const T = 1e-300; let c = 1, d = 1 - (a + b) * x / (a + 1); if (Math.abs(d) < T) d = T; d = 1 / d; let h = d;
    for (let m = 1; m <= 500; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((a - 1 + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < T) d = T; c = 1 + aa / c; if (Math.abs(c) < T) c = T; d = 1 / d; h *= d * c;
      aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + 1 + m2));
      d = 1 + aa * d; if (Math.abs(d) < T) d = T; c = 1 + aa / c; if (Math.abs(c) < T) c = T; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-15) break;
    }
    return h;
  }
  function betai(a, b, x) {
    if (!(x > 0)) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  /* gama incompleta regularizada superior */
  function gammq(a, x) {
    if (x <= 0) return 1;
    if (x < a + 1) { let ap = a, s = 1 / a, d = s; for (let i = 0; i < 1000; i++) { ap++; d *= x / ap; s += d; if (Math.abs(d) < Math.abs(s) * 1e-16) break; } return 1 - s * Math.exp(-x + a * Math.log(x) - lgamma(a)); }
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i < 1000; i++) { const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300; c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; const e = d * c; h *= e; if (Math.abs(e - 1) < 1e-16) break; }
    return Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }
  const normSf = z => z < 0 ? 1 - normSf(-z) : 0.5 * gammq(0.5, z * z / 2);
  const normCdf = z => 1 - normSf(z);
  const tP2 = (t, df) => df > 0 ? betai(df / 2, 0.5, df / (df + t * t)) : NaN;          // p bicaudal
  const fSf = (f, a, b) => !(f > 0) ? 1 : f === Infinity ? 0 : betai(b / 2, a / 2, b / (b + a * f));
  const chiSf = (x, k) => gammq(k / 2, x / 2);
  function root(f, a, b) { let fa = f(a); for (let i = 0; i < 200; i++) { const m = (a + b) / 2, fm = f(m); if (fm === 0) return m; if ((fm < 0) === (fa < 0)) { a = m; fa = fm; } else b = m; if (Math.abs(b - a) < 1e-13 * (1 + Math.abs(m))) break; } return (a + b) / 2; }
  const tInv2 = (p, df) => { let hi = 2; while (tP2(hi, df) > p && hi < 1e12) hi *= 2; return root(t => tP2(t, df) - p, 0, hi); };
  const fInv = (p, a, b) => { let hi = 4; while (fSf(hi, a, b) > p && hi < 1e12) hi *= 2; return root(x => fSf(x, a, b) - p, 0, hi); };
  const normInv = p => p <= 0 ? -Infinity : p >= 1 ? Infinity : root(z => normCdf(z) - p, -12, 12);
  /* Kolmogorov exato (Marsaglia, Tsang & Wang, 2003) */
  function ksCdf(d, n) {
    if (d <= 0) return 0; if (d >= 1) return 1;
    if (n > 140) { const t = (Math.sqrt(n) + 0.12 + 0.11 / Math.sqrt(n)) * d; let s = 0; for (let k = 1; k < 100; k++) s += (k % 2 ? 1 : -1) * Math.exp(-2 * k * k * t * t); return Math.max(0, Math.min(1, 1 - 2 * s)); }
    const k = Math.floor(n * d) + 1, m = 2 * k - 1, h = k - n * d;
    let H = Array.from({ length: m }, (_, i) => Array.from({ length: m }, (_, j) => i - j + 1 < 0 ? 0 : 1));
    for (let i = 0; i < m; i++) { H[i][0] -= h ** (i + 1); H[m - 1][i] -= h ** (m - i); }
    H[m - 1][0] += 2 * h - 1 > 0 ? (2 * h - 1) ** m : 0;
    for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) if (i - j + 1 > 0) for (let g = 1; g <= i - j + 1; g++) H[i][j] /= g;
    const mul = (A, B) => A.map(r => B[0].map((_, j) => r.reduce((s, v, q) => s + v * B[q][j], 0)));
    let Q = null, P = H, e = n; while (e) { if (e & 1) Q = Q ? mul(Q, P) : P; e >>= 1; if (e) P = mul(P, P); }
    let s = Q[k - 1][k - 1]; for (let i = 1; i <= n; i++) s = s * i / n;
    return Math.min(1, s);
  }
  const ksMem = {}, ksCrit = (a, n) => ksMem[a+'|'+n] ??= root(d => 1 - ksCdf(d, n) - a, 1e-6, 1 - 1e-9);

  /* ---------- álgebra ---------- */
  function cholesky(A) {
    const n = A.length, L = A.map(r => r.map(() => 0));
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
      let s = A[i][j]; for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
      if (i === j) { if (s <= 1e-11 * Math.abs(A[i][i]) || !isFinite(s)) return null; L[i][i] = Math.sqrt(s); } else L[i][j] = s / L[j][j];
    }
    return L;
  }
  function invSPD(A) {
    const L = cholesky(A); if (!L) return null; const n = A.length, X = A.map(r => r.map(() => 0));
    for (let c = 0; c < n; c++) {
      const y = Array(n).fill(0);
      for (let i = 0; i < n; i++) { let s = i === c ? 1 : 0; for (let k = 0; k < i; k++) s -= L[i][k] * y[k]; y[i] = s / L[i][i]; }
      for (let i = n - 1; i >= 0; i--) { let s = y[i]; for (let k = i + 1; k < n; k++) s -= L[k][i] * X[k][c]; X[i][c] = s / L[i][i]; }
    }
    return X;
  }
  function eigSym(A) { // autovalores por Jacobi
    A = A.map(r => r.slice()); const n = A.length;
    for (let sw = 0; sw < 60; sw++) {
      let off = 0; for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) off += A[i][j] ** 2; if (off < 1e-22) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        if (Math.abs(A[p][q]) < 1e-300) continue;
        const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (th >= 0 ? 1 : -1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) { const a = A[k][p], b = A[k][q]; A[k][p] = c * a - s * b; A[k][q] = s * a + c * b; }
        for (let k = 0; k < n; k++) { const a = A[p][k], b = A[q][k]; A[p][k] = c * a - s * b; A[q][k] = s * a + c * b; }
      }
    }
    return A.map((r, i) => r[i]);
  }
  /* ---------- transformações (as 14 do Infer + "não usada") ---------- */
  const E = Math.exp, L = Math.log;
  const T = {
    x: { l: 'x', n: 'Proporcional', f: x => x, i: y => y, w: v => v },
    ln: { l: 'ln(x)', n: 'Logarítmica', f: x => x > 0 ? L(x) : NaN, i: E, w: v => `ln(${v})` },
    inv: { l: '1/x', n: 'Inversa', f: x => x ? 1 / x : NaN, i: y => 1 / y, w: v => `1/${v}` },
    sqrt: { l: '√x', n: 'Raiz quadrada', f: x => x >= 0 ? Math.sqrt(x) : NaN, i: y => y >= 0 ? y * y : NaN, w: v => `√${v}` },
    isqrt: { l: '1/√x', n: '1/Raiz quadrada', f: x => x > 0 ? 1 / Math.sqrt(x) : NaN, i: y => y > 0 ? 1 / (y * y) : NaN, w: v => `1/√${v}` },
    sq: { l: 'x²', n: 'Quadrática', f: x => x * x, i: y => y >= 0 ? Math.sqrt(y) : NaN, w: v => `${v}²`, pos: 1 },
    isq: { l: '1/x²', n: '1/Quadrática', f: x => x ? 1 / (x * x) : NaN, i: y => y > 0 ? 1 / Math.sqrt(y) : NaN, w: v => `1/${v}²`, pos: 1 },
    cbrt: { l: '∛x', n: 'Raiz cúbica', f: Math.cbrt, i: y => y ** 3, w: v => `∛${v}` },
    icbrt: { l: '1/∛x', n: '1/Raiz cúbica', f: x => x ? 1 / Math.cbrt(x) : NaN, i: y => 1 / y ** 3, w: v => `1/∛${v}` },
    cub: { l: 'x³', n: 'Cúbica', f: x => x ** 3, i: Math.cbrt, w: v => `${v}³` },
    icub: { l: '1/x³', n: '1/Cúbica', f: x => x ? x ** -3 : NaN, i: y => 1 / Math.cbrt(y), w: v => `1/${v}³` },
    iln: { l: '1/ln(x)', n: '1/Logarítmica', f: x => x > 0 && x !== 1 ? 1 / L(x) : NaN, i: y => E(1 / y), w: v => `1/ln(${v})` },
    exp: { l: 'eˣ', n: 'Exponencial', f: x => x < 300 ? E(x) : NaN, i: y => y > 0 ? L(y) : NaN, w: v => `e^${v}` },
    iexp: { l: 'e⁻ˣ', n: '1/Exponencial', f: x => Math.abs(x) < 300 ? E(-x) : NaN, i: y => y > 0 ? -L(y) : NaN, w: v => `e^-${v}` }
  };
  const TK = Object.keys(T), PADRAO = ['x', 'ln', 'inv'];
  /* transformação válida para toda a coluna; dicotômicas só entram em x (as demais são equivalentes) */
  function col(tk, xs) {
    if (T[tk].pos && xs.some(x => x < 0)) return null;
    if ((tk === 'inv' || tk === 'icub' || tk === 'icbrt') && xs.some(x => x < 0) && xs.some(x => x > 0)) return null;
    if (tk === 'iln' && xs.some(x => x < 1) && xs.some(x => x > 1)) return null;
    const v = xs.map(T[tk].f); if (v.some(x => !isFinite(x))) return null;
    const lo = Math.min(...v), hi = Math.max(...v); return hi - lo > 1e-12 * Math.max(Math.abs(hi), Math.abs(lo)) ? v : null;
  }
  const sum = a => a.reduce((s, x) => s + x, 0), mean = a => sum(a) / a.length;
  const ss = a => { const m = mean(a); return a.reduce((s, x) => s + (x - m) ** 2, 0); };
  const sd = a => Math.sqrt(ss(a) / (a.length - 1));
  const quant = (a, p) => { const s = [...a].sort((x, y) => x - y), h = (s.length - 1) * p, i = Math.floor(h); return s[i] + (h - i) * ((s[i + 1] ?? s[i]) - s[i]); };
  function corr(a, b) { const ma = mean(a), mb = mean(b); let s = 0; a.forEach((x, i) => s += (x - ma) * (b[i] - mb)); return s / Math.sqrt(ss(a) * ss(b)); }
  function basic(a) { const m = mean(a), s = sd(a); return { n: a.length, mean: m, sd: s, cv: s / Math.abs(m), min: Math.min(...a), max: Math.max(...a), med: quant(a, .5) }; }

  /* ---------- normalidade e aleatoriedade ---------- */
  function ks(e, m, s, alpha) {
    const o = e.map((x, i) => ({ i, x })).sort((a, b) => a.x - b.x), n = e.length;
    const rows = o.map((r, j) => { const F = normCdf((r.x - m) / s); return { i: r.i, x: r.x, F, G: (j + 1) / n, dl: Math.abs(F - j / n), dr: Math.abs(F - (j + 1) / n) }; });
    const D = Math.max(...rows.map(r => Math.max(r.dl, r.dr)));
    return { rows, D, crit: ksCrit(alpha, n), p: 1 - ksCdf(D, n), alpha, ok: D <= ksCrit(alpha, n) };
  }
  /* Shapiro-Wilk, algoritmo AS R94 (Royston, 1995) */
  function shapiro(x) {
    const n = x.length; if (n < 3 || n > 5000) return null; const s = [...x].sort((a, b) => a - b);
    const m = s.map((_, i) => normInv((i + 1 - .375) / (n + .25))), mm = sum(m.map(v => v * v)), u = 1 / Math.sqrt(n), a = Array(n).fill(0);
    const P = (c, z) => c.reduce((r, v) => r * z + v, 0);
    if (n === 3) { a[2] = Math.SQRT1_2; a[0] = -a[2]; }
    else {
      const an = m[n - 1] / Math.sqrt(mm) + P([-2.706056, 4.434685, -2.07119, -.147981, .221157, 0], u);
      if (n > 5) {
        const an1 = m[n - 2] / Math.sqrt(mm) + P([-3.582633, 5.682633, -1.752461, -.293762, .042981, 0], u);
        const phi = (mm - 2 * m[n - 1] ** 2 - 2 * m[n - 2] ** 2) / (1 - 2 * an * an - 2 * an1 * an1);
        for (let i = 2; i < n - 2; i++) a[i] = m[i] / Math.sqrt(phi); a[n - 1] = an; a[0] = -an; a[n - 2] = an1; a[1] = -an1;
      } else { const phi = (mm - 2 * m[n - 1] ** 2) / (1 - 2 * an * an); for (let i = 1; i < n - 1; i++) a[i] = m[i] / Math.sqrt(phi); a[n - 1] = an; a[0] = -an; }
    }
    const W = Math.min(1, s.reduce((r, v, i) => r + a[i] * v, 0) ** 2 / ss(s)); let p;
    if (n === 3) p = Math.max(0, 6 / Math.PI * (Math.asin(Math.sqrt(W)) - Math.asin(Math.sqrt(.75))));
    else if (n <= 11) { const g = -2.273 + .459 * n, mu = .544 - .39978 * n + .025054 * n * n - .0006714 * n ** 3, sg = E(1.3822 - .77857 * n + .062767 * n * n - .0020322 * n ** 3); const y = L(1 - W); p = y >= g ? 0 : normSf((-L(g - y) - mu) / sg); }
    else { const l = L(n), mu = -1.5861 - .31082 * l - .083751 * l * l + .0038915 * l ** 3, sg = E(-.4803 - .082676 * l + .0030302 * l * l); p = normSf((L(1 - W) - mu) / sg); }
    return { W, p };
  }
  function moments(e) {
    const n = e.length, m = mean(e), M = k => sum(e.map(x => (x - m) ** k)) / n, m2 = M(2), m3 = M(3), m4 = M(4), g1 = m3 / m2 ** 1.5, g2 = m4 / (m2 * m2) - 3, jb = n / 6 * (g1 * g1 + g2 * g2 / 4);
    return { m1: m, m2, m3, m4, g1, g2, jb, jbp: chiSf(jb, 2) };
  }
  const gauss = z => [[1, 68.27], [1.64, 89.9], [1.96, 95]].map(([k, g]) => ({ k, g, v: 100 * z.filter(x => Math.abs(x) <= k).length / z.length }));
  function runs(e, alpha) {
    const s = e.filter(x => x !== 0).map(x => x > 0), n1 = s.filter(Boolean).length, n2 = s.length - n1, n = n1 + n2; let r = 1; for (let i = 1; i < n; i++) if (s[i] !== s[i - 1]) r++;
    const mu = 2 * n1 * n2 / n + 1, sg = Math.sqrt(2 * n1 * n2 * (2 * n1 * n2 - n) / (n * n * (n - 1)));
    const z = Math.abs(r - mu) <= .5 ? 0 : (r - mu - .5 * Math.sign(r - mu)) / sg, zs = Math.abs(n1 - n2) / Math.sqrt(n), p = 2 * normSf(Math.abs(z)), ps = 2 * normSf(zs);
    return { n1, n2, r, mu, sg, z, p, zs, ps, ok: !(p < alpha), oks: ps >= alpha };
  }
  function classes(e) {
    const k = Math.max(3, Math.floor(1 + 3.322 * Math.log10(e.length))), lo = Math.min(...e), hi = Math.max(...e), w = (hi - lo) / k || 1;
    return Array.from({ length: k }, (_, j) => { const a = lo + j * w, b = a + w, v = e.filter(x => (j === 0 ? x >= a : x > a + 1e-12 * w) && (j === k - 1 || x <= b + 1e-12 * w)); return { a, b, f: v.length, pc: 100 * v.length / e.length, m: v.length ? mean(v) : NaN }; });
  }
  /* p exato de Durbin-Watson: P(d < dw) via Imhof com os autovalores de M·A */
  function dwP(X, dw) {
    const n = X.length; if (n > 120) return null; const p = X[0].length;
    // base ortonormal do complemento de X (Gram-Schmidt)
    const Q = []; const add = v => { v = v.slice(); for (let r = 0; r < 2; r++) for (const q of Q) { const d = sum(v.map((x, i) => x * q[i])); v = v.map((x, i) => x - d * q[i]); } const nn = Math.sqrt(sum(v.map(x => x * x))); if (nn > 1e-8) Q.push(v.map(x => x / nn)); };
    for (let j = 0; j < p; j++) { const c = X.map(r => r[j]), s = Math.sqrt(sum(c.map(x => x * x))) || 1; add(c.map(x => x / s)); } const r0 = Q.length;
    for (let i = 0; i < n && Q.length < n; i++) add(X.map((_, k) => k === i ? 1 : 0));
    const K = Q.slice(r0), D = K.map(q => q.slice(1).map((x, i) => x - q[i])), M = D.map(a => D.map(b => sum(a.map((x, i) => x * b[i]))));
    const lam = eigSym(M).map(v => v - dw), sc = Math.max(...lam.map(Math.abs)), la = lam.map(x => x / sc);
    const g = u => { let t = 0, r = 0; for (const l of la) { t += Math.atan(l * u); r += .25 * L(1 + l * l * u * u); } return Math.sin(t / 2) / (u * E(r)); };
    const G = v => { const u = v / (1 - v); return g(u) / (1 - v) ** 2; }; const N = 4000; let s = 0; // regra do ponto médio em (0,1)
    for (let i = 0; i < N; i++) { const y = G((i + .5) / N); if (isFinite(y)) s += y; }
    return Math.max(0, Math.min(1, .5 - s / N / Math.PI));
  }

  /* ---------- regressão ---------- */
  function ols(X, y) { // X sem a coluna de 1; centra e escala antes de resolver
    const n = y.length, k = X[0] ? X[0].length : 0, my = mean(y), mx = [], sx = [];
    for (let j = 0; j < k; j++) { const c = X.map(r => r[j]); mx[j] = mean(c); sx[j] = Math.sqrt(ss(c)); if (!(sx[j] > 0)) return null; }
    const Z = X.map(r => r.map((v, j) => (v - mx[j]) / sx[j])), R = [];
    for (let a = 0; a < k; a++) { R[a] = []; for (let b = 0; b < k; b++) R[a][b] = sum(Z.map(z => z[a] * z[b])); }
    const Ri = k ? invSPD(R) : []; if (!Ri) return null;
    const c = Array.from({ length: k }, (_, j) => sum(Z.map((z, i) => z[j] * (y[i] - my)))), g = Ri.map(r => sum(r.map((v, j) => v * c[j])));
    const b = g.map((v, j) => v / sx[j]), b0 = my - sum(b.map((v, j) => v * mx[j]));
    const fit = X.map(r => b0 + sum(r.map((v, j) => v * b[j]))), e = y.map((v, i) => v - fit[i]);
    const lev = x => { const z = x.map((v, j) => (v - mx[j]) / sx[j]); return 1 / n + sum(z.map((v, a) => v * sum(Ri[a].map((w, q) => w * z[q])))); };
    return { n, k, b0, b, mx, sx, Ri, fit, e, lev, sst: ss(y), sse: sum(e.map(v => v * v)), my };
  }
  /**
   * Ajuste completo. d = {y:[], X:[[]] em unidades originais, ty, tx:[...], names:[...], yname, ids}
   * o = {alphaReg, alphaKS, alphaCorr, conf, out}
   */
  function fit(d, o = {}) {
    o = { alphaReg: .3, alphaKS: .1, alphaCorr: .1, alphaF: .05, conf: .8, out: 2, ...o };
    const n = d.y.length, k = d.tx.length, yt = col(d.ty, d.y); if (!yt || n < k + 2 || !k) return null;
    const cols = d.tx.map((t, j) => col(t, d.X.map(r => r[j]))); if (cols.some(c => !c)) return null;
    const X = yt.map((_, i) => cols.map(c => c[i])), m = ols(X, yt); if (!m) return null;
    const df = n - k - 1, ssr = m.sst - m.sse, s2 = m.sse / df, s = Math.sqrt(s2), r2 = 1 - m.sse / m.sst, F = ssr / k / s2, tc = tInv2(1 - o.conf, df);
    const h = X.map(m.lev), stud = m.e.map((e, i) => e / (s * Math.sqrt(1 - h[i]))), del = m.e.map((e, i) => e / (1 - h[i]));
    const s2i = m.e.map((e, i) => df > 1 ? (m.sse - e * e / (1 - h[i])) / (df - 1) : NaN), rstud = m.e.map((e, i) => e / Math.sqrt(s2i[i] * (1 - h[i])));
    const cook = stud.map((r, i) => r * r * h[i] / ((1 - h[i]) * (k + 1))), dffits = rstud.map((r, i) => r * Math.sqrt(h[i] / (1 - h[i]))), z = m.e.map(e => e / s);
    // HC3
    const Z = X.map(r => r.map((v, j) => (v - m.mx[j]) / m.sx[j]));
    const reg = m.b.map((b, j) => {
      const se = s * Math.sqrt(m.Ri[j][j]) / m.sx[j], t = b / se; let hc = 0; Z.forEach((zz, i) => { const w = sum(zz.map((v, q) => v * m.Ri[j][q])); hc += (w * m.e[i] / (1 - h[i])) ** 2; }); const seh = Math.sqrt(hc) / m.sx[j];
      return { name: d.names[j], tk: d.tx[j], b, se, t, p: tP2(t, df), lo: b - tc * se, hi: b + tc * se, vif: m.Ri[j][j], beta: b * m.sx[j] / Math.sqrt(m.sst), seh, ph: tP2(b / seh, df), ok: tP2(t, df) <= o.alphaReg };
    });
    const se0 = s * Math.sqrt(m.lev(Array(k).fill(0))), inv = T[d.ty].i, est = m.fit.map(inv);
    const all = [yt, ...cols], R = all.map(a => all.map(b => a === b ? 1 : corr(a, b)));
    const Pinv = invSPD(R), PC = Pinv ? R.map((r, i) => r.map((_, j) => i === j ? 1 : -Pinv[i][j] / Math.sqrt(Pinv[i][i] * Pinv[j][j]))) : null;
    const ssW = sum(m.e.map((e, i) => i ? (e - m.e[i - 1]) ** 2 : 0)), dw = ssW / m.sse;
    const bp = ols(X, m.e.map(e => e * e)), bpLM = bp ? n * (1 - bp.sse / bp.sst) : NaN;
    // validação cruzada deixando-um-de-fora, na escala original
    const loo = yt.map((v, i) => inv(v - del[i])), good = loo.every(isFinite);
    const rat = est.map((v, i) => v / d.y[i]), medR = quant(rat, .5), cod = 100 * mean(rat.map(r => Math.abs(r - medR))) / medR;
    const ybar = mean(d.y), r2o = 1 - sum(d.y.map((v, i) => (v - est[i]) ** 2)) / ss(d.y);
    const press = sum(del.map(v => v * v));
    const M = {
      d, o, n, k, df, ty: d.ty, tx: d.tx, names: d.names, yname: d.yname, ids: d.ids, X, yt, cols, m, s, s2, r2, r: Math.sqrt(Math.max(0, r2)), r2a: 1 - (1 - r2) * (n - 1) / df,
      ssr, sse: m.sse, sst: m.sst, F, Fp: fSf(F, k, df), b0: m.b0, se0, t0: m.b0 / se0, p0: tP2(m.b0 / se0, df), reg, fit: m.fit, est, e: m.e, z, h, stud, del, s2i, rstud, cook, dffits, R, PC, dw,
      tr: Math.sqrt(r2 * df / (1 - r2)), aic: n * L(m.sse / n) + 2 * (k + 2), bic: n * L(m.sse / n) + L(n) * (k + 2), r2o, q2: 1 - press / m.sst,
      loo, mape: good ? 100 * mean(loo.map((v, i) => Math.abs(v - d.y[i]) / Math.abs(d.y[i]))) : NaN, rmse: good ? Math.sqrt(mean(loo.map((v, i) => (v - d.y[i]) ** 2))) : NaN,
      ratio: { med: medR, cod, prd: mean(rat) / (sum(est) / sum(d.y)) }, bp: { lm: bpLM, p: chiSf(bpLM, k) }, ybar
    };
    M.outliers = z.map((v, i) => Math.abs(v) > o.out ? i : -1).filter(i => i >= 0);
    M.ks = ks(m.e, 0, s, o.alphaKS); M.sw = shapiro(m.e); M.mom = moments(m.e); M.gauss = gauss(z); M.runs = runs(m.e, o.alphaKS); M.classes = classes(m.e);
    M.dwp = () => { if (M._d === undefined) M._d = dwP(X.map(r => [1, ...r]), dw); return M._d; };
    return M;
  }
  /* Previsão no ponto x (unidades originais) */
  function predict(M, x, conf = .8, mode = 'mediana') {
    const xt = x.map((v, j) => T[M.tx[j]].f(v)); if (xt.some(v => !isFinite(v))) return null;
    const f = M.b0 + sum(xt.map((v, j) => v * M.reg[j].b)), h = M.m.lev(xt), t = tInv2(1 - conf, M.df), sc = t * M.s * Math.sqrt(h), sp = t * M.s * Math.sqrt(1 + h), inv = T[M.ty].i;
    const adj = M.ty === 'ln' ? (mode === 'media' ? E(M.s2 / 2) : mode === 'moda' ? E(-M.s2) : 1) : 1;
    const g = v => inv(v) * adj, v = g(f), pair = w => [g(f - w), g(f + w)].sort((a, b) => a - b), ci = pair(sc), pi = pair(sp);
    if (!isFinite(v) || ci.some(q => !isFinite(q))) return null;
    return { v, ft: f, h, ci, pi, prec: 100 * (ci[1] - ci[0]) / Math.abs(v), al: 100 * (v - ci[0]) / Math.abs(v), ah: 100 * (ci[1] - v) / Math.abs(v) };
  }
  /* derivada e elasticidade no ponto */
  function sens(M, x) { const v0 = predict(M, x)?.v; return M.tx.map((_, j) => { const up = x.slice(), dn = x.slice(), h = Math.max(Math.abs(x[j]) * 1e-5, 1e-7); up[j] += h; dn[j] -= h; const a = predict(M, up)?.v, b = predict(M, dn)?.v, dy = (a - b) / (2 * h); const u1 = x.slice(); u1[j] *= 1.01; return { dy, el: 100 * (predict(M, u1)?.v / v0 - 1) }; }); }

  /* ---------- pesquisa de modelos ---------- */
  /**
   * P = {y, X, names, ty:[...], tx:[[...] por variável; '' = não usada], sort, keep, sign:[+1|-1|0], maxVif, limit, onlySig, alpha}
   * gerador: devolve progresso; retorno final {top, tested, total, quick}
   */
  function* search(P) {
    const n = P.y.length, kv = P.X[0].length, keep = P.keep || 50, limit = P.limit || 1.5e6;
    const norm = v => { const m = mean(v), s = Math.sqrt(ss(v)); return v.map(x => (x - m) / s); }; const inc = tk => ['x', 'ln', 'sqrt', 'sq', 'cbrt', 'cub', 'exp'].includes(tk) ? 1 : -1;
    const C = [], opts = P.tx.map((l, j) => { const xs = P.X.map(r => r[j]), bin = new Set(xs).size <= 2; const o = []; for (const tk of l) { if (tk === '') { o.push(-1); continue; } if (bin && tk !== 'x' && l.includes('x')) continue; const c = col(tk, xs); if (c) { C.push({ j, tk, z: norm(c) }); o.push(C.length - 1); } } return o.length ? o : [-1]; });
    const ys = P.ty.map(tk => ({ tk, c: col(tk, P.y) })).filter(q => q.c).map(q => ({ tk: q.tk, z: norm(q.c) }));
    const G = C.map(a => C.map(b => a.j === b.j && a !== b ? 0 : a.z.reduce((s, v, i) => s + v * b.z[i], 0))), Y = ys.map(q => C.map(c => c.z.reduce((s, v, i) => s + v * q.z[i], 0)));
    const total = opts.reduce((s, o) => s * o.length, 1) * ys.length, quick = total > limit; let tested = 0; const top = [], seen = new Set(); let worst = -Infinity;
    const crit = {}; const tcrit = df => crit[df] ?? (crit[df] = tInv2(P.alpha ?? .3, df));
    const A = Array.from({ length: kv }, () => new Float64Array(kv)), Q = Array.from({ length: kv }, () => new Float64Array(kv));
    function test(sel, yi) { // sel: índices em C
      tested++; const k = sel.length, df = n - k - 1; if (!k || df < 1) return -Infinity;
      for (let i = 0; i < k; i++) for (let j = 0; j <= i; j++) { let s = G[sel[i]][sel[j]]; for (let q = 0; q < j; q++) s -= A[i][q] * A[j][q]; if (i === j) { if (s < 1e-9) return -Infinity; A[i][i] = Math.sqrt(s); } else A[i][j] = s / A[j][j]; }
      const w = []; let r2 = 0; for (let i = 0; i < k; i++) { let s = Y[yi][sel[i]]; for (let q = 0; q < i; q++) s -= A[i][q] * w[q]; w[i] = s / A[i][i]; r2 += w[i] * w[i]; }
      if (r2 > 1) r2 = 1; const F = r2 / k / ((1 - r2) / df), r2a = 1 - (1 - r2) * (n - 1) / df;
      // inversa do fator: diag(R^-1) para t e VIF
      let nsig = 0, vifm = 0, bad = false; const tc = tcrit(df), s = Math.sqrt((1 - r2) / df);
      for (let c = 0; c < k; c++) { Q[c][c] = 1 / A[c][c]; for (let i = c + 1; i < k; i++) { let v = 0; for (let q = c; q < i; q++) v -= A[i][q] * Q[q][c]; Q[i][c] = v / A[i][i]; } }
      for (let c = 0; c < k; c++) { let v = 0, b = 0; for (let i = c; i < k; i++) { v += Q[i][c] ** 2; b += Q[i][c] * w[i]; } if (Math.abs(b) / (s * Math.sqrt(v)) >= tc) nsig++; if (v > vifm) vifm = v; const cc = C[sel[c]], sg = P.sign?.[cc.j]; if (sg && Math.sign(b) * inc(cc.tk) * inc(ys[yi].tk) !== sg) bad = true; }
      if (bad || P.maxVif && vifm > P.maxVif || P.onlySig && nsig < k) return -Infinity;
      const ic = (yi2 => -(n * L(1 - r2 + 1e-300) + L(n) * (k + 2)))(yi);
      const sc = P.sort === 'F' ? F : P.sort === 'sig' ? nsig + r2 : P.sort === 'r2a' ? r2a : P.sort === 'bic' ? ic : r2;
      if (top.length < keep || sc > worst) { const key = yi + ':' + sel.join(); if (!seen.has(key)) { seen.add(key); top.push({ sc, r: Math.sqrt(r2), r2a, F, nsig, k, vif: vifm, ty: ys[yi].tk, tx: (() => { const t = Array(kv).fill(''); sel.forEach(i => t[C[i].j] = C[i].tk); return t; })() }); top.sort((a, b) => b.sc - a.sc); if (top.length > keep) top.pop(); worst = top[top.length - 1].sc; } }
      return sc;
    }
    if (!quick) {
      const idx = Array(kv).fill(0); let stop = false, cnt = 0;
      while (!stop) {
        const sel = []; for (let j = 0; j < kv; j++) { const c = opts[j][idx[j]]; if (c >= 0) sel.push(c); }
        for (let yi = 0; yi < ys.length; yi++) test(sel, yi);
        let j = kv - 1; while (j >= 0 && ++idx[j] === opts[j].length) idx[j--] = 0; stop = j < 0;
        if ((++cnt & 4095) === 0) yield { tested, total, top };
      }
    } else { // pesquisa rápida: descida por pares de variáveis, com vários reinícios
      let seed = 7; const rnd = m => { seed = (seed * 1103515245 + 12345) % 2147483648; return Math.floor(seed / 2147483648 * m); };
      for (let yi = 0; yi < ys.length; yi++) for (let st = 0; st < (P.starts || 14); st++) {
        const cur = opts.map(o => st === 0 ? o[o[0] < 0 && o[1] !== undefined ? 1 : 0] : o[rnd(o.length)]), val = () => test(cur.filter(c => c >= 0), yi); let best = val(), imp = true, g = 0;
        while (imp && g++ < 12) { imp = false; for (let a = 0; a < kv; a++) for (let b = a + 1; b < Math.max(kv, a + 2); b++) { const two = b < kv; let ba = cur[a], bb = two ? cur[b] : 0; for (const ca of opts[a]) for (const cb of two ? opts[b] : [0]) { cur[a] = ca; if (two) cur[b] = cb; const v = val(); if (v > best + 1e-12) { best = v; ba = ca; bb = cb; imp = true; } } cur[a] = ba; if (two) cur[b] = bb; } yield { tested, total, top, quick }; }
      }
    }
    return { top, tested, total, quick };
  }

  /* ---------- NBR 14653-2 (2011) e, para regressão em imóveis rurais, NBR 14653-3 (2019) ----------
     rural: transcrição das Tabelas 2 e 3 da parte 3 em um laudo; conferir com o texto da ABNT. A transcrição não traz o
     percentual da extrapolação no Grau I; aqui vale o mesmo limite do Grau II, por prudência. */
  const NORMA = {
    reg: { nA: [6, 4, 3], sig: [.10, .20, .30], F: [.01, .02, .05], hi: 2, lo: .5, front: [0, .15, .20], pts: [16, 10, 6], obr: [1, 3, 4, 5] },
    rural: { nA: [4, 3, 2], sig: [.10, .20, .30], F: [.01, .02, .05], hi: 2, lo: .5, front: [0, .20, .20], pts: [15, 9, 6], obr: [1, 4, 5] },
    fat: { n: [12, 5, 3], int: [[.8, 1.25], [.5, 2], [.4, 2.5]], pts: [10, 6, 4] },
    prec: [30, 40, 50], arb: .15
  };
  const roman = p => ({ 3: 'III', 2: 'II', 1: 'I', 0: 'Fora' })[p];
  const by = (v, lim, cmp) => cmp(v, lim[0]) ? 3 : cmp(v, lim[1]) ? 2 : cmp(v, lim[2]) ? 1 : 0;
  const precisao = p => by(p, NORMA.prec, (a, b) => a <= b + 1e-9);
  function enquadra(its, obrig, pts) {
    const tot = sum(its.map(i => i.g)), mn = Math.min(...its.map(i => i.g)); let g = 0;
    for (const q of [3, 2, 1]) if (tot >= pts[3 - q] && its.every((it, i) => it.g >= (obrig.includes(i) ? q : Math.max(1, q - 1)))) { g = q; break; }
    return { tot, g, mn };
  }
  /** extrapolação segundo o item 4 da Tabela 1. kinds: 'num' | 'dic' | 'qual' */
  function extrap(M, x, kinds, mode, N = NORMA.reg) {
    const v0 = predict(M, x, .8, mode)?.v, cl = x.slice(), rows = x.map((v, j) => {
      const c = M.d.X.map(r => r[j]), lo = Math.min(...c), hi = Math.max(...c), out = v > hi || v < lo, r = { name: M.names[j], v, lo, hi, out };
      if (out) { const f = v > hi ? hi : lo; cl[j] = f; const w = x.slice(); w[j] = f; const vf = predict(M, w, .8, mode)?.v; r.vf = vf; r.dv = Math.abs(v0 / vf - 1); r.pc = v > hi ? v / hi - 1 : 1 - v / lo; r.lim = kinds[j] === 'num' && (v > hi ? v <= hi * N.hi : v >= lo * N.lo); }
      return r;
    }), o = rows.filter(r => r.out); let g = 3, tot = 0;
    if (o.length) { const vf = predict(M, cl, .8, mode)?.v; tot = Math.abs(v0 / vf - 1); const lim = o.every(r => r.lim); g = !lim ? 0 : o.length === 1 && tot <= N.front[1] ? 2 : tot <= N.front[2] && o.every(r => r.dv <= N.front[2]) ? 1 : 0; }
    return { rows, g, tot, n: o.length };
  }
  /** micronumerosidade (Anexo A): dados por estado de variáveis dicotômicas/qualitativas */
  function micro(M, kinds, labels, N = NORMA.reg) {
    const n = M.n, need = n <= 30 ? 3 : n <= 100 ? Math.ceil(.1 * n) : 10, out = [];
    M.names.forEach((nm, j) => { if (kinds[j] === 'num') return; const c = {}; M.d.X.forEach(r => c[r[j]] = (c[r[j]] || 0) + 1); Object.entries(c).forEach(([v, q]) => out.push({ name: nm, v: labels?.[j]?.(+v) ?? v, q, ok: q >= need })); });
    return { need, rows: out, ok: out.every(r => r.ok), nk: N.nA[2], nmin: N.nA[2] * (M.k + 1), okn: n >= N.nA[2] * (M.k + 1) };
  }
  function grauReg(M, ex, i1, i3, N = NORMA.reg) {
    const a = Math.max(...M.reg.map(r => r.p)), k1 = M.k + 1, ge = (x, y) => x >= y, le = (x, y) => x <= y;
    const its = [
      { t: 'Caracterização do imóvel avaliando', v: ['Situação paradigma', 'Completa quanto às variáveis utilizadas no modelo', 'Completa quanto a todas as variáveis analisadas'][i1 - 1], g: i1 },
      { t: 'Quantidade mínima de dados efetivamente utilizados', v: `${M.n} dados (III: ${N.nA[0] * k1}, II: ${N.nA[1] * k1}, I: ${N.nA[2] * k1})`, g: by(M.n, N.nA.map(q => q * k1), ge) },
      { t: 'Identificação dos dados de mercado', v: ['Dados e variáveis efetivamente utilizados', 'Todos os dados e variáveis analisados', N === NORMA.rural ? 'Todos os dados e variáveis analisados, com foto' : 'Todos os dados, com foto e características observadas no local pelo autor'][i3 - 1], g: i3 },
      { t: 'Extrapolação', v: !ex ? 'Preencha o imóvel avaliando' : ex.n ? `${ex.n} variável(is) fora da amostra; efeito de ${(100 * ex.tot).toFixed(1).replace('.', ',')}% no valor` : 'Não há', g: ex ? ex.g : 0 },
      { t: 'Significância dos regressores (soma das duas caudas)', v: `maior: ${a < 1e-4 ? '< 0,01' : (100 * a).toFixed(2).replace('.', ',')}% (III: 10%, II: 20%, I: 30%)`, g: by(a, N.sig, le) },
      { t: 'Significância do modelo (F de Snedecor)', v: `${M.Fp < 1e-5 ? '< 0,001' : (100 * M.Fp).toFixed(3).replace('.', ',')}% (III: 1%, II: 2%, I: 5%)`, g: by(M.Fp, N.F, le) }];
    return { its, ...enquadra(its, N.obr, N.pts), pts: N.pts, obr: N.obr };
  }

  /* ---------- tratamento por fatores (estatística descritiva) ---------- */
  function saneia(v, crit, lim) { // devolve true = fora
    const m = mean(v), s = sd(v), n = v.length; if (!(s > 0)) return v.map(() => false);
    if (crit === 'media') return v.map(x => Math.abs(x / m - 1) > lim / 100);
    let c = lim; if (crit === 'chauvenet') c = normInv(1 - 1 / (4 * n)); if (crit === 'arley') { const f = n - 2, t = tInv2(lim / 100, f); c = t * Math.sqrt(f + 1) / Math.sqrt(f + t * t); }
    return v.map(x => Math.abs(x - m) / s > c);
  }
  /** d={v:[], F:[[]], ids}, o={crit,lim,conf,alphaKS,auto} */
  function fatores(d, o) {
    const hom = d.v.map((x, i) => d.F[i].reduce((a, b) => a * b, x)), conj = d.F.map(f => f.reduce((a, b) => a * b, 1)); let keep = hom.map((_, i) => i), elim = [], g = 0;
    while (o.crit !== 'nenhum' && keep.length > 3 && g++ < 50) { const out = saneia(keep.map(i => hom[i]), o.crit, o.lim); const w = keep.map(i => hom[i]), m = mean(w); let bad = keep.filter((_, j) => out[j]); if (!bad.length) break; bad = [bad.sort((a, b) => Math.abs(hom[b] - m) - Math.abs(hom[a] - m))[0]]; elim.push({ i: bad[0], v: hom[bad[0]], it: g }); keep = keep.filter(i => !bad.includes(i)); }
    const v = keep.map(i => hom[i]), n = v.length; if (n < 3) return null; const m = mean(v), s = sd(v), t = tInv2(1 - o.conf, n - 1), a = t * s / Math.sqrt(n), raw = keep.map(i => d.v[i]);
    const e = v.map(x => x - m), z = e.map(x => x / s), st = e.map(x => x / (s * Math.sqrt(1 - 1 / n)));
    return { hom, conj, keep, elim, v, n, mean: m, sd: s, cv: 100 * s / m, cvRaw: 100 * sd(raw) / mean(raw), med: quant(v, .5), min: Math.min(...v), max: Math.max(...v), t, ci: [m - a, m + a], prec: 200 * a / m, e, z, st, ks: ks(v, m, s, o.alphaKS), sw: shapiro(v), mom: moments(v), runs: runs(e, o.alphaKS), classes: classes(v), gauss: gauss(z), del: e.map(x => x * n / (n - 1)) };
  }
  function grauFat(R, d, i1, i3) {
    const N = NORMA.fat, all = R.keep.flatMap(i => [...d.F[i], R.conj[i]]), lo = Math.min(...all), hi = Math.max(...all), r = ([a, b]) => lo >= a - 1e-9 && hi <= b + 1e-9; let g = r(N.int[0]) ? 3 : r(N.int[1]) ? 2 : r(N.int[2]) ? 1 : 0; if (R.n < 5 && g < 3) g = 0; const f = x => x.toFixed(2).replace('.', ',');
    const its = [
      { t: 'Caracterização do imóvel avaliando', v: ['Situação paradigma', 'Completa quanto aos fatores utilizados', 'Completa quanto a todos os fatores analisados'][i1 - 1], g: i1 },
      { t: 'Quantidade mínima de dados efetivamente utilizados', v: `${R.n} dados (III: 12, II: 5, I: 3)`, g: by(R.n, N.n, (a, b) => a >= b) },
      { t: 'Identificação dos dados de mercado', v: ['Características dos dados correspondentes aos fatores utilizados', 'Características de todos os dados analisados', 'Todos os dados, com foto e características observadas pelo autor'][i3 - 1], g: i3 },
      { t: 'Intervalo admissível de ajuste (cada fator e o conjunto)', v: `${f(lo)} a ${f(hi)} (III: 0,80–1,25; II: 0,50–2,00; I: 0,40–2,50${R.n < 5 ? '; com menos de 5 dados: 0,80–1,25' : ''})`, g }];
    return { its, ...enquadra(its, [1, 3], N.pts), pts: N.pts, obr: [1, 3] };
  }

  /* ---------- servidão de passagem aérea de linha de transmissão ----------
     Equação e pesos de Cláudio Souza Alves (COBREAP XVI), transcritos de um laudo; conferir com o trabalho original. */
  const ALVES = [
    ['topo', 'Topografia', ['Escarpada', 'Acidentada', 'Ondulada', 'Plana']],
    ['regiao', 'Região', ['Rural', 'Suburbana', 'Expansão urbana', 'Urbana']],
    ['tipo', 'Tipo de propriedade', ['Latifúndio', 'Minifúndio', 'Fazenda', 'Sítio', 'Chácara', 'Lote']],
    ['posic', 'Posição da faixa', ['Canto (fundo)', 'Canto (frente)', 'Lateral', 'Transversal', 'Longitudinal', 'Diagonal', 'Transversal (meio)', 'Longitudinal (meio)', 'Frontal parcial', 'Frontal']],
    ['torres', 'Torres no imóvel', ['Nenhuma', '1', '2 a 3', '4 a 5', '6 a 7', '8 a 9', '10 a 12', '13 a 15', '16 a 25', '26 a 35', 'Mais de 35'], 0],
    ['acesso', 'Acesso', ['Péssimo', 'Ruim', 'Regular', 'Bom', 'Ótimo']],
    ['uso', 'Uso do solo', ['Pasto nativo', 'Pasto artificial', 'Cultura temporária', 'Floresta nativa', 'Cultura permanente, erradicação parcial', 'Cultura permanente, erradicação total', 'Reflorestamento ou cana-de-açúcar', 'Lazer ou construção']],
    ['aptidao', 'Aptidão agrícola', ['Inapta', 'Restrita', 'Regular', 'Boa', 'Ótima']],
    ['benf', 'Benfeitorias atingidas', ['Agropecuária', 'Residencial', 'Comercial', 'Industrial', 'Residencial e agropecuária', 'Residencial e comercial', 'Residencial e industrial', 'Comercial e agropecuária', 'Industrial e agropecuária', 'Comercial e industrial']],
    ['superf', 'Superfície', ['Seca', 'Brejosa', 'Rochosa', 'Alagada']]
  ];
  const pesoArea = pct => 1 + [2, 4, 8, 16, 32, 64, 80].filter(q => pct >= q).length;
  const alves = w => 46.431 + 5.0875 * w.area - 11.5 / w.regiao + 6.4932 / w.tipo + 1.2112 * w.acesso - .3957 * w.torres - 7.964 * L(w.topo) + 3.0655 * w.posic + 6.0125 / w.uso - 26.21 / w.aptidao + .5562 * w.arb - 7.8063 / w.benf - 2.9437 * w.superf;
  /** v: valor por unidade de área; at: área total; af: área da faixa; cs e pr em %. Arredonda como se escreve no laudo, para a conta poder ser refeita à mão. */
  function servidao({ v, at, af, cs, pr }) {
    const rd = (x, n) => Math.round((x + Number.EPSILON) * 10 ** n) / 10 ** n; v = rd(v, 2); cs = rd(cs, 3); pr = rd(pr, 3); const ar = rd(at - af, 4), v1 = rd(v * cs / 100 * af, 2), v2 = rd(v * pr / 100 * ar, 2); return { v, at, af, ar, cs, pr, v1, v2, vt: rd(v1 + v2, 2) };
  }
  /* I de Moran dos resíduos, pesos 1/d, p por permutação (semente fixa) */
  function moran(lat, lon, e) {
    const n = e.length, m = mean(e), z = e.map(x => x - m), W = lat.map((a, i) => lat.map((b, j) => { if (i === j) return 0; const d = dist(a, lon[i], b, lon[j]); return 1 / Math.max(d, .02); }));
    const S = sum(W.map(sum)), den = sum(z.map(v => v * v)), I = v => { let s = 0; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) s += W[i][j] * v[i] * v[j]; return n / S * s / den; };
    const I0 = I(z); let c = 0, sd = 11; const N = 499; for (let r = 0; r < N; r++) { const p = z.slice(); for (let i = n - 1; i > 0; i--) { sd = (sd * 1103515245 + 12345) % 2147483648; const j = Math.floor(sd / 2147483648 * (i + 1)); [p[i], p[j]] = [p[j], p[i]]; } if (I(p) >= I0) c++; }
    return { I: I0, exp: -1 / (n - 1), p: (c + 1) / (N + 1) };
  }
  function dist(a, b, c, d) { const r = Math.PI / 180, x = Math.sin((c - a) * r / 2) ** 2 + Math.cos(a * r) * Math.cos(c * r) * Math.sin((d - b) * r / 2) ** 2; return 12742 * Math.asin(Math.sqrt(x)); }

  /* ---------- equações: [Var], + - * / ^, funções. Analisador próprio, sem eval ---------- */
  function compile(src) {
    const tk = []; let m; const re = /\s*(?:\[([^\]]+)\]|(\d+(?:[.,]\d+)?)|([A-Za-zÀ-ú_]+)|([-+*/^();×÷]))/y; src = src.trim(); while (re.lastIndex < src.length) { const at = re.lastIndex; m = re.exec(src); if (!m) throw Error('Símbolo inesperado em "' + src.slice(at, at + 8) + '"'); tk.push(m[1] ? { v: m[1].trim() } : m[2] ? { n: +m[2].replace(',', '.') } : m[3] ? { f: m[3].toUpperCase() } : { o: m[4].replace('×', '*').replace('÷', '/') }); }
    let i = 0; const is = o => tk[i]?.o === o, vars = [];
    const FN = { LN: L, LOG: Math.log10, EXP: E, RAIZ: Math.sqrt, ABS: Math.abs, MIN: Math.min, MAX: Math.max, ARRED: (x, n = 0) => Math.round(x * 10 ** n) / 10 ** n, SE: (c, a, b) => c > 0 ? a : b, DISTKM: dist };
    const ex = () => { let a = te(); while (is('+') || is('-')) { const o = tk[i++].o, l = a, r = te(); a = o === '+' ? e => l(e) + r(e) : e => l(e) - r(e); } return a; };
    const te = () => { let a = un(); while (is('*') || is('/')) { const o = tk[i++].o, l = a, r = un(); a = o === '*' ? e => l(e) * r(e) : e => l(e) / r(e); } return a; };
    const un = () => { if (is('-')) { i++; const a = un(); return e => -a(e); } if (is('+')) { i++; return un(); } return po(); };
    const po = () => { const a = at(); if (is('^')) { i++; const b = un(); return e => a(e) ** b(e); } return a; };
    const at = () => { const t = tk[i++]; if (!t) throw Error('Equação incompleta'); if (t.n !== undefined) return () => t.n; if (t.v) { vars.push(t.v); return e => e(t.v); } if (t.f) { const f = Object.hasOwn(FN, t.f) ? FN[t.f] : null; if (!f) throw Error('Função desconhecida: ' + t.f); if (!is('(')) throw Error('Falta "(" após ' + t.f); i++; const a = []; if (!is(')')) { a.push(ex()); while (is(';')) { i++; a.push(ex()); } } if (!is(')')) throw Error('Falta ")"'); i++; return e => f(...a.map(q => q(e))); } if (t.o === '(') { const a = ex(); if (!is(')')) throw Error('Falta ")"'); i++; return a; } throw Error('Sinal fora de lugar: ' + t.o); };
    if (!tk.length) throw Error('Equação vazia'); const f = ex(); if (i < tk.length) throw Error('Sobra texto no fim da equação'); return { f, vars };
  }
  return { T, TK, PADRAO, NORMA, roman, fit, predict, sens, search, extrap, micro, grauReg, precisao, fatores, grauFat, saneia, ALVES, pesoArea, alves, servidao, moran, dist, compile, basic, mean, sd, quant, corr, col, tP2, tInv2, fSf, fInv, normCdf, normSf, normInv, chiSf, ksCrit, ksCdf, shapiro, dwP };
})();
if (typeof module !== 'undefined') module.exports = Engine;
