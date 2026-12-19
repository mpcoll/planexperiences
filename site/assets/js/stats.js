/* Fonctions statistiques utilisées par les simulations du site.
   Aucune dépendance externe. Exposé sous window.S. */
(function () {
  'use strict';
  const S = {};

  // ----- Nombres aléatoires -----
  let spare = null;
  S.randn = function () {
    if (spare !== null) { const v = spare; spare = null; return v; }
    let u, v, s;
    do { u = Math.random() * 2 - 1; v = Math.random() * 2 - 1; s = u * u + v * v; } while (s >= 1 || s === 0);
    const m = Math.sqrt(-2 * Math.log(s) / s);
    spare = v * m; return u * m;
  };
  S.rnorm = function (n, mu, sigma) {
    const a = new Float64Array(n);
    for (let i = 0; i < n; i++) a[i] = mu + sigma * S.randn();
    return a;
  };
  S.rexp = function (n, scale) {
    const a = new Float64Array(n);
    for (let i = 0; i < n; i++) a[i] = -scale * Math.log(1 - Math.random());
    return a;
  };
  S.shuffle = function (arr) {
    for (let i = arr.length - 1; i > 0; i--) { const j = Math.floor(Math.random() * (i + 1)); [arr[i], arr[j]] = [arr[j], arr[i]]; }
    return arr;
  };

  // ----- Statistiques descriptives -----
  S.mean = function (a) { let s = 0; for (let i = 0; i < a.length; i++) s += a[i]; return s / a.length; };
  S.variance = function (a, m) { // variance non biaisée (n - 1)
    if (a.length < 2) return NaN;
    if (m === undefined) m = S.mean(a);
    let s = 0; for (let i = 0; i < a.length; i++) { const d = a[i] - m; s += d * d; }
    return s / (a.length - 1);
  };
  S.sd = function (a, m) { return Math.sqrt(S.variance(a, m)); };
  S.corr = function (x, y) {
    const mx = S.mean(x), my = S.mean(y); let sxy = 0, sxx = 0, syy = 0;
    for (let i = 0; i < x.length; i++) { const a = x[i] - mx, b = y[i] - my; sxy += a * b; sxx += a * a; syy += b * b; }
    return sxy / Math.sqrt(sxx * syy);
  };
  S.linreg = function (x, y) { // y = a + b x
    const mx = S.mean(x), my = S.mean(y); let sxy = 0, sxx = 0;
    for (let i = 0; i < x.length; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; }
    const b = sxy / sxx; return { a: my - b * mx, b: b };
  };
  S.resid = function (x, y) { const r = S.linreg(x, y); return Array.from(y, (v, i) => v - (r.a + r.b * x[i])); };

  S.hist = function (vals, lo, hi, nb) {
    const counts = new Array(nb).fill(0), w = (hi - lo) / nb; let n = 0;
    for (let i = 0; i < vals.length; i++) {
      let k = Math.floor((vals[i] - lo) / w);
      if (k < 0 || k > nb) continue; if (k === nb) k = nb - 1;
      counts[k]++; n++;
    }
    return { counts, lo, hi, nb, w, n: vals.length, max: Math.max.apply(null, counts) };
  };

  // ----- Fonctions spéciales -----
  S.lgamma = function (x) {
    const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, t = x + 5.5; t -= (x + 0.5) * Math.log(t); let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += c[j] / ++y;
    return -t + Math.log(2.5066282746310005 * ser / x);
  };
  function betacf(a, b, x) {
    const FPMIN = 1e-300; let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= 300; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-14) break;
    }
    return h;
  }
  S.ibeta = function (a, b, x) { // bêta incomplète régularisée I_x(a, b)
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(S.lgamma(a + b) - S.lgamma(a) - S.lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  };

  // ----- Loi normale -----
  S.normPdf = function (x, mu = 0, sd = 1) { const z = (x - mu) / sd; return Math.exp(-0.5 * z * z) / (sd * 2.5066282746310002); };
  S.normCdf = function (x, mu = 0, sd = 1) {
    const z = (x - mu) / sd / Math.SQRT2, t = 1 / (1 + 0.3275911 * Math.abs(z));
    const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-z * z);
    return 0.5 * (1 + (z >= 0 ? y : -y));
  };
  S.normInv = function (p) { // Acklam
    const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    const b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
    const c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    const d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    const pl = 0.02425; let q, r;
    if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    if (p > 1 - pl) { q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  };

  // ----- Loi t de Student -----
  S.tPdf = function (t, df) { return Math.exp(S.lgamma((df + 1) / 2) - S.lgamma(df / 2) - 0.5 * Math.log(df * Math.PI) - (df + 1) / 2 * Math.log(1 + t * t / df)); };
  S.tCdf = function (t, df) { const p = 0.5 * S.ibeta(df / 2, 0.5, df / (df + t * t)); return t > 0 ? 1 - p : p; };
  S.tP2 = function (t, df) { return S.ibeta(df / 2, 0.5, df / (df + t * t)); }; // valeur p bilatérale
  const tInvCache = {};
  S.tInv = function (p, df) { // quantile, par bissection
    const key = p + '|' + df; if (key in tInvCache) return tInvCache[key];
    if (p < 0.5) return -S.tInv(1 - p, df);
    let lo = 0, hi = 10; while (S.tCdf(hi, df) < p) hi *= 2;
    for (let i = 0; i < 70; i++) { const mid = (lo + hi) / 2; if (S.tCdf(mid, df) < p) lo = mid; else hi = mid; }
    return (tInvCache[key] = (lo + hi) / 2);
  };

  // ----- Autres densités -----
  S.lognormPdf = function (x, mu = 0, s = 1) { return x <= 0 ? 0 : Math.exp(-((Math.log(x) - mu) ** 2) / (2 * s * s)) / (x * s * 2.5066282746310002); };
  S.expPdf = function (x, scale) { return x < 0 ? 0 : Math.exp(-x / scale) / scale; };

  // ----- Simulation d'expériences à deux groupes indépendants -----
  // Retourne, pour N expériences, la différence des moyennes (traitement - placebo)
  // et l'erreur standard estimée à partir de l'écart-type combiné.
  S.simTwoGroups = function (N, n, mu1, mu2, sigma) {
    const d = new Float64Array(N), se = new Float64Array(N);
    for (let k = 0; k < N; k++) {
      let s1 = 0, q1 = 0, s2 = 0, q2 = 0;
      for (let i = 0; i < n; i++) { const a = mu1 + sigma * S.randn(), b = mu2 + sigma * S.randn(); s1 += a; q1 += a * a; s2 += b; q2 += b * b; }
      const m1 = s1 / n, m2 = s2 / n;
      const v1 = (q1 - n * m1 * m1) / (n - 1), v2 = (q2 - n * m2 * m2) / (n - 1);
      d[k] = m2 - m1; se[k] = Math.sqrt((v1 + v2) / 2) * Math.sqrt(2 / n);
    }
    return { d, se };
  };
  S.simMeans = function (N, n, draw) { // draw(n) -> échantillon
    const m = new Float64Array(N), s = new Float64Array(N);
    for (let k = 0; k < N; k++) { const a = draw(n); m[k] = S.mean(a); s[k] = S.sd(a, m[k]); }
    return { m, s };
  };

  window.S = S;
})();
