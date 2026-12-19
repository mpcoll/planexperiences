/* Cours 4 — Plans complètement aléatoires I : simulations interactives.
   Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const fmtP = p => (p < 0.001 ? '&lt; 0.001' : fmt(p, 3));

  // ---------------------------------------------------------------- Lois F, bêta et F non centrale
  const lbeta = (a, b) => S.lgamma(a) + S.lgamma(b) - S.lgamma(a + b);
  const fCdf = (x, d1, d2) => (x <= 0 ? 0 : S.ibeta(d1 / 2, d2 / 2, d1 * x / (d1 * x + d2)));
  const fSf = (x, d1, d2) => (x <= 0 ? 1 : S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * x)));
  const fPdf = (x, d1, d2) => {
    if (x <= 0) return 0;
    return Math.exp(0.5 * d1 * Math.log(d1 / d2) + (0.5 * d1 - 1) * Math.log(x) - 0.5 * (d1 + d2) * Math.log(1 + d1 * x / d2) - lbeta(d1 / 2, d2 / 2));
  };
  const fInvCache = {};
  const fInv = (p, d1, d2) => { // quantile, par bissection
    const key = p + '|' + d1 + '|' + d2; if (key in fInvCache) return fInvCache[key];
    let lo = 0, hi = 10; while (fCdf(hi, d1, d2) < p && hi < 1e7) hi *= 2;
    for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (fCdf(m, d1, d2) < p) lo = m; else hi = m; }
    return (fInvCache[key] = (lo + hi) / 2);
  };
  const betaPdf = (x, a, b) => (x <= 0 || x >= 1 ? 0 : Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) - lbeta(a, b)));
  // P(F' > x) pour une loi F non centrale (mélange de Poisson de lois bêta)
  const ncfSf = (x, d1, d2, lam) => {
    const y = d1 * x / (d1 * x + d2), h = lam / 2;
    if (h < 1e-10) return 1 - S.ibeta(d1 / 2, d2 / 2, y);
    const mode = Math.floor(h), span = Math.ceil(8 * Math.sqrt(h) + 12);
    let cdf = 0;
    for (let j = Math.max(0, mode - span); j <= mode + span; j++) {
      const w = Math.exp(-h + j * Math.log(h) - S.lgamma(j + 1));
      if (w < 1e-14) continue;
      cdf += w * S.ibeta(d1 / 2 + j, d2 / 2, y);
    }
    return Math.max(0, Math.min(1, 1 - cdf));
  };
  const power = (k, N, f, alpha) => { const d1 = k - 1, d2 = N - k; return ncfSf(fInv(1 - alpha, d1, d2), d1, d2, f * f * N); };

  // ---------------------------------------------------------------- Données de groupes et ANOVA
  function genGroups(ns, mus, sds) {
    return ns.map((n, j) => {
      const y = S.rnorm(n, mus[j], sds[j]);
      const jit = Array.from({ length: n }, () => (Math.random() - 0.5) * 0.56);
      return { y, jit, m: S.mean(y) };
    });
  }
  function anova(G) {
    let N = 0, sum = 0; G.forEach(g => { N += g.y.length; for (const v of g.y) sum += v; });
    const k = G.length, gm = sum / N; let SCT = 0, SCM = 0, SCR = 0;
    G.forEach(g => { SCM += g.y.length * (g.m - gm) ** 2; for (const v of g.y) { SCT += (v - gm) ** 2; SCR += (v - g.m) ** 2; } });
    const dfM = k - 1, dfR = N - k, MCM = SCM / dfM, MCR = SCR / dfR, F = MCM / MCR;
    return { N, k, gm, SCT, SCM, SCR, dfM, dfR, MCM, MCR, F, p: fSf(F, dfM, dfR), eta2: SCM / SCT, omega2: (SCM - dfM * MCR) / (SCT + MCR) };
  }
  // ANOVA rapide à partir des moyennes et des sommes des carrés intragroupes
  function quickF(ms, ss, ns) {
    let N = 0, sum = 0; for (let j = 0; j < ms.length; j++) { N += ns[j]; sum += ns[j] * ms[j]; }
    const gm = sum / N; let SCM = 0, SCR = 0;
    for (let j = 0; j < ms.length; j++) { SCM += ns[j] * (ms[j] - gm) ** 2; SCR += ss[j]; }
    return { SCM, SCR, SCT: SCM + SCR, F: (SCM / (ms.length - 1)) / (SCR / (N - ms.length)), N };
  }
  function drawGroup(n, mu, sd) { let s = 0, q = 0; for (let i = 0; i < n; i++) { const v = mu + sd * S.randn(); s += v; q += v * v; } const m = s / n; return [m, Math.max(0, q - n * m * m)]; }

  // ---------------------------------------------------------------- Primitives graphiques supplémentaires
  const seg = (p, x1, y1, x2, y2, cls, w = 1.2, op = 1, layer = 'mid') => p[layer].push(`<line class="${cls}" x1="${p.sx(x1).toFixed(1)}" y1="${p.sy(y1).toFixed(1)}" x2="${p.sx(x2).toFixed(1)}" y2="${p.sy(y2).toFixed(1)}" stroke-width="${w}"${op < 1 ? ` opacity="${op}"` : ''} stroke-linecap="round"/>`);
  const hline = (p, y, cls = 'ref') => { if (y >= p.y0 && y <= p.y1) p.front.push(`<line class="${cls}" x1="${p.o.ml}" x2="${p.o.ml + p.pw}" y1="${p.sy(y).toFixed(1)}" y2="${p.sy(y).toFixed(1)}"/>`); return p; };
  const poly = (p, xs, ys, cls, dash) => { let d = ''; xs.forEach((x, i) => { d += (i ? 'L' : 'M') + p.sx(x).toFixed(1) + ' ' + p.sy(ys[i]).toFixed(1); }); p.front.push(`<path class="line ${cls}" d="${d}"${dash ? ' stroke-dasharray="6 4"' : ''}/>`); return p; };

  // Graphique des observations par groupe. mode : obs, total, model, resid
  function groupPlot(G, mode, yr, opt = {}) {
    const k = G.length, gm = anova(G).gm;
    const p = new Plot(Object.assign({ x: [0.5, k + 0.5], y: yr, xticks: k, xlabel: 'Groupe (niveau du facteur)', ylabel: opt.ylabel || 'Mesure', h: 260 }, opt));
    const r = G.reduce((a, g) => a + g.y.length, 0) > 160 ? 2.4 : 3.2, op = 0.55;
    G.forEach((g, j) => {
      const X = j + 1, xs = g.jit.map(t => X + t);
      if (mode === 'total') xs.forEach((x, i) => seg(p, x, g.y[i], x, gm, 'st-s3', 1, op));
      if (mode === 'model') xs.forEach(x => seg(p, x, g.m, x, gm, 'st-s1', 1, op));
      if (mode === 'resid') xs.forEach((x, i) => seg(p, x, g.y[i], x, g.m, 'st-s2', 1, op));
      if (mode !== 'model') p.dots(xs, g.y, { cls: mode === 'total' ? 'f-s3' : mode === 'resid' ? 'f-s2' : 'f-mute', r });
      if (mode === 'obs' || mode === 'resid') seg(p, X - 0.36, g.m, X + 0.36, g.m, 'st-ink', 3, 1, 'front');
      if (mode === 'model') seg(p, X - 0.36, g.m, X + 0.36, g.m, 'st-s1', 3, 1, 'front');
    });
    if (mode === 'total' || mode === 'model' || opt.gm) hline(p, gm);
    return p;
  }
  const yRange = (G, pad = 0.08) => { let lo = Infinity, hi = -Infinity; G.forEach(g => { for (const v of g.y) { if (v < lo) lo = v; if (v > hi) hi = v; } }); const d = (hi - lo) * pad || 1; return [lo - d, hi + d]; };

  // ---------------------------------------------------------------- 1. Comparaisons multiples
  demo('d-multcomp', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'nombre de niveaux', min: 2, max: 10, step: 1, val: 4 },
      { k: 'alpha', label: 'α', desc: 'seuil par comparaison', min: 0.01, max: 0.10, step: 0.01, val: 0.05, dec: 2 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 5, max: 50, step: 1, val: 20 }
    ],
    button: 'Relancer la simulation',
    panels: [['A', 'Probabilité d’au moins une erreur de type I'], ['B', 'Seuil corrigé de Bonferroni pour chaque comparaison']],
    note: 'Simulation : pour chaque nombre de niveaux, des centaines d’expériences où l’hypothèse nulle globale est vraie (toutes les moyennes sont égales) sont analysées par des tests <i>t</i> sur toutes les paires de groupes. Le résultat simulé varie légèrement d’une exécution à l’autre.',
    draw(v, P, out) {
      const ks = [2, 3, 4, 5, 6, 7, 8, 9, 10], R = Math.max(250, Math.floor(7e5 / (54 * v.n))), df = 2 * v.n - 2;
      const theo = [], simU = [], simB = [], bonf = [];
      for (const k of ks) {
        const m = k * (k - 1) / 2, tc = S.tInv(1 - v.alpha / 2, df), tb = S.tInv(1 - v.alpha / (2 * m), df);
        let anyU = 0, anyB = 0;
        const ms = new Float64Array(k), ss = new Float64Array(k);
        for (let r = 0; r < R; r++) {
          for (let j = 0; j < k; j++) { const g = drawGroup(v.n, 0, 1); ms[j] = g[0]; ss[j] = g[1]; }
          let maxT = 0;
          for (let a = 0; a < k; a++) for (let b = a + 1; b < k; b++) {
            const t = Math.abs(ms[a] - ms[b]) / Math.sqrt((ss[a] + ss[b]) / df * 2 / v.n); if (t > maxT) maxT = t;
          }
          if (maxT > tc) anyU++; if (maxT > tb) anyB++;
        }
        theo.push(1 - Math.pow(1 - v.alpha, m)); simU.push(anyU / R); simB.push(anyB / R); bonf.push(v.alpha / m);
      }
      const pa = new Plot({ x: [1.5, 10.5], y: [0, 1], xticks: 9, xlabel: 'Nombre de niveaux (k)', ylabel: 'Probabilité', mt: 14 });
      pa.vline(v.k, { cls: 'ref0' }); hline(pa, v.alpha, 'ref');
      poly(pa, ks, theo, 'st-s1').dots(ks, theo, { cls: 'f-s1', r: 3.5, tip: (x, y) => `k = ${x}\nFormule : ${fmt(y, 3)}` });
      pa.dots(ks, simU, { cls: 'f-s2', r: 4, tip: (x, y) => `k = ${x}\nSimulation sans correction : ${fmt(y, 3)}` });
      pa.dots(ks, simB, { cls: 'f-s3', r: 4, tip: (x, y) => `k = ${x}\nSimulation avec Bonferroni : ${fmt(y, 3)}` });
      pa.legend('s1', 'Formule 1 − (1 − α)<sup>m</sup>', 'ln').legend('s2', 'Simulation, sans correction').legend('s3', 'Simulation, Bonferroni').legend('ink', 'α', 'dash').into(P[0]);
      const pb = new Plot({ x: [1.5, 10.5], y: [0, v.alpha * 1.08], xticks: 9, xlabel: 'Nombre de niveaux (k)', ylabel: 'Seuil par comparaison', ml: 58, mt: 14 });
      pb.vline(v.k, { cls: 'ref0' });
      poly(pb, ks, bonf, 'st-s3').dots(ks, bonf, { cls: 'f-s3', r: 3.5, tip: (x, y) => `k = ${x}\nα corrigé : ${fmt(y, 4)}` });
      pb.legend('s3', 'α / m', 'ln').into(P[1]);
      const i = v.k - 2, m = v.k * (v.k - 1) / 2;
      out.innerHTML = stat('Comparaisons par paires, m = k(k − 1)/2', m) + stat('Formule 1 − (1 − α)<sup>m</sup>', fmt(theo[i], 3)) +
        stat('Simulation, sans correction', fmt(simU[i], 3)) + stat('Simulation, avec Bonferroni', fmt(simB[i], 3)) + stat('α de Bonferroni', fmt(bonf[i], 4));
    }
  });

  // ---------------------------------------------------------------- 2. Sources de variation
  demo('d-sources', {
    controls: [
      { k: 'e2', label: 'Effet groupe 2', desc: 'par rapport au groupe 1', min: -5, max: 5, step: 0.5, val: 1, dec: 1 },
      { k: 'e3', label: 'Effet groupe 3', desc: 'par rapport au groupe 1', min: -5, max: 5, step: 0.5, val: -1, dec: 1 },
      { k: 'e4', label: 'Effet groupe 4', desc: 'par rapport au groupe 1', min: -5, max: 5, step: 0.5, val: 0.5, dec: 1 },
      { k: 's', label: 'Erreur', desc: 'écart-type σ dans chaque groupe', min: 0.1, max: 5, step: 0.1, val: 1, dec: 1 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Observations'], ['B', 'Variation totale : écarts à la grande moyenne'], ['C', 'Variation du modèle : écarts des moyennes de groupe'], ['D', 'Variation résiduelle : écarts aux moyennes de groupe']],
    note: 'Données simulées : 4 groupes de 20 unités tirés de populations normales de même écart-type. Les quatre panneaux partagent la même échelle verticale.',
    draw(v, P, out) {
      const G = genGroups([20, 20, 20, 20], [0, v.e2, v.e3, v.e4], [v.s, v.s, v.s, v.s]), A = anova(G), yr = yRange(G);
      groupPlot(G, 'obs', yr).legend('mute', 'Observation').legend('ink', 'Moyenne du groupe', 'ln').into(P[0]);
      groupPlot(G, 'total', yr).legend('s3', 'Écart à la grande moyenne').legend('ink', 'Grande moyenne', 'dash').into(P[1]);
      groupPlot(G, 'model', yr).legend('s1', 'Moyenne du groupe − grande moyenne', 'ln').legend('ink', 'Grande moyenne', 'dash').into(P[2]);
      groupPlot(G, 'resid', yr).legend('s2', 'Observation − moyenne du groupe').legend('ink', 'Moyenne du groupe', 'ln').into(P[3]);
      out.innerHTML = stat('SCT', fmt(A.SCT, 2)) + stat('SCM', fmt(A.SCM, 2)) + stat('SCR', fmt(A.SCR, 2)) + stat('SCM + SCR', fmt(A.SCM + A.SCR, 2)) + stat('<i>R</i><sup>2</sup> = η<sup>2</sup> = SCM / SCT', fmt(A.eta2, 2));
    }
  });

  // ---------------------------------------------------------------- 3. Distribution d'échantillonnage de R² sous H0
  demo('d-r2null', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'nombre de groupes', min: 2, max: 8, step: 1, val: 3 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 2, max: 200, step: 1, val: 20, log: true }
    ],
    panels: [['A', 'Dernière expérience simulée (aucun effet réel)'], ['B', 'Distribution d’échantillonnage de R²']],
    note: 'Dans toutes les expériences simulées, l’hypothèse nulle est vraie : les k groupes proviennent de la même population normale (μ = 0, σ = 1). La courbe est la distribution théorique de <i>R</i><sup>2</sup> sous l’hypothèse nulle, une loi bêta de paramètres (k − 1)/2 et (N − k)/2.',
    draw(v, P, out) {
      const N = v.k * v.n, R = Math.max(400, Math.min(4000, Math.floor(1.2e6 / N)));
      const r2 = new Float64Array(R), ms = new Float64Array(v.k), ss = new Float64Array(v.k), ns = new Array(v.k).fill(v.n);
      for (let r = 0; r < R; r++) { for (let j = 0; j < v.k; j++) { const g = drawGroup(v.n, 0, 1); ms[j] = g[0]; ss[j] = g[1]; } const q = quickF(ms, ss, ns); r2[r] = q.SCM / q.SCT; }
      const G = genGroups(ns, new Array(v.k).fill(0), new Array(v.k).fill(1));
      groupPlot(G, 'obs', yRange(G), { gm: true }).legend('mute', 'Observation').legend('ink', 'Moyenne du groupe', 'ln').legend('ink', 'Grande moyenne', 'dash').into(P[0]);
      const sorted = Float64Array.from(r2).sort(), q95 = sorted[Math.floor(0.95 * R)], q995 = sorted[Math.floor(0.995 * R)];
      const xmax = Math.min(1, Math.max(0.1, q995 * 1.15)), h = S.hist(r2, 0, xmax, 50), a = (v.k - 1) / 2, b = (N - v.k) / 2;
      const ymax = Math.max(h.max / (R * h.w), betaPdf(Math.max(0.02 * xmax, a < 1 ? 0.03 * xmax : (a - 1) / (a + b - 2)), a, b)) * 1.12;
      const mean = S.mean(r2), theo = (v.k - 1) / (N - 1);
      new Plot({ x: [0, xmax], y: [0, ymax], xlabel: 'R² observé', ylabel: 'Densité', mt: 14 })
        .bars(h, { cls: 'f-s1', density: true, dec: 3, what: 'expériences' }).curve(x => betaPdf(x, a, b), { cls: 'st-ink', n: 300 })
        .vline(mean, { cls: 'ref' })
        .legend('s1', `${R} expériences simulées`).legend('ink', 'Distribution théorique', 'ln').legend('ink', 'Moyenne simulée', 'dash').into(P[1]);
      out.innerHTML = stat('<i>N</i> total', N) + stat('<i>R</i><sup>2</sup> moyen (simulation)', fmt(mean, 3)) + stat('<i>R</i><sup>2</sup> moyen attendu, (k − 1)/(N − 1)', fmt(theo, 3)) + stat('95 % des <i>R</i><sup>2</sup> sont sous', fmt(q95, 3));
    }
  });

  // ---------------------------------------------------------------- 4. La distribution F
  demo('d-fdist', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'nombre de niveaux', min: 2, max: 10, step: 1, val: 3 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 2, max: 100, step: 1, val: 10, log: true },
      { k: 'prop', label: 'Aire colorée', desc: 'proportion', min: 0.5, max: 0.99, step: 0.01, val: 0.95, dec: 2 }
    ],
    button: 'Simuler d’autres expériences',
    panels: [['', 'Distribution F sous l’hypothèse nulle et valeur critique']],
    note: 'L’histogramme montre la statistique <i>F</i> calculée dans des expériences simulées où l’hypothèse nulle est vraie; la courbe est la distribution théorique <i>F</i>(k − 1, N − k).',
    draw(v, P, out) {
      const d1 = v.k - 1, N = v.k * v.n, d2 = N - v.k, crit = fInv(v.prop, d1, d2);
      const R = Math.max(500, Math.min(4000, Math.floor(1.2e6 / N))), Fs = new Float64Array(R), ms = new Float64Array(v.k), ss = new Float64Array(v.k), ns = new Array(v.k).fill(v.n);
      for (let r = 0; r < R; r++) { for (let j = 0; j < v.k; j++) { const g = drawGroup(v.n, 0, 1); ms[j] = g[0]; ss[j] = g[1]; } Fs[r] = quickF(ms, ss, ns).F; }
      const xmax = Math.max(4, Math.min(16, Math.max(crit, fInv(0.99, d1, d2)) * 1.15));
      const h = S.hist(Fs, 0, xmax, 60);
      let ymax = 0; for (let x = xmax / 200; x <= xmax; x += xmax / 200) ymax = Math.max(ymax, fPdf(x, d1, d2));
      ymax = Math.min(Math.max(ymax, 0.3), 1.6) * 1.12;
      const above = Fs.reduce((a, f) => a + (f > crit), 0) / R;
      const pf = new Plot({ wide: true, x: [0, xmax], y: [0, ymax], xlabel: 'Valeur F', ylabel: 'Densité', mt: 18, xticks: 10 })
        .bars(h, { cls: 'f-mute', density: true, dec: 2, what: 'expériences' })
        .curve(x => fPdf(x, d1, d2), { to: crit, fill: 'f-s1', fillCls: 'wash2', n: 300 });
      pf.mid.push(pf.back.pop()); // aire colorée par-dessus l'histogramme
      pf.curve(x => fPdf(x, d1, d2), { cls: 'st-s1', n: 400 })
        .vline(crit, { cls: 'ref', label: '\u00a0\u00a0F critique = ' + fmt(crit, 2), anchor: 'start', dy: 12 })
        .legend('s1', `Distribution F(${d1}, ${d2})`, 'ln').legend('s1', `${fmt(100 * v.prop, 0)} % de l’aire sous la courbe`).legend('mute', `F de ${R} expériences simulées`).into(P[0]);
      out.innerHTML = stat('dl numérateur, k − 1', d1) + stat('dl dénominateur, N − k', d2) + stat(`Valeur critique (${fmt(100 * v.prop, 0)} %)`, fmt(crit, 2)) +
        stat('Moyenne théorique de F, dl<sub>dén</sub>/(dl<sub>dén</sub> − 2)', d2 > 2 ? fmt(d2 / (d2 - 2), 3) : 'non définie') + stat('F simulés au-delà de la valeur critique', pct(above));
    }
  });

  // ---------------------------------------------------------------- 5. ANOVA complète
  demo('d-anova', {
    controls: [
      { k: 'n1', label: '<i>n</i><sub>1</sub>', desc: 'groupe 1', min: 2, max: 100, step: 1, val: 20 },
      { k: 'n2', label: '<i>n</i><sub>2</sub>', desc: 'groupe 2', min: 2, max: 100, step: 1, val: 20 },
      { k: 'n3', label: '<i>n</i><sub>3</sub>', desc: 'groupe 3', min: 2, max: 100, step: 1, val: 20 },
      { k: 'n4', label: '<i>n</i><sub>4</sub>', desc: 'groupe 4', min: 2, max: 100, step: 1, val: 20 },
      { k: 'e2', label: 'Effet groupe 2', desc: 'vs groupe 1', min: -5, max: 5, step: 0.5, val: 1, dec: 1 },
      { k: 'e3', label: 'Effet groupe 3', desc: 'vs groupe 1', min: -5, max: 5, step: 0.5, val: 0, dec: 1 },
      { k: 'e4', label: 'Effet groupe 4', desc: 'vs groupe 1', min: -5, max: 5, step: 0.5, val: 0, dec: 1 },
      { k: 's', label: 'Erreur', desc: 'écart-type σ', min: 0.1, max: 5, step: 0.1, val: 1.5, dec: 1 }
    ],
    button: 'Refaire l’expérience',
    panels: [['A', 'Observations'], ['B', 'Valeur F observée dans la distribution F sous H₀']],
    body: '<div class="scroll-x" style="padding:0 20px"><table class="t aov" style="margin:6px 0 14px;font-size:15px"></table></div>',
    note: 'Données simulées à partir de populations normales de même écart-type. Le seuil α est fixé à 0.05.',
    draw(v, P, out, el) {
      const ns = [v.n1, v.n2, v.n3, v.n4], G = genGroups(ns, [0, v.e2, v.e3, v.e4], [v.s, v.s, v.s, v.s]), A = anova(G);
      groupPlot(G, 'obs', yRange(G), { gm: true }).legend('mute', 'Observation').legend('ink', 'Moyenne du groupe', 'ln').legend('ink', 'Grande moyenne', 'dash').into(P[0]);
      const crit = fInv(0.95, A.dfM, A.dfR), xmax = Math.max(6, crit * 1.6, Math.min(A.F * 1.12, 30));
      const pb = new Plot({ x: [0, xmax], y: [0, 0.85], xlabel: 'Valeur F', ylabel: 'Densité', mt: 18 })
        .curve(x => fPdf(x, A.dfM, A.dfR), { from: crit, fill: 'f-bad', fillCls: 'wash2', n: 200 })
        .curve(x => fPdf(x, A.dfM, A.dfR), { cls: 'st-s1', n: 300 });
      if (A.F <= xmax) pb.vline(A.F, { cls: 'ref', label: A.F > xmax * 0.7 ? 'F = ' + fmt(A.F, 2) + '\u00a0\u00a0' : '\u00a0\u00a0F = ' + fmt(A.F, 2), anchor: A.F > xmax * 0.7 ? 'end' : 'start', dy: 12 });
      else pb.text(xmax * 0.97, 0.75, `F = ${fmt(A.F, 1)} →`, { anchor: 'end' });
      pb.legend('s1', `F(${A.dfM}, ${A.dfR})`, 'ln').legend('bad', 'Région de rejet (5 %)').legend('ink', 'F observé', 'dash').into(P[1]);
      el.querySelector('.aov').innerHTML = `<tr><th>Source</th><th>Somme des carrés</th><th>dl</th><th>Moyenne des carrés</th><th>F</th><th>p</th></tr>
        <tr><th>Modèle (intergroupes)</th><td>${fmt(A.SCM, 2)}</td><td>${A.dfM}</td><td>${fmt(A.MCM, 2)}</td><td>${fmt(A.F, 2)}</td><td>${fmtP(A.p)}</td></tr>
        <tr><th>Résidus (intragroupes)</th><td>${fmt(A.SCR, 2)}</td><td>${A.dfR}</td><td>${fmt(A.MCR, 2)}</td><td></td><td></td></tr>
        <tr><th>Total</th><td>${fmt(A.SCT, 2)}</td><td>${A.N - 1}</td><td></td><td></td><td></td></tr>`;
      out.innerHTML = stat('F critique (α = 0.05)', fmt(crit, 2)) + stat('Décision', A.p < 0.05 ? 'H₀ rejetée' : 'H₀ non rejetée') + stat('η<sup>2</sup>', fmt(A.eta2, 3)) + stat('ω<sup>2</sup>', fmt(Math.abs(A.omega2) < 5e-4 ? 0 : A.omega2, 3));
    }
  });

  // ---------------------------------------------------------------- 6. Postulats : observations ou valeurs résiduelles
  demo('d-residus', {
    controls: [
      { k: 's', label: 'Erreur', desc: 'écart-type σ', min: 0.1, max: 5, step: 0.1, val: 0.5, dec: 1 },
      { k: 'het', label: 'Hétérogénéité', desc: '0 = variances égales', min: 0, max: 1, step: 0.25, val: 0, dec: 2 }
    ],
    seg: { k: 'mode', val: 'obs', options: [['obs', 'Observations brutes'], ['res', 'Valeurs résiduelles']] },
    button: 'Nouvel échantillon',
    panels: [['A', 'Distribution par groupe'], ['B', 'Figure quantile-quantile (Q-Q)']],
    note: 'Données simulées : moyennes de population 0, 5, −10 et 10. Avec de l’hétérogénéité, les écarts-types deviennent σ × (1, 1 + h, 1 + 2h, 1) et les tailles 40 × (1 + h, 1 + 2h, 1, 1).',
    draw(v, P, out) {
      const h = v.het, ns = [1 + h, 1 + 2 * h, 1, 1].map(x => Math.round(40 * x)), sds = [1, 1 + h, 1 + 2 * h, 1].map(x => x * v.s);
      const G0 = genGroups(ns, [0, 5, -10, 10], sds), res = v.mode === 'res';
      const G = res ? G0.map(g => ({ y: g.y.map(x => x - g.m), jit: g.jit, m: 0 })) : G0;
      const lab = res ? 'Valeur résiduelle' : 'Mesure';
      groupPlot(G, res ? 'resid' : 'obs', yRange(G), { ylabel: lab }).legend(res ? 's2' : 'mute', res ? 'Valeur résiduelle' : 'Observation').legend('ink', 'Moyenne du groupe', 'ln').into(P[0]);
      const all = Float64Array.from(G.flatMap(g => Array.from(g.y))).sort(), n = all.length, m = S.mean(all), sd = S.sd(all, m);
      const q = Array.from(all, (_, i) => S.normInv((i + 1 - 0.375) / (n + 0.25)));
      const yr = [all[0] - 0.08 * (all[n - 1] - all[0]), all[n - 1] + 0.08 * (all[n - 1] - all[0])];
      new Plot({ x: [-3.2, 3.2], y: yr, xlabel: 'Quantiles théoriques de la loi normale', ylabel: lab, h: 260 })
        .curve(z => m + sd * z, { cls: 'st-ink', dash: true, n: 2 }).dots(q, Array.from(all), { cls: res ? 'f-s2' : 'f-s1', r: 3 })
        .legend(res ? 's2' : 's1', res ? 'Valeurs résiduelles' : 'Observations').legend('ink', 'Distribution normale attendue', 'dash').into(P[1]);
      const sdsObs = G0.map(g => S.sd(g.y));
      out.innerHTML = stat('<i>N</i>', n) + stat('Écarts-types observés par groupe', sdsObs.map(x => fmt(x, 2)).join(' · ')) + stat('Plus grand / plus petit écart-type', fmt(Math.max(...sdsObs) / Math.min(...sdsObs), 2));
    }
  });

  // ---------------------------------------------------------------- 7. Hétéroscédasticité : F classique et Welch
  demo('d-hetero', {
    controls: [{ k: 'r', label: 'Rapport des écarts-types', desc: 'groupe 3 / groupes 1 et 2', min: 1, max: 4, step: 0.25, val: 2, dec: 2 }],
    seg: { k: 'plan', val: 'neg', options: [['egal', 'Tailles égales (20, 20, 20)'], ['pos', 'Grand groupe plus variable (10, 20, 40)'], ['neg', 'Petit groupe plus variable (40, 20, 10)']] },
    button: 'Relancer la simulation',
    panels: [['A', 'Valeurs p du test F classique'], ['B', 'Valeurs p de l’ANOVA de Welch']],
    note: 'Simulation de 3000 expériences à trois groupes où l’hypothèse nulle est vraie (μ₁ = μ₂ = μ₃) : seules les variances diffèrent. Si le test respecte son seuil, les valeurs <i>p</i> sont uniformes (ligne tiretée) et 5 % d’entre elles sont inférieures à 0.05.',
    draw(v, P, out) {
      const ns = { egal: [20, 20, 20], pos: [10, 20, 40], neg: [40, 20, 10] }[v.plan], sds = [1, 1, v.r], R = 3000, k = 3;
      const pF = new Float64Array(R), pW = new Float64Array(R), ms = [0, 0, 0], ss = [0, 0, 0];
      for (let r = 0; r < R; r++) {
        for (let j = 0; j < k; j++) { const g = drawGroup(ns[j], 0, sds[j]); ms[j] = g[0]; ss[j] = g[1]; }
        const q = quickF(ms, ss, ns); pF[r] = fSf(q.F, k - 1, q.N - k);
        let W = 0, Xw = 0; const w = ms.map((m, j) => ns[j] / (ss[j] / (ns[j] - 1)));
        w.forEach((wj, j) => { W += wj; Xw += wj * ms[j]; }); Xw /= W;
        let A = 0, L = 0; for (let j = 0; j < k; j++) { A += w[j] * (ms[j] - Xw) ** 2; L += (1 - w[j] / W) ** 2 / (ns[j] - 1); }
        const Fw = (A / (k - 1)) / (1 + 2 * (k - 2) / (k * k - 1) * L), df2 = (k * k - 1) / (3 * L);
        pW[r] = fSf(Fw, k - 1, df2);
      }
      const hF = S.hist(pF, 0, 1, 20), hW = S.hist(pW, 0, 1, 20), ytop = Math.max(2.2, Math.max(hF.max, hW.max) / (R * hF.w) * 1.1);
      const panel = (ps, cls, label) => {
        const h = S.hist(ps, 0, 1, 20), p = new Plot({ x: [0, 1], y: [0, ytop], xlabel: 'Valeur p', ylabel: 'Densité', mt: 14 });
        p.bars(h, { density: true, dec: 2, what: 'expériences', cls: c => (c < 0.05 ? 'f-bad' : cls) }); hline(p, 1);
        return p.legend(cls.slice(2), label).legend('bad', 'p &lt; 0.05').legend('ink', 'Distribution uniforme attendue', 'dash');
      };
      panel(pF, 'f-s1', 'F classique').into(P[0]); panel(pW, 'f-s3', 'Welch').into(P[1]);
      const rate = a => a.reduce((s, p) => s + (p < 0.05), 0) / R;
      out.innerHTML = stat('Taux d’erreur de type I, F classique', pct(rate(pF))) + stat('Taux d’erreur de type I, Welch', pct(rate(pW))) + stat('Taux nominal (α)', '5.0 %');
    }
  });

  // ---------------------------------------------------------------- 8. Analyse de puissance
  demo('d-puissance', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'nombre de groupes', min: 2, max: 8, step: 1, val: 4 },
      { k: 'f', label: '<i>f</i> de Cohen', desc: 'taille d’effet', min: 0.05, max: 0.8, step: 0.01, val: 0.25, dec: 2 },
      { k: 'N', label: '<i>N</i>', desc: 'taille totale de l’échantillon', min: 10, max: 500, step: 1, val: 100, log: true },
      { k: 'alpha', label: 'α', desc: 'seuil', min: 0.01, max: 0.10, step: 0.01, val: 0.05, dec: 2 }
    ],
    button: false,
    panels: [['A', 'Puissance selon la taille d’effet (N fixé)'], ['B', 'Puissance selon la taille d’échantillon (f fixé)']],
    note: 'Calcul exact avec la distribution <i>F</i> non centrale, de paramètre de non-centralité λ = f² × N (la convention de G*Power pour l’ANOVA à un facteur à effets fixes).',
    draw(v, P, out) {
      const N = Math.max(v.N, v.k + 2), pw = power(v.k, N, v.f, v.alpha);
      const fs = Array.from({ length: 61 }, (_, i) => 0.05 + 0.75 * i / 60), pf = fs.map(f => power(v.k, N, f, v.alpha));
      const pa = new Plot({ x: [0.05, 0.8], y: [0, 1], xlabel: 'Taille d’effet f', ylabel: 'Puissance (1 − β)', mt: 14 });
      hline(pa, 0.8, 'ref0'); poly(pa, fs, pf, 'st-s1').dots([v.f], [pw], { cls: 'f-s2', r: 5.5 });
      pa.legend('s1', `N = ${N}, k = ${v.k}`, 'ln').legend('s2', 'Plan actuel').legend('ink', 'Puissance de 0.80', 'dash').into(P[0]);
      const Ns = []; for (let i = 0; i <= 60; i++) Ns.push(Math.round((v.k + 2) * Math.pow(500 / (v.k + 2), i / 60)));
      const pn = Ns.map(n => power(v.k, n, v.f, v.alpha));
      const pb = new Plot({ x: [0, 500], y: [0, 1], xlabel: 'Taille totale de l’échantillon N', ylabel: 'Puissance (1 − β)', mt: 14 });
      hline(pb, 0.8, 'ref0'); poly(pb, Ns, pn, 'st-s1').dots([N], [pw], { cls: 'f-s2', r: 5.5 });
      pb.legend('s1', `f = ${fmt(v.f, 2)}, k = ${v.k}`, 'ln').legend('s2', 'Plan actuel').legend('ink', 'Puissance de 0.80', 'dash').into(P[1]);
      let lo = v.k + 1, hi = v.k + 2; while (power(v.k, hi, v.f, v.alpha) < 0.8 && hi < 20000) hi *= 2;
      while (hi - lo > 1) { const mid = Math.floor((lo + hi) / 2); if (power(v.k, mid, v.f, v.alpha) < 0.8) lo = mid; else hi = mid; }
      out.innerHTML = stat('Puissance', fmt(pw, 3)) + stat('λ = f² × N', fmt(v.f * v.f * N, 2)) + stat('dl', `${v.k - 1}, ${N - v.k}`) +
        stat('F critique', fmt(fInv(1 - v.alpha, v.k - 1, N - v.k), 2)) + stat('N total requis pour 0.80', hi >= 20000 ? '&gt; 20 000' : hi + ` <small>(≈ ${Math.ceil(hi / v.k)} par groupe)</small>`);
    }
  });

  // ---------------------------------------------------------------- 9. Modèle linéaire général : modèle nul et modèle complet
  demo('d-glm', {
    controls: [
      { k: 'e2', label: 'Effet groupe 2', desc: 'vs groupe 1', min: -5, max: 5, step: 0.5, val: 2, dec: 1 },
      { k: 'e3', label: 'Effet groupe 3', desc: 'vs groupe 1', min: -5, max: 5, step: 0.5, val: 1, dec: 1 },
      { k: 'e4', label: 'Effet groupe 4', desc: 'vs groupe 1', min: -5, max: 5, step: 0.5, val: 0, dec: 1 },
      { k: 's', label: 'Erreur', desc: 'écart-type σ', min: 0.1, max: 5, step: 0.1, val: 1, dec: 1 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Modèle nul : Y = β₀ + ε'], ['B', 'Modèle complet : Y = β₀ + β₁X₁ + β₂X₂ + β₃X₃ + ε']],
    note: 'Données simulées : 4 groupes de 20 unités. Le groupe 1 sert de référence (codage par variables muettes) : l’estimation de β<sub>0</sub> est sa moyenne et celle de chaque β<sub><i>j</i></sub> est l’écart entre la moyenne d’un groupe et celle du groupe 1.',
    draw(v, P, out) {
      const G = genGroups([20, 20, 20, 20], [0, v.e2, v.e3, v.e4], [v.s, v.s, v.s, v.s]), A = anova(G), yr = yRange(G);
      groupPlot(G, 'total', yr).legend('s3', 'Valeur résiduelle du modèle nul').legend('ink', 'Prédiction : grande moyenne', 'dash').into(P[0]);
      groupPlot(G, 'resid', yr).legend('s2', 'Valeur résiduelle du modèle complet').legend('ink', 'Prédiction : moyenne du groupe', 'ln').into(P[1]);
      const b = G.map((g, j) => (j ? g.m - G[0].m : g.m));
      out.innerHTML = stat('SC<sub>nul</sub> (dl = ' + (A.N - 1) + ')', fmt(A.SCT, 2)) + stat('SC<sub>complet</sub> (dl = ' + A.dfR + ')', fmt(A.SCR, 2)) +
        stat('F = [(SC<sub>nul</sub> − SC<sub>complet</sub>)/3] / [SC<sub>complet</sub>/' + A.dfR + ']', fmt(A.F, 2) + ` <small>p ${A.p < 0.001 ? '&lt; 0.001' : '= ' + fmt(A.p, 3)}</small>`) +
        stat('Estimations de β<sub>0</sub> · β<sub>1</sub> · β<sub>2</sub> · β<sub>3</sub>', b.map(x => fmt(x, 2)).join(' · '));
    }
  });
})();
