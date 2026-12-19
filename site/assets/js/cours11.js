/* Cours 11 — Analyse de la covariance : simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;

  // ================================================================ Outils statistiques propres au cours
  // Valeur p d'une statistique F (queue supérieure)
  const fP = (F, d1, d2) => (F === Infinity ? 0 : !(F >= 0) ? NaN : S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * F)));
  const pTxt = p => (!Number.isFinite(p) ? '–' : p < 0.001 ? '&lt; 0.001' : fmt(p, 3));
  const pSPSS = p => (!Number.isFinite(p) ? '–' : p < 0.001 ? '&lt; 0.001' : fmt(p, 3));
  const Ftxt = F => (F === Infinity ? '∞' : fmt(F, 2));
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const SDY = Math.sqrt(5), SDZ = Math.sqrt(15); // mêmes paramètres que les figures des diapositives

  // Tire n paires (Y, Z) : corrélation r à l'intérieur du groupe
  function pairs(n, muY, muZ, sdY, sdZ, r) {
    const y = new Float64Array(n), z = new Float64Array(n), e = Math.sqrt(Math.max(0, 1 - r * r));
    for (let i = 0; i < n; i++) { const a = S.randn(), b = S.randn(); z[i] = muZ + sdZ * a; y[i] = muY + sdY * (r * a + e * b); }
    return { y, z };
  }

  // Sommes des carrés et des produits d'un groupe
  function sums(g) {
    const n = g.y.length, my = S.mean(g.y), mz = S.mean(g.z); let yy = 0, zz = 0, zy = 0;
    for (let i = 0; i < n; i++) { const a = g.y[i] - my, b = g.z[i] - mz; yy += a * a; zz += b * b; zy += a * b; }
    return { n, my, mz, yy, zz, zy, b: zy / zz };
  }

  // ANCOVA à un facteur (k groupes) et une covariable, et ANOVA correspondante
  function ancova(G) {
    const k = G.length, s = G.map(sums); let N = 0, Syy = 0, Szz = 0, Szy = 0, sy = 0, sz = 0;
    s.forEach((g, j) => { N += g.n; Syy += g.yy; Szz += g.zz; Szy += g.zy; sy += g.my * g.n; sz += g.mz * g.n; });
    const my = sy / N, mz = sz / N; let Tyy = 0, Tzz = 0, Tzy = 0;
    G.forEach(g => { for (let i = 0; i < g.y.length; i++) { const a = g.y[i] - my, b = g.z[i] - mz; Tyy += a * a; Tzz += b * b; Tzy += a * b; } });
    const bw = Szy / Szz, bt = Tzy / Tzz;               // pente commune intragroupe; pente du modèle nul
    const scrH1 = Math.max(0, Syy - Szy * Szy / Szz);    // erreur du modèle complet
    const scrH0 = Math.max(0, Tyy - Tzy * Tzy / Tzz);    // erreur du modèle nul (covariable seulement)
    const dfE = N - k - 1, mcr = scrH1 / dfE, scmA = Math.max(0, scrH0 - scrH1), scCV = Syy - scrH1;
    const FA = scrH1 > 1e-12 ? (scmA / (k - 1)) / mcr : Infinity, FCV = scrH1 > 1e-12 ? scCV / mcr : Infinity;
    // Pentes séparées (homogénéité des droites de régression)
    let scrSep = 0; s.forEach(g => { scrSep += g.yy - g.zy * g.zy / g.zz; });
    const dfSep = N - 2 * k, Fhom = ((scrH1 - scrSep) / (k - 1)) / (scrSep / dfSep);
    // ANOVA sans covariable
    const scmAnova = Tyy - Syy, dfAnova = N - k, mcrAnova = Syy / dfAnova, FAnova = (scmAnova / (k - 1)) / mcrAnova;
    const adj = s.map(g => g.my - bw * (g.mz - mz));
    const seAdj = s.map(g => Math.sqrt(mcr * (1 / g.n + (g.mz - mz) ** 2 / Szz)));
    return { k, N, s, my, mz, bw, bt, Szz, scrH0, scrH1, scmA, scCV, dfE, mcr, FA, pA: fP(FA, k - 1, dfE), FCV, pCV: fP(FCV, 1, dfE),
      scrSep, dfSep, Fhom, pHom: fP(Fhom, k - 1, dfSep), scmAnova, dfAnova, mcrAnova, FAnova, pAnova: fP(FAnova, k - 1, dfAnova), adj, seAdj, Tyy };
  }

  // Moindres carrés (équations normales, élimination de Gauss) : X tableau de lignes
  function ols(X, y) {
    const p = X[0].length, A = Array.from({ length: p }, () => new Float64Array(p + 1));
    for (let i = 0; i < X.length; i++) { const r = X[i]; for (let a = 0; a < p; a++) { A[a][p] += r[a] * y[i]; for (let b = 0; b < p; b++) A[a][b] += r[a] * r[b]; } }
    for (let c = 0; c < p; c++) {
      let piv = c; for (let r = c + 1; r < p; r++) if (Math.abs(A[r][c]) > Math.abs(A[piv][c])) piv = r;
      [A[c], A[piv]] = [A[piv], A[c]];
      for (let r = 0; r < p; r++) if (r !== c) { const f = A[r][c] / A[c][c]; for (let q = c; q <= p; q++) A[r][q] -= f * A[c][q]; }
    }
    const beta = A.map((row, i) => row[p] / row[i]); let sse = 0;
    for (let i = 0; i < X.length; i++) { let f = 0; for (let a = 0; a < p; a++) f += X[i][a] * beta[a]; sse += (y[i] - f) ** 2; }
    return { beta, sse };
  }

  // Intervalle de confiance à 95 % d'une moyenne
  const ci95 = a => { const m = S.mean(a), h = S.tInv(0.975, a.length - 1) * S.sd(a, m) / Math.sqrt(a.length); return [m - h, m + h, m]; };
  const range = (arrs, padFrac = 0.06) => {
    let lo = Infinity, hi = -Infinity; arrs.forEach(a => { for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v; } });
    const pad = (hi - lo || 1) * padFrac; return [lo - pad, hi + pad];
  };

  // ================================================================ Graphique à abscisse catégorielle
  class CatPlot extends Plot {
    constructor(o) { super(Object.assign({ x: [0.4, o.cats.length + 0.6] }, o)); }
    svg() {
      const s = super.svg(), o = this.o;
      // Remplace les graduations numériques de l'axe horizontal par les étiquettes des catégories
      const base = o.mt + this.ph;
      let ax = '';
      o.cats.forEach((c, i) => { const X = this.sx(i + 1).toFixed(1); ax += `<line class="ax" x1="${X}" x2="${X}" y1="${base}" y2="${base + 4}"/><text x="${X}" y="${base + 17}" text-anchor="middle">${c}</text>`; });
      return s.replace(/(<line class="ax" x1="[\d.]+" x2="[\d.]+" y1="[\d.]+" y2="[\d.]+"\/><text x="[\d.]+" y="[\d.]+" text-anchor="middle">[^<]*<\/text>)+/, () => ax);
    }
  }
  // Points dispersés horizontalement autour d'une catégorie
  function strip(p, j, vals, cls, jit) {
    const xs = [], ys = [];
    for (let i = 0; i < vals.length; i++) { xs.push(j + (jit[i] ?? 0)); ys.push(vals[i]); }
    p.dots(xs, ys, { cls, r: 3.4 });
  }
  // Intervalle vertical (moyenne ± IC)
  function vint(p, x, lo, hi, m, cls, tip) {
    const X = p.sx(x).toFixed(1);
    p.front.push(`<g${tip ? ` data-tip="${tip}"` : ''}><line class="st-${cls}" stroke-width="3" stroke-linecap="round" x1="${X}" x2="${X}" y1="${p.sy(lo).toFixed(1)}" y2="${p.sy(hi).toFixed(1)}"/><circle class="f-${cls}" cx="${X}" cy="${p.sy(m).toFixed(1)}" r="6.5" stroke="var(--surface)" stroke-width="2"/></g>`);
  }
  // Segment quelconque
  function seg(p, x1, y1, x2, y2, cls, opt = {}) {
    p[opt.layer || 'front'].push(`<line class="${cls}" x1="${p.sx(x1).toFixed(1)}" y1="${p.sy(y1).toFixed(1)}" x2="${p.sx(x2).toFixed(1)}" y2="${p.sy(y2).toFixed(1)}"${opt.w ? ` stroke-width="${opt.w}"` : ' stroke-width="1.4"'}${opt.dash ? ` stroke-dasharray="${opt.dash}"` : ''}${opt.op ? ` opacity="${opt.op}"` : ''}/>`);
  }
  // Repères pointillés de la moyenne d'un groupe (Z̄_j, Ȳ_j) vers les axes
  function guide(p, zx, yv, cls) {
    p.mid.push(`<path class="line st-${cls}" stroke-width="1.5" stroke-dasharray="5 4" d="M${p.sx(zx).toFixed(1)} ${p.sy(p.y0).toFixed(1)}V${p.sy(yv).toFixed(1)}H${p.sx(p.x0).toFixed(1)}"/>`);
    p.front.push(`<circle class="f-${cls}" cx="${p.sx(zx).toFixed(1)}" cy="${p.sy(yv).toFixed(1)}" r="5.5" stroke="var(--ink)" stroke-width="1.8"/>`);
  }
  const jitter = n => Array.from({ length: n }, () => (Math.random() - 0.5) * 0.36);
  const GCLS = ['s1', 's2', 's3'];

  // ---------------------------------------------------------------- Les quatre panneaux de l'ajustement
  function fourPanels(P, G, A, names, opt = {}) {
    const k = G.length, adjVals = G.map(g => Array.from(g.y, (v, i) => v - A.bw * (g.z[i] - A.mz)));
    const yr = range(G.map(g => g.y).concat(adjVals)), zr = range(G.map(g => g.z));
    const cats = names;
    // A : données brutes
    const pa = new CatPlot({ cats, y: yr, ylabel: 'Score au test (mots retenus)', ml: 56 });
    G.forEach((g, j) => { strip(pa, j + 1, g.y, 'f-' + GCLS[j], opt.jit[j]); const c = ci95(g.y); vint(pa, j + 1, c[0], c[1], c[2], 'ink', `Moyenne brute ${fmt(c[2], 2)}\nIC 95 % [${fmt(c[0], 2)}, ${fmt(c[1], 2)}]`); });
    pa.legend('ink', 'Moyenne ± IC à 95 %', 'ln').into(P[0]);
    // B : VD selon la covariable
    const pb = new Plot({ x: zr, y: yr, xlabel: 'QI (covariable)', ylabel: 'Score au test (mots retenus)', ml: 56 });
    G.forEach((g, j) => {
      const sj = A.s[j];
      const zlo = Math.min(...g.z), zhi = Math.max(...g.z);
      if (opt.lines === 'own') pb.curve(x => sj.my + sj.b * (x - sj.mz), { cls: 'st-' + GCLS[j], n: 2, from: zlo, to: zhi });
      else pb.curve(x => sj.my + A.bw * (x - sj.mz), { cls: 'st-' + GCLS[j], n: 2 });
      if (opt.quad && opt.quad[j]) pb.curve(opt.quad[j], { cls: 'st-' + GCLS[j], dash: true, n: 80, from: zlo, to: zhi });
      pb.dots(g.z, g.y, { cls: 'f-' + GCLS[j], r: 3 });
      guide(pb, sj.mz, sj.my, GCLS[j]);
    });
    pb.vline(A.mz, { cls: 'ref0', label: 'Z̄', dy: 12, anchor: 'start' });
    names.forEach((nm, j) => pb.legend(GCLS[j], nm));
    pb.legend('ink', opt.lines === 'own' ? 'Droite propre à chaque groupe' : 'Droites de l’ANCOVA (pente commune)', 'ln');
    if (opt.quad) pb.legend('ink', 'Ajustement quadratique', 'dash');
    pb.into(P[1]);
    // C : VD ajustée selon la covariable
    const pc = new Plot({ x: zr, y: yr, xlabel: 'QI (covariable)', ylabel: 'Score ajusté pour le QI', ml: 56 });
    G.forEach((g, j) => {
      const r = S.linreg(g.z, adjVals[j]);
      pc.curve(x => r.a + r.b * x, { cls: 'st-' + GCLS[j], n: 2, from: Math.min(...g.z), to: Math.max(...g.z) });
      pc.dots(g.z, adjVals[j], { cls: 'f-' + GCLS[j], r: 3 });
      guide(pc, A.s[j].mz, A.adj[j], GCLS[j]);
    });
    pc.vline(A.mz, { cls: 'ref0', label: 'Z̄', dy: 12, anchor: 'start' });
    names.forEach((nm, j) => pc.legend(GCLS[j], nm));
    pc.into(P[2]);
    // D : données ajustées
    const pd = new CatPlot({ cats, y: yr, ylabel: 'Score ajusté pour le QI', ml: 56 });
    G.forEach((g, j) => {
      strip(pd, j + 1, adjVals[j], 'f-' + GCLS[j], opt.jit[j]);
      const m = A.adj[j], h = S.tInv(0.975, A.dfE) * A.seAdj[j];
      vint(pd, j + 1, m - h, m + h, m, 'ink', `Moyenne ajustée ${fmt(m, 2)}\nIC 95 % [${fmt(m - h, 2)}, ${fmt(m + h, 2)}]`);
    });
    pd.legend('ink', 'Moyenne ajustée ± IC à 95 %', 'ln').into(P[3]);
    return adjVals;
  }
  const quadPanels = [['A', 'Données'], ['B', 'Relation entre le score et la covariable'], ['C', 'Score ajusté selon la covariable'], ['D', 'Données ajustées']];

  // ================================================================ 1. Ajustement pour une covariable
  demo('d-ajust', {
    controls: [
      { k: 'ma', label: 'Moyenne A', desc: 'score moyen, méthode A', min: 15, max: 40, step: 1, val: 20 },
      { k: 'mb', label: 'Moyenne B', desc: 'score moyen, méthode B', min: 15, max: 40, step: 1, val: 30 },
      { k: 'r', label: '<i>r</i>', desc: 'corrélation score–QI dans chaque groupe', min: 0, max: 1, step: 0.05, val: 0.7, dec: 2 },
      { k: 'dz', label: 'Écart de QI', desc: 'QI moyen de B moins celui de A', min: -20, max: 40, step: 1, val: 0 }
    ],
    button: 'Nouvel échantillon',
    panels: quadPanels,
    note: 'Données simulées : 25 personnes par méthode. Dans chaque groupe, le score (écart-type de 2.2) et le QI (écart-type de 3.9) suivent une loi normale bivariée de corrélation <i>r</i>. Les curseurs fixent les moyennes <em>brutes</em> des groupes. L’ajustement utilise la pente commune intragroupe.',
    draw(v, P, out) {
      const G = [pairs(25, v.ma, 100, SDY, SDZ, v.r), pairs(25, v.mb, 100 + v.dz, SDY, SDZ, v.r)], A = ancova(G);
      fourPanels(P, G, A, ['Méthode A', 'Méthode B'], { jit: [jitter(25), jitter(25)] });
      out.innerHTML = stat('Moyennes brutes A / B', fmt(A.s[0].my, 1) + ' / ' + fmt(A.s[1].my, 1)) +
        stat('Moyennes ajustées A / B', fmt(A.adj[0], 1) + ' / ' + fmt(A.adj[1], 1)) +
        stat('Pente commune <i>b</i><sub>w</sub>', fmt(A.bw, 3) + ' <small>mot par point de QI</small>') +
        stat('Écart-type d’erreur ANOVA → ANCOVA', fmt(Math.sqrt(A.mcrAnova), 2) + ' → ' + fmt(Math.sqrt(A.mcr), 2)) +
        stat(`ANOVA : <i>F</i>(1, ${A.dfAnova})`, Ftxt(A.FAnova) + ` <small>p ${A.pAnova < 0.001 ? '&lt; 0.001' : '= ' + fmt(A.pAnova, 3)}</small>`) +
        stat(`ANCOVA : <i>F</i>(1, ${A.dfE})`, Ftxt(A.FA) + ` <small>p ${A.pA < 0.001 ? '&lt; 0.001' : '= ' + fmt(A.pA, 3)}</small>`);
    }
  });
  document.getElementById('d-ajust')?.classList.add('quad');

  // ================================================================ 2. Sensibilité : ANOVA ou ANCOVA dans une expérience randomisée
  demo('d-sensib', {
    controls: [
      { k: 'd', label: 'Effet réel', desc: 'différence entre les méthodes, en écarts-types', min: 0, max: 1, step: 0.05, val: 0.5, dec: 2 },
      { k: 'r', label: '<i>r</i>', desc: 'corrélation VD–covariable', min: 0, max: 0.95, step: 0.05, val: 0.6, dec: 2 },
      { k: 'n', label: '<i>n</i>', desc: 'personnes par groupe', min: 5, max: 100, step: 1, val: 25, log: true }
    ],
    button: 'Refaire les 1000 expériences',
    panels: [['A', 'Distribution des valeurs p (1000 expériences)'], ['B', 'Puissance selon la corrélation VD–covariable']],
    note: 'Expériences simulées avec assignation aléatoire : la covariable a la même distribution dans les deux groupes. α = 0.05. Les courbes du panneau B sont une approximation fondée sur la loi <i>t</i>; les points sont les puissances simulées pour la valeur de <i>r</i> choisie.',
    draw(v, P, out) {
      const R = 1000, pv1 = new Float64Array(R), pv2 = new Float64Array(R); let rej1 = 0, rej2 = 0, sumD = 0;
      for (let k = 0; k < R; k++) {
        const G = [pairs(v.n, 0, 0, 1, 1, v.r), pairs(v.n, v.d, 0, 1, 1, v.r)], A = ancova(G);
        pv1[k] = A.pAnova; pv2[k] = A.pA; if (A.pAnova < 0.05) rej1++; if (A.pA < 0.05) rej2++; sumD += A.adj[1] - A.adj[0];
      }
      const h1 = S.hist(pv1, 0, 1, 20), h2 = S.hist(pv2, 0, 1, 20), ym = Math.max(h1.max, h2.max) * 1.12;
      new Plot({ x: [0, 1], y: [0, ym], xlabel: 'Valeur p de l’effet de la méthode', ylabel: 'Nombre d’expériences', ml: 56 })
        .bars(h1, { cls: 'f-s1', half: true, dec: 2, what: 'expériences' }).bars(h2, { cls: 'f-s2', half: true, dec: 2, what: 'expériences' })
        .vline(0.05, { cls: 'ref', label: 'α', anchor: 'start', dy: 12 })
        .legend('s1', 'ANOVA (sans covariable)').legend('s2', 'ANCOVA (avec covariable)').into(P[0]);
      const pow = (dfE, varE) => { const delta = v.d / Math.sqrt(varE * 2 / v.n), tc = S.tInv(0.975, dfE); return 1 - S.tCdf(tc - delta, dfE) + S.tCdf(-tc - delta, dfE); };
      const N = 2 * v.n, p = new Plot({ x: [0, 0.95], y: [0, 1.04], xlabel: 'Corrélation VD–covariable (r)', ylabel: 'Puissance', ml: 56 });
      p.curve(() => pow(N - 2, 1), { cls: 'st-s1', n: 2 }).curve(r => pow(N - 3, 1 - r * r), { cls: 'st-s2', n: 120 })
        .vline(v.r, { cls: 'ref0' }).dots([v.r], [rej1 / R], { cls: 'f-s1', r: 5 }).dots([v.r], [rej2 / R], { cls: 'f-s2', r: 5 })
        .legend('s1', 'ANOVA', 'ln').legend('s2', 'ANCOVA', 'ln').into(P[1]);
      out.innerHTML = stat('Puissance de l’ANOVA (simulée)', pct(rej1 / R)) + stat('Puissance de l’ANCOVA (simulée)', pct(rej2 / R)) +
        stat('Variance d’erreur relative, 1 − <i>r</i>²', fmt(1 - v.r * v.r, 2)) + stat('Différence ajustée moyenne', fmt(sumD / R, 3) + ' <small>(vraie : ' + fmt(v.d, 2) + ')</small>');
    }
  });

  // ================================================================ 3. Régression, centrage et score ajusté
  demo('d-centrage', {
    controls: [{ k: 'r', label: '<i>r</i>', desc: 'corrélation score–QI', min: 0, max: 1, step: 0.05, val: 0.7, dec: 2 }],
    button: 'Nouvel échantillon',
    panels: [['A', 'Régression du score sur le QI'], ['B', 'Variables centrées sur leur moyenne'], ['C', 'Score ajusté pour le QI']],
    note: 'Données simulées : un seul groupe de 25 personnes, score moyen de 30 (écart-type de 2.2), QI moyen de 100 (écart-type de 3.9).',
    draw(v, P, out) {
      const g = pairs(25, 30, 100, SDY, SDZ, v.r), s = sums(g), b0 = s.my - s.b * s.mz;
      const zc = Array.from(g.z, z => z - s.mz), yc = Array.from(g.y, y => y - s.my), adj = Array.from(g.y, (y, i) => y - s.b * (g.z[i] - s.mz));
      const yr = range([g.y, adj]), zr = range([g.z]), ycr = range([yc]), zcr = range([zc]);
      new Plot({ x: zr, y: yr, xlabel: 'QI', ylabel: 'Score (mots retenus)', ml: 56 })
        .curve(x => b0 + s.b * x, { cls: 'st-s1', n: 2 }).dots(g.z, g.y, { cls: 'f-s1', r: 3.4 })
        .legend('s1', 'Observations').legend('s1', 'Droite de régression Ŷ = b₀ + b₁Z', 'ln').into(P[0]);
      const pb = new Plot({ x: zcr, y: ycr, xlabel: 'QI centré (Z − Z̄)', ylabel: 'Score centré (Y − Ȳ)', ml: 56 });
      pb.vline(0, { cls: 'ref0' }); seg(pb, zcr[0], 0, zcr[1], 0, 'ref0', { layer: 'front' });
      pb.curve(x => s.b * x, { cls: 'st-s1', n: 2 }).dots(zc, yc, { cls: 'f-s1', r: 3.4 }).legend('s1', 'Droite : passe par (0, 0)', 'ln').into(P[1]);
      const pc = new Plot({ x: zr, y: yr, xlabel: 'QI', ylabel: 'Score ajusté, Y − b₁(Z − Z̄)', ml: 56 });
      for (let i = 0; i < 25; i++) seg(pc, g.z[i], s.my, g.z[i], adj[i], 'st-mute', { layer: 'mid' });
      pc.curve(() => s.my, { cls: 'st-s1', n: 2 }).dots(g.z, adj, { cls: 'f-s1', r: 3.4 })
        .legend('s1', 'Moyenne Ȳ', 'ln').legend('mute', 'Erreur ε (écart à Ȳ)', 'ln').into(P[2]);
      out.innerHTML = stat('Ordonnée à l’origine (panneau A), <i>b</i><sub>0</sub>', fmt(b0, 2)) + stat('Pente, <i>b</i><sub>1</sub>', fmt(s.b, 3)) +
        stat('Ordonnée à l’origine centrée (panneau B)', fmt(0, 2)) + stat('Moyenne Ȳ', fmt(s.my, 2)) +
        stat('Écart-type : score brut → ajusté', fmt(S.sd(g.y), 2) + ' → ' + fmt(S.sd(adj), 2));
    }
  });
  document.querySelector('#d-centrage .panels')?.classList.add('tri');

  // ================================================================ 4. Comparaison de modèles
  demo('d-modeles', {
    controls: [
      { k: 'ma', label: 'Moyenne A', min: 15, max: 40, step: 1, val: 20 },
      { k: 'mb', label: 'Moyenne B', min: 15, max: 40, step: 1, val: 30 },
      { k: 'r', label: '<i>r</i>', desc: 'corrélation score–QI', min: 0, max: 1, step: 0.05, val: 0.7, dec: 2 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Données'], ['B', 'Modèle nul : covariable seulement'], ['C', 'Modèle complet : covariable et facteur']],
    note: 'Données simulées : 25 personnes par méthode, même distribution du QI dans les deux groupes. Les segments verticaux sont les erreurs (résidus) de chaque modèle; leurs carrés additionnés donnent SCR.',
    draw(v, P, out) {
      const G = [pairs(25, v.ma, 100, SDY, SDZ, v.r), pairs(25, v.mb, 100, SDY, SDZ, v.r)], A = ancova(G);
      const yr = range(G.map(g => g.y)), zr = range(G.map(g => g.z)), names = ['Méthode A', 'Méthode B'], jit = [jitter(25), jitter(25)];
      const pa = new CatPlot({ cats: names, y: yr, ylabel: 'Score au test (mots retenus)', ml: 56 });
      G.forEach((g, j) => { strip(pa, j + 1, g.y, 'f-' + GCLS[j], jit[j]); const c = ci95(g.y); vint(pa, j + 1, c[0], c[1], c[2], 'ink'); });
      pa.legend('ink', 'Moyenne ± IC à 95 %', 'ln').into(P[0]);
      const h0 = z => A.my + A.bt * (z - A.mz);
      const pb = new Plot({ x: zr, y: yr, xlabel: 'QI (covariable)', ylabel: 'Score au test (mots retenus)', ml: 56 });
      G.forEach((g, j) => { for (let i = 0; i < g.y.length; i++) seg(pb, g.z[i], g.y[i], g.z[i], h0(g.z[i]), 'st-' + GCLS[j], { layer: 'mid', dash: '3 3', op: 0.8 }); pb.dots(g.z, g.y, { cls: 'f-' + GCLS[j], r: 3 }); });
      pb.curve(h0, { cls: 'st-ink', n: 2 }).legend('ink', 'Ŷ = μ + b(Z − Z̄), pente totale', 'ln').legend(GCLS[0], names[0]).legend(GCLS[1], names[1]).into(P[1]);
      const pc = new Plot({ x: zr, y: yr, xlabel: 'QI (covariable)', ylabel: 'Score au test (mots retenus)', ml: 56 });
      G.forEach((g, j) => {
        const f = z => A.adj[j] + A.bw * (z - A.mz);
        for (let i = 0; i < g.y.length; i++) seg(pc, g.z[i], g.y[i], g.z[i], f(g.z[i]), 'st-' + GCLS[j], { layer: 'mid', dash: '3 3', op: 0.8 });
        pc.dots(g.z, g.y, { cls: 'f-' + GCLS[j], r: 3 }); pc.curve(f, { cls: 'st-' + GCLS[j], n: 2 });
      });
      pc.legend(GCLS[0], 'Droite de A', 'ln').legend(GCLS[1], 'Droite de B (même pente)', 'ln').into(P[2]);
      out.innerHTML = stat('SCR<sub>H0</sub> (modèle nul)', fmt(A.scrH0, 1)) + stat('SCR<sub>H1</sub> (modèle complet)', fmt(A.scrH1, 1)) +
        stat('SCM<sub>A</sub> = SCR<sub>H0</sub> − SCR<sub>H1</sub>', fmt(A.scmA, 1)) +
        stat(`Effet de la méthode : <i>F</i>(1, ${A.dfE})`, Ftxt(A.FA) + ` <small>p ${A.pA < 0.001 ? '&lt; 0.001' : '= ' + fmt(A.pA, 3)}</small>`) +
        stat('Écart vertical entre les droites de B et de A', fmt(A.adj[1] - A.adj[0], 2)) + stat('Pente commune <i>b</i><sub>w</sub> / pente du modèle nul', fmt(A.bw, 3) + ' / ' + fmt(A.bt, 3));
    }
  });
  document.querySelector('#d-modeles .panels')?.classList.add('tri');

  // ================================================================ 5. Covariable mesurée avec erreur (groupes non équivalents)
  demo('d-fiabilite', {
    controls: [
      { k: 'rho', label: 'Fiabilité', desc: 'de la mesure de la covariable', min: 0.3, max: 1, step: 0.05, val: 0.6, dec: 2 },
      { k: 'delta', label: 'Écart entre les groupes', desc: 'sur la covariable réelle, en écarts-types', min: 0, max: 1.5, step: 0.05, val: 0.8, dec: 2 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 20, max: 150, step: 1, val: 50, log: true }
    ],
    button: 'Refaire les 800 études',
    panels: [['A', 'Une étude : VD selon la covariable mesurée'], ['B', 'Valeurs p de l’effet du groupe, ajusté (800 études)']],
    note: 'Données simulées. Deux groupes intacts (non assignés aléatoirement) diffèrent sur une variable réelle <i>T</i> qui influence la VD (pente de 0.7); le groupe n’a <b>aucun</b> effet sur la VD. On ne dispose que d’une mesure imparfaite de <i>T</i> : <i>Z</i> = <i>T</i> + erreur, de fiabilité choisie. α = 0.05.',
    draw(v, P, out) {
      const R = 800, pv = new Float64Array(R), eM = Math.sqrt((1 - v.rho) / v.rho), eY = Math.sqrt(1 - 0.49); let rej = 0, sumD = 0, last;
      const study = () => {
        const G = [0, 1].map(j => { const y = new Float64Array(v.n), z = new Float64Array(v.n); for (let i = 0; i < v.n; i++) { const t = j * v.delta + S.randn(); y[i] = 0.7 * t + eY * S.randn(); z[i] = t + eM * S.randn(); } return { y, z }; });
        return { G, A: ancova(G) };
      };
      for (let k = 0; k < R; k++) { last = study(); pv[k] = last.A.pA; if (last.A.pA < 0.05) rej++; sumD += last.A.adj[1] - last.A.adj[0]; }
      const { G, A } = last, yr = range(G.map(g => g.y)), zr = range(G.map(g => g.z));
      const pa = new Plot({ x: zr, y: yr, xlabel: 'Covariable mesurée Z (unités standardisées)', ylabel: 'VD (unités standardisées)', ml: 56 });
      G.forEach((g, j) => { pa.dots(g.z, g.y, { cls: 'f-' + GCLS[j], r: 2.8 }); pa.curve(z => A.adj[j] + A.bw * (z - A.mz), { cls: 'st-' + GCLS[j], n: 2 }); });
      pa.legend('s1', 'Groupe 1').legend('s2', 'Groupe 2').legend('ink', 'Droites de l’ANCOVA', 'ln').into(P[0]);
      const h = S.hist(pv, 0, 1, 20);
      new Plot({ x: [0, 1], y: [0, Math.max(h.max * 1.12, R / 20 * 1.6)], xlabel: 'Valeur p de l’effet du groupe (ajusté pour Z)', ylabel: 'Nombre d’études', ml: 56 })
        .bars(h, { cls: c => (c < 0.05 ? 'f-bad' : 'f-mute'), dec: 2, what: 'études' }).curve(() => R / 20, { cls: 'st-ink', dash: true, n: 2 })
        .legend('bad', 'p < 0.05 : faux positif').legend('mute', 'p ≥ 0.05').legend('ink', 'Distribution uniforme attendue', 'dash').into(P[1]);
      out.innerHTML = stat('Taux de rejet de H<sub>0</sub> (erreur de type I)', pct(rej / R)) + stat('Taux nominal', '5 %') +
        stat('Différence ajustée moyenne (vraie : 0)', fmt(sumD / R, 3)) + stat('Pente attendue de Z (vraie pente de T : 0.7)', fmt(0.7 * v.rho, 2) + ' <small>= 0.7 × fiabilité</small>');
    }
  });

  // ================================================================ 6. Postulats : linéarité et homogénéité des pentes
  demo('d-postulats', {
    controls: [
      { k: 'r', label: '<i>r</i>', desc: 'force de la relation VD–covariable', min: 0, max: 1, step: 0.05, val: 0.7, dec: 2 },
      { k: 'dz', label: 'Écart de QI', desc: 'QI moyen de B moins celui de A', min: 0, max: 20, step: 1, val: 0 }
    ],
    seg: { k: 'mode', val: 'ok', options: [['ok', 'Postulats respectés'], ['nonlin', 'Relation non linéaire'], ['opp', 'Pentes de sens opposés'], ['nulle', 'Aucune relation dans B']] },
    button: 'Nouvel échantillon',
    panels: quadPanels,
    note: 'Données simulées : 25 personnes par méthode, scores moyens de 20 (A) et de 30 (B) avant ajustement. Au panneau B, chaque groupe a sa propre droite de régression : c’est le graphique à produire pour vérifier les postulats.',
    draw(v, P, out) {
      const n = 25, mus = [20, 30], G = [], quad = v.mode === 'nonlin' ? [] : null;
      for (let j = 0; j < 2; j++) {
        const muZ = 100 + j * v.dz;
        if (v.mode === 'nonlin') {
          const y = new Float64Array(n), z = new Float64Array(n), e = Math.sqrt(Math.max(0.04, 1 - v.r * v.r));
          for (let i = 0; i < n; i++) { z[i] = muZ + SDZ * S.randn(); const u = (z[i] - 101) / SDZ; y[i] = mus[j] + SDY * (1.4 * v.r * (0.5 + 0.6 * u - 0.55 * u * u) + e * S.randn()); }
          G.push({ y, z });
        } else {
          const rj = j === 1 ? (v.mode === 'opp' ? -v.r : v.mode === 'nulle' ? 0 : v.r) : v.r;
          G.push(pairs(n, mus[j], muZ, SDY, SDZ, rj));
        }
      }
      const A = ancova(G);
      if (quad) G.forEach(g => { const X = Array.from(g.z, z => [1, z - 100, (z - 100) ** 2]), f = ols(X, Array.from(g.y)).beta; quad.push(x => f[0] + f[1] * (x - 100) + f[2] * (x - 100) ** 2); });
      fourPanels(P, G, A, ['Méthode A', 'Méthode B'], { jit: [jitter(n), jitter(n)], lines: 'own', quad });
      // Test de la composante quadratique (pentes séparées) : modèle + Z² contre modèle linéaire
      const X1 = [], X2 = [], Y = [];
      G.forEach((g, j) => { for (let i = 0; i < n; i++) { const zc = g.z[i] - A.mz; X1.push([1, j, zc, j * zc]); X2.push([1, j, zc, j * zc, zc * zc]); Y.push(g.y[i]); } });
      const s1 = ols(X1, Y).sse, s2 = ols(X2, Y).sse, dfq = 2 * n - 5, Fq = (s1 - s2) / (s2 / dfq);
      out.innerHTML = stat('Pentes A / B', fmt(A.s[0].b, 2) + ' / ' + fmt(A.s[1].b, 2)) + stat('Pente commune utilisée', fmt(A.bw, 2)) +
        stat(`Homogénéité des pentes : <i>F</i>(1, ${A.dfSep})`, fmt(A.Fhom, 2) + ` <small>p ${A.pHom < 0.001 ? '&lt; 0.001' : '= ' + fmt(A.pHom, 3)}</small>`) +
        stat(`Composante quadratique : <i>F</i>(1, ${dfq})`, fmt(Fq, 2) + ` <small>p ${fP(Fq, 1, dfq) < 0.001 ? '&lt; 0.001' : '= ' + fmt(fP(Fq, 1, dfq), 3)}</small>`) +
        stat('Écart-type d’erreur ANOVA → ANCOVA', fmt(Math.sqrt(A.mcrAnova), 2) + ' → ' + fmt(Math.sqrt(A.mcr), 2));
    }
  });
  document.getElementById('d-postulats')?.classList.add('quad');

  // ================================================================ 7. Atelier simulé : trois méthodes, sortie de type SPSS
  demo('d-atelier', {
    controls: [
      { k: 'eff', label: 'Effet de la méthode', desc: 'avantage de A sur C (B au milieu), en mots', min: 0, max: 6, step: 0.5, val: 3, dec: 1 },
      { k: 'r', label: '<i>r</i>', desc: 'corrélation score–QI', min: 0, max: 0.9, step: 0.05, val: 0.6, dec: 2 }
    ],
    seg: { k: 'mode', val: 'alea', options: [['alea', 'Assignation aléatoire'], ['biais', 'QI plus élevé dans le groupe A']] },
    button: 'Nouvel échantillon',
    panels: [['A', 'Score selon le QI, par groupe'], ['B', 'Moyennes brutes et moyennes ajustées']],
    body: '<div class="spss" style="padding:4px 20px 0"></div>',
    note: 'Jeu de données simulé, inspiré de l’atelier : 150 personnes (50 par méthode), QI de moyenne 100 et d’écart-type 15, score de moyenne 30 et d’écart-type 5 dans chaque groupe. Les tableaux reproduisent la présentation de la sortie SPSS (Analyse > Modèle linéaire général > Univarié).',
    draw(v, P, out, el) {
      const n = 50, k = 3, mus = [30 + v.eff / 2, 30, 30 - v.eff / 2], dz = v.mode === 'biais' ? [10, 0, 0] : [0, 0, 0], names = ['A', 'B', 'C'];
      const G = mus.map((m, j) => pairs(n, m + (v.mode === 'biais' ? 5 * v.r * dz[j] / 15 : 0), 100 + dz[j], 5, 15, v.r)), A = ancova(G);
      const yr = range(G.map(g => g.y)), zr = range(G.map(g => g.z));
      const pa = new Plot({ x: zr, y: yr, xlabel: 'QI', ylabel: 'Score (mots retenus)', ml: 56 });
      G.forEach((g, j) => { pa.dots(g.z, g.y, { cls: 'f-' + GCLS[j], r: 2.6 }); });
      G.forEach((g, j) => { const s = A.s[j]; pa.curve(x => s.my + s.b * (x - s.mz), { cls: 'st-' + GCLS[j], n: 2 }); });
      names.forEach((nm, j) => pa.legend(GCLS[j], 'Groupe ' + nm)); pa.legend('ink', 'Droite de chaque groupe', 'ln'); pa.into(P[0]);
      const allM = A.s.map(s => s.my).concat(A.adj), lo = Math.min(...allM) - 3, hi = Math.max(...allM) + 3;
      const pb = new CatPlot({ cats: names.map(x => 'Groupe ' + x), y: [lo, hi], ylabel: 'Score moyen (mots retenus)', ml: 56 });
      const tc = S.tInv(0.975, A.dfE);
      A.s.forEach((s, j) => {
        const hr = S.tInv(0.975, n - 1) * Math.sqrt(s.yy / (n - 1) / n);
        vint(pb, j + 1 - 0.14, s.my - hr, s.my + hr, s.my, 'mute', `Moyenne brute ${fmt(s.my, 2)}`);
        vint(pb, j + 1 + 0.14, A.adj[j] - tc * A.seAdj[j], A.adj[j] + tc * A.seAdj[j], A.adj[j], 's4', `Moyenne ajustée ${fmt(A.adj[j], 2)}`);
      });
      pb.legend('mute', 'Moyenne brute ± IC 95 %', 'ln').legend('s4', 'Moyenne ajustée ± IC 95 %', 'ln').into(P[1]);

      // Sortie de type SPSS : sommes des carrés de type III (codage des effets)
      const X = [], Y = [];
      G.forEach((g, j) => { const e = j === 0 ? [1, 0] : j === 1 ? [0, 1] : [-1, -1]; for (let i = 0; i < n; i++) { X.push([1, g.z[i], e[0], e[1]]); Y.push(g.y[i]); } });
      const full = ols(X, Y).sse, drop = cols => ols(X.map(r => r.filter((_, c) => !cols.includes(c))), Y).sse;
      const N = n * k, dfE = N - 4, mcr = full / dfE, my = S.mean(Y);
      let sst = 0, sstu = 0; Y.forEach(y => { sst += (y - my) ** 2; sstu += y * y; });
      const rows = [['Modèle corrigé', sst - full, 3], ['Constante', drop([0]) - full, 1], ['QI', drop([1]) - full, 1], ['Groupe', drop([2, 3]) - full, 2]];
      let t = '<div class="scroll-x"><table class="t spss-t"><caption>Tests des effets intersujets · Variable dépendante : Score</caption><tr><th>Source</th><th>Somme des carrés de type III</th><th>ddl</th><th>Carré moyen</th><th><i>F</i></th><th>Sig.</th><th>Êta-carré partiel</th></tr>';
      rows.forEach(([nm, ss, df]) => { const F = (ss / df) / mcr; t += `<tr><th>${nm}</th><td>${fmt(ss, 3)}</td><td>${df}</td><td>${fmt(ss / df, 3)}</td><td>${fmt(F, 3)}</td><td>${pSPSS(fP(F, df, dfE))}</td><td>${fmt(ss / (ss + full), 3)}</td></tr>`; });
      t += `<tr><th>Erreur</th><td>${fmt(full, 3)}</td><td>${dfE}</td><td>${fmt(mcr, 3)}</td><td></td><td></td><td></td></tr><tr><th>Total</th><td>${fmt(sstu, 3)}</td><td>${N}</td><td></td><td></td><td></td><td></td></tr><tr><th>Total corrigé</th><td>${fmt(sst, 3)}</td><td>${N - 1}</td><td></td><td></td><td></td><td></td></tr></table></div>`;
      t += `<div class="scroll-x"><table class="t spss-t"><caption>Estimations (moyennes marginales estimées) · Groupe</caption><tr><th>Groupe</th><th>Moyenne</th><th>Erreur std.</th><th>Borne inférieure IC 95 %</th><th>Borne supérieure IC 95 %</th></tr>`;
      A.adj.forEach((m, j) => { t += `<tr><th>${names[j]}</th><td>${fmt(m, 3)}<sup>a</sup></td><td>${fmt(A.seAdj[j], 3)}</td><td>${fmt(m - tc * A.seAdj[j], 3)}</td><td>${fmt(m + tc * A.seAdj[j], 3)}</td></tr>`; });
      t += `<tr><td colspan="5" class="small">a. Les covariables apparaissant dans le modèle sont évaluées à la valeur suivante : QI = ${fmt(A.mz, 2)}.</td></tr></table></div>`;
      const tb = S.tInv(1 - 0.05 / (2 * 3), A.dfE);
      t += `<div class="scroll-x"><table class="t spss-t"><caption>Comparaisons par paires · ajustement pour comparaisons multiples : Bonferroni</caption><tr><th>(I) Groupe</th><th>(J) Groupe</th><th>Différence moyenne (I − J)</th><th>Erreur std.</th><th>Sig.</th><th>IC 95 % de la différence</th></tr>`;
      [[0, 1], [0, 2], [1, 2]].forEach(([a, b]) => {
        const d = A.adj[a] - A.adj[b], se = Math.sqrt(A.mcr * (1 / n + 1 / n + (A.s[a].mz - A.s[b].mz) ** 2 / A.Szz)), tt = d / se, p = Math.min(1, 3 * S.tP2(tt, A.dfE));
        t += `<tr><th>${names[a]}</th><th>${names[b]}</th><td>${fmt(d, 3)}${p < 0.05 ? '*' : ''}</td><td>${fmt(se, 3)}</td><td>${pSPSS(p)}</td><td>[${fmt(d - tb * se, 3)}, ${fmt(d + tb * se, 3)}]</td></tr>`;
      });
      t += '<tr><td colspan="6" class="small">Basées sur les moyennes marginales estimées. * La différence moyenne est significative au niveau 0.05. Chaque comparaison est présentée une seule fois (SPSS affiche aussi les comparaisons inverses).</td></tr></table></div>';
      el.querySelector('.spss').innerHTML = t;
      out.innerHTML = stat('QI moyen A / B / C', A.s.map(s => fmt(s.mz, 1)).join(' / ')) + stat('Moyennes brutes A / B / C', A.s.map(s => fmt(s.my, 1)).join(' / ')) +
        stat('Moyennes ajustées A / B / C', A.adj.map(m => fmt(m, 1)).join(' / ')) +
        stat(`Homogénéité des pentes : <i>F</i>(2, ${A.dfSep})`, fmt(A.Fhom, 2) + ` <small>p ${A.pHom < 0.001 ? '&lt; 0.001' : '= ' + fmt(A.pHom, 3)}</small>`);
    }
  });
})();
