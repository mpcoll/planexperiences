/* Cours 2 — simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const pfmt = p => (p < 0.001 ? '&lt; 0.001' : fmt(p, 3));
  const sgn = v => (v > 0 ? '+' : '');

  // ================================================================ Outils statistiques propres à ce cours
  // Loi gamma (Marsaglia et Tsang) et khi-deux, pour simuler directement l'écart-type combiné
  function rgamma(a) {
    if (a < 1) return rgamma(a + 1) * Math.pow(Math.random(), 1 / a);
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      let x, v;
      do { x = S.randn(); v = 1 + c * x; } while (v <= 0);
      v = v * v * v; const u = Math.random();
      if (u < 1 - 0.0331 * x * x * x * x) return d * v;
      if (Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
    }
  }
  const rchisq = k => 2 * rgamma(k / 2);

  // Puissance exacte du test t bilatéral pour deux groupes indépendants (loi t non centrale),
  // obtenue par intégration numérique sur la loi de l'écart-type estimé.
  function powerT(d, n1, n2, alpha) {
    const df = n1 + n2 - 2; if (df < 1) return NaN;
    const delta = d * Math.sqrt(n1 * n2 / (n1 + n2)), c = S.tInv(1 - alpha / 2, df);
    const s = 1 / Math.sqrt(2 * df), lo = Math.max(1e-9, 1 - 10 * s), hi = 1 + 10 * s, m = 300, h = (hi - lo) / m;
    const k = df / 2, lc = -k * Math.LN2 - S.lgamma(k);
    let acc = 0;
    for (let i = 0; i <= m; i++) {
      const u = lo + i * h, v = df * u * u;
      const fu = Math.exp(lc + (k - 1) * Math.log(v) - v / 2) * 2 * df * u;
      const g = S.normCdf(delta - c * u) + S.normCdf(-delta - c * u);
      acc += (i === 0 || i === m ? 1 : i % 2 ? 4 : 2) * fu * g;
    }
    return Math.min(1, acc * h / 3);
  }
  // Taille d'échantillon par groupe pour atteindre une puissance donnée
  function nFor(d, pw, alpha) {
    if (!(Math.abs(d) > 0)) return Infinity;
    if (powerT(d, 2, 2, alpha) >= pw) return 2;
    let lo = 2, hi = 4;
    while (powerT(d, hi, hi, alpha) < pw) { lo = hi; hi *= 2; if (hi > 4e6) return Infinity; }
    while (hi - lo > 1) { const mid = Math.floor((lo + hi) / 2); if (powerT(d, mid, mid, alpha) >= pw) hi = mid; else lo = mid; }
    return hi;
  }
  // Plus petite taille d'effet détectable avec une puissance donnée
  function dFor(n, pw, alpha) {
    let lo = 0, hi = 1; while (powerT(hi, n, n, alpha) < pw) { hi *= 2; if (hi > 100) return NaN; }
    for (let i = 0; i < 40; i++) { const mid = (lo + hi) / 2; if (powerT(mid, n, n, alpha) >= pw) hi = mid; else lo = mid; }
    return hi;
  }
  // Tests t (Student et Welch) à partir de deux échantillons
  function moments(a) { let s = 0, q = 0; for (let i = 0; i < a.length; i++) { s += a[i]; q += a[i] * a[i]; } const m = s / a.length; return { n: a.length, m, v: (q - a.length * m * m) / (a.length - 1) }; }
  function ttest(a, b, welch) {
    const A = moments(a), B = moments(b), d = B.m - A.m;
    let se, df;
    if (welch) {
      const ua = A.v / A.n, ub = B.v / B.n; se = Math.sqrt(ua + ub);
      df = (ua + ub) * (ua + ub) / (ua * ua / (A.n - 1) + ub * ub / (B.n - 1));
    } else {
      df = A.n + B.n - 2; const sp2 = ((A.n - 1) * A.v + (B.n - 1) * B.v) / df; se = Math.sqrt(sp2 * (1 / A.n + 1 / B.n));
    }
    const t = d / se; return { d, se, df, t, p: S.tP2(t, df), A, B };
  }
  const quant = (sorted, q) => { const i = (sorted.length - 1) * q, lo = Math.floor(i), hi = Math.ceil(i); return sorted[lo] + (sorted[hi] - sorted[lo]) * (i - lo); };

  // ================================================================ Graphique par catégories (nuages de points, boîtes)
  function niceTicks(lo, hi, target) {
    const span = hi - lo, raw = span / target, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / mag, step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return { ticks: out, dec: Math.max(0, -Math.floor(Math.log10(step) + 1e-9)) };
  }
  // o : { cats:[{label, vals, cls}], yr:[lo,hi], ylabel, xlabel, pairs:[i,j], zero, box, wide, h }
  function catPlot(o) {
    const W = (o.wide ? Plot.wideW : Plot.baseW) || 440, H = o.h || 280, ml = 52, mr = 14, mt = 10, mb = 44;
    const pw = W - ml - mr, ph = H - mt - mb, [y0, y1] = o.yr, nc = o.cats.length, bw = pw / nc;
    const sy = v => mt + ph - (v - y0) / (y1 - y0) * ph, cxk = k => ml + bw * (k + 0.5);
    let g = '', back = '', mid = '', front = '';
    const yt = niceTicks(y0, y1, 5);
    for (const v of yt.ticks) { const Y = sy(v).toFixed(1); if (v > y0) g += `<line class="gr" x1="${ml}" x2="${ml + pw}" y1="${Y}" y2="${Y}"/>`; g += `<text x="${ml - 7}" y="${Y}" text-anchor="end" dy="0.32em">${v.toFixed(Math.min(yt.dec, 3))}</text>`; }
    g += `<line class="ax" x1="${ml}" x2="${ml + pw}" y1="${mt + ph}" y2="${mt + ph}"/>`;
    if (o.zero && y0 < 0 && y1 > 0) front += `<line class="ref" x1="${ml}" x2="${ml + pw}" y1="${sy(0).toFixed(1)}" y2="${sy(0).toFixed(1)}"/>`;
    const xs = o.cats.map((c, k) => Array.from(c.vals, (_, i) => cxk(k) + (o.pairs ? 0 : (((i * 0.618034) % 1) - 0.5) * Math.min(60, bw * 0.45))));
    if (o.pairs) {
      const [a, b] = o.pairs, A = o.cats[a].vals, B = o.cats[b].vals;
      for (let i = 0; i < A.length; i++) mid += `<line class="st-mute" stroke-width="1" x1="${cxk(a).toFixed(1)}" x2="${cxk(b).toFixed(1)}" y1="${sy(A[i]).toFixed(1)}" y2="${sy(B[i]).toFixed(1)}"/>`;
    }
    o.cats.forEach((c, k) => {
      const v = Array.from(c.vals).sort((p, q) => p - q), X = cxk(k), half = Math.min(34, bw * 0.3);
      if (o.box !== false && v.length >= 4) {
        const q1 = quant(v, 0.25), q2 = quant(v, 0.5), q3 = quant(v, 0.75), iqr = q3 - q1;
        const wl = v.find(x => x >= q1 - 1.5 * iqr), wh = [...v].reverse().find(x => x <= q3 + 1.5 * iqr);
        back += `<rect class="f-${c.cls} wash" x="${X - half}" y="${sy(q3).toFixed(1)}" width="${2 * half}" height="${Math.max(0.5, sy(q1) - sy(q3)).toFixed(1)}"/>`;
        back += `<rect class="st-${c.cls}" fill="none" stroke-width="1.5" x="${X - half}" y="${sy(q3).toFixed(1)}" width="${2 * half}" height="${Math.max(0.5, sy(q1) - sy(q3)).toFixed(1)}"/>`;
        back += `<line class="st-${c.cls}" stroke-width="1.5" x1="${X}" x2="${X}" y1="${sy(q3).toFixed(1)}" y2="${sy(wh).toFixed(1)}"/><line class="st-${c.cls}" stroke-width="1.5" x1="${X}" x2="${X}" y1="${sy(q1).toFixed(1)}" y2="${sy(wl).toFixed(1)}"/>`;
        back += `<line class="st-${c.cls}" stroke-width="2.5" x1="${X - half}" x2="${X + half}" y1="${sy(q2).toFixed(1)}" y2="${sy(q2).toFixed(1)}"/>`;
      }
      const lim = Math.min(c.vals.length, 400);
      for (let i = 0; i < lim; i++) front += `<circle class="dot f-${c.cls}" fill-opacity="0.75" cx="${xs[k][i].toFixed(1)}" cy="${sy(c.vals[i]).toFixed(1)}" r="${o.r || 3.6}"/>`;
      const m = S.mean(c.vals);
      front += `<path d="M${X + half + 4} ${sy(m).toFixed(1)}l9 -5v10z" class="f-ink" data-tip="Moyenne : ${fmt(m, 2)}"/>`;
      g += `<text x="${X}" y="${mt + ph + 17}" text-anchor="middle">${c.label}</text>`;
    });
    if (o.ylabel) g += `<text class="lbl" transform="translate(12 ${mt + ph / 2}) rotate(-90)" text-anchor="middle">${o.ylabel}</text>`;
    if (o.xlabel) g += `<text class="lbl" x="${ml + pw / 2}" y="${H - 6}" text-anchor="middle">${o.xlabel}</text>`;
    const clip = 'k' + Math.random().toString(36).slice(2, 8);
    const svg = `<svg class="pl" viewBox="0 0 ${W} ${H}" role="img" aria-label="${o.aria || 'Distribution des observations par groupe'}"><defs><clipPath id="${clip}"><rect x="${ml}" y="0" width="${pw}" height="${mt + ph}"/></clipPath></defs>${g}<g clip-path="url(#${clip})">${back}${mid}${front}</g></svg>`;
    const leg = (o.legend || []);
    return { into(panel) { panel.querySelector('.svg').innerHTML = svg; panel.querySelector('.legend').innerHTML = leg.map(l => `<span><i class="${l[2] || ''} bg-${l[0]}"></i><span>${l[1]}</span></span>`).join(''); } };
  }
  const range = (arrs, pad = 0.08) => { let lo = Infinity, hi = -Infinity; for (const a of arrs) for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v; } const p = (hi - lo || 1) * pad; return [lo - p, hi + p]; };

  // ================================================================ 1. Puissance statistique
  demo('d-puiss', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 2, max: 5000, step: 1, val: 20, log: true },
      { k: 'd', label: '<i>d</i>', desc: 'taille d’effet réelle', min: -2, max: 2, step: 0.05, val: 0.4, dec: 2 },
      { k: 'alpha', label: 'α', desc: 'seuil', min: 0.01, max: 0.3, step: 0.01, val: 0.05, dec: 2 }
    ],
    button: 'Répéter les 5000 expériences',
    panels: [['A', 'Différences observées dans 5000 expériences simulées'], ['B', 'Puissance selon la taille de l’échantillon']],
    note: 'Chaque expérience compare deux groupes de <i>n</i> observations tirées de populations normales d’écart-type σ = 1; la différence entre les moyennes est donc directement exprimée en unités de <i>d</i>. Les décisions sont prises avec un test <i>t</i> bilatéral. Dans le panneau A, la couleur des barres est approximative (elle suppose un écart-type estimé égal à σ); les pourcentages sont calculés expérience par expérience.',
    draw(v, P, out) {
      const N = 5000, n = v.n, df = 2 * n - 2, se = Math.sqrt(2 / n), tc = S.tInv(1 - v.alpha / 2, df), crit = tc * se;
      const diff = new Float64Array(N); let rej = 0, sumAbs = 0, wrong = 0;
      for (let i = 0; i < N; i++) {
        const dd = v.d + se * S.randn(), sp = Math.sqrt(rchisq(df) / df); diff[i] = dd;
        if (Math.abs(dd / (sp * se)) > tc) { rej++; sumAbs += Math.abs(dd); if (v.d !== 0 && Math.sign(dd) !== Math.sign(v.d)) wrong++; }
      }
      const lim = Math.max(Math.abs(v.d) + 4.5 * se, crit * 1.6), h = S.hist(diff, -lim, lim, 70);
      const zero = v.d === 0;
      const pA = new Plot({ mt: 20, x: [-lim, lim], y: [0, h.max * 1.15], xlabel: 'Différence observée (en unités d’écart-type, σ)', ylabel: 'Fréquence' })
        .bars(h, { cls: c => (Math.abs(c) > crit ? (zero ? 'f-bad' : 'f-s3') : (zero ? 'f-mute' : 'f-bad')), dec: 2, what: 'expériences' })
        .vline(-crit).vline(crit).vline(0, { cls: 'ref0' });
      if (!zero) pA.vline(v.d, { cls: 'ref', style: 'stroke:var(--ink);stroke-width:2.5', label: 'effet réel' });
      if (zero) pA.legend('mute', 'Non-rejet (décision correcte)').legend('bad', 'Rejet : erreur de type I');
      else pA.legend('s3', 'Rejet de H₀ (décision correcte)').legend('bad', 'Non-rejet : erreur de type II');
      pA.legend('ink', 'Seuils de rejet', 'dash').into(P[0]);

      const exact = powerT(v.d, n, n, v.alpha), n90 = zero ? 60 : nFor(v.d, 0.9, v.alpha);
      const xmax = Math.min(5000, Math.max(30, Math.ceil(Math.max(n * 1.4, (Number.isFinite(n90) ? n90 : 5000) * 1.3))));
      const pB = new Plot({ x: [2, xmax], y: [0, 1.02], xlabel: '<tspan font-style="italic">n</tspan> par groupe', ylabel: 'Puissance (1 − β)' });
      pB.curve(() => 0.8, { cls: 'st-mute', dash: true, n: 2 }).curve(() => 0.9, { cls: 'st-mute', dash: true, n: 2 })
        .curve(x => powerT(v.d, Math.max(2, x), Math.max(2, x), v.alpha), { cls: 'st-s1', n: 120 })
        .dots([n], [exact], { cls: 'f-s1', r: 5.5, tip: () => `n = ${n}\npuissance = ${fmt(exact, 3)}` });
      pB.text(xmax, 0.8, '80 %', { anchor: 'end', dy: -4 }).text(xmax, 0.9, '90 %', { anchor: 'end', dy: -4 });
      pB.legend('s1', `Puissance pour d = ${fmt(v.d, 2)} et α = ${fmt(v.alpha, 2)}`, 'ln').legend('s1', 'Plan actuel').into(P[1]);

      out.innerHTML = zero
        ? stat('Rejets de H<sub>0</sub> (simulation)', pct(rej / N)) + stat('Ces rejets sont des…', 'erreurs de type I') + stat('Puissance', 'non définie <small>(aucun effet réel)</small>')
        : stat('Puissance simulée (rejets de H<sub>0</sub>)', pct(rej / N)) + stat('Puissance exacte, 1 − β', pct(exact)) + stat('Erreurs de type II, β', pct(1 - exact)) +
          stat('Effet moyen observé lorsque significatif', rej ? fmt(sumAbs / rej, 2) + ' <small>(réel : ' + fmt(Math.abs(v.d), 2) + ')</small>' : '–') +
          stat('Rejets de signe opposé (type S)', rej ? pct(wrong / rej) : '–');
    }
  });

  // ================================================================ 2. Calculateur de puissance
  (function () {
    const modes = { n: 'n', d: 'd', p: 'pw' };
    demo('d-calc', {
      controls: [
        { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 2, max: 5000, step: 1, val: 64, log: true },
        { k: 'd', label: '<i>d</i>', desc: 'taille d’effet', min: 0.05, max: 2, step: 0.01, val: 0.5, dec: 2 },
        { k: 'pw', label: '1 − β', desc: 'puissance visée', min: 0.5, max: 0.99, step: 0.01, val: 0.8, dec: 2 },
        { k: 'alpha', label: 'α', desc: 'seuil', min: 0.005, max: 0.2, step: 0.005, val: 0.05, dec: 3 }
      ],
      seg: { k: 'mode', val: 'n', options: [['n', 'Calculer <i>n</i>'], ['d', 'Calculer <i>d</i> minimal'], ['p', 'Calculer la puissance']] },
      button: false,
      panels: [['A', 'Différence observée sous H<sub>0</sub> et sous H<sub>1</sub>'], ['B', 'Taille d’échantillon requise selon la taille d’effet']],
      note: 'Calculs exacts pour un test <i>t</i> bilatéral comparant deux groupes indépendants de même taille, avec des variances égales. Le paramètre calculé est masqué des curseurs.',
      draw(v, P, out, el) {
        el.querySelectorAll('.ctl').forEach(c => { c.style.display = c.querySelector('input').dataset.k === modes[v.mode] ? 'none' : ''; });
        let n = v.n, d = v.d, pw;
        if (v.mode === 'n') { n = nFor(d, v.pw, v.alpha); pw = powerT(d, n, n, v.alpha); }
        else if (v.mode === 'd') { d = dFor(n, v.pw, v.alpha); pw = v.pw; }
        else pw = powerT(d, n, n, v.alpha);
        const df = 2 * n - 2, se = Math.sqrt(2 / n), crit = S.tInv(1 - v.alpha / 2, df) * se;
        const f0 = x => S.tPdf(x / se, df) / se, f1 = x => S.normPdf(x, d, se);
        const lo = Math.min(-4 * se, d - 4 * se), hi = Math.max(4 * se, d + 4 * se);
        new Plot({ mt: 20, x: [lo, hi], y: [0, f0(0) * 1.2], xlabel: 'Différence observée (unités de σ)', ylabel: 'Densité' })
          .curve(f1, { from: crit, to: hi, fill: 'f-s3', fillCls: 'wash2' }).curve(f1, { from: -crit, to: crit, fill: 'f-bad', fillCls: 'wash2' })
          .curve(f0, { cls: 'st-ink', n: 300 }).curve(f1, { cls: 'st-s1', n: 300 }).vline(-crit).vline(crit, { label: 'seuil' })
          .legend('ink', 'Sous H₀ (aucun effet)', 'ln').legend('s1', `Sous H₁ (d = ${fmt(d, 2)})`, 'ln').legend('s3', 'Puissance (1 − β)').legend('bad', 'Erreur de type II (β)').into(P[0]);
        const target = v.mode === 'p' ? pw : v.pw, ds = [], nsA = [];
        for (let x = 0.2; x <= 1.5001; x += 0.05) { ds.push(x); nsA.push(nFor(x, target, v.alpha)); }
        const ymax = Math.max(...nsA.filter(Number.isFinite)) * 1.08;
        const pB = new Plot({ x: [0.2, 1.5], y: [0, ymax], xlabel: 'Taille d’effet, <tspan font-style="italic">d</tspan>', ylabel: '<tspan font-style="italic">n</tspan> par groupe', ml: 58 });
        pB.curve(x => nFor(x, target, v.alpha), { cls: 'st-s1', n: 80 }).dots(ds, nsA, { cls: 'f-s1', r: 3, tip: (x, y) => `d = ${fmt(x, 2)}\nn = ${y} par groupe` });
        if (d >= 0.2 && d <= 1.5 && n <= ymax) pB.dots([d], [n], { cls: 'f-s2', r: 6 });
        pB.legend('s1', `Puissance ${pct(target, 0)}, α = ${fmt(v.alpha, 3)}`, 'ln').legend('s2', 'Plan actuel').into(P[1]);
        const big = (l, val) => `<div class="stat" style="flex-basis:220px"><div class="l">${l}</div><div class="v" style="font-size:26px">${val}</div></div>`;
        out.innerHTML = (v.mode === 'n' ? big('Taille d’échantillon requise', (Number.isFinite(n) ? n : '> 4 000 000') + ' <small>par groupe (' + (2 * n) + ' au total)</small>')
          : v.mode === 'd' ? big('Plus petite taille d’effet détectable', '<i>d</i> = ' + fmt(d, 2))
            : big('Puissance du plan', pct(pw))) +
          stat('<i>n</i> par groupe', n) + stat('<i>d</i>', fmt(d, 2)) + stat('Puissance', pct(pw)) + stat('Degrés de liberté', df);
      }
    });
  })();

  // ================================================================ 3. Précision et taille d'échantillon
  demo('d-prec', {
    controls: [
      { k: 'sd', label: 'σ', desc: 'écart-type attendu', min: 1, max: 50, step: 1, val: 20 },
      { k: 'ic', label: 'Niveau de confiance', min: 0.8, max: 0.99, step: 0.01, val: 0.95, fmt: x => fmt(100 * x, 0) + ' %' },
      { k: 'w', label: 'Largeur visée', desc: 'de l’IC (mêmes unités que σ)', min: 1, max: 40, step: 0.5, val: 5, dec: 1 }
    ],
    button: false,
    panels: [['A', 'Largeur de l’intervalle de confiance de la différence'], ['B', 'Puissance pour un effet de 0.5 σ (α = 1 − niveau de confiance)']],
    note: 'Deux groupes de même taille <i>n</i>, écart-type σ dans chaque groupe. Les intervalles sont centrés sur 0 pour faciliter la comparaison des largeurs. La ligne orange correspond à la taille d’échantillon qui donne la largeur visée.',
    draw(v, P, out) {
      const a = 1 - v.ic, width = n => 2 * S.tInv(1 - a / 2, 2 * n - 2) * v.sd * Math.sqrt(2 / n);
      let nw = 2; if (width(2) > v.w) { let lo = 2, hi = 4; while (width(hi) > v.w) { lo = hi; hi *= 2; } while (hi - lo > 1) { const m = Math.floor((lo + hi) / 2); if (width(m) <= v.w) hi = m; else lo = m; } nw = hi; }
      const ns = [5, 20, 50, 75, 100, 200, 500, 1000].filter(n => n !== nw); ns.push(nw); ns.sort((x, y) => x - y);
      const half = Math.max(...ns.map(width)) / 2;
      const pA = new Plot({ x: [-half * 1.05, half * 1.05], y: [-0.6, ns.length - 0.2], yaxis: false, ml: 14, h: 330, xlabel: 'Différence entre les moyennes (unités de la mesure)' });
      const pB = new Plot({ x: [0, 1], y: [-0.6, ns.length - 0.2], yaxis: false, ml: 14, h: 330, xlabel: 'Puissance (1 − β)', xticks: 5 });
      ns.forEach((n, i) => {
        const w = width(n), cls = n === nw ? 's2' : 's1', pw = powerT(0.5, n, n, a);
        pA.interval(-w / 2, w / 2, 0, i, cls, `n = ${n} par groupe\nlargeur = ${fmt(w, 2)}`).text(-half * 1.02, i + 0.28, `n = ${n} · largeur ${fmt(w, w < 10 ? 2 : 1)}`, { anchor: 'start' });
        pB.dots([pw], [i], { cls: 'f-' + cls, r: 5, tip: () => `n = ${n}\npuissance = ${fmt(pw, 3)}` }).text(0.02, i + 0.28, `n = ${n} · ${pct(pw, 1)}`, { anchor: 'start' });
      });
      pA.vline(0, { cls: 'ref0' }).legend('s1', 'Tailles d’échantillon de référence').legend('s2', 'Taille requise pour la largeur visée').into(P[0]);
      pB.vline(0.8, { cls: 'ref0' }).vline(0.9, { cls: 'ref0' }).legend('s1', 'Tailles de référence').legend('s2', 'Taille requise pour la largeur visée').into(P[1]);
      out.innerHTML = stat('Largeur visée', fmt(v.w, 1) + ` <small>soit ± ${fmt(v.w / 2, 2)}</small>`) + stat('<i>n</i> requis par groupe', nw) + stat('Largeur obtenue', fmt(width(nw), 3)) +
        stat(`Puissance à ce <i>n</i> pour <i>d</i> = 0.5 (α = ${fmt(a, 2)})`, pct(powerT(0.5, nw, nw, a)));
    }
  });

  // ================================================================ 4. Méthodes d'assignation aléatoire
  (function () {
    const BS = 6;
    function assign(mode, N) { // tableau de 0 (A) et 1 (B)
      const out = new Array(N);
      if (mode === 'piece') { for (let i = 0; i < N; i++) out[i] = Math.random() < 0.5 ? 0 : 1; }
      else if (mode === 'altern') { for (let i = 0; i < N; i++) out[i] = i % 2; }
      else if (mode === 'perm') { for (let i = 0; i < N; i++) out[i] = i < N / 2 ? 0 : 1; S.shuffle(out); }
      else {
        for (let s = 0; s < N; s += BS) {
          const m = Math.min(BS, N - s), blk = Array.from({ length: m }, (_, i) => (i < m / 2 ? 0 : 1));
          if (m % 2) blk[m - 1] = Math.random() < 0.5 ? 0 : 1;
          S.shuffle(blk); for (let i = 0; i < m; i++) out[s + i] = blk[i];
        }
      }
      return out;
    }
    // Proportion des assignations devinées par quelqu'un qui connaît la méthode et les assignations passées
    function guessRate(mode, seq) {
      let ok = 0; const N = seq.length;
      for (let i = 0; i < N; i++) {
        let g;
        if (mode === 'piece') g = Math.random() < 0.5 ? 0 : 1;
        else if (mode === 'altern') g = i === 0 ? (Math.random() < 0.5 ? 0 : 1) : 1 - seq[i - 1];
        else {
          const s = mode === 'perm' ? 0 : Math.floor(i / BS) * BS, e = mode === 'perm' ? N : Math.min(N, s + BS);
          let a = 0, b = 0; for (let j = s; j < i; j++) seq[j] ? b++ : a++;
          const ra = (e - s) / 2 - a, rb = (e - s) / 2 - b;
          g = ra > rb ? 0 : rb > ra ? 1 : (Math.random() < 0.5 ? 0 : 1);
        }
        if (g === seq[i]) ok++;
      }
      return ok / N;
    }
    const longest = seq => { let best = 1, cur = 1; for (let i = 1; i < seq.length; i++) { cur = seq[i] === seq[i - 1] ? cur + 1 : 1; if (cur > best) best = cur; } return best; };
    demo('d-assign2', {
      controls: [{ k: 'N', label: '<i>N</i>', desc: 'personnes participantes', min: 10, max: 100, step: 2, val: 40 }],
      seg: { k: 'mode', val: 'piece', options: [['piece', 'Pile ou face'], ['altern', 'Alternance'], ['perm', 'Permutation'], ['bloc', 'Blocs de 6']] },
      button: 'Nouvelle assignation',
      panels: [['A', 'Taille du groupe A sur 5000 assignations'], ['B', 'Une assignation, dans l’ordre d’arrivée des personnes']],
      draw(v, P, out) {
        const R = 5000, sizes = new Float64Array(R), thr = Math.max(2, Math.ceil(v.N / 10)); let bad = 0, guess = 0, run = 0;
        for (let r = 0; r < R; r++) {
          const s = assign(v.mode, v.N); let a = 0; for (const x of s) if (!x) a++;
          sizes[r] = a; if (Math.abs(2 * a - v.N) >= thr) bad++;
          if (r < 400) { guess += guessRate(v.mode, s); run += longest(s); }
        }
        const sd = Math.sqrt(v.N) / 2, lo = Math.floor(v.N / 2 - Math.max(4, 4 * sd)) - 0.5, hi = Math.ceil(v.N / 2 + Math.max(4, 4 * sd)) + 0.5;
        const h = S.hist(sizes, lo, hi, Math.round(hi - lo));
        new Plot({ x: [lo, hi], y: [0, h.max * 1.12], xlabel: 'Nombre de personnes dans le groupe A', ylabel: 'Fréquence', ml: 60 })
          .bars(h, { cls: c => (Math.abs(2 * Math.round(c) - v.N) >= thr ? 'f-bad' : 'f-s1'), dec: 1, what: 'assignations' }).vline(v.N / 2, { cls: 'ref0' })
          .legend('s1', 'Groupes équilibrés ou presque').legend('bad', `Écart d’au moins ${thr} personnes entre A et B`).into(P[0]);
        const seq = assign(v.mode, v.N), W = Plot.baseW || 440, per = v.mode === 'bloc' ? 18 : 20, gapB = v.mode === 'bloc' ? 6 : 0;
        const cell = Math.min(24, (W - 10 - gapB * (per / BS)) / per), rows = Math.ceil(v.N / per);
        let svg = '';
        seq.forEach((x, i) => {
          const r = Math.floor(i / per), c = i % per, X = 5 + c * cell + (gapB ? Math.floor(c / BS) * gapB : 0), Y = 8 + r * (cell + 8);
          svg += `<rect class="f-${x ? 's2' : 's1'}" x="${X.toFixed(1)}" y="${Y.toFixed(1)}" width="${(cell - 3).toFixed(1)}" height="${(cell - 3).toFixed(1)}" rx="${x ? 2 : (cell - 3) / 2}" data-tip="Personne ${i + 1} : groupe ${x ? 'B' : 'A'}"/>`;
        });
        const H = 16 + rows * (cell + 8);
        P[1].querySelector('.svg').innerHTML = `<svg class="pl" viewBox="0 0 ${W} ${H}" role="img" aria-label="Séquence des assignations">${svg}</svg>`;
        let a = 0; for (const x of seq) if (!x) a++;
        P[1].querySelector('.legend').innerHTML = `<span><i class="bg-s1" style="border-radius:50%"></i><span>Groupe A, nouvelle méthode (${a})</span></span><span><i class="bg-s2"></i><span>Groupe B, contrôle (${v.N - a})</span></span>`;
        out.innerHTML = stat(`Assignations avec un écart d’au moins ${thr} personnes`, pct(bad / R)) + stat('Plus longue série consécutive dans la même condition (moyenne)', fmt(run / 400, 1)) +
          stat('Assignations devinées par une personne qui connaît la méthode et les assignations précédentes', pct(guess / 400, 0));
      }
    });
  })();

  // ================================================================ 5. Surajustement procédural (p-hacking)
  (function () {
    const labels = ['Test bilatéral prévu', '+ exclusion des valeurs extrêmes', '+ transformation log', '+ test unilatéral a posteriori', '+ 10 personnes de plus par groupe'];
    const gen = n => { const a = new Float64Array(n); for (let i = 0; i < n; i++) a[i] = Math.exp(0.35 * S.randn()); return a; };
    const excl = a => { const m = moments(a), s = Math.sqrt(m.v); return a.filter(x => Math.abs(x - m.m) <= 2 * s); };
    const lg = a => a.map(Math.log);
    function analyses(a, b) { // valeurs p des 4 analyses (brut, exclusion, log, log + exclusion)
      const ea = excl(a), eb = excl(b), la = lg(a), lb = lg(b);
      return [ttest(a, b).p, ttest(ea, eb).p, ttest(la, lb).p, ttest(excl(la), excl(lb)).p];
    }
    demo('d-phack', {
      controls: [
        { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 10, max: 100, step: 1, val: 20 },
        { k: 'k', label: 'Stratégies essayées', desc: '', min: 1, max: 5, step: 1, val: 1, fmt: k => k + ' / 5' }
      ],
      button: 'Répéter les 2000 expériences',
      panels: [['A', 'Taux d’erreurs de type I selon le nombre de stratégies essayées'], ['B', 'Distribution de la valeur <i>p</i> rapportée']],
      note: 'Hypothèse nulle vraie dans toutes les expériences : les deux groupes proviennent de la même population (distribution asymétrique positive). La valeur <i>p</i> « rapportée » est la plus petite obtenue parmi les analyses essayées. Les stratégies s’ajoutent dans l’ordre de la mise en situation de Maxime.',
      draw(v, P, out) {
        const N = 2000, rates = [0, 0, 0, 0, 0], rep = new Float64Array(N);
        for (let e = 0; e < N; e++) {
          const a = gen(v.n), b = gen(v.n), p4 = analyses(a, b);
          const k = [p4[0], Math.min(p4[0], p4[1]), Math.min(...p4)];
          k.push(k[2] / 2);
          let p5 = k[3];
          if (p5 >= 0.05) { const a2 = Float64Array.from([...a, ...gen(10)]), b2 = Float64Array.from([...b, ...gen(10)]); p5 = Math.min(p5, Math.min(...analyses(a2, b2)) / 2); }
          k.push(p5);
          for (let j = 0; j < 5; j++) if (k[j] < 0.05) rates[j]++;
          rep[e] = k[v.k - 1];
        }
        const pA = new Plot({ x: [0.4, 5.6], y: [0, Math.max(0.3, Math.max(...rates) / N * 1.15)], xlabel: 'Nombre de stratégies essayées', ylabel: 'Proportion de p < 0.05', xticks: 5 });
        rates.forEach((r, j) => {
          const x = j + 1, y = r / N, cls = j + 1 === v.k ? 'f-bad' : 'f-mute';
          pA.mid.push(`<rect class="bar ${cls}" x="${pA.sx(x - 0.32).toFixed(1)}" y="${pA.sy(y).toFixed(1)}" width="${(pA.sx(x + 0.32) - pA.sx(x - 0.32)).toFixed(1)}" height="${(pA.sy(0) - pA.sy(y)).toFixed(1)}" data-tip="${labels[j]}\n${pct(y)} de faux positifs"/>`);
          pA.text(x, Math.max(y, 0.065), pct(y, 0), { dy: -5 });
        });
        pA.curve(() => 0.05, { cls: 'st-ink', dash: true, n: 2 }).legend('bad', 'Nombre de stratégies choisi').legend('mute', 'Autres').legend('ink', 'α nominal = 0.05', 'dash').into(P[0]);
        const h = S.hist(rep, 0, 1, 20);
        new Plot({ x: [0, 1], y: [0, Math.max(h.max, N / 10) * 1.12], xlabel: 'Valeur p rapportée', ylabel: 'Fréquence', xticks: 5 })
          .bars(h, { cls: c => (c < 0.05 ? 'f-bad' : 'f-mute'), dec: 2, what: 'expériences' }).curve(() => N / 20, { cls: 'st-ink', dash: true, n: 2 })
          .legend('bad', 'p < 0.05 : faux positif').legend('mute', 'p ≥ 0.05').legend('ink', 'Attendu sans surajustement (uniforme)', 'dash').into(P[1]);
        out.innerHTML = stat('Dernière stratégie ajoutée', labels[v.k - 1].replace('+ ', '')) + stat('Taux de faux positifs', pct(rates[v.k - 1] / N)) + stat('Taux nominal annoncé', '5 %');
      }
    });
  })();

  // ================================================================ 6. Test t de Student et test t de Welch
  demo('d-welch', {
    controls: [
      { k: 'n1', label: '<i>n</i><sub>1</sub>', desc: 'groupe 1', min: 2, max: 100, step: 1, val: 20 },
      { k: 'n2', label: '<i>n</i><sub>2</sub>', desc: 'groupe 2', min: 2, max: 100, step: 1, val: 20 },
      { k: 'eff', label: 'Effet réel', desc: 'μ<sub>2</sub> − μ<sub>1</sub> (unités de σ<sub>1</sub>)', min: -2, max: 2, step: 0.1, val: 0, dec: 1 },
      { k: 'ratio', label: 'σ<sub>2</sub> / σ<sub>1</sub>', desc: 'rapport des écarts-types', min: 1, max: 3, step: 0.1, val: 1, dec: 1 }
    ],
    button: 'Répéter les 4000 expériences',
    panels: [['A', 'Valeurs <i>p</i> du test <i>t</i> de Student'], ['B', 'Valeurs <i>p</i> du test <i>t</i> de Welch'], ['C', 'Observations de la dernière expérience simulée']],
    note: 'Populations normales; σ<sub>1</sub> = 1. Chaque panneau A et B résume les mêmes 4000 expériences analysées avec les deux tests. Seuil α = 0.05.',
    draw(v, P, out) {
      const N = 4000, s2 = v.ratio; let rs = 0, rw = 0, last;
      const ps = new Float64Array(N), pw = new Float64Array(N);
      for (let i = 0; i < N; i++) {
        const a = S.rnorm(v.n1, 0, 1), b = S.rnorm(v.n2, v.eff, s2);
        const st = ttest(a, b, false), we = ttest(a, b, true); ps[i] = st.p; pw[i] = we.p;
        if (st.p < 0.05) rs++; if (we.p < 0.05) rw++; if (i === N - 1) last = { a, b, st, we };
      }
      const h0 = v.eff === 0, ymax = Math.max(S.hist(ps, 0, 1, 20).max, S.hist(pw, 0, 1, 20).max, N / 10) * 1.12;
      const histP = (arr, panel) => new Plot({ x: [0, 1], y: [0, ymax], xlabel: 'Valeur p', ylabel: 'Fréquence', xticks: 5 })
        .bars(S.hist(arr, 0, 1, 20), { cls: c => (c < 0.05 ? (h0 ? 'f-bad' : 'f-s3') : 'f-mute'), dec: 2, what: 'expériences' }).curve(() => N / 20, { cls: 'st-ink', dash: true, n: 2 })
        .legend(h0 ? 'bad' : 's3', h0 ? 'p < 0.05 : erreur de type I' : 'p < 0.05 : rejet correct').legend('mute', 'p ≥ 0.05').legend('ink', 'Hauteur attendue si p uniforme', 'dash').into(panel);
      histP(ps, P[0]); histP(pw, P[1]);
      const yr = range([last.a, last.b]);
      catPlot({ wide: true, h: 260, cats: [{ label: `Groupe 1 (n = ${v.n1})`, vals: last.a, cls: 's1' }, { label: `Groupe 2 (n = ${v.n2})`, vals: last.b, cls: 's2' }], yr, ylabel: 'Mesure', legend: [['ink', 'Moyenne (▸)']] }).into(P[2]);
      const what = h0 ? 'Erreurs de type I' : 'Puissance';
      out.innerHTML = stat(`${what}, Student`, pct(rs / N)) + stat(`${what}, Welch`, pct(rw / N)) +
        stat('Dernière expérience : <i>p</i> du test de Student', `${pfmt(last.st.p)} <small style="white-space:nowrap"><i>t</i>(${last.st.df}) = ${fmt(last.st.t, 2)}</small>`) +
        stat('Dernière expérience : <i>p</i> du test de Welch', `${pfmt(last.we.p)} <small style="white-space:nowrap"><i>t</i>(${fmt(last.we.df, 1)}) = ${fmt(last.we.t, 2)}</small>`);
    }
  });

  // ================================================================ 7. Conséquences du non-respect des postulats
  (function () {
    const NS = [5, 25, 45, 65, 85], D1 = 0.5;
    // Générateur standardisé (moyenne 0, écart-type 1) : normal si s = 0, log-normal d'asymétrie s sinon
    const stdz = s => { if (s === 0) return { m: 0, k: 1 }; const e = Math.exp(s * s); return { m: Math.sqrt(e), k: Math.sqrt((e - 1) * e) }; };
    const draw1 = (n, mu, sig, s, c) => { const a = new Float64Array(n); for (let i = 0; i < n; i++) { const z = S.randn(); a[i] = mu + sig * (s === 0 ? z : (Math.exp(s * z) - c.m) / c.k); } return a; };
    const dens = (x, mu, sig, s, c) => { if (s === 0) return S.normPdf(x, mu, sig); const w = (x - mu) / sig * c.k + c.m; return w <= 0 ? 0 : S.lognormPdf(w, 0, s) * c.k / sig; };
    demo('d-postulats', {
      controls: [
        { k: 'ratio', label: 'σ<sub>2</sub> / σ<sub>1</sub>', desc: 'rapport des écarts-types', min: 1, max: 3, step: 0.25, val: 1, dec: 2 },
        { k: 'nr', label: '<i>n</i><sub>2</sub> / <i>n</i><sub>1</sub>', desc: 'rapport des tailles', min: 0.4, max: 2, step: 0.1, val: 1, dec: 1 },
        { k: 's', label: 'Asymétrie', desc: '0 = normale, &gt; 0 = log-normale', min: 0, max: 1.2, step: 0.1, val: 0, dec: 1 }
      ],
      seg: { k: 'h', val: 'h0', options: [['h0', 'H<sub>0</sub> vraie (aucun effet)'], ['h1', 'H<sub>0</sub> fausse (<i>d</i> = 0.5)']] },
      button: 'Relancer la simulation',
      panels: [['A', 'Distributions des deux populations'], ['B', 'Proportion de rejets de H<sub>0</sub> selon <i>n</i><sub>1</sub>']],
      note: 'Pour chaque valeur de <i>n</i><sub>1</sub>, 1500 expériences sont simulées; <i>n</i><sub>2</sub> = <i>n</i><sub>1</sub> × rapport des tailles. σ<sub>1</sub> = 1; sous H<sub>1</sub>, μ<sub>2</sub> − μ<sub>1</sub> = 0.5. La courbe grise donne la valeur attendue lorsque tous les postulats sont respectés (α sous H<sub>0</sub>, puissance exacte sous H<sub>1</sub>). Seuil α = 0.05.',
      draw(v, P, out) {
        const c = stdz(v.s), mu2 = v.h === 'h1' ? D1 : 0, R = 1500, st = [], we = [], ref = [];
        for (const n1 of NS) {
          const n2 = Math.max(2, Math.round(n1 * v.nr)); let a1 = 0, a2 = 0;
          for (let r = 0; r < R; r++) { const a = draw1(n1, 0, 1, v.s, c), b = draw1(n2, mu2, v.ratio, v.s, c); if (ttest(a, b).p < 0.05) a1++; if (ttest(a, b, true).p < 0.05) a2++; }
          st.push(a1 / R); we.push(a2 / R); ref.push(v.h === 'h1' ? powerT(D1, n1, n2, 0.05) : 0.05);
        }
        const lo = -3.5, hi = Math.max(4, mu2 + 3.5 * v.ratio), f1 = x => dens(x, 0, 1, v.s, c), f2 = x => dens(x, mu2, v.ratio, v.s, c);
        const ym = Math.max(...Array.from({ length: 200 }, (_, i) => Math.max(f1(lo + (hi - lo) * i / 199), f2(lo + (hi - lo) * i / 199))));
        new Plot({ x: [lo, hi], y: [0, ym * 1.12], xlabel: 'Mesure (unités de σ₁)', ylabel: 'Densité', ml: 54 })
          .curve(f1, { cls: 'st-s1', fill: 'f-s1', n: 300 }).curve(f2, { cls: 'st-s2', fill: 'f-s2', n: 300 }).vline(0, { cls: 'ref', style: 'stroke:var(--s1)' }).vline(mu2, { cls: 'ref', style: 'stroke:var(--s2)' })
          .legend('s1', 'Population du groupe 1', 'ln').legend('s2', 'Population du groupe 2', 'ln').legend('ink', 'Moyennes', 'dash').into(P[0]);
        const ytop = v.h === 'h1' ? 1.05 : Math.max(0.15, Math.max(...st, ...we) * 1.2);
        const pB = new Plot({ x: [0, 90], y: [0, ytop], xlabel: '<tspan font-style="italic">n</tspan>₁ (taille du groupe 1)', ylabel: v.h === 'h1' ? 'Puissance' : 'Erreurs de type I' });
        const line = (ys, cls, dash) => { pB.front.push(`<path class="line ${cls}" d="${ys.map((y, i) => (i ? 'L' : 'M') + pB.sx(NS[i]).toFixed(1) + ' ' + pB.sy(y).toFixed(1)).join('')}"${dash ? ' stroke-dasharray="6 4"' : ''}/>`); };
        line(ref, 'st-mute', true); line(st, 'st-s1'); line(we, 'st-s4');
        pB.dots(NS, st, { cls: 'f-s1', r: 4.5, tip: (x, y) => `Student, n₁ = ${x}\n${pct(y)}` }).dots(NS, we, { cls: 'f-s4', r: 4.5, tip: (x, y) => `Welch, n₁ = ${x}\n${pct(y)}` });
        pB.legend('s1', 'Student', 'ln').legend('s4', 'Welch', 'ln').legend('mute', v.h === 'h1' ? 'Puissance si les postulats sont respectés' : 'α = 0.05', 'dash').into(P[1]);
        const lbl = v.h === 'h1' ? 'Puissance' : 'Erreurs de type I';
        out.innerHTML = stat(`${lbl}, Student (n₁ = 85)`, pct(st[4])) + stat(`${lbl}, Welch (n₁ = 85)`, pct(we[4])) + stat(`${lbl}, Student (n₁ = 25)`, pct(st[1])) + stat(`${lbl}, Welch (n₁ = 25)`, pct(we[1])) +
          stat('Groupe ayant la plus grande variance', v.ratio === 1 ? 'aucun <small>(variances égales)</small>' : 'groupe 2' + (v.nr === 1 ? ' <small>(groupes de même taille)</small>' : v.nr > 1 ? ' <small>(le plus grand groupe)</small>' : ' <small>(le plus petit groupe)</small>'));
      }
    });
  })();

  // ================================================================ 8. Vérification visuelle de la normalité
  (function () {
    const D = [
      { name: 'normale', pdf: x => S.normPdf(x), gen: () => S.randn(), x: [-4, 4], y: 0.45 },
      { name: 'log-normale', pdf: x => S.lognormPdf(x, 0, 1), gen: () => Math.exp(S.randn()), x: [0, 8], y: 0.7 },
      { name: 'uniforme', pdf: x => (x >= -2 && x <= 2 ? 0.25 : 0), gen: () => -2 + 4 * Math.random(), x: [-3, 3], y: 0.3 }
    ];
    let order = [0, 1, 2];
    const panels = []; for (let r = 0; r < 3; r++) panels.push(['', 'Distribution théorique'], ['', 'Distribution de l’échantillon'], ['', 'Figure Q-Q']);
    demo('d-normal', {
      controls: [{ k: 'n', label: '<i>n</i>', desc: 'taille de l’échantillon', min: 5, max: 500, step: 1, val: 50, log: true }],
      seg: { k: 'quiz', val: 'non', options: [['non', 'Distributions identifiées'], ['oui', 'Mode devinette']] },
      button: 'Nouveaux échantillons',
      panels,
      note: 'Histogramme : la courbe est la distribution normale de même moyenne et de même écart-type que l’échantillon. Figure Q-Q : chaque point est une observation triée, placée en fonction du quantile qu’elle devrait avoir si la distribution était normale; la droite est ajustée aux points. En mode devinette, l’ordre des lignes est tiré au hasard et la colonne des distributions théoriques est masquée.',
      draw(v, P, out, el) {
        const grid = el.querySelector('.panels'), quiz = v.quiz === 'oui';
        grid.classList.add('tri'); grid.style.gridTemplateColumns = quiz && window.innerWidth > 700 ? 'repeat(2, minmax(0, 1fr))' : '';
        order = quiz ? S.shuffle([0, 1, 2]) : [0, 1, 2];
        Plot.baseW = Math.max(230, Math.round(P[1].clientWidth || 300));
        order.forEach((di, r) => {
          const dd = D[di], s = Float64Array.from({ length: v.n }, dd.gen), m = S.mean(s), sd = S.sd(s, m), [pT, pH, pQ] = [P[3 * r], P[3 * r + 1], P[3 * r + 2]];
          pT.style.display = quiz ? 'none' : '';
          const cap = (p, t) => { p.querySelector('figcaption').innerHTML = `<span>${t}</span>`; };
          cap(pT, `Population ${dd.name}`); cap(pH, quiz ? `Échantillon ${r + 1} : histogramme` : `Échantillon (${dd.name})`); cap(pQ, quiz ? `Échantillon ${r + 1} : figure Q-Q` : `Figure Q-Q (${dd.name})`);
          new Plot({ x: dd.x, y: [0, dd.y], h: 200, xlabel: 'Valeur', ylabel: 'Densité', ml: 50 }).curve(dd.pdf, { cls: 'st-s1', fill: 'f-s1', n: 300 }).into(pT);
          const lo = Math.min(...s), hi = Math.max(...s), pad = (hi - lo) * 0.1 || 1, nb = Math.max(5, Math.min(30, Math.round(Math.sqrt(v.n) * 1.5)));
          const h = S.hist(s, lo - pad, hi + pad, nb), dmax = h.max / (h.n * h.w);
          new Plot({ x: [lo - pad, hi + pad], y: [0, Math.max(dmax, S.normPdf(0, 0, sd)) * 1.15], h: 200, xlabel: 'Valeur', ylabel: 'Densité', ml: 50 })
            .bars(h, { cls: 'f-s1', density: true, dec: 2 }).curve(x => S.normPdf(x, m, sd), { cls: 'st-ink', n: 200 }).into(pH);
          const ys = Array.from(s).sort((a, b) => a - b), qs = ys.map((_, i) => S.normInv((i + 1 - 0.375) / (v.n + 0.25))), fit = S.linreg(qs, ys);
          const qx = Math.max(-qs[0], qs[v.n - 1]) * 1.1, yr = [ys[0] - pad, ys[v.n - 1] + pad];
          new Plot({ x: [-qx, qx], y: yr, h: 200, xlabel: 'Quantiles théoriques (normale)', ylabel: 'Valeurs observées', ml: 50 })
            .curve(x => fit.a + fit.b * x, { cls: 'st-ink', n: 2 }).dots(qs, ys, { cls: 'f-s1', r: v.n > 200 ? 2.2 : 3.2 }).into(pQ);
        });
        out.innerHTML = quiz
          ? `<details class="sol" style="padding:0 0 4px"><summary>réponse</summary><div><p>${order.map((di, r) => `Échantillon ${r + 1} : population ${D[di].name}`).join('<br>')}</p></div></details>`
          : stat('Taille de chaque échantillon', v.n) + stat('À observer', 'courbure ou points éloignés de la droite dans les figures Q-Q');
      }
    });
  })();

  // ================================================================ 9. Vérification visuelle de l'égalité des variances
  demo('d-var', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 100, step: 1, val: 20 },
      { k: 'eff', label: 'Effet réel', desc: 'μ<sub>2</sub> − μ<sub>1</sub>', min: 0, max: 3, step: 0.5, val: 0, dec: 1 },
      { k: 'ratio', label: 'σ<sub>2</sub> / σ<sub>1</sub>', desc: 'rapport des écarts-types', min: 1, max: 5, step: 0.1, val: 1, dec: 1 }
    ],
    button: 'Nouveaux échantillons',
    panels: [['A', 'Distributions des populations'], ['B', 'Observations des deux échantillons'], ['C', 'Valeurs résiduelles (observation − moyenne du groupe)']],
    note: 'Populations normales, σ<sub>1</sub> = 1. Les valeurs résiduelles retirent la différence entre les moyennes : on peut ainsi comparer la dispersion des deux groupes sur une même échelle, centrée à 0.',
    draw(v, P, out) {
      const a = S.rnorm(v.n, 0, 1), b = S.rnorm(v.n, v.eff, v.ratio), ma = S.mean(a), mb = S.mean(b), sa = S.sd(a, ma), sb = S.sd(b, mb);
      const lo = -4, hi = Math.max(4, v.eff + 3.5 * v.ratio);
      new Plot({ x: [lo, hi], y: [0, 0.45], xlabel: 'Mesure', ylabel: 'Densité', ml: 54 })
        .curve(x => S.normPdf(x, 0, 1), { cls: 'st-s1', fill: 'f-s1', n: 300 }).curve(x => S.normPdf(x, v.eff, v.ratio), { cls: 'st-s2', fill: 'f-s2', n: 300 })
        .legend('s1', 'Population 1', 'ln').legend('s2', 'Population 2', 'ln').into(P[0]);
      catPlot({ cats: [{ label: 'Groupe 1', vals: a, cls: 's1' }, { label: 'Groupe 2', vals: b, cls: 's2' }], yr: range([a, b]), ylabel: 'Mesure', legend: [['ink', 'Moyenne (▸)']] }).into(P[1]);
      const ra = a.map(x => x - ma), rb = b.map(x => x - mb), m = Math.max(...ra.map(Math.abs), ...rb.map(Math.abs)) * 1.1;
      catPlot({ wide: true, h: 250, zero: true, box: false, cats: [{ label: 'Groupe 1', vals: ra, cls: 's1' }, { label: 'Groupe 2', vals: rb, cls: 's2' }], yr: [-m, m], ylabel: 'Valeur résiduelle', legend: [['ink', 'Zéro (moyenne de chaque groupe)', 'dash']] }).into(P[2]);
      out.innerHTML = stat('<i>S</i><sub>1</sub>', fmt(sa, 2)) + stat('<i>S</i><sub>2</sub>', fmt(sb, 2)) + stat('Rapport <i>S</i><sub>2</sub> / <i>S</i><sub>1</sub>', fmt(sb / sa, 2) + ` <small>(réel : ${fmt(v.ratio, 1)})</small>`) + stat('Rapport des variances', fmt((sb * sb) / (sa * sa), 2) + ` <small>(réel : ${fmt(v.ratio * v.ratio, 2)})</small>`);
    }
  });

  // ================================================================ 10. Test t pour échantillons dépendants
  demo('d-paired', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'paires d’observations', min: 3, max: 200, step: 1, val: 17, log: true },
      { k: 'eff', label: 'Effet réel', desc: 'moyenne des différences, μ<sub>diff</sub>', min: -2, max: 2, step: 0.1, val: 0.5, dec: 1 },
      { k: 'sdd', label: 'σ<sub>diff</sub>', desc: 'écart-type des différences', min: 0.1, max: 3, step: 0.1, val: 1, dec: 1 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Observations dans les deux conditions et différences'], ['B', 'Distribution <i>t</i> sous H<sub>0</sub> et valeur <i>t</i> observée']],
    note: 'Chaque personne a un niveau de base tiré d’une population normale (écart-type 1) et mesuré en condition 1; sa mesure en condition 2 est ce niveau plus une différence tirée de N(μ<sub>diff</sub>, σ<sub>diff</sub>). Les lignes grises relient les deux mesures d’une même personne. Seuil α = 0.05, test bilatéral.',
    draw(v, P, out) {
      const y1 = S.rnorm(v.n, 0, 1), y2 = y1.map(x => x + v.eff + v.sdd * S.randn()), dd = y2.map((x, i) => x - y1[i]);
      const md = S.mean(dd), sd = S.sd(dd, md), df = v.n - 1, t = md / (sd / Math.sqrt(v.n)), p = S.tP2(t, df), tc = S.tInv(0.975, df), ind = ttest(y1, y2);
      catPlot({ cats: [{ label: 'Condition 1', vals: y1, cls: 's1' }, { label: 'Condition 2', vals: y2, cls: 's2' }, { label: 'Différence (2 − 1)', vals: dd, cls: 's4' }], pairs: [0, 1], zero: true, yr: range([y1, y2, dd]), ylabel: 'Mesure', r: v.n > 80 ? 2.6 : 3.6, legend: [['ink', 'Moyenne (▸)'], ['ink', 'Zéro', 'dash']] }).into(P[0]);
      const lim = Math.max(4.5, Math.abs(t) * 1.15), f = x => S.tPdf(x, df);
      new Plot({ mt: 20, x: [-lim, lim], y: [0, f(0) * 1.2], xlabel: 'Valeur t', ylabel: 'Densité' })
        .curve(f, { from: -lim, to: -tc, fill: 'f-s2', fillCls: 'wash2' }).curve(f, { from: tc, to: lim, fill: 'f-s2', fillCls: 'wash2' }).curve(f, { cls: 'st-ink', n: 300 })
        .vline(t, { cls: 'ref', style: 'stroke:var(--s1);stroke-width:2.5', label: 't observé' })
        .legend('ink', `Distribution t à ${df} dl`, 'ln').legend('s2', 'Régions de rejet (α = 0.05)').legend('s1', 't observé', 'dash').into(P[1]);
      out.innerHTML = stat('<i>d̄</i> (moyenne des différences)', fmt(md, 2)) + stat('<i>S</i><sub>d</sub>', fmt(sd, 2)) + stat(`<i>t</i>(${df})`, fmt(t, 2)) + stat('Valeur <i>p</i>', pfmt(p)) +
        stat('Corrélation entre les conditions', '<i>r</i> = ' + fmt(S.corr(y1, y2), 2)) + stat('À titre de comparaison : test indépendant (inapproprié ici)', `<i>p</i> = ${pfmt(ind.p)}`);
    }
  });
})();
