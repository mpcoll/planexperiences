/* Cours 1 — simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const MU = 170, SIGMA = 20; // taille (cm) : population fictive utilisée dans tout le cours
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';

  // ---------------------------------------------------------------- Cible : biais, bruit, répétition
  demo('d-cible', {
    controls: [
      { k: 'biais', label: 'Biais', desc: 'erreur systématique', min: 0, max: 100, step: 1, val: 0 },
      { k: 'bruit', label: 'Bruit', desc: 'erreur aléatoire', min: 2, max: 100, step: 1, val: 35 },
      { k: 'n', label: '<i>n</i>', desc: 'observations', min: 1, max: 300, step: 1, val: 20, log: true }
    ],
    button: 'Nouvelles observations',
    body: '<div class="panels" style="grid-template-columns:minmax(0,360px);justify-content:center"><figure class="panel"><div class="svg"></div><div class="legend"></div></figure></div>',
    draw(v, _p, out, el) {
      const c = 160, off = v.biais / 100 * 85, sd = v.bruit / 100 * 48, ang = -Math.PI * 0.72;
      const bx = c + off * Math.cos(ang), by = c + off * Math.sin(ang);
      let pts = '', mx = 0, my = 0;
      for (let i = 0; i < v.n; i++) { const x = bx + sd * S.randn(), y = by + sd * S.randn(); mx += x; my += y; pts += `<circle class="dot f-s1" cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="4"/>`; }
      mx /= v.n; my /= v.n;
      const rings = [150, 112, 74, 36].map((r, i) => `<circle cx="${c}" cy="${c}" r="${r}" fill="var(${i % 2 ? '--surface' : '--surface-2'})" stroke="var(--axis)"/>`).join('');
      const X = (x, y) => `<path d="M${x - 8} ${y - 8}L${x + 8} ${y + 8}M${x + 8} ${y - 8}L${x - 8} ${y + 8}" stroke="var(--surface)" stroke-width="7" stroke-linecap="round"/><path d="M${x - 8} ${y - 8}L${x + 8} ${y + 8}M${x + 8} ${y - 8}L${x - 8} ${y + 8}" class="st-s2" stroke-width="3.5" stroke-linecap="round"/>`;
      el.querySelector('.svg').innerHTML = `<svg class="pl" viewBox="0 0 320 320" role="img" aria-label="Cible montrant les observations et leur moyenne"><clipPath id="cc"><rect width="320" height="320"/></clipPath>${rings}<circle cx="${c}" cy="${c}" r="5" class="f-ink"/><g clip-path="url(#cc)">${pts}${X(mx, my)}</g></svg>`;
      el.querySelector('.legend').innerHTML = '<span><i class="bg-ink" style="border-radius:50%"></i>Valeur réelle (centre)</span><span><i class="bg-s1" style="border-radius:50%"></i>Observations</span><span><i class="bg-s2"></i>Moyenne des observations (✕)</span>';
      const dist = Math.hypot(mx - c, my - c);
      out.innerHTML = stat('Erreur de la moyenne (distance au centre)', fmt(dist / 36, 2) + ' <small>anneau</small>') +
        stat('Part due au biais', fmt(off / 36, 2) + ' <small>anneau</small>') +
        stat('Erreur aléatoire attendue de la moyenne', '± ' + fmt(sd / Math.sqrt(v.n) / 36, 2) + ' <small>anneau</small>');
    }
  });

  // ---------------------------------------------------------------- Assignation aléatoire et blocage
  demo('d-assign', {
    controls: [{ k: 'N', label: '<i>N</i>', desc: 'unités expérimentales', min: 8, max: 64, step: 4, val: 16 }],
    seg: { k: 'mode', val: 'complet', options: [['complet', 'Complètement aléatoire'], ['blocs', 'En blocs aléatoires']] },
    button: 'Réassigner',
    body: '<div class="assign"><div class="grp"><h5>Condition A</h5><div class="units" data-g="A"></div><p></p></div><div class="grp"><h5>Condition B</h5><div class="units" data-g="B"></div><p></p></div></div><div class="legend" style="padding:0 20px"><span><i class="bg-s1" style="border-radius:50%"></i>Unités de 20 à 39 ans</span><span><i class="bg-s2"></i>Unités de 40 à 59 ans</span></div>',
    draw(v, _p, out, el) {
      const half = v.N / 2;
      const assign = () => { // retourne le nombre d'unités « a » dans la condition A
        if (v.mode === 'blocs') return half / 2;
        const u = S.shuffle(Array.from({ length: v.N }, (_, i) => i < half ? 1 : 0)); let a = 0;
        for (let i = 0; i < half; i++) a += u[i]; return a;
      };
      const aInA = assign();
      const groups = { A: [aInA, half - aInA], B: [half - aInA, aInA] };
      for (const g of ['A', 'B']) {
        const box = el.querySelector(`[data-g="${g}"]`);
        box.innerHTML = '<span class="unit a"></span>'.repeat(groups[g][0]) + '<span class="unit b"></span>'.repeat(groups[g][1]);
        box.nextElementSibling.textContent = `${groups[g][0]} / ${half} ont de 20 à 39 ans (${fmt(100 * groups[g][0] / half, 0)} %)`;
      }
      let bad = 0; const R = 4000;
      for (let r = 0; r < R; r++) { const a = assign(); if (Math.abs(a - (half - a)) / half >= 0.25) bad++; }
      out.innerHTML = stat('Écart entre A et B pour cette assignation', fmt(100 * Math.abs(2 * aInA - half) / half, 0) + ' <small>points de %</small>') +
        stat('Assignations (sur 4000) avec un écart d’au moins 25 points', pct(bad / R, 0));
    }
  });

  // ---------------------------------------------------------------- Contrôle statistique (données simulées)
  demo('d-statctl', {
    button: 'Simuler un autre été',
    panels: [['A', 'Corrélation simple'], ['B', 'En contrôlant pour la température']],
    note: 'Données simulées, inspirées de l’exemple de Westfall et Yarkoni (2016). Dans cette simulation, la température influence à la fois les ventes de crème glacée et les noyades; les ventes de crème glacée n’ont aucun effet sur les noyades.',
    draw(v, P, out) {
      const n = 120, temp = S.rnorm(n, 22, 5);
      const glace = Array.from(temp, t => 300 + 45 * t + 170 * S.randn());
      const noy = Array.from(temp, t => 1.5 + 0.2 * t + 1.25 * S.randn());
      const scatter = (x, y, xl, yl) => {
        const xr = [Math.min(...x), Math.max(...x)], yr = [Math.min(...y), Math.max(...y)], px = (xr[1] - xr[0]) * .06, py = (yr[1] - yr[0]) * .08;
        const p = new Plot({ x: [xr[0] - px, xr[1] + px], y: [yr[0] - py, yr[1] + py], xlabel: xl, ylabel: yl, ml: 56 });
        const r = S.linreg(x, y); p.dots(x, y, { cls: 'f-s1', r: 3.2 }); p.curve(t => r.a + r.b * t, { cls: 'st-ink', n: 2 });
        return p;
      };
      scatter(glace, noy, 'Cornets vendus par jour', 'Noyades par semaine').into(P[0]);
      const rg = S.resid(temp, glace), rn = S.resid(temp, noy);
      scatter(rg, rn, 'Cornets vendus (ajusté pour la température)', 'Noyades (ajusté)').into(P[1]);
      out.innerHTML = stat('Corrélation simple', '<i>r</i> = ' + fmt(S.corr(glace, noy), 2)) + stat('Corrélation partielle', '<i>r</i> = ' + fmt(S.corr(rg, rn), 2));
    }
  });

  // ---------------------------------------------------------------- Trois distributions (figure statique)
  (function () {
    const el = document.getElementById('d-dists'); if (!el) return;
    const defs = [
      ['Distribution normale', x => S.normPdf(x), [-3.5, 3.5], 0.45],
      ['Distribution log-normale', x => S.lognormPdf(x, 0.6, 0.7), [0, 10], 0.45],
      ['Distribution uniforme', x => (x >= 20 && x <= 80 ? 1 / 60 : 0), [0, 100], 0.022]
    ];
    el.innerHTML = '<div class="panels tri">' + defs.map(d => `<figure class="panel"><figcaption><span>${d[0]}</span></figcaption><div class="svg"></div><div class="legend"></div></figure>`).join('') + '</div>';
    Plot.baseW = Math.max(260, el.querySelector('.panel').clientWidth);
    el.querySelectorAll('.panel').forEach((p, i) => {
      const d = defs[i]; new Plot({ x: d[2], y: [0, d[3]], xlabel: 'Valeur', ylabel: 'Densité', h: 220, ml: 56 }).curve(d[1], { cls: 'st-s1', fill: 'f-s1', n: 400 }).into(p);
    });
  })();

  // ---------------------------------------------------------------- Distribution normale
  demo('d-normale', {
    controls: [
      { k: 'mu', label: 'μ', desc: 'moyenne', min: 130, max: 210, step: 1, val: MU },
      { k: 'sigma', label: 'σ', desc: 'écart-type', min: 8, max: 40, step: 1, val: SIGMA }
    ],
    button: false,
    panels: [['', 'Proportion des observations à ±1, ±2 et ±3 écarts-types de la moyenne']],
    draw(v, P, out) {
      const f = x => S.normPdf(x, v.mu, v.sigma), p = new Plot({ wide: true, h: 270, mt: 20, x: [50, 290], y: [0, 0.052], xlabel: 'Taille (cm)', ylabel: 'Densité', xticks: 10 });
      for (const k of [3, 2, 1]) p.curve(f, { from: v.mu - k * v.sigma, to: v.mu + k * v.sigma, fill: 'f-s1', fillCls: 'wash2' });
      p.curve(f, { cls: 'st-s1', n: 300 }).vline(v.mu, { label: 'μ' });
      for (const k of [1, 2, 3]) { p.vline(v.mu - k * v.sigma, { cls: 'ref0', label: `−${k}σ` }); p.vline(v.mu + k * v.sigma, { cls: 'ref0', label: `+${k}σ` }); }
      p.into(P[0]);
      out.innerHTML = [1, 2, 3].map(k => stat(`Entre ${v.mu - k * v.sigma} et ${v.mu + k * v.sigma} cm (±${k}σ)`, pct(2 * S.normCdf(k) - 1))).join('');
    }
  });

  // ---------------------------------------------------------------- Échantillonnage aléatoire
  const popPanel = (mu, sigma, sample, cls) => {
    const p = new Plot({ x: [mu - 4 * sigma, mu + 4 * sigma], y: [0, S.normPdf(0, 0, sigma) * 1.12], xlabel: 'Taille (cm)', ylabel: 'Densité', ml: 56 });
    p.curve(x => S.normPdf(x, mu, sigma), { cls: 'st-' + cls, fill: 'f-' + cls, n: 200 }).vline(mu);
    if (sample) p.dots(Array.from(sample).slice(0, 150), x => S.normPdf(x, mu, sigma), { cls: 'f-ink', r: 3.5 });
    return p;
  };
  const samplePanel = (sample, lo, hi, m) => {
    const h = S.hist(sample, lo, hi, 32);
    return new Plot({ x: [lo, hi], y: [0, Math.max(3, h.max * 1.15)], xlabel: 'Taille (cm)', ylabel: 'Fréquence' }).bars(h, { cls: 'f-s1', unit: 'cm' }).vline(m, { cls: 'ref' });
  };

  demo('d-ech', {
    controls: [
      { k: 'mu', label: 'μ', desc: 'moyenne de la population', min: 150, max: 190, step: 1, val: MU },
      { k: 'sigma', label: 'σ', desc: 'écart-type de la population', min: 5, max: 40, step: 1, val: SIGMA },
      { k: 'n', label: '<i>n</i>', desc: 'taille de l’échantillon', min: 2, max: 1000, step: 1, val: 5, log: true }
    ],
    button: 'Tirer un nouvel échantillon',
    panels: [['A', 'Distribution de la taille dans la population'], ['B', 'Distribution de l’échantillon aléatoire']],
    draw(v, P, out) {
      const s = S.rnorm(v.n, v.mu, v.sigma), m = S.mean(s), sd = S.sd(s, m);
      popPanel(v.mu, v.sigma, s, 's1').legend('s1', 'Population', 'ln').legend('ink', 'Observations échantillonnées').legend('ink', 'μ', 'dash').into(P[0]);
      samplePanel(s, v.mu - 4 * v.sigma, v.mu + 4 * v.sigma, m).legend('s1', 'Échantillon').legend('ink', 'Moyenne de l’échantillon', 'dash').into(P[1]);
      out.innerHTML = stat('Moyenne de la population, μ', fmt(v.mu, 0)) + stat('Moyenne de l’échantillon, <i>Ȳ</i>', fmt(m, 1)) + stat('Écart-type de la population, σ', fmt(v.sigma, 0)) + stat('Écart-type de l’échantillon, <i>S</i>', fmt(sd, 1));
    }
  });

  // ---------------------------------------------------------------- Distribution d'échantillonnage
  demo('d-echdist', {
    controls: [
      { k: 'mu', label: 'μ', desc: 'moyenne', min: 150, max: 190, step: 1, val: MU },
      { k: 'sigma', label: 'σ', desc: 'écart-type', min: 5, max: 40, step: 1, val: SIGMA },
      { k: 'n', label: '<i>n</i>', desc: 'taille de chaque échantillon', min: 2, max: 500, step: 1, val: 20, log: true },
      { k: 'N', label: 'Échantillons', desc: 'nombre de répétitions', min: 10, max: 5000, step: 10, val: 2000, log: true }
    ],
    panels: [['A', 'Population et dernier échantillon'], ['B', 'Distribution d’échantillonnage de la moyenne']],
    note: 'Les deux panneaux partagent la même échelle horizontale : on voit directement que les moyennes varient beaucoup moins que les observations individuelles.',
    draw(v, P, out) {
      const lo = v.mu - 4 * v.sigma, hi = v.mu + 4 * v.sigma, se = v.sigma / Math.sqrt(v.n);
      let last; const r = S.simMeans(v.N, v.n, n => (last = S.rnorm(n, v.mu, v.sigma)));
      const mm = S.mean(r.m), sm = S.sd(r.m, mm);
      popPanel(v.mu, v.sigma, last, 's1').legend('s1', 'Population', 'ln').legend('ink', `Observations du dernier échantillon (n = ${v.n})`).legend('ink', 'μ', 'dash').into(P[0]);
      const h = S.hist(r.m, lo, hi, 96);
      new Plot({ x: [lo, hi], y: [0, h.max * 1.12], xlabel: 'Moyenne de l’échantillon (cm)', ylabel: 'Fréquence' })
        .bars(h, { cls: 'f-s3', unit: 'cm', what: 'moyennes' }).curve(x => S.normPdf(x, v.mu, se) * v.N * h.w, { cls: 'st-ink', n: 400 })
        .legend('s3', `Moyennes de ${v.N} échantillons`).legend('ink', 'Distribution théorique', 'ln').into(P[1]);
      out.innerHTML = stat('Moyenne des moyennes', fmt(mm, 2)) + stat('μ', fmt(v.mu, 0)) + stat('Écart-type des moyennes (simulation)', fmt(sm, 2)) + stat('Erreur standard théorique, σ / √<i>n</i>', fmt(se, 2));
    }
  });

  // ---------------------------------------------------------------- Intervalle de confiance
  demo('d-ic', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'taille de chaque échantillon', min: 2, max: 1000, step: 1, val: 30, log: true },
      { k: 'ic', label: 'Niveau de confiance', min: 0.5, max: 0.99, step: 0.01, val: 0.95, fmt: x => fmt(100 * x, 0) + ' %' },
      { k: 'N', label: 'Échantillons', desc: 'répétitions', min: 100, max: 5000, step: 100, val: 1000, log: true }
    ],
    panels: [['A', 'Distribution d’échantillonnage de la moyenne'], ['B', 'Intervalles de confiance des 100 premiers échantillons']],
    note: 'Population : μ = 170 cm, σ = 20 cm. Comme σ est connu ici, les intervalles sont calculés avec la distribution normale : Ȳ ± Z × σ/√n.',
    draw(v, P, out) {
      const se = SIGMA / Math.sqrt(v.n), z = S.normInv(1 - (1 - v.ic) / 2), lo = MU - z * se, hi = MU + z * se, xr = [MU - 4.2 * se, MU + 4.2 * se];
      const m = S.simMeans(v.N, v.n, n => S.rnorm(n, MU, SIGMA)).m; let inside = 0;
      for (let i = 0; i < m.length; i++) if (m[i] >= lo && m[i] <= hi) inside++;
      const h = S.hist(m, xr[0], xr[1], 60);
      new Plot({ x: xr, y: [0, h.max * 1.15], xlabel: 'Moyenne de l’échantillon (cm)', ylabel: 'Fréquence' })
        .bars(h, { cls: c => (c < lo || c > hi ? 'f-bad' : 'f-s3'), dec: 2, unit: 'cm', what: 'moyennes' })
        .vline(lo, { cls: 'ref' }).vline(hi, { cls: 'ref' }).vline(MU, { cls: 'ref0' })
        .legend('s3', `Moyennes dans μ ± ${fmt(z, 2)} erreurs standard`).legend('bad', 'Moyennes à l’extérieur').into(P[0]);
      const p = new Plot({ x: xr, y: [-1, 100], xlabel: 'Taille (cm)', ylabel: 'Échantillon', h: 330 }); let hit = 0;
      for (let i = 0; i < 100; i++) {
        const a = m[i] - z * se, b = m[i] + z * se, ok = a <= MU && MU <= b; if (ok) hit++;
        p.interval(a, b, m[i], i, ok ? 's3' : 'bad', `Échantillon ${i + 1}\nȲ = ${fmt(m[i], 1)} ; IC [${fmt(a, 1)}, ${fmt(b, 1)}]`);
      }
      p.vline(MU, { cls: 'ref' }).legend('s3', 'L’intervalle inclut μ').legend('bad', 'L’intervalle n’inclut pas μ').legend('ink', 'μ = 170', 'dash').into(P[1]);
      out.innerHTML = stat(`<i>Z</i> critique`, fmt(z, 3)) + stat('Erreur standard, σ / √<i>n</i>', fmt(se, 2)) + stat('Demi-largeur de l’intervalle', '± ' + fmt(z * se, 2) + ' <small>cm</small>') +
        stat(`Moyennes dans μ ± ${fmt(z, 2)} ES (panneau A)`, pct(inside / v.N)) + stat('Intervalles incluant μ (panneau B)', hit + ' <small>sur 100</small>');
    }
  });

  // ---------------------------------------------------------------- Théorème central limite
  demo('d-tcl', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'taille de chaque échantillon', min: 1, max: 300, step: 1, val: 2, log: true },
      { k: 'N', label: 'Échantillons', desc: 'répétitions', min: 100, max: 5000, step: 100, val: 2000, log: true }
    ],
    panels: [['A', 'Distribution de la population (exponentielle)'], ['B', 'Distribution du dernier échantillon'], ['C', 'Distribution d’échantillonnage de la moyenne']],
    draw(v, P, out) {
      const sc = 10, se = sc / Math.sqrt(v.n); let last;
      const m = S.simMeans(v.N, v.n, n => (last = S.rexp(n, sc))).m;
      new Plot({ x: [0, 60], y: [0, 0.11], xlabel: 'Valeur', ylabel: 'Densité', ml: 56 }).curve(x => S.expPdf(x, sc), { cls: 'st-s1', fill: 'f-s1' }).vline(sc).legend('s1', 'Population', 'ln').legend('ink', 'μ = 10', 'dash').into(P[0]);
      const hb = S.hist(last, 0, 60, 30);
      new Plot({ x: [0, 60], y: [0, Math.max(3, hb.max * 1.15)], xlabel: 'Valeur', ylabel: 'Fréquence' }).bars(hb, { cls: 'f-s1' }).vline(S.mean(last)).legend('s1', `Échantillon (n = ${v.n})`).legend('ink', 'Sa moyenne', 'dash').into(P[1]);
      const xr = [Math.max(0, sc - 4 * se), sc + 5 * se], h = S.hist(m, xr[0], xr[1], 60);
      new Plot({ wide: true, h: 250, xticks: 10, x: xr, y: [0, h.max * 1.15], xlabel: 'Moyenne de l’échantillon', ylabel: 'Fréquence' }).bars(h, { cls: 'f-s3', dec: 2, what: 'moyennes' })
        .curve(x => S.normPdf(x, sc, se) * v.N * h.w, { cls: 'st-ink', n: 300 }).legend('s3', `Moyennes de ${v.N} échantillons`).legend('ink', 'Distribution normale de même moyenne et erreur standard', 'ln').into(P[2]);
      out.innerHTML = stat('Moyenne des moyennes', fmt(S.mean(m), 2)) + stat('Écart-type des moyennes', fmt(S.sd(m), 2)) + stat('σ / √<i>n</i>', fmt(se, 2));
    }
  });

  // ---------------------------------------------------------------- Distribution t
  demo('d-t', {
    controls: [{ k: 'n', label: '<i>n</i>', desc: 'taille de l’échantillon', min: 2, max: 200, step: 1, val: 4, log: true }],
    button: false,
    panels: [['A', 'Distribution normale et distribution <i>t</i>'], ['B', 'Valeur critique (95 %) selon les degrés de liberté']],
    draw(v, P, out) {
      const df = v.n - 1, tc = S.tInv(0.975, df), z = 1.959964;
      new Plot({ x: [-5, 5], y: [0, 0.43], xlabel: 'Écart à la moyenne (en erreurs standard)', ylabel: 'Densité', xticks: 10 })
        .curve(x => S.normPdf(x), { cls: 'st-s1', n: 300 }).curve(x => S.tPdf(x, df), { cls: 'st-s2', fill: 'f-s2', n: 300 })
        .vline(-z, { cls: 'ref0', style: 'stroke:var(--s1)' }).vline(z, { cls: 'ref0', style: 'stroke:var(--s1)' }).vline(-tc, { cls: 'ref', style: 'stroke:var(--s2)' }).vline(tc, { cls: 'ref', style: 'stroke:var(--s2)' })
        .legend('s1', 'Normale standard (Z)', 'ln').legend('s2', `<i>t</i> à ${df} degré${df > 1 ? 's' : ''} de liberté`, 'ln').legend('ink', 'Valeurs critiques : 95 % de la distribution se trouve entre les deux', 'dash').into(P[0]);
      const p = new Plot({ x: [0, 60], y: [1.5, 5], xlabel: 'Degrés de liberté (n − 1)', ylabel: 'Valeur critique' });
      p.curve(d => (d < 1 ? 99 : S.tInv(0.975, d)), { cls: 'st-s2', from: 1, n: 240 }).curve(() => z, { cls: 'st-s1', n: 2 });
      if (df <= 60) p.dots([df], [Math.min(tc, 4.95)], { cls: 'f-s2', r: 5.5 });
      p.legend('s2', '<i>t</i> critique', 'ln').legend('s1', 'Z critique = 1.96', 'ln').into(P[1]);
      out.innerHTML = stat('Degrés de liberté', df) + stat('<i>Z</i><sub>0.025</sub>', fmt(z, 3)) + stat(`<i>t</i>(${df})<sub>0.025</sub>`, fmt(tc, 3)) + stat('Intervalle <i>t</i> par rapport à l’intervalle <i>Z</i>', '× ' + fmt(tc / z, 2));
    }
  });

  // ---------------------------------------------------------------- Deux populations
  const twoPop = (effet, s1, s2, extra) => {
    const lo = MU - 3.5 * SIGMA + Math.min(0, effet), hi = MU + 3.5 * SIGMA + Math.max(0, effet);
    const p = new Plot(Object.assign({ x: [lo, hi], y: [0, 0.0225], xlabel: 'Taille (cm)', ylabel: 'Densité', ml: 56 }, extra));
    p.curve(x => S.normPdf(x, MU, SIGMA), { cls: 'st-s1', fill: 'f-s1' }).curve(x => S.normPdf(x, MU + effet, SIGMA), { cls: 'st-s2', fill: 'f-s2' })
      .vline(MU, { cls: 'ref', style: 'stroke:var(--s1)' }).vline(MU + effet, { cls: 'ref', style: 'stroke:var(--s2)' });
    if (s1) { p.dots(Array.from(s1).slice(0, 100), x => S.normPdf(x, MU, SIGMA), { cls: 'f-s1', r: 3.5 }); p.dots(Array.from(s2).slice(0, 100), x => S.normPdf(x, MU + effet, SIGMA), { cls: 'f-s2', r: 3.5 }); }
    return p.legend('s1', 'Population placebo', 'ln').legend('s2', 'Population traitement', 'ln');
  };

  demo('d-deuxpop', {
    controls: [{ k: 'effet', label: 'Effet réel', desc: 'μ<sub>traitement</sub> − μ<sub>placebo</sub> (cm)', min: -30, max: 30, step: 1, val: 10 }],
    button: false,
    panels: [['', 'Distribution de la taille dans les populations dont proviennent les deux groupes']],
    draw(v, P, out) {
      twoPop(v.effet, null, null, { wide: true, xticks: 10 }).into(P[0]);
      out.innerHTML = stat('μ<sub>placebo</sub>', MU + ' cm') + stat('μ<sub>traitement</sub>', (MU + v.effet) + ' cm') +
        stat('Hypothèse vraie dans cette simulation', v.effet === 0 ? 'H<sub>0</sub> <small>(aucun effet)</small>' : 'H<sub>1</sub> <small>(effet de ' + (v.effet > 0 ? '+' : '') + v.effet + ' cm)</small>');
    }
  });

  demo('d-deuxech', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 1000, step: 1, val: 10, log: true },
      { k: 'effet', label: 'Effet réel', desc: 'cm', min: -20, max: 20, step: 1, val: 0 }
    ],
    button: 'Refaire l’expérience',
    panels: [['A', 'Populations et observations échantillonnées'], ['B', 'Distribution des deux échantillons']],
    draw(v, P, out) {
      const a = S.rnorm(v.n, MU, SIGMA), b = S.rnorm(v.n, MU + v.effet, SIGMA), ma = S.mean(a), mb = S.mean(b);
      const pa = twoPop(v.effet, a, b); pa.into(P[0]);
      const ha = S.hist(a, pa.x0, pa.x1, 30), hb = S.hist(b, pa.x0, pa.x1, 30);
      new Plot({ x: [pa.x0, pa.x1], y: [0, Math.max(3, ha.max, hb.max) * 1.15], xlabel: 'Taille (cm)', ylabel: 'Fréquence' })
        .bars(ha, { cls: 'f-s1', half: true, unit: 'cm', what: 'observations (placebo)' }).bars(hb, { cls: 'f-s2', half: true, unit: 'cm', what: 'observations (traitement)' })
        .vline(ma, { cls: 'ref', style: 'stroke:var(--s1)' }).vline(mb, { cls: 'ref', style: 'stroke:var(--s2)' })
        .legend('s1', 'Échantillon placebo').legend('s2', 'Échantillon traitement').legend('ink', 'Moyennes', 'dash').into(P[1]);
      out.innerHTML = stat('<i>Ȳ</i><sub>placebo</sub>', fmt(ma, 1)) + stat('<i>Ȳ</i><sub>traitement</sub>', fmt(mb, 1)) + stat('Différence observée', (mb - ma >= 0 ? '+' : '') + fmt(mb - ma, 1) + ' <small>cm</small>') + stat('Effet réel', (v.effet > 0 ? '+' : '') + v.effet + ' <small>cm</small>');
    }
  });

  // ---------------------------------------------------------------- IC autour d'une différence
  const seTheo = n => SIGMA * Math.sqrt(2 / n);
  demo('d-icdiff', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 500, step: 1, val: 20, log: true },
      { k: 'effet', label: 'Effet réel', desc: 'cm', min: -20, max: 20, step: 1, val: 0 },
      { k: 'ic', label: 'Niveau de confiance', min: 0.5, max: 0.99, step: 0.01, val: 0.95, fmt: x => fmt(100 * x, 0) + ' %' },
      { k: 'N', label: 'Expériences', desc: 'répétitions', min: 100, max: 5000, step: 100, val: 1000, log: true }
    ],
    button: 'Répéter les expériences',
    panels: [['A', 'Distribution d’échantillonnage de la différence des moyennes'], ['B', 'Intervalles de confiance des 100 premières expériences']],
    draw(v, P, out) {
      const se = seTheo(v.n), df = 2 * v.n - 2, tc = S.tInv(1 - (1 - v.ic) / 2, df), r = S.simTwoGroups(v.N, v.n, MU, MU + v.effet, SIGMA);
      const xr = [Math.min(0, v.effet) - 4.2 * se, Math.max(0, v.effet) + 4.2 * se], h = S.hist(r.d, xr[0], xr[1], 60);
      new Plot({ x: xr, y: [0, h.max * 1.15], xlabel: 'Différence observée, Ȳ traitement − Ȳ placebo (cm)', ylabel: 'Fréquence' })
        .bars(h, { cls: 'f-s4', unit: 'cm', what: 'expériences' }).curve(x => S.normPdf(x, v.effet, se) * v.N * h.w, { cls: 'st-ink', n: 300 })
        .vline(v.effet, { cls: 'ref' }).vline(0, { cls: 'ref0' })
        .legend('s4', `Différences de ${v.N} expériences`).legend('ink', 'Distribution théorique', 'ln').legend('ink', 'Effet réel (tirets), absence d’effet (pointillé)', 'dash').into(P[0]);
      let excl = 0, cover = 0, width = 0;
      for (let i = 0; i < v.N; i++) { const a = r.d[i] - tc * r.se[i], b = r.d[i] + tc * r.se[i]; if (a > 0 || b < 0) excl++; if (a <= v.effet && v.effet <= b) cover++; width += b - a; }
      const p = new Plot({ x: xr, y: [-1, 100], xlabel: 'Différence observée (cm)', ylabel: 'Expérience', h: 330 });
      for (let i = 0; i < 100; i++) {
        const a = r.d[i] - tc * r.se[i], b = r.d[i] + tc * r.se[i], ex = a > 0 || b < 0;
        p.interval(a, b, r.d[i], i, ex ? 's2' : 's1', `Expérience ${i + 1}\nd = ${fmt(r.d[i], 1)} ; IC [${fmt(a, 1)}, ${fmt(b, 1)}]`);
      }
      p.vline(v.effet, { cls: 'ref' }).vline(0, { cls: 'ref0' }).legend('s1', 'L’IC inclut 0 : H₀ non rejetée').legend('s2', 'L’IC exclut 0 : H₀ rejetée').into(P[1]);
      out.innerHTML = stat(`<i>t</i> critique (${df} dl)`, fmt(tc, 3)) + stat('Expériences où l’IC exclut 0 (H<sub>0</sub> rejetée)', pct(excl / v.N)) +
        stat('Expériences où l’IC inclut l’effet réel', pct(cover / v.N)) + stat('Largeur moyenne de l’IC', fmt(width / v.N, 1) + ' <small>cm</small>');
    }
  });

  // ---------------------------------------------------------------- Valeur p d'une expérience
  demo('d-p', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 500, step: 1, val: 20, log: true },
      { k: 'effet', label: 'Effet réel', desc: 'cm', min: -20, max: 20, step: 1, val: 0 }
    ],
    button: 'Refaire l’expérience',
    panels: [['', 'Distribution d’échantillonnage de la différence <em>si l’hypothèse nulle est vraie</em>, et différence observée']],
    draw(v, P, out) {
      const r = S.simTwoGroups(1, v.n, MU, MU + v.effet, SIGMA), d = r.d[0], se = r.se[0], df = 2 * v.n - 2, t = d / se, pv = S.tP2(t, df);
      const lim = Math.max(4.5 * se, Math.abs(d) * 1.25), f = x => S.tPdf(x / se, df) / se;
      const p = new Plot({ wide: true, h: 280, mt: 20, x: [-lim, lim], y: [0, f(0) * 1.18], xlabel: 'Différence entre les moyennes, Ȳ traitement − Ȳ placebo (cm)', ylabel: 'Densité', xticks: 10, ml: 56 });
      p.curve(f, { cls: 'st-ink', n: 400 }).curve(f, { from: -lim, to: -Math.abs(d), fill: 'f-bad', fillCls: 'wash2' }).curve(f, { from: Math.abs(d), to: lim, fill: 'f-bad', fillCls: 'wash2' })
        .vline(d, { cls: 'ref', style: 'stroke:var(--s2);stroke-width:2.5', label: 'observée' }).vline(-d, { cls: 'ref0' }).vline(0, { cls: 'ref0' });
      p.legend('ink', 'Distribution sous H₀', 'ln').legend('s2', 'Différence observée', 'dash').legend('bad', 'Résultats aussi extrêmes ou plus extrêmes : leur aire est la valeur p').into(P[0]);
      out.innerHTML = stat('Différence observée, <i>d</i>', (d >= 0 ? '+' : '') + fmt(d, 2) + ' <small>cm</small>') + stat('Erreur standard estimée', fmt(se, 2)) + stat(`<i>t</i>(${df}) = <i>d</i> / ES`, fmt(t, 2)) +
        stat('Valeur <i>p</i> bilatérale', pv < 0.001 ? '&lt; 0.001' : fmt(pv, 3)) + stat('Décision au seuil α = 0.05', pv < 0.05 ? 'Rejet de H<sub>0</sub>' : 'Non-rejet de H<sub>0</sub>');
    }
  });

  // ---------------------------------------------------------------- Distribution des valeurs p
  demo('d-pdist', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 500, step: 1, val: 20, log: true },
      { k: 'effet', label: 'Effet réel', desc: 'cm', min: -20, max: 20, step: 1, val: 0 },
      { k: 'alpha', label: 'α', desc: 'seuil', min: 0.01, max: 0.2, step: 0.01, val: 0.05, dec: 2 },
      { k: 'N', label: 'Expériences', desc: 'répétitions', min: 500, max: 10000, step: 500, val: 5000, log: true }
    ],
    button: 'Répéter les expériences',
    panels: [['A', 'Différences observées et région de rejet'], ['B', 'Distribution des valeurs <i>p</i> obtenues']],
    draw(v, P, out) {
      const se = seTheo(v.n), df = 2 * v.n - 2, tc = S.tInv(1 - v.alpha / 2, df), crit = tc * se, r = S.simTwoGroups(v.N, v.n, MU, MU + v.effet, SIGMA);
      const ps = new Float64Array(v.N); let sig = 0;
      for (let i = 0; i < v.N; i++) { ps[i] = S.tP2(r.d[i] / r.se[i], df); if (ps[i] < v.alpha) sig++; }
      const xr = [Math.min(0, v.effet) - 4.2 * se, Math.max(0, v.effet) + 4.2 * se], h = S.hist(r.d, xr[0], xr[1], 60);
      new Plot({ x: xr, y: [0, h.max * 1.15], xlabel: 'Différence observée (cm)', ylabel: 'Fréquence' })
        .bars(h, { cls: c => (Math.abs(c) > crit ? 'f-s2' : 'f-mute'), unit: 'cm', what: 'expériences' })
        .curve(x => S.normPdf(x, 0, se) * v.N * h.w, { cls: 'st-ink', dash: true, n: 300 }).vline(-crit, { cls: 'ref' }).vline(crit, { cls: 'ref' })
        .legend('s2', 'Région de rejet de H₀').legend('mute', 'Non-rejet').legend('ink', 'Distribution attendue sous H₀', 'dash').into(P[0]);
      const hp = S.hist(ps, 0, 1, 100);
      new Plot({ x: [0, 1], y: [0, Math.max(hp.max * 1.1, v.N / 100 * 2.2)], xlabel: 'Valeur p', ylabel: 'Fréquence', xticks: 5 })
        .bars(hp, { cls: (c) => (c < v.alpha ? 'f-s2' : 'f-mute'), dec: 2, what: 'expériences' })
        .legend('s2', `p < ${fmt(v.alpha, 2)}`).legend('mute', `p ≥ ${fmt(v.alpha, 2)}`).into(P[1]);
      out.innerHTML = stat(`Expériences avec <i>p</i> &lt; ${fmt(v.alpha, 2)}`, pct(sig / v.N)) +
        stat(v.effet === 0 ? 'H<sub>0</sub> est vraie : ces rejets sont des…' : 'H<sub>0</sub> est fausse : cette proportion est la…', v.effet === 0 ? 'erreurs de type I' : 'puissance');
    }
  });

  // ---------------------------------------------------------------- Types d'erreur
  demo('d-erreurs', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 500, step: 1, val: 20, log: true },
      { k: 'effet', label: 'Effet réel', desc: 'cm', min: -10, max: 10, step: 0.5, val: 0, dec: 1 },
      { k: 'alpha', label: 'α', desc: 'seuil', min: 0.01, max: 0.2, step: 0.01, val: 0.05, dec: 2 }
    ],
    button: 'Répéter les expériences',
    panels: [['A', 'Si l’hypothèse nulle est vraie (aucun effet)'], ['B', 'Avec l’effet réel choisi']],
    note: 'Chaque panneau montre les différences observées dans 5000 expériences simulées. Une surestimation est comptée ici comme erreur de type M lorsque l’effet significatif observé dépasse de plus de 50 % l’effet réel; ce critère est arbitraire.',
    draw(v, P, out) {
      const N = 5000, se = seTheo(v.n), df = 2 * v.n - 2, crit = S.tInv(1 - v.alpha / 2, df) * se, e = v.effet;
      const r = S.simTwoGroups(N, v.n, MU, MU + e, SIGMA), d0 = Array.from(r.d, x => x - e);
      const lim = Math.max(Math.abs(e) + 4.2 * se, crit * 1.5), xr = [-lim, lim];
      const hA = S.hist(d0, xr[0], xr[1], 80), hB = S.hist(r.d, xr[0], xr[1], 80), ymax = Math.max(hA.max, hB.max) * 1.15;
      let t1 = 0; for (const x of d0) if (Math.abs(x) > crit) t1++;
      new Plot({ mt: 20, x: xr, y: [0, ymax], xlabel: 'Différence observée (cm)', ylabel: 'Fréquence' })
        .bars(hA, { cls: c => (Math.abs(c) > crit ? 'f-bad' : 'f-mute'), unit: 'cm', what: 'expériences' }).vline(-crit).vline(crit).vline(0, { cls: 'ref0' })
        .legend('mute', 'Non-rejet de H₀ (décision correcte)').legend('bad', 'Rejet de H₀ : erreur de type I').legend('ink', 'Seuils de rejet', 'dash').into(P[0]);
      const kind = c => { if (Math.abs(c) <= crit) return e === 0 ? 'ok0' : 't2'; if (e === 0) return 't1'; if (Math.sign(c) !== Math.sign(e)) return 'S'; return Math.abs(c) > 1.5 * Math.abs(e) ? 'M' : 'ok'; };
      const col = { ok0: 'f-mute', t2: 'f-mute', t1: 'f-bad', S: 'f-bad', M: 'f-s4', ok: 'f-s3' };
      const cnt = { ok0: 0, t2: 0, t1: 0, S: 0, M: 0, ok: 0 }; let sumAbs = 0, nsig = 0;
      for (const x of r.d) { const k = kind(x); cnt[k]++; if (k !== 't2' && k !== 'ok0') { nsig++; sumAbs += Math.abs(x); } }
      const pB = new Plot({ mt: 20, x: xr, y: [0, ymax], xlabel: 'Différence observée (cm)', ylabel: 'Fréquence' })
        .bars(hB, { cls: c => col[kind(c)], unit: 'cm', what: 'expériences' }).vline(-crit).vline(crit).vline(0, { cls: 'ref0' });
      if (e !== 0) pB.vline(e, { cls: 'ref', style: 'stroke:var(--ink);stroke-width:2.5', label: 'effet réel' });
      if (e === 0) pB.legend('mute', 'Non-rejet de H₀ (décision correcte)').legend('bad', 'Rejet de H₀ : erreur de type I');
      else pB.legend('mute', 'Non-rejet : erreur de type II').legend('s3', 'Rejet, estimation raisonnable').legend('s4', 'Rejet, effet surestimé : type M').legend('bad', 'Rejet, mauvais signe : type S');
      pB.into(P[1]);
      out.innerHTML = e === 0
        ? stat('Erreurs de type I (panneau A)', pct(t1 / N)) + stat('Seuil α choisi', pct(v.alpha, 0)) + stat('Erreurs de type II, S ou M', 'impossibles <small>(aucun effet réel)</small>')
        : stat('Puissance (H<sub>0</sub> rejetée)', pct(nsig / N)) + stat('Erreurs de type II', pct(cnt.t2 / N)) +
          stat('Parmi les rejets : mauvais signe (type S)', nsig ? pct(cnt.S / nsig) : '–') + stat('Parmi les rejets : surestimation &gt; 50 % (type M)', nsig ? pct(cnt.M / nsig) : '–') +
          stat('Effet moyen observé lorsque significatif', nsig ? fmt(sumAbs / nsig, 1) + ' <small>cm (réel : ' + fmt(Math.abs(e), 1) + ')</small>' : '–');
    }
  });

  // ---------------------------------------------------------------- Degrés de liberté
  (function () {
    let key = '';
    demo('d-dl', {
      controls: [
        { k: 'n', label: '<i>n</i>', desc: 'nombre d’observations', min: 2, max: 10, step: 1, val: 5 },
        { k: 'cible', label: 'Moyenne imposée', min: 50, max: 150, step: 1, val: 100 }
      ],
      button: false,
      body: '<div class="dfgrid"></div>',
      draw(v, _p, out, el) {
        const grid = el.querySelector('.dfgrid');
        if (key !== v.n + '|' + v.cible) {
          key = v.n + '|' + v.cible;
          grid.innerHTML = Array.from({ length: v.n }, (_, i) => `<label>Observation ${i + 1}${i === v.n - 1 ? ' (déterminée)' : ''}<input type="number" step="1" ${i === v.n - 1 ? 'readonly' : `value="${Math.round(v.cible + 15 * S.randn())}"`}></label>`).join('');
          grid.oninput = () => update();
        }
        function update() {
          const inp = [...grid.querySelectorAll('input')]; let sum = 0;
          for (let i = 0; i < v.n - 1; i++) sum += parseFloat(inp[i].value) || 0;
          const last = v.cible * v.n - sum; inp[v.n - 1].value = +last.toFixed(4);
          out.innerHTML = stat('Somme requise (<i>n</i> × moyenne)', v.cible * v.n) + stat('Somme des ' + (v.n - 1) + ' valeurs libres', +sum.toFixed(4)) + stat('Dernière valeur, imposée', +last.toFixed(4)) + stat('Degrés de liberté', (v.n - 1) + ' <small>= n − 1</small>');
        }
        update();
      }
    });
  })();
})();
