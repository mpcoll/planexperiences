/* Cours 8 — Plans en blocs aléatoires : simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 0) => fmt(100 * v, d) + ' %';
  const METH = ['Méth. A', 'Méth. B', 'Méth. C'];
  const EDUC = ['Secondaire et moins', 'Collégial', 'Universitaire'];

  // ---------------------------------------------------------------- Lois F (centrale et non centrale)
  const fCdf = (x, d1, d2) => (x <= 0 ? 0 : S.ibeta(d1 / 2, d2 / 2, d1 * x / (d1 * x + d2)));
  const fP = (x, d1, d2) => (Number.isFinite(x) ? 1 - fCdf(x, d1, d2) : NaN);
  const fInvCache = {};
  function fInv(p, d1, d2) {
    const key = p + '|' + d1 + '|' + d2; if (key in fInvCache) return fInvCache[key];
    let lo = 0, hi = 10; while (fCdf(hi, d1, d2) < p) hi *= 2;
    for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (fCdf(m, d1, d2) < p) lo = m; else hi = m; }
    return (fInvCache[key] = (lo + hi) / 2);
  }
  // P(F' > x) pour une loi F non centrale (paramètre de non-centralité lambda) : somme pondérée de Poisson
  function ncfSf(x, d1, d2, lam) {
    const y = d1 * x / (d1 * x + d2), h = lam / 2; let cdf = 0;
    const jmax = Math.ceil(h + 12 * Math.sqrt(h + 1) + 20);
    for (let j = 0; j <= jmax; j++) {
      const w = Math.exp(-h + j * Math.log(h || 1e-300) - S.lgamma(j + 1));
      if (h === 0 && j > 0) break;
      cdf += (h === 0 ? 1 : w) * S.ibeta(d1 / 2 + j, d2 / 2, y);
    }
    return Math.max(0, Math.min(1, 1 - cdf));
  }
  const pTxt = p => (p < 0.001 ? '< 0.001' : fmt(p, 3));

  // ---------------------------------------------------------------- ANOVA à deux voies, plan équilibré
  // y[i][j] = tableau des n observations du niveau i du facteur dans le bloc j.
  // model : 'A' (facteur seul), 'AB' (facteur + bloc), 'AxB' (facteur + bloc + interaction)
  function anova(y, model, names) {
    const k = y.length, b = y[0].length, n = y[0][0].length, N = k * b * n;
    let g = 0; const mi = new Array(k).fill(0), mj = new Array(b).fill(0), mij = [];
    for (let i = 0; i < k; i++) { mij.push([]); for (let j = 0; j < b; j++) { const m = S.mean(y[i][j]); mij[i].push(m); mi[i] += m / b; mj[j] += m / k; g += m / (k * b); } }
    let sst = 0, ssw = 0, ssab = 0;
    for (let i = 0; i < k; i++) for (let j = 0; j < b; j++) {
      ssab += n * (mij[i][j] - mi[i] - mj[j] + g) ** 2;
      for (const v of y[i][j]) { sst += (v - g) ** 2; ssw += (v - mij[i][j]) ** 2; }
    }
    let ssa = 0, ssb = 0; for (const m of mi) ssa += b * n * (m - g) ** 2; for (const m of mj) ssb += k * n * (m - g) ** 2;
    const rows = [{ src: names[0], ss: ssa, df: k - 1 }];
    let sse, dfe;
    if (model === 'A') { sse = sst - ssa; dfe = N - k; }
    else {
      rows.push({ src: names[1], ss: ssb, df: b - 1 });
      if (model === 'AxB') { rows.push({ src: names[2], ss: ssab, df: (k - 1) * (b - 1) }); sse = ssw; dfe = N - k * b; }
      else { sse = sst - ssa - ssb; dfe = (N - k - b + 1); }
    }
    const mse = sse / dfe;
    rows.forEach(r => { r.ms = r.ss / r.df; r.F = r.ms / mse; r.p = fP(r.F, r.df, dfe); });
    rows.push({ src: 'Erreur', ss: sse, df: dfe, ms: mse });
    rows.push({ src: 'Total', ss: sst, df: N - 1 });
    return { rows, mi, mj, mij, g, mse, dfe, sst };
  }
  const aovTable = (title, rows) => `<div class="aov"><h5>${title}</h5><div class="scroll-x"><table class="t"><tr><th>Source</th><th>SC</th><th>dl</th><th>MC</th><th><i>F</i></th><th><i>p</i></th></tr>` +
    rows.map(r => `<tr><td>${r.src}</td><td>${fmt(r.ss, 2)}</td><td>${r.df}</td><td>${r.ms != null ? fmt(r.ms, 2) : ''}</td><td>${r.F != null ? fmt(r.F, 2) : ''}</td><td>${r.p != null ? pTxt(r.p) : ''}</td></tr>`).join('') + '</table></div></div>';

  // Graphique à axe horizontal catégoriel : remplace les étiquettes 1, 2, 3... par des noms
  function catPlot(o, cats) {
    const p = new Plot(Object.assign({ x: [0.5, cats.length + 0.5], xticks: cats.length }, o));
    const svg = p.svg.bind(p);
    p.svg = () => { let s = svg(); cats.forEach((c, i) => { s = s.replace(`text-anchor="middle">${i + 1}</text>`, `text-anchor="middle">${c}</text>`); }); return s; };
    return p;
  }
  // Ligne brisée reliant des points (x croissants)
  function poly(p, xs, ys, cls, dash) {
    const f = x => { let i = 0; while (i < xs.length - 2 && x > xs[i + 1]) i++; const t = (x - xs[i]) / (xs[i + 1] - xs[i]); return ys[i] + t * (ys[i + 1] - ys[i]); };
    p.curve(f, { cls, from: xs[0], to: xs[xs.length - 1], n: 120, dash });
  }
  const jit = w => (Math.random() - 0.5) * w;
  const range = a => { let lo = Infinity, hi = -Infinity; for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v; } return [lo, hi]; };

  // ================================================================ 1. Assignation avec ou sans blocage (rang QI)
  (function () {
    const K = 3, B = 10;
    const people = []; for (let r = 1; r <= B; r++) for (let c = 0; c < K; c++) people.push(r);
    const assign = blocs => {
      const g = [[], [], []];
      if (blocs) for (let r = 1; r <= B; r++) S.shuffle([0, 1, 2]).forEach(m => g[m].push(r));
      else { const p = S.shuffle(people.slice()); p.forEach((r, i) => g[Math.floor(i / B)].push(r)); }
      return g.map(a => a.sort((x, y) => x - y));
    };
    const spread = g => { const m = g.map(a => S.mean(a)); return Math.max(...m) - Math.min(...m); };
    demo('d-assign8', {
      seg: { k: 'mode', val: 'sans', options: [['sans', 'Sans blocage'], ['blocs', 'En blocs (rang QI)']] },
      button: 'Réassigner',
      body: '<div class="iqgrid"></div><div class="legend" style="padding:0 20px"><span><i class="bg-s1" style="opacity:.25"></i>Rang QI faible</span><span><i class="bg-s1"></i>Rang QI élevé</span></div>',
      note: 'Chaque case est une personne; le chiffre indique son bloc (rang QI de 1 à 10, trois personnes par rang). Les 30 personnes sont réparties en trois groupes de 10.',
      draw(v, _p, out, el) {
        const g = assign(v.mode === 'blocs');
        el.querySelector('.iqgrid').innerHTML = g.map((a, m) => `<div class="iqcol"><h5>Méthode ${'ABC'[m]}</h5>${a.map(r => `<span style="--a:${(0.12 + 0.88 * (r - 1) / 9).toFixed(2)}">${r}</span>`).join('')}<p>Rang moyen : <b>${fmt(S.mean(a), 1)}</b></p></div>`).join('');
        let big = 0; const R = 4000; for (let i = 0; i < R; i++) if (spread(assign(v.mode === 'blocs')) >= 1.5) big++;
        out.innerHTML = stat('Écart entre le rang moyen le plus élevé et le plus faible', fmt(spread(g), 1)) +
          stat('Assignations (sur 4000) avec un écart d’au moins 1.5 rang', pct(big / R, 1));
      }
    });
  })();

  // ================================================================ 2. PBCC : ANOVA avec ou sans blocage
  (function () {
    const K = 3, B = 10;
    const simulate = v => {
      const y = [];
      for (let i = 0; i < K; i++) {
        const mu = [v.a, v.b, v.c][i]; y.push([]);
        for (let j = 0; j < B; j++) { const pi = v.e * (j - 4.5) / 4.5; y[i].push([Math.max(0, Math.round(mu + pi + v.s * S.randn()))]); }
      }
      return y;
    };
    demo('d-pbcc', {
      controls: [
        { k: 'a', label: 'Méthode A', desc: 'moyenne (mots)', min: 5, max: 25, step: 0.5, val: 10, dec: 1 },
        { k: 'b', label: 'Méthode B', desc: 'moyenne (mots)', min: 5, max: 25, step: 0.5, val: 11, dec: 1 },
        { k: 'c', label: 'Méthode C', desc: 'moyenne (mots)', min: 5, max: 25, step: 0.5, val: 12, dec: 1 },
        { k: 'e', label: 'Effet du bloc', desc: 'écart du bloc 10 par rapport à la moyenne', min: 0, max: 10, step: 0.5, val: 4, dec: 1 },
        { k: 's', label: 'Erreur', desc: 'écart-type résiduel σ', min: 0.5, max: 8, step: 0.5, val: 2, dec: 1 }
      ],
      button: 'Nouvelle expérience',
      panels: [['A', 'Mots retenus selon le bloc (rang QI) et la méthode'], ['B', 'Résidus selon l’analyse']],
      body: '<div class="aovs"></div>',
      note: 'Données simulées : 30 personnes, 10 blocs de 3 (rang QI), une personne par méthode dans chaque bloc. L’effet du bloc augmente linéairement du rang 1 au rang 10; les scores sont arrondis au mot près. La puissance est estimée sur 2000 expériences simulées avec les mêmes paramètres.',
      draw(v, P, out, el) {
        const y = simulate(v), names = ['Méthode', 'Bloc (rang QI)'];
        const r0 = anova(y, 'A', names), r1 = anova(y, 'AB', names);
        const all = []; y.forEach(a => a.forEach(c => all.push(c[0])));
        const [lo, hi] = range(all), pad = Math.max(1, (hi - lo) * 0.08);
        const p = new Plot({ x: [0.5, 10.5], y: [Math.max(0, lo - pad), hi + pad], xlabel: 'Bloc (rang QI)', ylabel: 'Mots retenus', xticks: 10 });
        const xs = Array.from({ length: B }, (_, j) => j + 1);
        for (let i = 0; i < K; i++) {
          const ys = y[i].map(c => c[0]), cls = 's' + (i + 1);
          poly(p, xs, ys, 'st-' + cls); p.dots(xs.map(x => x + (i - 1) * 0.12), ys, { cls: 'f-' + cls, r: 3.6, tip: (x, yy) => `${METH[i]}, bloc ${Math.round(x)}\n${yy} mots` });
          p.legend(cls, METH[i]);
        }
        p.into(P[0]);
        // Résidus
        const res0 = [], res1 = [];
        for (let i = 0; i < K; i++) for (let j = 0; j < B; j++) { const yy = y[i][j][0]; res0.push([i, yy - r0.mi[i]]); res1.push([i, yy - r1.mi[i] - r1.mj[j] + r1.g]); }
        const m = Math.max(1, ...res0.map(r => Math.abs(r[1])), ...res1.map(r => Math.abs(r[1]))) * 1.12;
        const q = catPlot({ y: [-m, m], ylabel: 'Résidu (mots)', xlabel: 'Méthode' }, METH);
        q.dots(res0.map(r => r[0] + 1 - 0.17 + jit(0.16)), res0.map(r => r[1]), { cls: 'f-mute', r: 3.4 });
        q.dots(res1.map(r => r[0] + 1 + 0.17 + jit(0.16)), res1.map(r => r[1]), { cls: 'f-s4', r: 3.4 });
        q.curve(() => 0, { cls: 'st-ink', dash: true, n: 2 });
        q.legend('mute', 'Sans blocage').legend('s4', 'Avec blocage').into(P[1]);
        el.querySelector('.aovs').innerHTML = aovTable('Analyse de la variance sans blocage', r0.rows) + aovTable('Analyse de la variance avec blocage', r1.rows);
        // Puissance (2000 expériences)
        const R = 2000, c0 = fInv(0.95, 2, 27), c1 = fInv(0.95, 2, 18); let w0 = 0, w1 = 0;
        for (let r = 0; r < R; r++) { const yy = simulate(v); if (anova(yy, 'A', names).rows[0].F > c0) w0++; if (anova(yy, 'AB', names).rows[0].F > c1) w1++; }
        out.innerHTML = stat('<i>F</i> méthode sans blocage', fmt(r0.rows[0].F, 2) + ` <small>p ${r0.rows[0].p < 0.001 ? '< 0.001' : '= ' + fmt(r0.rows[0].p, 3)}</small>`) +
          stat('<i>F</i> méthode avec blocage', fmt(r1.rows[0].F, 2) + ` <small>p ${r1.rows[0].p < 0.001 ? '< 0.001' : '= ' + fmt(r1.rows[0].p, 3)}</small>`) +
          stat('Part de la SC totale due aux blocs', pct(r1.rows[1].ss / r1.sst)) +
          stat('Puissance estimée sans blocage', pct(w0 / R)) + stat('Puissance estimée avec blocage', pct(w1 / R));
      }
    });
  })();

  // ================================================================ 3. Additivité et transformation logarithmique
  (function () {
    const DATA = {
      add: [[2, 4, 6, 8], [4, 6, 8, 10], [0, 2, 4, 6], [10, 12, 14, 16]],
      inter: [[2, 4, 6, 8], [10, 8, 6, 4], [0, 2, 4, 6], [16, 14, 12, 10]],
      mult: [1.5, 8, 2.4, 0.8].map(p => [1, 2, 4, 6].map(d => p * d))
    };
    demo('d-additif', {
      seg: { k: 'cas', val: 'add', options: [['add', 'Effets additifs'], ['inter', 'Interaction'], ['mult', 'Effets multiplicatifs'], ['log', 'Multiplicatifs, log(Y)']] },
      button: false,
      panels: [['A', 'Intensité des tremblements selon la portée et le médicament'], ['B', 'Écarts au modèle additif (interaction bloc × facteur)']],
      note: 'Données fictives sans erreur aléatoire, inspirées de l’exemple des rats (4 médicaments, 4 portées). Le panneau B montre, pour chaque cellule, \\(Y_{ij} - \\bar{Y}_{i\\cdot} - \\bar{Y}_{\\cdot j} + \\bar{Y}_{\\cdot\\cdot}\\) : ce qui reste une fois retirés l’effet du médicament et celui de la portée.',
      draw(v, P, out) {
        const log = v.cas === 'log', base = DATA[log ? 'mult' : v.cas];
        const y = base.map(row => row.map(x => (log ? Math.log(x) : x)));   // y[portée][médicament]
        const b = 4, k = 4; let g = 0; const mj = [0, 0, 0, 0], mi = [0, 0, 0, 0];
        for (let j = 0; j < b; j++) for (let i = 0; i < k; i++) { g += y[j][i] / 16; mj[j] += y[j][i] / 4; mi[i] += y[j][i] / 4; }
        const [lo, hi] = range(y.flat()), pad = (hi - lo) * 0.1;
        const p = catPlot({ y: [Math.min(0, lo - pad), hi + pad], xlabel: 'Portée (bloc)', ylabel: log ? 'log(intensité)' : 'Intensité des tremblements' }, ['Portée 1', 'Portée 2', 'Portée 3', 'Portée 4']);
        const xs = [1, 2, 3, 4];
        for (let i = 0; i < k; i++) { const cls = 's' + (i + 1); poly(p, xs, y.map(r => r[i]), 'st-' + cls); p.dots(xs, y.map(r => r[i]), { cls: 'f-' + cls, r: 4 }); p.legend(cls, 'Médicament ' + 'ABCD'[i]); }
        p.into(P[0]);
        let ssi = 0, sst = 0; const res = [];
        for (let j = 0; j < b; j++) for (let i = 0; i < k; i++) { const e = y[j][i] - mi[i] - mj[j] + g; res.push([j, i, e]); ssi += e * e; sst += (y[j][i] - g) ** 2; }
        const m = Math.max(0.5, ...res.map(r => Math.abs(r[2]))) * 1.15;
        const q = catPlot({ y: [-m, m], xlabel: 'Portée (bloc)', ylabel: 'Écart au modèle additif' }, ['Portée 1', 'Portée 2', 'Portée 3', 'Portée 4']);
        q.curve(() => 0, { cls: 'st-ink', dash: true, n: 2 });
        for (let i = 0; i < k; i++) { const cls = 's' + (i + 1); q.dots(res.filter(r => r[1] === i).map(r => r[0] + 1 + (i - 1.5) * 0.12), res.filter(r => r[1] === i).map(r => r[2]), { cls: 'f-' + cls, r: 4 }); q.legend(cls, 'Médicament ' + 'ABCD'[i]); }
        q.into(P[1]);
        out.innerHTML = stat('SC de l’interaction bloc × facteur', fmt(ssi, 2)) + stat('Part de la SC totale', pct(ssi / sst, 1)) +
          stat('Le modèle additif convient-il?', ssi / sst < 1e-6 ? 'Oui' : 'Non');
      }
    });
  })();

  // ================================================================ 4. Quand le blocage est-il avantageux? (puissance théorique)
  demo('d-efficacite', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'niveaux du facteur', min: 2, max: 6, step: 1, val: 3 },
      { k: 'b', label: '<i>b</i>', desc: 'nombre de blocs', min: 3, max: 30, step: 1, val: 10 },
      { k: 'f', label: '<i>f</i>', desc: 'taille d’effet de Cohen', min: 0.1, max: 0.8, step: 0.01, val: 0.4, dec: 2 },
      { k: 'rho', label: 'ρ', desc: 'part de la variance due aux blocs', min: 0, max: 0.6, step: 0.01, val: 0.2, fmt: x => pct(x) }
    ],
    button: false,
    panels: [['', 'Puissance du test du facteur (α = 0.05) selon la part de la variance expliquée par les blocs']],
    note: 'Calcul théorique avec la loi <i>F</i> non centrale. La variance des observations à l’intérieur d’une condition est fixée à 1 : ρ en est la part attribuable aux blocs, 1 − ρ la part résiduelle. Sans blocage, la variance des blocs s’ajoute à l’erreur (approximation : on traite cette erreur comme une variance aléatoire de 1).',
    draw(v, P, out) {
      const k = v.k, b = v.b, N = k * b, d1 = k - 1, dB = (k - 1) * (b - 1), dC = N - k;
      const cB = fInv(0.95, d1, dB), cC = fInv(0.95, d1, dC);
      const powB = rho => ncfSf(cB, d1, dB, N * v.f * v.f / Math.max(1e-9, 1 - rho));
      const powC = ncfSf(cC, d1, dC, N * v.f * v.f);
      const pts = []; for (let i = 0; i <= 60; i++) { const r = 0.6 * i / 60; pts.push([r, powB(r)]); }
      let cross = null; for (let i = 0; i < pts.length - 1; i++) if (pts[i][1] < powC && pts[i + 1][1] >= powC) { cross = pts[i][0] + (powC - pts[i][1]) / (pts[i + 1][1] - pts[i][1]) * (pts[i + 1][0] - pts[i][0]); break; }
      if (pts[0][1] >= powC) cross = 0;
      const p = new Plot({ wide: true, h: 300, mt: 22, x: [0, 0.6], y: [0, 1], xlabel: 'Part de la variance due aux blocs, ρ (%)', ylabel: 'Puissance', xticks: 6 });
      const s = p.svg.bind(p); p.svg = () => s().replace(/text-anchor="middle">(0\.\d+|0)<\/text>/g, (m0, a) => `text-anchor="middle">${Math.round(100 * a)}</text>`);
      if (cross != null && cross > 0) p.band(0, cross, 'f-s2');
      p.curve(() => powC, { cls: 'st-s2', n: 2 });
      poly(p, pts.map(q => q[0]), pts.map(q => q[1]), 'st-s1');
      if (cross != null) p.vline(cross, { cls: 'ref0' });
      p.vline(v.rho, { cls: 'ref', label: 'ρ choisi' });
      p.legend('s1', `Avec blocage (dl erreur = ${dB})`, 'ln').legend('s2', `Sans blocage (dl erreur = ${dC})`, 'ln');
      if (cross > 0) p.legend('s2', 'Zone où le plan sans blocage est plus puissant');
      p.into(P[0]);
      out.innerHTML = stat('Puissance avec blocage', pct(powB(v.rho))) + stat('Puissance sans blocage', pct(powC)) +
        stat('<i>F</i> critique avec / sans blocage', fmt(cB, 2) + ' / ' + fmt(cC, 2)) +
        stat('Seuil de rentabilité du blocage', cross == null ? '> 60 %' : 'ρ ≈ ' + pct(cross, 1));
    }
  });

  // ================================================================ 5. Carré latin aléatoire ou équilibré
  (function () {
    const L = 'ABCDEF';
    function randomLatin(k) {
      const rows = S.shuffle([...Array(k).keys()]), cols = S.shuffle([...Array(k).keys()]), sym = S.shuffle([...Array(k).keys()]);
      return rows.map(r => cols.map(c => sym[(r + c) % k]));
    }
    function williams(k) {
      const first = [0]; for (let i = 1; first.length < k; i++) { first.push(i); if (first.length < k) first.push(k - i); }
      let sq = []; for (let r = 0; r < k; r++) sq.push(first.map(x => (x + r) % k));
      if (k % 2) sq = sq.concat(sq.map(row => row.slice().reverse()));
      const sym = S.shuffle([...Array(k).keys()]);
      return S.shuffle(sq).map(row => row.map(x => sym[x]));
    }
    demo('d-carre', {
      controls: [{ k: 'k', label: '<i>k</i>', desc: 'nombre de conditions', min: 3, max: 6, step: 1, val: 4 }],
      seg: { k: 'mode', val: 'latin', options: [['latin', 'Carré latin aléatoire'], ['will', 'Carré latin équilibré']] },
      button: 'Tirer un nouveau carré',
      body: '<div class="lsq"></div>',
      note: 'Rangées : participants (ou niveaux d’une première variable de blocage). Colonnes : position dans la séquence (ou niveaux d’une seconde variable de blocage). Le carré aléatoire est obtenu en permutant au hasard les rangées, les colonnes et les étiquettes d’un carré cyclique. Le carré équilibré suit la construction de Williams; lorsque <i>k</i> est impair, il faut deux carrés (2<i>k</i> séquences).',
      draw(v, _p, out, el) {
        const k = v.k, sq = v.mode === 'latin' ? randomLatin(k) : williams(k);
        el.querySelector('.lsq').innerHTML = `<div class="scroll-x"><table class="t lsq-t"><tr><th>Participant</th>${Array.from({ length: k }, (_, c) => `<th>Position ${c + 1}</th>`).join('')}</tr>` +
          sq.map((row, r) => `<tr><th>${r + 1}</th>${row.map(x => `<td>${L[x]}</td>`).join('')}</tr>`).join('') + '</table></div>';
        let okR = true, okC = true;
        sq.forEach(row => { if (new Set(row).size !== k) okR = false; });
        const reps = sq.length / k;
        for (let c = 0; c < k; c++) for (let x = 0; x < k; x++) if (sq.filter(r => r[c] === x).length !== reps) okC = false;
        const cnt = {}; sq.forEach(row => { for (let c = 0; c < k - 1; c++) { const key = row[c] + '-' + row[c + 1]; cnt[key] = (cnt[key] || 0) + 1; } });
        const vals = []; for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) if (a !== b) vals.push(cnt[a + '-' + b] || 0);
        const mn = Math.min(...vals), mx = Math.max(...vals);
        const colTxt = !okC ? 'Non' : reps === 1 ? 'Oui' : `Oui <small>(${reps} fois, deux carrés)</small>`;
        out.innerHTML = stat('Chaque condition une fois par rangée', okR ? 'Oui' : 'Non') + stat('Chaque condition une fois par colonne', colTxt) +
          stat('Nombre de fois où une condition précède immédiatement une autre', mn === mx ? `${mn} <small>pour chaque paire</small>` : `de ${mn} à ${mx} <small>selon la paire</small>`);
      }
    });
  })();

  // ================================================================ 6. PBG : fixer, randomiser ou bloquer le niveau d'éducation
  (function () {
    const compose = (mode, n) => { // retourne pour chaque méthode la liste des niveaux d'éducation (0, 1, 2)
      if (mode === 'fixe') return [0, 1, 2].map(() => new Array(n).fill(2));
      if (mode === 'blocs') return [0, 1, 2].map(() => S.shuffle(Array.from({ length: n }, (_, i) => i % 3)));
      const pool = S.shuffle(Array.from({ length: 3 * n }, (_, i) => i % 3));
      return [0, 1, 2].map(m => pool.slice(m * n, (m + 1) * n));
    };
    const maxDev = g => { let d = 0; for (const a of g) for (let e = 0; e < 3; e++) d = Math.max(d, Math.abs(a.filter(x => x === e).length / a.length - 1 / 3)); return d; };
    demo('d-pbg-assign', {
      controls: [{ k: 'n', label: '<i>n</i>', desc: 'personnes par méthode', min: 3, max: 240, step: 3, val: 9, log: true }],
      seg: { k: 'mode', val: 'alea', options: [['fixe', 'Fixer la variable'], ['alea', 'Assignation aléatoire'], ['blocs', 'Blocage']] },
      button: 'Réassigner',
      body: '<div class="edgrid"></div><div class="legend" style="padding:0 20px"><span><i class="bg-s1"></i>Secondaire et moins</span><span><i class="bg-s2"></i>Collégial</span><span><i class="bg-s3"></i>Universitaire</span></div>',
      note: 'En assignation aléatoire, on recrute autant de personnes de chaque niveau d’éducation (<i>n</i> au total par niveau), puis on les répartit au hasard entre les méthodes, sans tenir compte de l’éducation. En fixant la variable, on ne recrute que des personnes de niveau universitaire.',
      draw(v, _p, out, el) {
        const g = compose(v.mode, v.n), sz = v.n > 100 ? 7 : v.n > 30 ? 10 : 18;
        el.querySelector('.edgrid').innerHTML = g.map((a, m) => {
          const c = [0, 1, 2].map(e => a.filter(x => x === e).length);
          return `<div class="grp"><h5>Méthode ${'ABC'[m]}</h5><div class="cells" style="--sz:${sz}px">${a.map(e => `<i class="bg-s${e + 1}"></i>`).join('')}</div><p>${c[0]} sec. · ${c[1]} coll. · ${c[2]} univ.</p></div>`;
        }).join('');
        let big = 0; const R = 2000; for (let r = 0; r < R; r++) if (maxDev(compose(v.mode, v.n)) >= 0.1) big++;
        out.innerHTML = stat('Plus grand écart à la proportion attendue (1/3)', v.mode === 'fixe' ? '–' : fmt(100 * maxDev(g), 0) + ' <small>points de %</small>') +
          stat('Assignations (sur 2000) avec un écart d’au moins 10 points', v.mode === 'fixe' ? '–' : pct(big / R, 1)) +
          stat('Population à laquelle on peut généraliser', v.mode === 'fixe' ? 'Universitaire seulement' : 'Tous les niveaux');
      }
    });
  })();

  // ================================================================ 7. PBG : ANOVA avec ou sans blocage, avec ou sans interaction
  (function () {
    const simulate = v => {
      const y = [];
      for (let i = 0; i < 3; i++) {
        const mu = [v.a, v.b, v.c][i]; y.push([]);
        for (let j = 0; j < 3; j++) {
          const pi = v.e * (j - 1), ap = v.g * (i - 1) * (j - 1), cell = [];
          for (let r = 0; r < v.n; r++) cell.push(Math.max(0, Math.round(mu + pi + ap + v.s * S.randn())));
          y[i].push(cell);
        }
      }
      return y;
    };
    demo('d-pbg', {
      controls: [
        { k: 'a', label: 'Méthode A', desc: 'moyenne (mots)', min: 5, max: 25, step: 0.5, val: 10, dec: 1 },
        { k: 'b', label: 'Méthode B', desc: 'moyenne (mots)', min: 5, max: 25, step: 0.5, val: 11, dec: 1 },
        { k: 'c', label: 'Méthode C', desc: 'moyenne (mots)', min: 5, max: 25, step: 0.5, val: 12, dec: 1 },
        { k: 'e', label: 'Effet du bloc', desc: 'écart entre niveaux d’éducation adjacents', min: 0, max: 8, step: 0.5, val: 2, dec: 1 },
        { k: 'g', label: 'Interaction', desc: 'méthode × éducation', min: 0, max: 4, step: 0.25, val: 0, dec: 2 },
        { k: 's', label: 'Erreur', desc: 'écart-type résiduel σ', min: 0.5, max: 8, step: 0.5, val: 3, dec: 1 },
        { k: 'n', label: '<i>n</i>', desc: 'personnes par cellule', min: 2, max: 30, step: 1, val: 10 }
      ],
      seg: { k: 'mod', val: 'AxB', options: [['AxB', 'Modèle avec interaction'], ['AB', 'Modèle sans interaction']] },
      button: 'Nouvelle expérience',
      panels: [['A', 'Mots retenus selon la méthode et le niveau d’éducation'], ['B', 'Résidus selon l’analyse']],
      body: '<div class="aovs"></div>',
      note: 'Données simulées : 3 méthodes × 3 niveaux d’éducation, <i>n</i> personnes par cellule. L’interaction rend la méthode C de plus en plus avantageuse (et la méthode A de moins en moins) à mesure que le niveau d’éducation augmente. La puissance est estimée sur 1000 expériences simulées.',
      draw(v, P, out, el) {
        const y = simulate(v), names = ['Méthode', 'Bloc (éducation)', 'Méthode × Bloc'];
        const r0 = anova(y, 'A', names), r1 = anova(y, v.mod, names);
        const all = y.flat(2), [lo, hi] = range(all), pad = Math.max(1, (hi - lo) * 0.06);
        const p = catPlot({ y: [Math.max(0, lo - pad), hi + pad], xlabel: 'Méthode', ylabel: 'Mots retenus' }, METH);
        for (let j = 0; j < 3; j++) {
          const cls = 's' + (j + 1), off = (j - 1) * 0.22, xs = [], ys = [];
          for (let i = 0; i < 3; i++) for (const val of y[i][j]) { xs.push(i + 1 + off + jit(0.12)); ys.push(val); }
          p.dots(xs, ys, { cls: 'f-' + cls, r: 2.2 });
          poly(p, [1 + off, 2 + off, 3 + off], [0, 1, 2].map(i => r1.mij[i][j]), 'st-' + cls);
          p.dots([1 + off, 2 + off, 3 + off], [0, 1, 2].map(i => r1.mij[i][j]), { cls: 'f-' + cls, r: 5, tip: (x, yy) => `${EDUC[j]}\nMoyenne : ${fmt(yy, 2)} mots` });
          p.legend(cls, EDUC[j]);
        }
        p.into(P[0]);
        const res0 = [], res1 = [];
        for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) for (const val of y[i][j]) {
          res0.push([i, val - r0.mi[i]]);
          res1.push([i, v.mod === 'AxB' ? val - r1.mij[i][j] : val - r1.mi[i] - r1.mj[j] + r1.g]);
        }
        const m = Math.max(1, ...res0.map(r => Math.abs(r[1])), ...res1.map(r => Math.abs(r[1]))) * 1.1;
        const q = catPlot({ y: [-m, m], ylabel: 'Résidu (mots)', xlabel: 'Méthode' }, METH);
        q.dots(res0.map(r => r[0] + 1 - 0.18 + jit(0.2)), res0.map(r => r[1]), { cls: 'f-mute', r: 2.4 });
        q.dots(res1.map(r => r[0] + 1 + 0.18 + jit(0.2)), res1.map(r => r[1]), { cls: 'f-s4', r: 2.4 });
        q.curve(() => 0, { cls: 'st-ink', dash: true, n: 2 });
        q.legend('mute', 'Sans blocage').legend('s4', 'Avec blocage').into(P[1]);
        el.querySelector('.aovs').innerHTML = aovTable('Analyse de la variance sans blocage', r0.rows) + aovTable('Analyse de la variance avec blocage' + (v.mod === 'AxB' ? ' et interaction' : ', sans interaction'), r1.rows);
        // Puissance
        const R = 1000, N = 9 * v.n, c0 = fInv(0.95, 2, N - 3), c1 = fInv(0.95, 2, r1.dfe), cI = fInv(0.95, 4, N - 9);
        let w0 = 0, w1 = 0, wI = 0;
        for (let r = 0; r < R; r++) {
          const yy = simulate(v); if (anova(yy, 'A', names).rows[0].F > c0) w0++;
          const a1 = anova(yy, v.mod, names); if (a1.rows[0].F > c1) w1++;
          if (v.mod === 'AxB' && a1.rows[2].F > cI) wI++;
        }
        out.innerHTML = stat('<i>F</i> méthode sans / avec blocage', fmt(r0.rows[0].F, 2) + ' / ' + fmt(r1.rows[0].F, 2)) +
          stat('Puissance estimée (méthode) sans blocage', pct(w0 / R)) + stat('Puissance estimée (méthode) avec blocage', pct(w1 / R)) +
          (v.mod === 'AxB' ? stat('Taux de rejet pour l’interaction', pct(wI / R)) : stat('dl de l’erreur', r1.dfe));
      }
    });
  })();
})();
