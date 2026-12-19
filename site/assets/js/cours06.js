/* Cours 6 — Plans factoriels complètement aléatoires à deux facteurs.
   Simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 0) => fmt(100 * v, d) + ' %';
  const fmtP = p => (p < 0.001 ? '< 0.001' : fmt(p, 3));
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/"/g, '&quot;');

  // ---------------------------------------------------------------- Loi F (absente de stats.js)
  const F = {
    pdf(x, d1, d2) {
      if (x <= 0) return d1 === 2 ? 1 : (d1 < 2 ? Infinity : 0);
      return Math.exp(S.lgamma((d1 + d2) / 2) - S.lgamma(d1 / 2) - S.lgamma(d2 / 2) + (d1 / 2) * Math.log(d1 / d2) +
        (d1 / 2 - 1) * Math.log(x) - ((d1 + d2) / 2) * Math.log(1 + d1 * x / d2));
    },
    cdf(x, d1, d2) { return x <= 0 ? 0 : S.ibeta(d1 / 2, d2 / 2, d1 * x / (d1 * x + d2)); },
    sf(x, d1, d2) { return x <= 0 ? 1 : S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * x)); }, // valeur p
    _c: {},
    inv(p, d1, d2) { // quantile, par bissection
      const key = p + '|' + d1 + '|' + d2; if (key in F._c) return F._c[key];
      let lo = 0, hi = 10; while (F.cdf(hi, d1, d2) < p) hi *= 2;
      for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (F.cdf(m, d1, d2) < p) lo = m; else hi = m; }
      return (F._c[key] = (lo + hi) / 2);
    }
  };
  // Khi-deux par la loi gamma (Marsaglia et Tsang)
  function rgamma(a) {
    if (a < 1) return rgamma(a + 1) * Math.pow(Math.random(), 1 / a);
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      let x, v; do { x = S.randn(); v = 1 + c * x; } while (v <= 0);
      v = v * v * v; const u = Math.random();
      if (u < 1 - 0.0331 * x * x * x * x || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
    }
  }
  const rchisq = df => 2 * rgamma(df / 2);

  // ---------------------------------------------------------------- Graphique à catégories en x
  function niceTicks(lo, hi, target) {
    const span = hi - lo, raw = span / target, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / mag, step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return { ticks: out, dec: Math.max(0, -Math.floor(Math.log10(step) + 1e-9)) };
  }
  class CPlot extends Plot {
    // o.cats : étiquettes placées en x = 0, 1, ..., n - 1 (« \n » pour une deuxième ligne)
    constructor(o) { super(Object.assign({ x: [-0.5, o.cats.length - 0.5] }, o)); }
    rect(x0, x1, y0, y1, cls, tip) {
      const a = this.sx(x0), b = this.sx(x1), ya = this.sy(Math.max(y0, y1)), yb = this.sy(Math.min(y0, y1));
      this.mid.push(`<rect class="bar ${cls}" x="${a.toFixed(2)}" y="${ya.toFixed(2)}" width="${Math.max(0.5, b - a).toFixed(2)}" height="${Math.max(0.5, yb - ya).toFixed(2)}"${tip ? ` data-tip="${esc(tip)}"` : ''}/>`);
      return this;
    }
    seg(x0, y0, x1, y1, cls, w = 1.5, extra = '', front) {
      (front ? this.front : this.mid).push(`<line class="${cls}" stroke-width="${w}" x1="${this.sx(x0).toFixed(2)}" y1="${this.sy(y0).toFixed(2)}" x2="${this.sx(x1).toFixed(2)}" y2="${this.sy(y1).toFixed(2)}" ${extra}/>`);
      return this;
    }
    hline(y, cls = 'ref') {
      if (y < this.y0 || y > this.y1) return this;
      const Y = this.sy(y).toFixed(2); this.front.push(`<line class="${cls}" x1="${this.o.ml}" x2="${this.o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`); return this;
    }
    pline(xs, ys, cls, dash) {
      const d = xs.map((x, i) => (i ? 'L' : 'M') + this.sx(x).toFixed(2) + ' ' + this.sy(ys[i]).toFixed(2)).join('');
      this.front.push(`<path class="line ${cls}" d="${d}"${dash ? ' stroke-dasharray="7 4"' : ''}/>`); return this;
    }
    svg() {
      const o = this.o, yt = niceTicks(this.y0, this.y1, o.yticks);
      let g = '';
      for (const v of yt.ticks) {
        const Y = this.sy(v).toFixed(1);
        if (v > this.y0) g += `<line class="gr" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`;
        g += `<text x="${o.ml - 7}" y="${Y}" text-anchor="end" dy="0.32em">${v.toFixed(Math.min(yt.dec, 4))}</text>`;
      }
      let ax = `<line class="ax" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph}"/>`;
      o.cats.forEach((c, i) => {
        const X = this.sx(i).toFixed(1), parts = String(c).split('\n');
        ax += `<line class="ax" x1="${X}" x2="${X}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph + 4}"/><text x="${X}" y="${o.mt + this.ph + 17}" text-anchor="middle">${parts.map((s, k) => `<tspan x="${X}" dy="${k ? '1.15em' : 0}">${s}</tspan>`).join('')}</text>`;
      });
      if (o.xlabel) ax += `<text class="lbl" x="${o.ml + this.pw / 2}" y="${o.h - 6}" text-anchor="middle">${o.xlabel}</text>`;
      if (o.ylabel) ax += `<text class="lbl" transform="translate(12 ${o.mt + this.ph / 2}) rotate(-90)" text-anchor="middle">${o.ylabel}</text>`;
      const clip = 'c' + Math.random().toString(36).slice(2, 8);
      return `<svg class="pl" viewBox="0 0 ${o.w} ${o.h}" role="img" aria-label="${esc(o.aria || o.xlabel || 'Figure')}"><defs><clipPath id="${clip}"><rect x="${o.ml}" y="0" width="${this.pw}" height="${o.mt + this.ph}"/></clipPath></defs>${g}<g clip-path="url(#${clip})">${this.back.join('')}${this.mid.join('')}</g>${ax}<g clip-path="url(#${clip})">${this.front.join('')}</g></svg>`;
    }
  }
  // Ajoute à Plot (axe numérique) les mêmes outils de tracé
  ['seg', 'hline', 'pline'].forEach(m => { if (!Plot.prototype[m]) Plot.prototype[m] = CPlot.prototype[m]; });

  // ---------------------------------------------------------------- ANOVA à deux facteurs (plan équilibré)
  // y[j][k] : tableau des n observations de la cellule (A = j, B = k)
  function anova2(y) {
    const p = y.length, q = y[0].length, n = y[0][0].length, N = p * q * n;
    const cm = y.map(r => r.map(c => S.mean(c)));
    const am = cm.map(r => S.mean(r)), bm = cm[0].map((_, k) => S.mean(cm.map(r => r[k])));
    const g = S.mean(am);
    let sct = 0, scr = 0, sca = 0, scb = 0, scab = 0;
    const inter = cm.map((r, j) => r.map((m, k) => m - am[j] - bm[k] + g));
    for (let j = 0; j < p; j++) for (let k = 0; k < q; k++) {
      for (const v of y[j][k]) { sct += (v - g) ** 2; scr += (v - cm[j][k]) ** 2; }
      scab += n * inter[j][k] ** 2;
    }
    am.forEach(m => { sca += n * q * (m - g) ** 2; });
    bm.forEach(m => { scb += n * p * (m - g) ** 2; });
    const dla = p - 1, dlb = q - 1, dlab = dla * dlb, dlr = N - p * q, mcr = scr / dlr;
    const row = (sc, dl) => { const f = (sc / dl) / mcr; return { sc, dl, cm: sc / dl, F: f, p: F.sf(f, dl, dlr), eta: sc / sct, etap: sc / (sc + scr), omegap: Math.max(0, (sc - dl * mcr) / (sc + (N - dl) * mcr)) }; };
    return { p, q, n, N, cm, am, bm, g, inter, sct, scr, mcr, dlr, A: row(sca, dla), B: row(scb, dlb), AB: row(scab, dlab) };
  }

  // Relie un groupe de boutons « préréglages » aux curseurs d'une simulation
  function presets(id, ctl, sets) {
    const el = document.getElementById(id); if (!el) return;
    el.querySelectorAll('.seg button').forEach(b => b.addEventListener('click', () => {
      const vals = sets[b.dataset.v]; if (!vals) return;
      ctl.forEach((k, i) => {
        const inp = el.querySelector(`#${id}-${k}`); inp.value = vals[i];
        inp.dispatchEvent(new Event('input'));
      });
    }));
    // Un déplacement manuel d'un curseur désélectionne le préréglage
    ctl.forEach(k => el.querySelector(`#${id}-${k}`).addEventListener('change', () => el.querySelectorAll('.seg button').forEach(x => x.setAttribute('aria-pressed', 'false'))));
  }

  const SEM = ['4 sem.', '8 sem.', '12 sem.'];
  const TYPES = ['Contrôle', 'Entraînement'];
  const CLS = ['s1', 's2'];

  // ================================================================ 1. Efficience et complexité
  const choose = (n, k) => { let r = 1; for (let i = 1; i <= k; i++) r = r * (n - k + i) / i; return Math.round(r); };
  demo('d-efficience', {
    controls: [
      { k: 'k', label: 'Facteurs', desc: 'nombre de facteurs', min: 2, max: 6, step: 1, val: 2 },
      { k: 'lv', label: 'Niveaux', desc: 'par facteur', min: 2, max: 4, step: 1, val: 2 }
    ],
    button: false,
    panels: [['A', 'Efficience relative du plan factoriel (facteurs à deux niveaux)'], ['B', 'Nombre d’effets à tester']],
    note: 'Panneau A : efficience d’un plan factoriel 2 × 2 × … par rapport à l’approche « un facteur à la fois », pour un même nombre total d’unités (Montgomery, 2012). Elle vaut (k + 1) / 2 et ne dépend pas du nombre de niveaux. Panneau B : chaque plan factoriel complet à k facteurs comporte 2<sup>k</sup> − 1 effets (effets principaux et interactions), quel que soit le nombre de niveaux.',
    draw(v, P, out) {
      const ks = [2, 3, 4, 5, 6];
      const pA = new Plot({ x: [1.6, 6.4], y: [1, 4], xlabel: 'Nombre de facteurs', ylabel: 'Efficience relative', xticks: 5, yticks: 6 });
      pA.pline(ks, ks.map(k => (k + 1) / 2), 'st-mute');
      pA.dots(ks, ks.map(k => (k + 1) / 2), { cls: 'f-mute', r: 4, tip: (x, y) => `${x} facteurs : efficience de ${fmt(y, 1)}` });
      pA.dots([v.k], [(v.k + 1) / 2], { cls: 'f-s1', r: 7 });
      pA.legend('s1', `${v.k} facteurs : ${fmt((v.k + 1) / 2, 1)} fois plus efficace`).into(P[0]);
      const pB = new CPlot({ cats: ks.map(String), y: [0, 66], xlabel: 'Nombre de facteurs', ylabel: 'Nombre d’effets', yticks: 5 });
      ks.forEach((k, i) => {
        const main = k, two = choose(k, 2), high = 2 ** k - 1 - main - two, half = k === v.k ? '' : ' half';
        pB.rect(i - 0.32, i + 0.32, 0, main, 'f-s1' + half, `${k} facteurs\n${main} effets principaux`);
        pB.rect(i - 0.32, i + 0.32, main, main + two, 'f-s2' + half, `${k} facteurs\n${two} interactions doubles`);
        if (high) pB.rect(i - 0.32, i + 0.32, main + two, main + two + high, 'f-s3' + half, `${k} facteurs\n${high} interactions d’ordre 3 ou plus`);
        pB.text(i, main + two + high, String(2 ** k - 1), { dy: -5 });
      });
      pB.legend('s1', 'Effets principaux').legend('s2', 'Interactions doubles').legend('s3', 'Interactions d’ordre ≥ 3').into(P[1]);
      const cells = v.lv ** v.k;
      out.innerHTML = stat('Effets principaux', v.k) + stat('Interactions', 2 ** v.k - 1 - v.k) + stat('Total des effets testés', 2 ** v.k - 1) +
        stat(`Cellules (${v.lv} niveaux par facteur)`, cells) + stat('Unités requises avec <i>n</i> = 10 par cellule', 10 * cells);
    }
  });

  // ================================================================ 2. Plan 2 × 2 : effets principaux et interaction
  demo('d-2x2', {
    controls: [
      { k: 'fm', label: 'Film, matin', min: 0, max: 100, step: 1, val: 50 },
      { k: 'fs', label: 'Film, soir', min: 0, max: 100, step: 1, val: 70 },
      { k: 'lm', label: 'Livre, matin', min: 0, max: 100, step: 1, val: 40 },
      { k: 'ls', label: 'Livre, soir', min: 0, max: 100, step: 1, val: 30 }
    ],
    button: false,
    panels: [['A', 'Plaisir moyen dans chaque cellule'], ['B', 'Effets principaux et interaction']],
    note: 'Exemple fictif : les curseurs fixent directement le plaisir moyen (de 0 à 100) dans chacune des quatre cellules du plan.',
    draw(v, P, out) {
      const pA = new CPlot({ cats: ['Matin', 'Soir'], y: [0, 100], xlabel: 'Moment de la journée', ylabel: 'Plaisir moyen (0 à 100)', yticks: 5 });
      pA.pline([0, 1], [v.lm, v.ls], 'st-s1').pline([0, 1], [v.fm, v.fs], 'st-s2', true);
      pA.dots([0, 1], [v.lm, v.ls], { cls: 'f-s1', r: 5 }).dots([0, 1], [v.fm, v.fs], { cls: 'f-s2', r: 5 });
      pA.legend('s1', 'Livre', 'ln').legend('s2', 'Film', 'dash').into(P[0]);
      const eA = ((v.fm - v.lm) + (v.fs - v.ls)) / 2, eB = ((v.fm - v.fs) + (v.lm - v.ls)) / 2, eAB = (v.fm - v.lm) - (v.fs - v.ls);
      const pB = new CPlot({ cats: ['Type d’activité\n(film − livre)', 'Moment\n(matin − soir)', 'Interaction'], y: [-220, 220], ylabel: 'Taille de l’effet (points)', yticks: 8, mb: 50 });
      [eA, eB, eAB].forEach((e, i) => { pB.rect(i - 0.28, i + 0.28, 0, e, 'f-s3', fmt(e, 1)); pB.text(i, e, (e > 0 ? '+' : '') + fmt(e, 1), { dy: e >= 0 ? -6 : 16 }); });
      pB.hline(0, 'ref0').into(P[1]);
      out.innerHTML = stat('Effet principal du type d’activité', fmt(eA, 1) + ' <small>= [(FM − LM) + (FS − LS)] / 2</small>') +
        stat('Effet principal du moment', fmt(eB, 1) + ' <small>= [(FM − FS) + (LM − LS)] / 2</small>') +
        stat('Interaction (différence de différences)', fmt(eAB, 1) + ' <small>= (FM − LM) − (FS − LS)</small>');
    }
  });

  // ================================================================ Figures fixes : trois exemples (exercice)
  (function () {
    const el = document.getElementById('d-figs'); if (!el) return;
    const defs = [
      ['Figure A', [4, 8, 12], [8, 12, 16], [0, 18]],
      ['Figure B', [10, 10, 10], [4, 8, 12], [0, 14]],
      ['Figure C', [4, 4, 26], [8, 8, 30], [0, 32]]
    ];
    el.innerHTML = '<div class="panels tri">' + defs.map(d => `<figure class="panel"><figcaption><span>${d[0]}</span></figcaption><div class="svg"></div><div class="legend"></div></figure>`).join('') + '</div><p class="demo-note">Données fictives, reprises des exemples du cours. Ordonnée : amélioration de la performance en mémoire (points).</p>';
    const draw = () => {
      Plot.baseW = Math.max(260, el.querySelector('.panel').clientWidth);
      el.querySelectorAll('.panel').forEach((pn, i) => {
        const d = defs[i], p = new CPlot({ cats: ['4', '8', '12'], y: d[3], xlabel: 'Semaines d’entraînement', ylabel: 'Amélioration', h: 230, ml: 50 });
        p.pline([0, 1, 2], d[1], 'st-s1').pline([0, 1, 2], d[2], 'st-s2', true).dots([0, 1, 2], d[1], { cls: 'f-s1' }).dots([0, 1, 2], d[2], { cls: 'f-s2' });
        p.legend('s2', 'Entraînement', 'dash').legend('s1', 'Contrôle', 'ln').into(pn);
      });
    };
    draw(); let rt; window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(draw, 250); });
  })();

  // ================================================================ 3. Types d'interaction (plan 2 × 3)
  const KEYS6 = ['c4', 'c8', 'c12', 'e4', 'e8', 'e12'];
  const ctl6 = (vals, max) => KEYS6.map((k, i) => ({ k, label: (i < 3 ? 'Contrôle, ' : 'Entraînement, ') + SEM[i % 3], min: 0, max, step: 1, val: vals[i] }));
  const PRESETS = {
    add: [4, 8, 12, 8, 12, 16],
    syn: [4, 7, 10, 5, 12, 20],
    sup: [4, 4, 4, 4, 8, 12],
    cro: [12, 8, 4, 4, 8, 12],
    nd: [5, 7, 8, 4, 8, 6]
  };
  const t3 = demo('d-types', {
    controls: ctl6(PRESETS.add, 30),
    seg: { k: 'pre', val: 'add', options: [['add', 'Sans interaction'], ['syn', 'Synergie'], ['sup', 'Suppression'], ['cro', 'Croisée'], ['nd', 'Non définie']] },
    button: false,
    panels: [['A', 'Moyennes des cellules'], ['B', 'Effets simples du type d’intervention (entraînement − contrôle)']],
    note: 'Données fictives. Les boutons chargent des préréglages; ajustez ensuite les curseurs librement.',
    draw(v, P, out) {
      const C = [v.c4, v.c8, v.c12], E = [v.e4, v.e8, v.e12];
      const pA = new CPlot({ cats: SEM, y: [0, 32], xlabel: 'Nombre de semaines d’intervention', ylabel: 'Amélioration (points)', yticks: 4 });
      pA.pline([0, 1, 2], C, 'st-s1').pline([0, 1, 2], E, 'st-s2', true).dots([0, 1, 2], C, { cls: 'f-s1', r: 5 }).dots([0, 1, 2], E, { cls: 'f-s2', r: 5 });
      pA.legend('s2', 'Entraînement', 'dash').legend('s1', 'Contrôle', 'ln').into(P[0]);
      const se = E.map((e, i) => e - C[i]), mA = S.mean(se);
      const pB = new CPlot({ cats: SEM, y: [-30, 30], xlabel: 'Nombre de semaines d’intervention', ylabel: 'Effet simple (points)', yticks: 6 });
      se.forEach((d, i) => { pB.rect(i - 0.25, i + 0.25, 0, d, 'f-s3', `Effet simple à ${SEM[i]} : ${fmt(d, 0)}`); pB.text(i, d, (d > 0 ? '+' : '') + fmt(d, 0), { dy: d >= 0 ? -6 : 16 }); });
      pB.hline(0, 'ref0').hline(mA, 'ref').legend('s3', 'Effet simple').legend('ink', `Moyenne des effets simples = effet principal (${fmt(mA, 1)})`, 'dash').into(P[1]);
      const bm = C.map((c, i) => (c + E[i]) / 2), rng = Math.max(...se) - Math.min(...se);
      const type = rng === 0 ? 'Aucune' : (Math.min(...se) >= 0 || Math.max(...se) <= 0) ? 'Ordinale' : 'Croisée';
      out.innerHTML = stat('Effet principal du type<br><small>moyenne Entr. − moyenne Contr.</small>', fmt(mA, 1)) +
        stat('Moyennes marginales des semaines<br><small>4 · 8 · 12 sem.</small>', bm.map(x => fmt(x, 1)).join(' · ')) +
        stat('Écart entre les effets simples<br><small>max − min</small>', fmt(rng, 0)) +
        stat('Interaction (vue selon le type)', type);
    }
  });
  if (t3) presets('d-types', KEYS6, PRESETS);

  // ================================================================ Données simulées d'un plan 2 × 3
  // Le bruit standardisé est conservé tant qu'on ne demande pas un nouvel échantillon,
  // pour que les curseurs déplacent les moyennes sans tout retirer au hasard.
  function sampler(id, nmax) {
    const st = { z: null, u: null };
    const fresh = () => {
      st.z = [0, 1].map(() => [0, 1, 2].map(() => Array.from(S.rnorm(nmax, 0, 1))));
      st.u = [0, 1].map(() => [0, 1, 2].map(() => Array.from({ length: nmax }, () => Math.random() * 2 - 1)));
    };
    fresh();
    const go = document.querySelector(`#${id} [data-go]`); if (go) go.addEventListener('click', fresh);
    return (v, n) => {
      const M = [[v.c4, v.c8, v.c12], [v.e4, v.e8, v.e12]];
      return { M, y: M.map((r, j) => r.map((m, k) => st.z[j][k].slice(0, n).map(z => m + v.err * z))), u: st.u };
    };
  }
  const xpos = (j, k) => k + (j ? 0.2 : -0.2);

  // ================================================================ 4. Sources de variation
  let samp4;
  demo('d-sc', {
    controls: [...ctl6([20, 50, 90, 25, 40, 55], 100), { k: 'err', label: 'Erreur', desc: 'écart-type intra-cellule', min: 1, max: 75, step: 1, val: 12 }],
    button: 'Nouvel échantillon',
    panels: [['A', 'Échantillon aléatoire (<i>n</i> = 10 par cellule)'], ['B', 'Variation totale : <i>Y<sub>ijk</sub></i> − <i>Ȳ</i>··'], ['C', 'Variation résiduelle : <i>Y<sub>ijk</sub></i> − <i>Ȳ<sub>jk</sub></i>'],
      ['D', 'Facteur A (type) : <i>Ȳ<sub>j</sub></i>· − <i>Ȳ</i>··'], ['E', 'Facteur B (semaines) : <i>Ȳ</i>·<i><sub>k</sub></i> − <i>Ȳ</i>··'], ['F', 'Interaction : <i>Ȳ<sub>jk</sub></i> − <i>Ȳ<sub>j</sub></i>· − <i>Ȳ</i>·<i><sub>k</sub></i> + <i>Ȳ</i>··']],
    note: 'Données simulées. Les curseurs fixent les moyennes des populations (μ<sub>jk</sub>) et l’écart-type de l’erreur; chaque cellule contient 10 observations tirées d’une distribution normale. Dans D et E, chaque trait vertical représente une observation : la somme des carrés multiplie l’écart de la moyenne marginale par le nombre d’observations qu’elle résume.',
    draw(v, P, out) {
      if (!samp4) samp4 = sampler('d-sc', 10);
      const n = 10, { y, u } = samp4(v, n), r = anova2(y);
      const all = y.flat(2), lo = Math.min(-20, ...all) - 5, hi = Math.max(120, ...all) + 5, yr = [lo, hi];
      const base = { cats: SEM, y: yr, xlabel: 'Nombre de semaines d’intervention', ylabel: 'Amélioration (points)', h: 260 };
      // A
      const pA = new CPlot(base);
      for (let j = 0; j < 2; j++) {
        for (let k = 0; k < 3; k++) pA.dots(y[j][k].map((_, i) => xpos(j, k) + 0.07 * u[j][k][i]), y[j][k], { cls: 'f-' + CLS[j], r: 2.8 });
        pA.pline([0, 1, 2].map(k => xpos(j, k)), r.cm[j], 'st-' + CLS[j], j === 1);
        r.cm[j].forEach((m, k) => pA.seg(xpos(j, k) - 0.13, m, xpos(j, k) + 0.13, m, 'st-' + CLS[j], 3.5, '', true));
      }
      pA.legend('s1', 'Contrôle').legend('s2', 'Entraînement').into(P[0]);
      // B et C
      const pB = new CPlot(base), pC = new CPlot(base);
      for (let j = 0; j < 2; j++) for (let k = 0; k < 3; k++) y[j][k].forEach((val, i) => {
        const x = xpos(j, k) + 0.07 * u[j][k][i];
        pB.seg(x, r.g, x, val, 'st-s4', 1.2, 'opacity=".55"'); pC.seg(x, r.cm[j][k], x, val, 'st-bad', 1.2, 'opacity=".55"');
      });
      for (let j = 0; j < 2; j++) for (let k = 0; k < 3; k++) {
        const xs = y[j][k].map((_, i) => xpos(j, k) + 0.07 * u[j][k][i]);
        pB.dots(xs, y[j][k], { cls: 'f-s4', r: 2.6 }); pC.dots(xs, y[j][k], { cls: 'f-bad', r: 2.6 });
        pC.seg(xpos(j, k) - 0.13, r.cm[j][k], xpos(j, k) + 0.13, r.cm[j][k], 'st-ink', 2.5, '', true);
      }
      pB.hline(r.g).legend('s4', 'Écart à la grande moyenne').legend('ink', 'Grande moyenne', 'dash').into(P[1]);
      pC.legend('bad', 'Écart à la moyenne de la cellule').legend('ink', 'Moyenne de la cellule', 'ln').into(P[2]);
      // D
      const pD = new CPlot(Object.assign({}, base, { cats: TYPES, xlabel: 'Type d’intervention' }));
      r.am.forEach((m, j) => {
        for (let i = 0; i < 30; i++) { const x = j - 0.3 + 0.6 * i / 29; pD.seg(x, r.g, x, m, 'st-s3', 1, 'opacity=".55"'); }
        pD.seg(j - 0.34, m, j + 0.34, m, 'st-s3', 3.5, '', true);
      });
      pD.hline(r.g).legend('s3', 'Moyenne marginale (30 obs.)').legend('ink', 'Grande moyenne', 'dash').into(P[3]);
      // E
      const pE = new CPlot(base);
      r.bm.forEach((m, k) => {
        for (let i = 0; i < 20; i++) { const x = k - 0.3 + 0.6 * i / 19; pE.seg(x, r.g, x, m, 'st-s3', 1, 'opacity=".55"'); }
        pE.seg(k - 0.34, m, k + 0.34, m, 'st-s3', 3.5, '', true);
      });
      pE.hline(r.g).legend('s3', 'Moyenne marginale (20 obs.)').legend('ink', 'Grande moyenne', 'dash').into(P[4]);
      // F
      const mx = Math.max(10, ...r.inter.flat().map(Math.abs)) * 1.25;
      const pF = new CPlot({ cats: SEM, y: [-mx, mx], xlabel: 'Nombre de semaines d’intervention', ylabel: 'Écart d’interaction (points)', h: 260 });
      for (let j = 0; j < 2; j++) r.inter[j].forEach((d, k) => pF.rect(xpos(j, k) - 0.14, xpos(j, k) + 0.14, 0, d, 'f-' + CLS[j], `${TYPES[j]}, ${SEM[k]}\nécart d’interaction : ${fmt(d, 2)}`));
      pF.hline(0, 'ref0').legend('s1', 'Contrôle').legend('s2', 'Entraînement').into(P[5]);
      const sh = x => ` <small>(${pct(x / r.sct)})</small>`;
      out.innerHTML = stat('SCT', fmt(r.sct, 0)) + stat('SCR <small>(% de la SCT)</small>', fmt(r.scr, 0) + sh(r.scr)) + stat('SCM<sub>A</sub>, type', fmt(r.A.sc, 0) + sh(r.A.sc)) +
        stat('SCM<sub>B</sub>, semaines', fmt(r.B.sc, 0) + sh(r.B.sc)) + stat('SCM<sub>AB</sub>, interaction', fmt(r.AB.sc, 0) + sh(r.AB.sc));
    }
  });

  // ================================================================ 5. Analyse de la variance complète
  let samp5;
  demo('d-anova', {
    controls: [...ctl6([20, 50, 90, 25, 40, 55], 100),
      { k: 'err', label: 'Erreur', desc: 'écart-type intra-cellule', min: 1, max: 75, step: 1, val: 30 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par cellule', min: 2, max: 50, step: 1, val: 10 }],
    button: 'Nouvel échantillon',
    panels: [['A', 'Moyennes des cellules et IC à 95 %'], ['B', 'Effet principal du type d’intervention (A)'], ['C', 'Effet principal du nombre de semaines (B)'], ['D', 'Interaction type × semaines (AB)']],
    body: '<div class="scroll-x" style="padding:0 20px"><table class="t aov"></table></div>',
    note: 'Données simulées. Les intervalles de confiance du panneau A utilisent la variance résiduelle combinée (CMR) et <i>t</i> à <i>N</i> − <i>pq</i> degrés de liberté. Dans les panneaux B à D, la courbe est la distribution <i>F</i> sous l’hypothèse nulle et la zone rouge, les 5 % de valeurs les plus extrêmes (région de rejet pour α = 0.05).',
    draw(v, P, out, el) {
      if (!samp5) samp5 = sampler('d-anova', 50);
      const { y, u } = samp5(v, v.n), r = anova2(y);
      const tc = S.tInv(0.975, r.dlr), hw = tc * Math.sqrt(r.mcr / v.n);
      const pA = new CPlot({ cats: SEM, y: [-30, 130], xlabel: 'Nombre de semaines d’intervention', ylabel: 'Amélioration (points)', yticks: 8 });
      for (let j = 0; j < 2; j++) {
        pA.pline([0, 1, 2].map(k => xpos(j, k)), r.cm[j], 'st-' + CLS[j], j === 1);
        r.cm[j].forEach((m, k) => pA.seg(xpos(j, k), m - hw, xpos(j, k), m + hw, 'st-' + CLS[j], 2, '', true));
        pA.dots([0, 1, 2].map(k => xpos(j, k)), r.cm[j], { cls: 'f-' + CLS[j], r: 4.5, tip: (x, m, k) => `${TYPES[j]}, ${SEM[k]}\nȲ = ${fmt(m, 1)} ; IC [${fmt(m - hw, 1)}, ${fmt(m + hw, 1)}]` });
      }
      pA.legend('s2', 'Entraînement', 'dash').legend('s1', 'Contrôle', 'ln').into(P[0]);
      [['A', r.A], ['B', r.B], ['AB', r.AB]].forEach(([nm, e], i) => {
        const fc = F.inv(0.95, e.dl, r.dlr), xm = Math.max(6, fc * 2.4, Math.min(e.F * 1.15, 20));
        const p = new Plot({ x: [0, xm], y: [0, 1.05], xlabel: `<tspan font-style="italic">F</tspan>(${e.dl}, ${r.dlr})`, ylabel: 'Densité', yticks: 4 });
        p.curve(x => F.pdf(Math.max(x, 1e-4), e.dl, r.dlr), { cls: 'st-ink', n: 240 });
        p.band(fc, xm, 'f-bad').curve(x => F.pdf(x, e.dl, r.dlr), { from: fc, fill: 'f-bad', fillCls: 'wash2', n: 120 });
        p.vline(fc, { cls: 'ref0' });
        if (e.F <= xm) p.vline(e.F, { cls: 'ref', style: 'stroke:var(--ink);stroke-width:2.5' });
        else p.text(xm, 0.55, `F = ${fmt(e.F, 1)} →`, { anchor: 'end' });
        p.legend('bad', `Région de rejet : F > ${fmt(fc, 2)}`).legend('ink', `F observé = ${fmt(e.F, 2)}`, 'dash').into(P[i + 1]);
      });
      const tr = (nm, e) => `<tr><th>${nm}</th><td>${fmt(e.sc, 1)}</td><td>${e.dl}</td><td>${fmt(e.cm, 1)}</td><td>${fmt(e.F, 2)}</td><td>${fmtP(e.p)}</td><td>${fmt(e.etap, 3)}</td></tr>`;
      el.querySelector('.aov').innerHTML = '<tr><th>Source</th><th>SC</th><th>dl</th><th>CM</th><th><i>F</i></th><th><i>p</i></th><th>η²<sub>p</sub></th></tr>' +
        tr('Type d’intervention (A)', r.A) + tr('Nombre de semaines (B)', r.B) + tr('Interaction A × B', r.AB) +
        `<tr><th>Résidus</th><td>${fmt(r.scr, 1)}</td><td>${r.dlr}</td><td>${fmt(r.mcr, 1)}</td><td></td><td></td><td></td></tr>` +
        `<tr><th>Total</th><td>${fmt(r.sct, 1)}</td><td>${r.N - 1}</td><td></td><td></td><td></td><td></td></tr>`;
      const dec = e => (e.p < 0.05 ? 'rejetée' : 'non rejetée');
      out.innerHTML = stat('<i>N</i> = <i>pqn</i>', r.N) + stat('H<sub>0</sub> du type (A)', dec(r.A)) + stat('H<sub>0</sub> des semaines (B)', dec(r.B)) + stat('H<sub>0</sub> de l’interaction (AB)', dec(r.AB));
    }
  });

  // ================================================================ 6. Erreurs de type I dans l'ANOVA factorielle
  function fwht(a) { // transformée de Walsh-Hadamard en place : contrastes ±1 des 2^k cellules
    for (let h = 1; h < a.length; h *= 2) for (let i = 0; i < a.length; i += 2 * h) for (let j = i; j < i + h; j++) { const x = a[j], y = a[j + h]; a[j] = x + y; a[j + h] = x - y; }
    return a;
  }
  demo('d-fwer', {
    controls: [
      { k: 'k', label: 'Facteurs', desc: 'à deux niveaux chacun', min: 2, max: 6, step: 1, val: 2 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par cellule', min: 2, max: 20, step: 1, val: 5 },
      { k: 'a', label: 'α', desc: 'seuil de chaque test', min: 0.01, max: 0.1, step: 0.01, val: 0.05, dec: 2 }
    ],
    button: 'Simuler 4000 autres expériences',
    panels: [['A', 'Nombre d’effets « significatifs » par expérience'], ['B', 'Probabilité d’au moins une erreur de type I']],
    note: 'Simulation : toutes les hypothèses nulles sont vraies (aucun effet principal, aucune interaction). Chaque expérience est un plan factoriel complet 2 × 2 × … équilibré, analysé par une ANOVA qui teste ses 2<sup>k</sup> − 1 effets au seuil α. Courbe du panneau B : approximation 1 − (1 − α)<sup>m</sup>, où m est le nombre de tests (les tests partagent le même dénominateur et ne sont donc pas tout à fait indépendants).',
    draw(v, P, out) {
      const R = 4000, C = 2 ** v.k, T = C - 1, df = C * (v.n - 1), fc = F.inv(1 - v.a, 1, df);
      const counts = new Array(T + 1).fill(0), m = new Float64Array(C), sd = 1 / Math.sqrt(v.n);
      let fp = 0;
      for (let r = 0; r < R; r++) {
        for (let i = 0; i < C; i++) m[i] = sd * S.randn();
        const mse = rchisq(df) / df; fwht(m);
        let s = 0; for (let e = 1; e < C; e++) if (v.n * m[e] * m[e] / C / mse > fc) s++;
        counts[s]++; fp += s;
      }
      const shown = Math.min(T, 6), cats = [];
      for (let i = 0; i <= shown; i++) cats.push(i === shown && T > shown ? shown + '+' : String(i));
      const vals = cats.map((_, i) => (i === shown ? counts.slice(i).reduce((a, b) => a + b, 0) : counts[i]) / R);
      const pA = new CPlot({ cats, y: [0, 1], xlabel: 'Nombre d’effets significatifs dans l’expérience', ylabel: 'Proportion des expériences', yticks: 5 });
      vals.forEach((p, i) => { pA.rect(i - 0.32, i + 0.32, 0, p, i ? 'f-bad' : 'f-s3', `${cats[i]} effet(s) significatif(s)\n${pct(p, 1)} des expériences`); if (p > 0.004) pA.text(i, p, pct(p, p < 0.1 ? 1 : 0), { dy: -6 }); });
      pA.legend('s3', 'Aucune erreur de type I').legend('bad', 'Au moins une erreur de type I').into(P[0]);
      const fwer = 1 - counts[0] / R, ks = [2, 3, 4, 5, 6], th = k => 1 - (1 - v.a) ** (2 ** k - 1);
      const pB = new Plot({ x: [1.6, 6.4], y: [0, 1], xlabel: 'Nombre de facteurs (2 niveaux chacun)', ylabel: 'Probabilité', xticks: 5, yticks: 5 });
      pB.curve(th, { cls: 'st-ink', n: 120 }).dots(ks, ks.map(th), { cls: 'f-ink', r: 3.5, tip: (k, p) => `${k} facteurs, ${2 ** k - 1} tests\napproximation : ${pct(p, 1)}` });
      pB.dots([v.k], [fwer], { cls: 'f-bad', r: 7 });
      pB.hline(v.a, 'ref');
      pB.legend('ink', 'Approximation 1 − (1 − α)<sup>m</sup>', 'ln').legend('bad', 'Simulation (facteurs choisis)').legend('ink', 'α d’un seul test', 'dash').into(P[1]);
      out.innerHTML = stat('Tests (effets) par expérience', T) + stat('Expériences avec au moins une erreur de type I', pct(fwer, 1)) +
        stat('Approximation 1 − (1 − α)<sup>m</sup>', pct(th(v.k), 1)) + stat('Faux positifs par expérience (moyenne)', fmt(fp / R, 2) + ` <small>attendu : m × α = ${fmt(T * v.a, 2)}</small>`);
    }
  });

  // ================================================================ 7. η² et η² partiel
  demo('d-eta', {
    controls: [
      { k: 'a', label: 'Effet de A', desc: 'a₂ − a₁', min: 0, max: 20, step: 1, val: 6 },
      { k: 'b', label: 'Effet de B', desc: 'b₂ − b₁', min: 0, max: 40, step: 1, val: 0 },
      { k: 'ab', label: 'Interaction', desc: 'diff. de différences', min: 0, max: 20, step: 1, val: 0 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par cellule', min: 5, max: 200, step: 1, val: 100, log: true }
    ],
    panels: [['A', 'Partition de la somme des carrés totale'], ['B', 'Taille d’effet : η² ou η² partiel']],
    note: 'Données simulées d’un plan 2 × 2 avec un écart-type d’erreur de 10 points dans chaque cellule. Les curseurs fixent les effets dans la population; chaque mise à jour tire un nouvel échantillon.',
    draw(v, P, out) {
      const sg = [-1, 1], y = sg.map(sa => sg.map(sb => Array.from(S.rnorm(v.n, 50 + sa * v.a / 2 + sb * v.b / 2 + sa * sb * v.ab / 4, 10))));
      const r = anova2(y), parts = [r.A.sc, r.B.sc, r.AB.sc, r.scr].map(x => x / r.sct);
      const pA = new CPlot({ cats: ['A', 'B', 'A × B', 'Résidus'], y: [0, 1], ylabel: 'Proportion de la SCT', yticks: 5, xlabel: 'Source de variation' });
      ['s1', 's2', 's3', 'mute'].forEach((c, i) => { pA.rect(i - 0.3, i + 0.3, 0, parts[i], 'f-' + c, pct(parts[i], 1)); pA.text(i, parts[i], pct(parts[i], 1), { dy: -6 }); });
      pA.into(P[0]);
      const es = [r.A, r.B, r.AB], top = Math.min(1, Math.max(0.3, ...es.map(e => e.etap)) * 1.2);
      const pB = new CPlot({ cats: ['A', 'B', 'A × B'], y: [0, top], ylabel: 'Proportion de variance', yticks: 5, xlabel: 'Effet' });
      [0.01, 0.06, 0.14].forEach(t => pB.hline(t, 'ref'));
      es.forEach((e, i) => {
        pB.rect(i - 0.34, i - 0.02, 0, e.eta, 'f-mute', `η² = ${fmt(e.eta, 3)}`);
        pB.rect(i + 0.02, i + 0.34, 0, e.etap, 'f-s4', `η²p = ${fmt(e.etap, 3)}`);
      });
      pB.legend('mute', 'η² = SC<sub>effet</sub> / SCT').legend('s4', 'η²<sub>p</sub> = SC<sub>effet</sub> / (SC<sub>effet</sub> + SCR)').legend('ink', 'Repères 0.01, 0.06, 0.14', 'dash').into(P[1]);
      out.innerHTML = stat('η² de A', fmt(r.A.eta, 3)) + stat('η²<sub>p</sub> de A', fmt(r.A.etap, 3)) + stat('ω²<sub>p</sub> de A', fmt(r.A.omegap, 3)) +
        stat('η²<sub>p</sub> de B', fmt(r.B.etap, 3)) + stat('η²<sub>p</sub> de A × B', fmt(r.AB.etap, 3));
    }
  });
})();
