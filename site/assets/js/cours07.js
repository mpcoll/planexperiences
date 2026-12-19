/* Cours 7 — simulations interactives. Dépend de stats.js et plot.js.
   Plans factoriels : taille d'effet, puissance, effets simples,
   interactions facteur-contraste, plans à trois facteurs, plans déséquilibrés. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const fmtP = p => (!Number.isFinite(p) ? '–' : p < 0.001 ? '< 0.001' : fmt(p, 3));
  const fmtN = (v, d = 2) => { if (!Number.isFinite(v)) return '–'; const [i, f] = Math.abs(v).toFixed(d).split('.'); return (v < 0 ? '−' : '') + i.replace(/\B(?=(\d{3})+(?!\d))/g, '\u202f') + (f ? '.' + f : ''); };

  // ================================================================ Lois F
  const fCdf = (x, d1, d2) => (x <= 0 ? 0 : S.ibeta(d1 / 2, d2 / 2, d1 * x / (d1 * x + d2)));
  const fSf = (x, d1, d2) => (x <= 0 ? 1 : S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * x))); // P(F > x)
  const fInvCache = {};
  function fInv(p, d1, d2) { // quantile de la loi F, par bissection
    const key = p + '|' + d1 + '|' + d2; if (key in fInvCache) return fInvCache[key];
    let lo = 0, hi = 10; while (fCdf(hi, d1, d2) < p) hi *= 2;
    for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (fCdf(m, d1, d2) < p) lo = m; else hi = m; }
    return (fInvCache[key] = (lo + hi) / 2);
  }
  // P(F' > x) pour une loi F non centrale (paramètre de non-centralité lam) :
  // mélange de Poisson de lois bêta.
  function ncfSf(x, d1, d2, lam) {
    if (lam <= 0) return fSf(x, d1, d2);
    if (lam > 400) return 1;
    const m = lam / 2, y = d2 / (d2 + d1 * x), sd = Math.sqrt(m);
    const j0 = Math.max(0, Math.floor(m - 9 * sd - 5)), j1 = Math.ceil(m + 9 * sd + 20);
    let s = 0;
    for (let j = j0; j <= j1; j++) {
      const w = Math.exp(-m + (j ? j * Math.log(m) : 0) - S.lgamma(j + 1));
      if (w < 1e-14) continue;
      s += w * S.ibeta(d2 / 2, d1 / 2 + j, y);
    }
    return Math.min(1, s);
  }
  // Approximation de Wilson-Hilferty d'un tirage khi-deux à k dl
  const rchisq = k => { const a = 2 / (9 * k); return k * Math.max(0, Math.pow(1 - a + S.randn() * Math.sqrt(a), 3)); };

  // ================================================================ ANOVA factorielle équilibrée
  // cells : tableau de Float64Array (une par cellule), ordre « ligne par ligne » selon levels.
  // names : noms des facteurs. Retourne les sources (effets principaux et interactions) et l'erreur.
  function anova(cells, levels, names) {
    const k = levels.length, nc = cells.length, n = cells[0].length;
    const idx = c => { const out = []; for (let f = k - 1; f >= 0; f--) { out[f] = c % levels[f]; c = Math.floor(c / levels[f]); } return out; };
    const I = Array.from({ length: nc }, (_, c) => idx(c));
    const M = cells.map(a => S.mean(a));
    let scr = 0, sct = 0, N = 0, gsum = 0;
    cells.forEach(a => { for (const y of a) { gsum += y; N++; } });
    const gm = gsum / N;
    cells.forEach((a, c) => { for (const y of a) { scr += (y - M[c]) ** 2; sct += (y - gm) ** 2; } });
    const margin = T => { // moyenne des moyennes de cellules partageant les niveaux des facteurs de T
      const acc = {}, cnt = {};
      for (let c = 0; c < nc; c++) { const key = T.map(f => I[c][f]).join(','); acc[key] = (acc[key] || 0) + M[c]; cnt[key] = (cnt[key] || 0) + 1; }
      return Array.from({ length: nc }, (_, c) => { const key = T.map(f => I[c][f]).join(','); return acc[key] / cnt[key]; });
    };
    const subsets = [];
    for (let r = 1; r <= k; r++) (function rec(start, cur) { if (cur.length === r) { subsets.push(cur.slice()); return; } for (let f = start; f < k; f++) { cur.push(f); rec(f + 1, cur); cur.pop(); } })(0, []);
    const cache = {}; const mg = T => (cache[T.join()] ||= margin(T));
    const dfe = N - nc, mce = scr / dfe;
    const rows = subsets.map(Sb => {
      let ss = 0;
      for (let c = 0; c < nc; c++) {
        let comp = 0;
        for (let mask = 0; mask < (1 << Sb.length); mask++) {
          const T = Sb.filter((_, i) => mask & (1 << i)), sign = (Sb.length - T.length) % 2 ? -1 : 1;
          comp += sign * mg(T)[c];
        }
        ss += n * comp * comp;
      }
      const df = Sb.reduce((p, f) => p * (levels[f] - 1), 1), F = (ss / df) / mce;
      return { name: Sb.map(f => names[f]).join(' × '), ss, df, ms: ss / df, F, p: fSf(F, df, dfe), eta2: ss / sct, etap2: ss / (ss + scr) };
    });
    return { rows, err: { ss: scr, df: dfe, ms: mce }, sct, N, M, n, gm };
  }

  const anovaTable = (rows, err, opt = {}) => {
    const h = `<tr><th>Source</th><th>SC</th><th>dl</th><th>MC</th><th><i>F</i></th><th><i>p</i></th>${opt.eta ? '<th>η²</th>' : ''}<th>η²<sub>p</sub></th></tr>`;
    const body = rows.map(r => `<tr${r.hl ? ' class="hl"' : ''}><td>${r.name}</td><td>${fmtN(r.ss)}</td><td>${r.df}</td><td>${fmtN(r.ms)}</td><td>${fmt(r.F, 2)}</td><td>${fmtP(r.p)}</td>${opt.eta ? `<td>${fmt(r.eta2, 3)}</td>` : ''}<td>${fmt(r.etap2, 3)}</td></tr>`).join('');
    const e = err ? `<tr><td>Erreur (résiduelle)</td><td>${fmtN(err.ss)}</td><td>${err.df}</td><td>${fmtN(err.ms)}</td><td></td><td></td>${opt.eta ? '<td></td>' : ''}<td></td></tr>` : '';
    return `${opt.title ? `<p class="at-title">${opt.title}</p>` : ''}<div class="scroll-x"><table class="t at">${h}${body}${e}</table></div>`;
  };

  const gen = (means, sd, n) => means.map(mu => S.rnorm(n, mu, sd));

  // ================================================================ Graphique à axe catégoriel
  function ticksFor(lo, hi, target) {
    const span = hi - lo, raw = span / target, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / mag, step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return { ticks: out, dec: Math.max(0, -Math.floor(Math.log10(step) + 1e-9)) };
  }
  class CatPlot extends Plot {
    constructor(o) { super(Object.assign({}, o, { x: [-0.5, o.cats.length - 0.5] })); this.cats = o.cats; }
    svg() {
      const o = this.o, yt = ticksFor(this.y0, this.y1, o.yticks);
      let g = '';
      for (const v of yt.ticks) {
        const Y = this.sy(v).toFixed(1);
        if (v > this.y0) g += `<line class="gr" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`;
        g += `<text x="${o.ml - 7}" y="${Y}" text-anchor="end" dy="0.32em">${v.toFixed(Math.min(yt.dec, 4))}</text>`;
      }
      let ax = `<line class="ax" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph}"/>`;
      this.cats.forEach((c, i) => {
        if (c === '') return; const X = this.sx(i).toFixed(1);
        ax += `<line class="ax" x1="${X}" x2="${X}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph + 4}"/><text x="${X}" y="${o.mt + this.ph + 17}" text-anchor="middle">${c}</text>`;
      });
      if (o.xlabel) ax += `<text class="lbl" x="${o.ml + this.pw / 2}" y="${o.h - 6}" text-anchor="middle">${o.xlabel}</text>`;
      if (o.ylabel) ax += `<text class="lbl" transform="translate(12 ${o.mt + this.ph / 2}) rotate(-90)" text-anchor="middle">${o.ylabel}</text>`;
      const clip = 'c' + Math.random().toString(36).slice(2, 8);
      return `<svg class="pl" viewBox="0 0 ${o.w} ${o.h}" role="img" aria-label="${(o.aria || o.xlabel || 'Figure').replace(/"/g, '')}"><defs><clipPath id="${clip}"><rect x="${o.ml}" y="0" width="${this.pw}" height="${o.mt + this.ph}"/></clipPath></defs>${g}<g clip-path="url(#${clip})">${this.back.join('')}${this.mid.join('')}</g>${ax}<g clip-path="url(#${clip})">${this.front.join('')}</g></svg>`;
    }
    // Ligne brisée reliant des moyennes
    poly(xs, ys, cls, dash) {
      let d = ''; xs.forEach((x, i) => { if (Number.isFinite(ys[i])) d += (d ? 'L' : 'M') + this.sx(x).toFixed(1) + ' ' + this.sy(ys[i]).toFixed(1); });
      this.front.push(`<path class="line st-${cls}" d="${d}"${dash === true ? ' stroke-dasharray="6 4"' : dash ? ` stroke-dasharray="${dash}"` : ''}/>`); return this;
    }
    // Marqueurs de forme variée : circle, square, diamond, triangle
    mark(x, y, cls, shape = 'circle', r = 4.5, tip) {
      const X = this.sx(x), Y = this.sy(y), t = tip ? ` data-tip="${tip.replace(/"/g, '')}"` : '';
      let s;
      if (shape === 'square') s = `<rect class="dot f-${cls}" x="${(X - r * 0.9).toFixed(1)}" y="${(Y - r * 0.9).toFixed(1)}" width="${(1.8 * r).toFixed(1)}" height="${(1.8 * r).toFixed(1)}"${t}/>`;
      else if (shape === 'diamond') s = `<path class="dot f-${cls}" d="M${X.toFixed(1)} ${(Y - r * 1.25).toFixed(1)}L${(X + r * 1.25).toFixed(1)} ${Y.toFixed(1)}L${X.toFixed(1)} ${(Y + r * 1.25).toFixed(1)}L${(X - r * 1.25).toFixed(1)} ${Y.toFixed(1)}Z"${t}/>`;
      else if (shape === 'triangle') s = `<path class="dot f-${cls}" d="M${X.toFixed(1)} ${(Y - r * 1.3).toFixed(1)}L${(X + r * 1.2).toFixed(1)} ${(Y + r * 0.9).toFixed(1)}L${(X - r * 1.2).toFixed(1)} ${(Y + r * 0.9).toFixed(1)}Z"${t}/>`;
      else s = `<circle class="dot f-${cls}" cx="${X.toFixed(1)}" cy="${Y.toFixed(1)}" r="${r}"${t}/>`;
      this.front.push(s); return this;
    }
    ebar(x, lo, hi, cls) {
      const X = this.sx(x).toFixed(1), a = this.sy(lo).toFixed(1), b = this.sy(hi).toFixed(1), w = 4;
      this.front.push(`<path class="st-${cls}" stroke-width="1.6" fill="none" d="M${X} ${a}V${b}M${(+X - w)} ${a}H${(+X + w)}M${(+X - w)} ${b}H${(+X + w)}"/>`); return this;
    }
    rawdots(x, vals, cls) {
      for (const v of vals) this.mid.push(`<circle class="f-${cls}" opacity=".32" cx="${(this.sx(x + (Math.random() - 0.5) * 0.16)).toFixed(1)}" cy="${this.sy(v).toFixed(1)}" r="2.6"/>`);
      return this;
    }
    bar(x, w, y, cls, tip, base = 0) {
      const xa = this.sx(x - w / 2), xb = this.sx(x + w / 2), y0 = this.sy(base), y1 = this.sy(y);
      this.mid.push(`<rect class="bar f-${cls}" x="${xa.toFixed(1)}" y="${Math.min(y0, y1).toFixed(1)}" width="${(xb - xa).toFixed(1)}" height="${Math.abs(y0 - y1).toFixed(1)}"${tip ? ` data-tip="${tip}"` : ''}/>`); return this;
    }
    hline(y, cls = 'ref') { if (y < this.y0 || y > this.y1) return this; const Y = this.sy(y).toFixed(1); this.front.push(`<line class="${cls}" x1="${this.o.ml}" x2="${this.o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`); return this; }
    vsep(x) { const X = this.sx(x).toFixed(1); this.back.push(`<line class="gr" x1="${X}" x2="${X}" y1="${this.o.mt}" y2="${this.o.mt + this.ph}" style="stroke:var(--axis)"/>`); return this; }
    label(x, y, s, anchor = 'middle', dy = 0) { this.front.push(`<text class="lbl ink" x="${this.sx(x).toFixed(1)}" y="${this.sy(y).toFixed(1)}" text-anchor="${anchor}" dy="${dy}">${s}</text>`); return this; }
  }

  // Graphique d'interaction : séries × niveaux, avec observations et IC à 95 % de chaque moyenne
  // series : [{label, cls, shape, cells:[Float64Array par niveau]}]
  function interPlot(cats, series, o) {
    const all = []; series.forEach(s => s.cells.forEach(a => { for (const v of a) all.push(v); }));
    let lo = Math.min(o.ymin ?? 0, ...all), hi = Math.max(o.ymax ?? 100, ...all);
    const pad = (hi - lo) * 0.05;
    const p = new CatPlot(Object.assign({ cats, y: [lo - pad, hi + pad], ml: 52 }, o));
    const off = series.length > 1 ? 0.12 : 0;
    series.forEach((s, si) => {
      const dx = (si - (series.length - 1) / 2) * off * 2 / Math.max(1, series.length - 1);
      const xs = cats.map((_, j) => j + dx), ms = s.cells.map(a => S.mean(a));
      if (o.raw !== false) s.cells.forEach((a, j) => p.rawdots(xs[j], a, s.cls));
      s.cells.forEach((a, j) => { const n = a.length, h = S.tInv(0.975, n - 1) * S.sd(a, ms[j]) / Math.sqrt(n); p.ebar(xs[j], ms[j] - h, ms[j] + h, s.cls); });
      p.poly(xs, ms, s.cls, s.dash);
      xs.forEach((x, j) => p.mark(x, ms[j], s.cls, s.shape || 'circle', 4.5, `${s.label}, ${cats[j]}\nmoyenne = ${fmt(ms[j], 1)}`));
      p.legend(s.cls, s.label);
    });
    return p;
  }

  // Préréglages : boutons qui fixent les curseurs d'une simulation
  function presets(el, list) {
    el.querySelectorAll('[data-preset]').forEach(b => b.addEventListener('click', () => {
      const vals = list[b.dataset.preset];
      Object.entries(vals).forEach(([k, val]) => {
        const inp = el.querySelector(`input[data-k="${k}"]`); if (!inp) return;
        inp.value = val; inp.dispatchEvent(new Event('input'));
      });
    }));
  }
  const presetBar = (items) => `<div class="presets"><span>Préréglages :</span>${items.map(([k, l]) => `<button type="button" class="chipbtn" data-preset="${k}">${l}</button>`).join('')}</div>`;

  const SEM = ['4', '8', '12'];
  const semCats = ['4 sem.', '8 sem.', '12 sem.'];
  const meanCtl = (k, label, val, desc) => ({ k, label, desc, min: 0, max: 100, step: 1, val });

  // ================================================================ Figures statiques
  function staticFig(id, defs, opt = {}) {
    const el = document.getElementById(id); if (!el) return;
    const draw = () => {
      el.innerHTML = `<div class="panels${opt.tri ? ' tri' : ''}">` + defs.map(d => `<figure class="panel"><figcaption><span>${d.l ? `<i class="l">${d.l}</i>` : ''}${d.title}</span></figcaption><div class="svg"></div><div class="legend"></div></figure>`).join('') + '</div>' + (opt.note ? `<p class="demo-note">${opt.note}</p>` : '');
      el.querySelectorAll('.panel').forEach((p, i) => { Plot.baseW = Math.max(240, Math.round(p.clientWidth)); defs[i].draw().into(p); });
    };
    draw();
    let rt; window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(draw, 250); });
  }
  const linesPlot = (cats, series, o) => {
    const p = new CatPlot(Object.assign({ cats, ml: 52, h: 250 }, o));
    series.forEach(s => { const xs = cats.map((_, i) => i); p.poly(xs, s.y, s.cls, s.dash); s.y.forEach((v, i) => p.mark(i, v, s.cls, s.shape, 4.2, `${s.label} : ${v}`)); p.legend(s.cls, s.label); });
    return p;
  };

  // Deux types d'interaction (diapo de révision)
  staticFig('f-inter', [
    { l: 'A', title: 'Interaction simple (sans croisement)', draw: () => linesPlot(['4', '8', '12'], [
      { label: 'Contrôle', cls: 's1', y: [4, 8, 12], shape: 'circle' },
      { label: 'Entraînement', cls: 's2', y: [8, 20, 30], shape: 'square', dash: true }], { y: [0, 32], xlabel: 'Nombre de semaines d’entraînement', ylabel: 'Effet de l’entraînement' }) },
    { l: 'B', title: 'Interaction complexe (croisée)', draw: () => linesPlot(['4', '8', '12'], [
      { label: 'Contrôle', cls: 's1', y: [12, 8, 4], shape: 'circle' },
      { label: 'Entraînement', cls: 's2', y: [4, 8, 12], shape: 'square', dash: true }], { y: [0, 14], xlabel: 'Nombre de semaines d’entraînement', ylabel: 'Effet de l’entraînement' }) }
  ], { note: 'Moyennes fictives.' });

  // Choix des effets simples : trois situations
  staticFig('f-choix', [
    { l: 'A', title: 'Un facteur quantitatif B', draw: () => linesPlot(['10', '20', '30'], [
      { label: 'Hommes', cls: 's1', y: [30, 30, 30], shape: 'circle' },
      { label: 'Femmes', cls: 's2', y: [40, 50, 60], shape: 'square', dash: true }], { y: [0, 100], xlabel: 'Facteur quantitatif B', ylabel: 'Variable dépendante' }) },
    { l: 'B', title: 'Deux facteurs qualitatifs', draw: () => linesPlot(['b₁', 'b₂', 'b₃'], [
      { label: 'a₁', cls: 's1', y: [15, 5, 1], shape: 'circle' },
      { label: 'a₂', cls: 's2', y: [70, 75, 85], shape: 'square', dash: true },
      { label: 'a₃', cls: 's3', y: [40, 40, 40], shape: 'diamond', dash: '2 3' }], { y: [0, 100], xlabel: 'Facteur B', ylabel: 'Variable dépendante' }) },
    { l: 'C', title: 'B quantitatif à six niveaux', draw: () => linesPlot(['10', '20', '30', '40', '50', '60'], [
      { label: 'a₁', cls: 's1', y: [80, 50, 60, 70, 20, 25], shape: 'circle' },
      { label: 'a₂', cls: 's2', y: [40, 50, 60, 30, 20, 50], shape: 'square', dash: true },
      { label: 'a₃', cls: 's3', y: [10, 12, 15, 25, 22, 32], shape: 'diamond', dash: '2 3' }], { y: [0, 100], xlabel: 'Facteur quantitatif B', ylabel: 'Variable dépendante' }) }
  ], { tri: true, note: 'Moyennes fictives.' });

  // Interaction complexe : 4 types d'intervention × 6 durées
  const CPLX = {
    cats: ['4', '8', '12', '16', '20', '24'],
    series: [
      { label: 'Contrôle', cls: 's1', y: [40, 40, 40, 40, 40, 40], shape: 'circle' },
      { label: 'Entraînement – mémoire', cls: 's2', y: [40, 52, 58, 65, 82, 90], shape: 'square', dash: true },
      { label: 'Entraînement – physique', cls: 's3', y: [40, 45, 50, 55, 60, 65], shape: 'diamond', dash: '2 3' },
      { label: 'Entraînement – attention', cls: 's4', y: [50, 55, 60, 60, 55, 50], shape: 'triangle', dash: '8 3 2 3' }
    ]
  };
  staticFig('f-complexe', [
    { title: 'Performance cognitive selon le type d’intervention et la durée', draw: () => linesPlot(CPLX.cats, CPLX.series, { y: [0, 100], h: 300, xlabel: 'Nombre de semaines', ylabel: 'Performance cognitive' }) }
  ], { note: 'Moyennes fictives, reprises dans le calcul de l’interaction facteur-contraste plus bas.' });

  // Interaction triple? Quatre situations 2 × 2 × 3
  const trip = (a1, a2) => () => {
    const p = new CatPlot({ cats: ['B1', 'B2', '', 'B1', 'B2'], y: [0, 100], ml: 46, h: 230, xlabel: 'Facteur B', ylabel: 'Variable dépendante', mt: 22 });
    p.vsep(2); p.label(0.5, 100, 'A1', 'middle', -8); p.label(3.5, 100, 'A2', 'middle', -8);
    const cl = [['C1', 's1', 'circle', false], ['C2', 's2', 'square', true], ['C3', 's3', 'diamond', '2 3']];
    cl.forEach(([lab, cls, sh, dash], i) => {
      p.poly([0, 1], a1[i], cls, dash).poly([3, 4], a2[i], cls, dash);
      a1[i].forEach((v, j) => p.mark(j, v, cls, sh, 4)); a2[i].forEach((v, j) => p.mark(3 + j, v, cls, sh, 4));
      p.legend(cls, lab);
    });
    return p;
  };
  staticFig('f-triple', [
    { l: 'A', title: '', draw: trip([[18, 37], [22, 44], [17, 36]], [[20, 41], [40, 41], [52, 38]]) },
    { l: 'B', title: '', draw: trip([[21, 50], [31, 48], [39, 45]], [[28, 57], [34, 51], [44, 49]]) },
    { l: 'C', title: '', draw: trip([[20, 50], [30, 62], [45, 75]], [[22, 16], [30, 25], [45, 39]]) },
    { l: 'D', title: '', draw: trip([[10, 10], [20, 20], [30, 30]], [[30, 30], [20, 20], [10, 10]]) }
  ], { note: 'Moyennes fictives d’un plan 2 (A) × 2 (B) × 3 (C).' });

  // ================================================================ 1. Taille d'effet η² et η²p
  demo('d-eta', {
    controls: [
      meanCtl('c4', 'Contrôle', 40, '4 sem.'), meanCtl('c8', 'Contrôle', 45, '8 sem.'), meanCtl('c12', 'Contrôle', 50, '12 sem.'),
      meanCtl('e4', 'Entraînement', 45, '4 sem.'), meanCtl('e8', 'Entraînement', 60, '8 sem.'), meanCtl('e12', 'Entraînement', 80, '12 sem.'),
      { k: 'sd', label: 'Erreur', desc: 'écart-type σ', min: 1, max: 75, step: 1, val: 15 },
      { k: 'n', label: '<i>n</i>', desc: 'par cellule', min: 2, max: 50, step: 1, val: 10 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Échantillon aléatoire (moyennes et IC à 95 %)'], ['B', 'Taille d’effet : η² et η²<sub>p</sub>']],
    body: '<div class="demo-table"></div>',
    note: 'Données simulées : plan 2 (Type d’intervention) × 3 (Nombre de semaines), erreurs normales de même variance dans les six cellules.',
    draw(v, P, out, el) {
      const cells = gen([v.c4, v.c8, v.c12, v.e4, v.e8, v.e12], v.sd, v.n);
      const r = anova(cells, [2, 3], ['Type', 'Semaines']);
      interPlot(semCats, [
        { label: 'Contrôle', cls: 's1', shape: 'circle', cells: cells.slice(0, 3) },
        { label: 'Entraînement', cls: 's2', shape: 'square', dash: true, cells: cells.slice(3) }
      ], { xlabel: 'Nombre de semaines de traitement', ylabel: 'Efficacité de l’intervention' }).into(P[0]);
      const p = new CatPlot({ cats: ['Type', 'Semaines', 'Interaction'], y: [0, 1.08], xlabel: 'Facteur ou interaction', ylabel: 'Taille d’effet', mt: 14 });
      r.rows.forEach((row, i) => {
        p.bar(i - 0.17, 0.32, row.eta2, 's3', `η² = ${fmt(row.eta2, 3)}`).bar(i + 0.17, 0.32, row.etap2, 's4', `η²p = ${fmt(row.etap2, 3)}`);
        p.label(i - 0.17, row.eta2, fmt(row.eta2, 2), 'middle', -4).label(i + 0.17, row.etap2, fmt(row.etap2, 2), 'middle', -4);
      });
      p.legend('s3', 'η² = SC<sub>effet</sub> / SCT').legend('s4', 'η²<sub>p</sub> = SC<sub>effet</sub> / (SC<sub>effet</sub> + SCR)').into(P[1]);
      r.rows[2].name = 'Type × Semaines';
      el.querySelector('.demo-table').innerHTML = anovaTable(r.rows, r.err, { eta: true });
      const sumEta = r.rows.reduce((s, x) => s + x.eta2, 0);
      out.innerHTML = stat('Somme des η² (effets)', fmt(sumEta, 3)) + stat('Somme des η²<sub>p</sub>', fmt(r.rows.reduce((s, x) => s + x.etap2, 0), 3)) + stat('Part de l’erreur, SCR / SCT', fmt(r.err.ss / r.sct, 3));
    }
  });

  // ================================================================ 2. Puissance : effets principaux et interaction (2 × 2)
  const SCEN = {
    none: { ctl: [20, 20], trt: [80, 80] },
    partial: { ctl: [20, 20], trt: [30, 80] },
    single: { ctl: [20, 20], trt: [100, 20] },
    cross: { ctl: [20, 80], trt: [80, 20] }
  };
  function lambdas(sc, n, sd) { // paramètres de non-centralité pour un plan 2 × 2 équilibré
    const m = [sc.ctl[0], sc.ctl[1], sc.trt[0], sc.trt[1]], g = (m[0] + m[1] + m[2] + m[3]) / 4;
    const a = [(m[0] + m[1]) / 2 - g, (m[2] + m[3]) / 2 - g], b = [(m[0] + m[2]) / 2 - g, (m[1] + m[3]) / 2 - g];
    let la = 0, lb = 0, lab = 0;
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) { const ab = m[2 * i + j] - g - a[i] - b[j]; la += a[i] ** 2; lb += b[j] ** 2; lab += ab ** 2; }
    return [la, lb, lab].map(x => n * x / (sd * sd));
  }
  const power = (lam, n) => { const dfe = 4 * (n - 1); return ncfSf(fInv(0.95, 1, dfe), 1, dfe, lam); };
  function nFor(sc, sd, j, target = 0.8) {
    const l1 = lambdas(sc, 1, sd)[j]; if (l1 < 1e-9) return Infinity;
    let hi = 2; while (power(l1 * hi, hi) < target) { hi *= 2; if (hi > 1e5) return Infinity; }
    let lo = Math.max(2, hi / 2); if (power(l1 * lo, lo) >= target) return lo;
    while (hi - lo > 1) { const m = Math.floor((lo + hi) / 2); if (power(l1 * m, m) >= target) hi = m; else lo = m; }
    return hi;
  }
  demo('d-puiss', {
    seg: { k: 'sc', val: 'partial', options: [['none', 'Sans interaction'], ['partial', 'Interaction partielle'], ['single', 'Effet dans un seul groupe'], ['cross', 'Interaction croisée']] },
    controls: [
      { k: 'sd', label: 'σ', desc: 'écart-type de l’erreur', min: 10, max: 120, step: 1, val: 60 },
      { k: 'n', label: '<i>n</i>', desc: 'par cellule', min: 2, max: 200, step: 1, val: 20, log: true }
    ],
    button: false,
    panels: [['A', 'Moyennes de la population (scénario)'], ['B', 'Puissance (α = 0.05) selon la taille de chaque cellule']],
    note: 'Calcul exact par la loi F non centrale, plan 2 × 2 équilibré. Les quatre scénarios reprennent les exemples du cours (moyennes fictives).',
    draw(v, P, out) {
      const sc = SCEN[v.sc];
      linesPlot(['Condition A', 'Condition B'], [
        { label: 'Contrôle', cls: 's1', y: sc.ctl, shape: 'circle' },
        { label: 'Traitement', cls: 's2', y: sc.trt, shape: 'square', dash: true }], { y: [0, 105], h: 270, xlabel: 'Groupe', ylabel: 'Effet' }).into(P[0]);
      const p = new Plot({ x: [2, 200], y: [0, 1.02], xlabel: 'Taille de chaque cellule, n', ylabel: 'Puissance', xticks: 8 });
      const effs = [['Effet principal Intervention', 's3', ''], ['Effet principal Groupe', 'ink', '2 3'], ['Interaction', 's4', true]];
      const ns = []; for (let n = 2; n <= 200; n += (n < 30 ? 1 : n < 80 ? 2 : 5)) ns.push(n);
      effs.forEach(([lab, cls, dash], j) => {
        const l1 = lambdas(sc, 1, v.sd)[j]; let d = '';
        ns.forEach((n, i) => { const pw = power(l1 * n, n); d += (i ? 'L' : 'M') + p.sx(n).toFixed(1) + ' ' + p.sy(pw).toFixed(1); });
        p.front.push(`<path class="line st-${cls}" d="${d}"${dash === true ? ' stroke-dasharray="6 4"' : dash ? ` stroke-dasharray="${dash}"` : ''} style="stroke-width:2.4"/>`);
        p.legend(cls, lab, dash ? 'dash' : 'ln');
      });
      const Y8 = p.sy(0.8).toFixed(1);
      p.front.push(`<line class="ref0" x1="${p.o.ml}" x2="${p.o.ml + p.pw}" y1="${Y8}" y2="${Y8}"/>`);
      p.vline(v.n, { cls: 'ref', label: `n = ${v.n}` }).into(P[1]);
      const L = lambdas(sc, v.n, v.sd), names = ['Intervention', 'Groupe', 'Interaction'];
      const req = [0, 1, 2].map(j => nFor(sc, v.sd, j));
      out.innerHTML = names.map((nm, j) => stat(`${nm} : puissance à n = ${v.n}`, L[j] < 1e-9 ? 'aucun effet' : pct(power(L[j], v.n), 0))).join('') +
        names.map((nm, j) => stat(`${nm} : n par cellule pour 80 %`, Number.isFinite(req[j]) ? req[j] + ` <small>(N = ${4 * req[j]})</small>` : '–')).join('');
    }
  });

  // ================================================================ 3. Significatif vs non significatif
  demo('d-sigdiff', {
    controls: [
      { k: 'd1', label: 'Effet simple', desc: 'dans le groupe 1', min: -20, max: 20, step: 1, val: 8 },
      { k: 'd2', label: 'Effet simple', desc: 'dans le groupe 2', min: -20, max: 20, step: 1, val: 8 },
      { k: 'n', label: '<i>n</i>', desc: 'par cellule', min: 5, max: 100, step: 1, val: 20 }
    ],
    button: 'Refaire 4000 expériences',
    panels: [['A', 'Dernière expérience simulée (moyennes et IC à 95 %)'], ['B', 'Résultats de 4000 expériences (α = 0.05)']],
    note: 'Plan 2 (Groupe) × 2 (Intervention), σ = 15. Les effets simples et l’interaction sont testés avec le carré moyen résiduel du modèle complet. Données simulées.',
    draw(v, P, out) {
      const R = 4000, sd = 15, n = v.n, dfe = 4 * (n - 1), tc = S.tInv(0.975, dfe), se = sd / Math.sqrt(n);
      let both = 0, one = 0, none = 0, oneInt = 0, intSig = 0, last;
      for (let r = 0; r < R; r++) {
        const m = [50 + se * S.randn(), 50 + v.d1 + se * S.randn(), 50 + se * S.randn(), 50 + v.d2 + se * S.randn()];
        const mce = sd * sd * rchisq(dfe) / dfe, e1 = m[1] - m[0], e2 = m[3] - m[2];
        const s1 = Math.abs(e1) / Math.sqrt(2 * mce / n) > tc, s2 = Math.abs(e2) / Math.sqrt(2 * mce / n) > tc;
        const si = Math.abs(e1 - e2) / Math.sqrt(4 * mce / n) > tc;
        if (s1 && s2) both++; else if (s1 || s2) { one++; if (si) oneInt++; } else none++;
        if (si) intSig++;
        if (r === R - 1) last = { m, mce, e1, e2 };
      }
      // Panneau A
      const h = tc * Math.sqrt(last.mce / n), m = last.m;
      const lo = Math.min(...m) - h - 5, hi = Math.max(...m) + h + 5;
      const p = new CatPlot({ cats: ['Groupe 1', 'Groupe 2'], y: [Math.min(20, lo), Math.max(85, hi)], xlabel: 'Groupe', ylabel: 'Score moyen', ml: 52 });
      [[0, 's1', 'Contrôle', 'circle', false], [1, 's2', 'Traitement', 'square', true]].forEach(([t, cls, lab, sh, dash]) => {
        const xs = [-0.06 + 0.12 * t, 0.94 + 0.12 * t], ys = [m[t], m[2 + t]];
        xs.forEach((x, j) => p.ebar(x, ys[j] - h, ys[j] + h, cls));
        p.poly(xs, ys, cls, dash); xs.forEach((x, j) => p.mark(x, ys[j], cls, sh)); p.legend(cls, lab);
      });
      p.into(P[0]);
      // Panneau B
      const q = new CatPlot({ cats: ['Deux sig.', 'Un seul sig.', 'Aucun sig.', 'Interaction sig.'], y: [0, 100], xlabel: '', ylabel: '% des expériences', mb: 30 });
      [both, one, none].forEach((c, i) => { q.bar(i, 0.6, 100 * c / R, 'mute', `${pct(c / R)} des expériences`); q.label(i, 100 * c / R, pct(c / R, 0), 'middle', -4); });
      q.bar(1, 0.6, 100 * oneInt / R, 's2', `Un seul effet simple significatif ET interaction significative : ${pct(oneInt / R)}`);
      q.bar(3, 0.6, 100 * intSig / R, 's4', `Interaction significative : ${pct(intSig / R)}`); q.label(3, 100 * intSig / R, pct(intSig / R, 0), 'middle', -4);
      q.legend('mute', 'Tests des deux effets simples').legend('s2', 'dont l’interaction est aussi significative').legend('s4', 'Test de l’interaction').into(P[1]);
      out.innerHTML = stat('Un seul effet simple significatif', pct(one / R)) + stat('Parmi ces expériences, interaction significative', one ? pct(oneInt / one) : '–') +
        stat('Rejets de H<sub>0</sub> pour l’interaction', pct(intSig / R)) + stat('Vraie différence entre les effets simples', fmt(v.d1 - v.d2, 0));
    }
  });

  // ================================================================ 4. Tests d'effets simples (2 × 3)
  const N_FIX = 20;
  function simpleEffects(cells, fam, mce, dfe) {
    // fam 'sem' : effet de Semaines dans chaque Type ; 'type' : effet de Type à chaque durée
    const M = cells.map(a => S.mean(a)), n = cells[0].length, out = [];
    if (fam === 'sem') {
      ['Contrôle', 'Entraînement'].forEach((lab, t) => {
        const ms = M.slice(3 * t, 3 * t + 3), g = S.mean(ms), ss = n * ms.reduce((s, x) => s + (x - g) ** 2, 0);
        out.push({ name: `Semaines dans ${lab}`, ss, df: 2 });
      });
    } else {
      semCats.forEach((lab, j) => {
        const ms = [M[j], M[3 + j]], g = (ms[0] + ms[1]) / 2, ss = n * ((ms[0] - g) ** 2 + (ms[1] - g) ** 2);
        out.push({ name: `Type à ${lab}`, ss, df: 1 });
      });
    }
    out.forEach(r => { r.ms = r.ss / r.df; r.F = r.ms / mce; r.p = fSf(r.F, r.df, dfe); r.etap2 = r.ss / (r.ss + mce * dfe); });
    return out;
  }
  demo('d-simples', {
    seg: { k: 'fam', val: 'type', options: [['type', 'Type d’intervention à chaque durée'], ['sem', 'Nombre de semaines dans chaque type']] },
    controls: [
      meanCtl('c4', 'Contrôle', 40, '4 sem.'), meanCtl('c8', 'Contrôle', 42, '8 sem.'), meanCtl('c12', 'Contrôle', 44, '12 sem.'),
      meanCtl('e4', 'Entraînement', 40, '4 sem.'), meanCtl('e8', 'Entraînement', 55, '8 sem.'), meanCtl('e12', 'Entraînement', 75, '12 sem.'),
      { k: 'sd', label: 'Erreur', desc: 'écart-type σ', min: 1, max: 75, step: 1, val: 15 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Échantillon aléatoire (moyennes et IC à 95 %), n = 20 par cellule'], ['B', 'Valeur F de chaque effet simple']],
    body: '<div class="demo-table"></div>',
    note: 'Données simulées. Chaque test d’effet simple utilise le carré moyen résiduel (MCR) et les degrés de liberté de l’erreur du modèle complet.',
    draw(v, P, out, el) {
      const cells = gen([v.c4, v.c8, v.c12, v.e4, v.e8, v.e12], v.sd, N_FIX);
      const r = anova(cells, [2, 3], ['Type', 'Semaines']); r.rows[2].name = 'Type × Semaines';
      const se = simpleEffects(cells, v.fam, r.err.ms, r.err.df);
      interPlot(semCats, [
        { label: 'Contrôle', cls: 's1', shape: 'circle', cells: cells.slice(0, 3) },
        { label: 'Entraînement', cls: 's2', shape: 'square', dash: true, cells: cells.slice(3) }
      ], { xlabel: 'Nombre de semaines de traitement', ylabel: 'Performance cognitive' }).into(P[0]);
      const fc = fInv(0.95, se[0].df, r.err.df), ymax = Math.max(fc * 2.2, ...se.map(s => s.F)) * 1.12;
      const p = new CatPlot({ cats: se.map(s => s.name.replace('Semaines dans ', '').replace('Type à ', '')), y: [0, ymax], xlabel: v.fam === 'sem' ? 'Type d’intervention (effet de Semaines testé)' : 'Durée (effet de Type testé)', ylabel: 'Valeur F', mt: 14 });
      se.forEach((s, i) => { p.bar(i, 0.5, s.F, s.p < 0.05 ? 's3' : 'mute', `${s.name}\nF(${s.df}, ${r.err.df}) = ${fmt(s.F, 2)}, p = ${fmtP(s.p)}`); p.label(i, Math.min(s.F, ymax * 0.97), fmt(s.F, 1), 'middle', -4); });
      p.hline(fc, 'ref').legend('s3', 'Significatif (p < 0.05)').legend('mute', 'Non significatif').legend('ink', `F critique = ${fmt(fc, 2)}`, 'dash').into(P[1]);
      el.querySelector('.demo-table').innerHTML = anovaTable(r.rows, r.err, { title: 'Analyse de la variance du plan complet' }) +
        anovaTable(se, r.err, { title: v.fam === 'sem' ? 'Tests d’effets simples du facteur Nombre de semaines' : 'Tests d’effets simples du facteur Type d’intervention' });
      const fIdx = v.fam === 'sem' ? 1 : 0, sumSe = se.reduce((s, x) => s + x.ss, 0);
      out.innerHTML = stat('Somme des SC des effets simples', fmtN(sumSe)) + stat(`SC<sub>${v.fam === 'sem' ? 'Semaines' : 'Type'}</sub> + SC<sub>interaction</sub>`, fmtN(r.rows[fIdx].ss + r.rows[2].ss)) + stat('Interaction', `<i>F</i>(2, ${r.err.df}) = ${fmt(r.rows[2].F, 2)} <small>p ${r.rows[2].p < 0.001 ? '< 0.001' : '= ' + fmt(r.rows[2].p, 3)}</small>`);
    }
  });

  // ================================================================ 5. Interaction facteur-contraste (2 × 3)
  const CONTR = { lin: [-1, 0, 1], quad: [1, -2, 1], c12: [-0.5, -0.5, 1], c48: [1, -1, 0] };
  const cTxt = c => '(' + c.map(x => (x === 0.5 ? '½' : x === -0.5 ? '−½' : String(x).replace('-', '−'))).join(', ') + ')';
  demo('d-fc', {
    seg: { k: 'c', val: 'lin', options: [['lin', 'Linéaire ' + cTxt(CONTR.lin)], ['quad', 'Quadratique ' + cTxt(CONTR.quad)], ['c12', '12 vs 4 et 8 ' + cTxt(CONTR.c12)], ['c48', '4 vs 8 ' + cTxt(CONTR.c48)]] },
    controls: [
      meanCtl('c4', 'Contrôle', 40, '4 sem.'), meanCtl('c8', 'Contrôle', 42, '8 sem.'), meanCtl('c12', 'Contrôle', 44, '12 sem.'),
      meanCtl('e4', 'Entraînement', 40, '4 sem.'), meanCtl('e8', 'Entraînement', 55, '8 sem.'), meanCtl('e12', 'Entraînement', 75, '12 sem.'),
      { k: 'sd', label: 'Erreur', desc: 'écart-type σ', min: 1, max: 75, step: 1, val: 15 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Échantillon aléatoire (moyennes et IC à 95 %), n = 20 par cellule'], ['B', 'Valeur du contraste dans chaque type d’intervention']],
    body: '<div class="demo-table"></div>',
    note: 'Données simulées. Le contraste porte sur le facteur Nombre de semaines; on teste s’il varie selon le Type d’intervention. Les barres d’erreur sont des IC à 95 % calculés avec le MCR du modèle complet.',
    draw(v, P, out, el) {
      const c = CONTR[v.c], n = N_FIX, sc2 = c.reduce((s, x) => s + x * x, 0);
      const cells = gen([v.c4, v.c8, v.c12, v.e4, v.e8, v.e12], v.sd, n);
      const r = anova(cells, [2, 3], ['Type', 'Semaines']); r.rows[2].name = 'Type × Semaines';
      const M = r.M, psi = [0, 1].map(t => c.reduce((s, ci, j) => s + ci * M[3 * t + j], 0)), delta = (psi[0] + psi[1]) / 2;
      const ssFc = n * ((psi[0] - delta) ** 2 + (psi[1] - delta) ** 2) / sc2, dfFc = 1, Ffc = ssFc / dfFc / r.err.ms;
      interPlot(semCats, [
        { label: 'Contrôle', cls: 's1', shape: 'circle', cells: cells.slice(0, 3) },
        { label: 'Entraînement', cls: 's2', shape: 'square', dash: true, cells: cells.slice(3) }
      ], { xlabel: 'Nombre de semaines de traitement', ylabel: 'Performance cognitive' }).into(P[0]);
      const hw = S.tInv(0.975, r.err.df) * Math.sqrt(r.err.ms * sc2 / n);
      const lo = Math.min(0, ...psi.map(x => x - hw)), hi = Math.max(0, ...psi.map(x => x + hw)), pad = (hi - lo) * 0.12 + 1;
      const p = new CatPlot({ cats: ['Contrôle', 'Entraînement'], y: [lo - pad, hi + pad], xlabel: 'Type d’intervention', ylabel: 'Contraste = Σ c × moyenne', mt: 14 });
      p.hline(0, 'ref0');
      psi.forEach((x, t) => { p.bar(t, 0.45, x, t ? 's2' : 's1', `Contraste = ${fmt(x, 2)}`); p.ebar(t, x - hw, x + hw, 'ink'); });
      p.hline(delta, 'ref');
      p.legend('s1', 'Contraste dans Contrôle').legend('s2', 'Contraste dans Entraînement').legend('ink', `δ = moyenne des contrastes = ${fmt(delta, 2)}`, 'dash').into(P[1]);
      const fcRow = { name: `Interaction Type × γ<sub>Semaines</sub> ${cTxt(c)}`, ss: ssFc, df: dfFc, ms: ssFc, F: Ffc, p: fSf(Ffc, 1, r.err.df), etap2: ssFc / (ssFc + r.err.ss), hl: true };
      const within = psi.map((x, t) => { const ss = n * x * x / sc2, F = ss / r.err.ms; return { name: `γ<sub>Semaines</sub> dans ${t ? 'Entraînement' : 'Contrôle'}`, ss, df: 1, ms: ss, F, p: fSf(F, 1, r.err.df), etap2: ss / (ss + r.err.ss) }; });
      el.querySelector('.demo-table').innerHTML = anovaTable([r.rows[2], fcRow], r.err, { title: 'Interaction globale et interaction facteur-contraste' }) +
        anovaTable(within, null, { title: 'Le contraste testé dans chaque type d’intervention' });
      out.innerHTML = stat('Contraste dans Contrôle', fmt(psi[0], 2)) + stat('Contraste dans Entraînement', fmt(psi[1], 2)) +
        stat('Part de SC<sub>interaction</sub> expliquée par ce contraste', r.rows[2].ss > 0 ? pct(Math.min(1, ssFc / r.rows[2].ss), 0) : '–');
    }
  });

  // ================================================================ 6. Plan à trois facteurs (2 × 2 × 3)
  // Ordre des cellules : Âge (âgées, jeunes) × Type (contrôle, entraînement) × Semaines (4, 8, 12)
  const T3 = [['ac', 'Âgées', 'cont.'], ['ae', 'Âgées', 'entr.'], ['jc', 'Jeunes', 'cont.'], ['je', 'Jeunes', 'entr.']];
  const EX3 = { ac: [18, 22, 17], ae: [20, 40, 52], jc: [38, 44, 36], je: [40, 41, 38] };
  const ctl3 = []; T3.forEach(([g, lab, ty]) => SEM.forEach((s, j) => ctl3.push(meanCtl(g + s, lab, EX3[g][j], ty + ' ' + s + ' sem.'))));
  const pre3 = { ex: {}, flat: {} };
  T3.forEach(([g]) => SEM.forEach((s, j) => { pre3.ex[g + s] = EX3[g][j]; pre3.flat[g + s] = 50; }));
  pre3.ex.sd = 20; pre3.ex.n = 10;
  const d3 = demo('d-triple', {
    seg: { k: 'vue', val: 'age', options: [['age', 'Type × Semaines dans chaque âge'], ['type', 'Âge × Semaines dans chaque type'], ['sem', 'Type × Âge à chaque durée']] },
    controls: ctl3.concat([
      { k: 'sd', label: 'Erreur', desc: 'écart-type σ', min: 1, max: 75, step: 1, val: 20 },
      { k: 'n', label: '<i>n</i>', desc: 'par cellule', min: 2, max: 50, step: 1, val: 10 }
    ]),
    button: 'Nouvel échantillon',
    body: presetBar([['ex', 'Exemple du cours'], ['flat', 'Aucun effet (toutes les moyennes à 50)']]) +
      '<div class="panels tri p3"><figure class="panel"><figcaption><span><i class="l">A</i><b class="t"></b></span></figcaption><div class="svg"></div><div class="legend"></div></figure><figure class="panel"><figcaption><span><i class="l">B</i><b class="t"></b></span></figcaption><div class="svg"></div><div class="legend"></div></figure><figure class="panel"><figcaption><span><i class="l">C</i><b class="t"></b></span></figcaption><div class="svg"></div><div class="legend"></div></figure></div><div class="demo-table"></div>',
    note: 'Données simulées : plan 2 (Âge) × 2 (Type d’intervention) × 3 (Nombre de semaines). Les moyennes de l’« exemple du cours » sont fictives.',
    draw(v, _P, out, el) {
      const means = []; T3.forEach(([g]) => SEM.forEach(s => means.push(v[g + s])));
      const cells = gen(means, v.sd, v.n); // indices : 6*âge + 3*type + semaine
      const r = anova(cells, [2, 2, 3], ['Âge', 'Type', 'Semaines']);
      const panels = [...el.querySelectorAll('.p3 .panel')];
      panels[2].style.display = v.vue === 'sem' ? '' : 'none';
      Plot.baseW = Math.max(240, Math.round(panels[0].clientWidth));
      const C = (a, t, s) => cells[6 * a + 3 * t + s];
      const ttl = (i, s) => { panels[i].querySelector('.t').textContent = s; };
      let gmin = 0, gmax = 100; cells.forEach(a => { for (const y of a) { if (y < gmin) gmin = y; if (y > gmax) gmax = y; } });
      const yo = { xlabel: 'Nombre de semaines', ylabel: 'Performance cognitive', ymin: gmin, ymax: gmax, h: 260 };
      if (v.vue === 'age') {
        ['Personnes âgées', 'Jeunes adultes'].forEach((lab, a) => {
          ttl(a, lab);
          interPlot(semCats, [
            { label: 'Contrôle', cls: 's1', shape: 'circle', cells: [0, 1, 2].map(s => C(a, 0, s)) },
            { label: 'Entraînement', cls: 's2', shape: 'square', dash: true, cells: [0, 1, 2].map(s => C(a, 1, s)) }], yo).into(panels[a]);
        });
      } else if (v.vue === 'type') {
        ['Contrôle', 'Entraînement'].forEach((lab, t) => {
          ttl(t, lab);
          interPlot(semCats, [
            { label: 'Personnes âgées', cls: 's3', shape: 'diamond', cells: [0, 1, 2].map(s => C(0, t, s)) },
            { label: 'Jeunes adultes', cls: 's4', shape: 'triangle', dash: true, cells: [0, 1, 2].map(s => C(1, t, s)) }], yo).into(panels[t]);
        });
      } else {
        semCats.forEach((lab, s) => {
          ttl(s, lab);
          interPlot(['Contrôle', 'Entraînement'], [
            { label: 'Personnes âgées', cls: 's3', shape: 'diamond', cells: [0, 1].map(t => C(0, t, s)) },
            { label: 'Jeunes adultes', cls: 's4', shape: 'triangle', dash: true, cells: [0, 1].map(t => C(1, t, s)) }], Object.assign({}, yo, { xlabel: 'Type d’intervention' })).into(panels[s]);
        });
      }
      r.rows[6].hl = true;
      el.querySelector('.demo-table').innerHTML = anovaTable(r.rows, r.err, { title: 'Analyse de la variance à trois facteurs' });
      const tr = r.rows[6];
      out.innerHTML = stat('Interaction triple', `<i>F</i>(${tr.df}, ${r.err.df}) = ${fmt(tr.F, 2)}`) + stat('<i>p</i>', fmtP(tr.p)) + stat('η²<sub>p</sub> de l’interaction triple', fmt(tr.etap2, 3));
    }
  });
  if (d3) presets(document.getElementById('d-triple'), pre3);

  // ================================================================ 7. Plans déséquilibrés : moyennes brutes et ajustées
  demo('d-deseq', {
    controls: [
      meanCtl('c4', 'Contrôle', 20, '4 sem.'), meanCtl('c8', 'Contrôle', 50, '8 sem.'),
      meanCtl('e4', 'Entraînement', 80, '4 sem.'), meanCtl('e8', 'Entraînement', 50, '8 sem.'),
      { k: 'nc4', label: '<i>n</i> Contrôle', desc: '4 sem.', min: 2, max: 100, step: 1, val: 10 },
      { k: 'nc8', label: '<i>n</i> Contrôle', desc: '8 sem.', min: 2, max: 100, step: 1, val: 10 },
      { k: 'ne4', label: '<i>n</i> Entraînement', desc: '4 sem.', min: 2, max: 100, step: 1, val: 10 },
      { k: 'ne8', label: '<i>n</i> Entraînement', desc: '8 sem.', min: 2, max: 100, step: 1, val: 10 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Échantillon aléatoire (moyennes et IC à 95 %)'], ['B', 'Moyennes du facteur Type d’intervention']],
    note: 'Données simulées, σ = 5. Moyenne brute : moyenne de toutes les observations du niveau. Moyenne ajustée (marginale estimée) : moyenne non pondérée des moyennes de cellules.',
    draw(v, P, out) {
      const cells = [S.rnorm(v.nc4, v.c4, 5), S.rnorm(v.nc8, v.c8, 5), S.rnorm(v.ne4, v.e4, 5), S.rnorm(v.ne8, v.e8, 5)];
      interPlot(['4 sem.', '8 sem.'], [
        { label: 'Contrôle', cls: 's1', shape: 'circle', cells: cells.slice(0, 2) },
        { label: 'Entraînement', cls: 's2', shape: 'square', dash: true, cells: cells.slice(2) }
      ], { xlabel: 'Nombre de semaines de traitement', ylabel: 'Efficacité de l’intervention' }).into(P[0]);
      const M = cells.map(a => S.mean(a));
      const raw = [0, 1].map(t => { const a = cells[2 * t], b = cells[2 * t + 1]; return (M[2 * t] * a.length + M[2 * t + 1] * b.length) / (a.length + b.length); });
      const adj = [0, 1].map(t => (M[2 * t] + M[2 * t + 1]) / 2);
      const lo = Math.min(0, ...raw, ...adj), hi = Math.max(100, ...raw, ...adj);
      const p = new CatPlot({ cats: ['Contrôle', 'Entraînement'], y: [lo, hi * 1.05], xlabel: 'Type d’intervention', ylabel: 'Efficacité moyenne', mt: 14 });
      [0, 1].forEach(t => {
        p.bar(t - 0.16, 0.3, raw[t], 'mute', `Moyenne brute = ${fmt(raw[t], 1)}`).bar(t + 0.16, 0.3, adj[t], 's4', `Moyenne ajustée = ${fmt(adj[t], 1)}`);
        p.label(t - 0.16, raw[t], fmt(raw[t], 1), 'middle', -4).label(t + 0.16, adj[t], fmt(adj[t], 1), 'middle', -4);
      });
      p.legend('mute', 'Moyenne brute (pondérée par n)').legend('s4', 'Moyenne ajustée (marginale)').into(P[1]);
      out.innerHTML = stat('Différence brute (Ent. − Cont.)', fmt(raw[1] - raw[0], 1)) + stat('Différence ajustée (Ent. − Cont.)', fmt(adj[1] - adj[0], 1)) +
        stat('Taille totale, N', v.nc4 + v.nc8 + v.ne4 + v.ne8);
    }
  });
})();
