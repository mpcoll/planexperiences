/* Cours 5 — simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const fmtP = p => (p < 0.001 ? '&lt; 0.001' : fmt(p, 3));
  const minus = s => String(s).replace(/-/g, '−');
  const sum = a => a.reduce((s, x) => s + x, 0);

  // ================================================================ Fonctions numériques
  const N = {};
  // Loi F (à partir de la bêta incomplète régularisée)
  N.fCdf = (x, d1, d2) => x <= 0 ? 0 : S.ibeta(d1 / 2, d2 / 2, d1 * x / (d1 * x + d2));
  N.fP = (x, d1, d2) => x <= 0 ? 1 : S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * x)); // P(F > x)
  N.fPdf = (x, d1, d2) => x <= 0 ? 0 : Math.exp(0.5 * (d1 * Math.log(d1 * x) + d2 * Math.log(d2) - (d1 + d2) * Math.log(d1 * x + d2)) - Math.log(x) - (S.lgamma(d1 / 2) + S.lgamma(d2 / 2) - S.lgamma((d1 + d2) / 2)));
  const fInvC = {};
  N.fInv = (p, d1, d2) => {
    const key = p + '|' + d1 + '|' + d2; if (key in fInvC) return fInvC[key];
    let lo = 0, hi = 5; while (N.fCdf(hi, d1, d2) < p) hi *= 2;
    for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (N.fCdf(m, d1, d2) < p) lo = m; else hi = m; }
    return (fInvC[key] = (lo + hi) / 2);
  };
  // Loi gamma (Marsaglia et Tsang) et khi-deux : permettent de simuler directement la somme des carrés résiduelle
  N.rgamma = a => {
    if (a < 1) return N.rgamma(a + 1) * Math.pow(Math.random(), 1 / a);
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      let x, v; do { x = S.randn(); v = 1 + c * x; } while (v <= 0);
      v = v * v * v; const u = Math.random();
      if (u < 1 - 0.0331 * x * x * x * x || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
    }
  };
  N.rchisq = df => 2 * N.rgamma(df / 2);
  // Distribution de l'étendue studentisée (intégration numérique, règle de Simpson)
  const ZN = 160, Z0 = -8.5, ZH = 17 / ZN, zg = [], phi = [], Phi = [], wz = [];
  for (let i = 0; i <= ZN; i++) { const z = Z0 + i * ZH; zg.push(z); phi.push(S.normPdf(z)); Phi.push(S.normCdf(z)); wz.push(i === 0 || i === ZN ? 1 : (i % 2 ? 4 : 2)); }
  function prange(w, k) { // P(étendue de k normales standards < w)
    if (w <= 0) return 0; let s = 0;
    for (let i = 0; i <= ZN; i++) { const d = Phi[i] - S.normCdf(zg[i] - w); if (d > 0) s += wz[i] * phi[i] * Math.pow(d, k - 1); }
    return Math.min(1, k * s * ZH / 3);
  }
  const sgrid = {};
  function sGrid(df) { // poids d'intégration pour s = racine(khi-deux / dl)
    if (sgrid[df]) return sgrid[df];
    const sd = 1 / Math.sqrt(2 * df), lo = Math.max(1e-6, 1 - 9 * sd), hi = 1 + 12 * sd, M = 96, h = (hi - lo) / M, ss = [], ww = [];
    const lc = (df / 2) * Math.log(df / 2) - S.lgamma(df / 2) + Math.log(2); let tot = 0;
    for (let i = 0; i <= M; i++) {
      const s = lo + i * h, f = Math.exp(lc + (df - 1) * Math.log(s) - df * s * s / 2);
      const w = (i === 0 || i === M ? 1 : (i % 2 ? 4 : 2)) * h / 3 * f; ss.push(s); ww.push(w); tot += w;
    }
    for (let i = 0; i < ww.length; i++) ww[i] /= tot;
    return (sgrid[df] = { ss, ww });
  }
  N.ptukey = (q, k, df) => {
    if (q <= 0) return 0; if (df > 5000) return prange(q, k);
    const g = sGrid(df); let p = 0;
    for (let i = 0; i < g.ss.length; i++) if (g.ww[i] > 1e-12) p += g.ww[i] * prange(q * g.ss[i], k);
    return Math.min(1, p);
  };
  const qtC = {};
  N.qtukey = (p, k, df) => {
    const key = p + '|' + k + '|' + df; if (key in qtC) return qtC[key];
    let lo = 0, hi = 4; while (N.ptukey(hi, k, df) < p) hi *= 1.6;
    for (let i = 0; i < 36; i++) { const m = (lo + hi) / 2; if (N.ptukey(m, k, df) < p) lo = m; else hi = m; }
    return (qtC[key] = (lo + hi) / 2);
  };
  const dtC = {};
  N.dtukeyCurve = (k, df, xmax) => { // densité sur une grille (différences finies de la fonction de répartition)
    const key = k + '|' + df + '|' + xmax; if (dtC[key]) return dtC[key];
    const M = 110, h = xmax / M, xs = [], F = [];
    for (let i = 0; i <= M; i++) { xs.push(i * h); F.push(N.ptukey(i * h, k, df)); }
    const d = xs.map((_, i) => i === 0 ? 0 : i === M ? (F[M] - F[M - 1]) / h : (F[i + 1] - F[i - 1]) / (2 * h));
    return (dtC[key] = { xs, d });
  };

  // ================================================================ Outils graphiques
  // Graphique à abscisse catégorielle : catégories placées en x = 1..m
  class CatPlot extends Plot {
    constructor(o) { super(Object.assign({ x: [0.4, o.cats.length + 0.6] }, o)); }
    svg() {
      const o = this.o, yt = (function (lo, hi, target) {
        const span = hi - lo, raw = span / target, mag = Math.pow(10, Math.floor(Math.log10(raw)));
        const f = raw / mag, step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
        for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
        return { ticks: out, dec: Math.max(0, -Math.floor(Math.log10(step) + 1e-9)) };
      })(this.y0, this.y1, o.yticks);
      let g = '';
      for (const v of yt.ticks) {
        const Y = this.sy(v).toFixed(1);
        if (v > this.y0) g += `<line class="gr" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`;
        g += `<text x="${o.ml - 7}" y="${Y}" text-anchor="end" dy="0.32em">${minus(v.toFixed(Math.min(yt.dec, 4)))}</text>`;
      }
      let ax = `<line class="ax" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph}"/>`;
      if (this.y0 < 0 && this.y1 > 0) ax += `<line class="ax" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${this.sy(0)}" y2="${this.sy(0)}" style="stroke:var(--ink-2)"/>`;
      o.cats.forEach((c, i) => {
        const X = this.sx(i + 1).toFixed(1);
        ax += `<line class="ax" x1="${X}" x2="${X}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph + 4}"/><text x="${X}" y="${o.mt + this.ph + 17}" text-anchor="middle">${c}</text>`;
      });
      if (o.xlabel) ax += `<text class="lbl" x="${o.ml + this.pw / 2}" y="${o.h - 6}" text-anchor="middle">${o.xlabel}</text>`;
      if (o.ylabel) ax += `<text class="lbl" transform="translate(12 ${o.mt + this.ph / 2}) rotate(-90)" text-anchor="middle">${o.ylabel}</text>`;
      const clip = 'c' + Math.random().toString(36).slice(2, 8);
      return `<svg class="pl" viewBox="0 0 ${o.w} ${o.h}" role="img" aria-label="${o.aria || o.ylabel || 'Figure'}"><defs><clipPath id="${clip}"><rect x="${o.ml}" y="0" width="${this.pw}" height="${o.mt + this.ph}"/></clipPath></defs>${g}<g clip-path="url(#${clip})">${this.back.join('')}${this.mid.join('')}</g>${ax}<g clip-path="url(#${clip})">${this.front.join('')}</g></svg>`;
    }
  }
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/"/g, '&quot;');
  function bar(p, x, v, cls, w, tip, base = 0) {
    const xa = p.sx(x - w / 2), xb = p.sx(x + w / 2), y0 = p.sy(base), y1 = p.sy(base + v);
    p.mid.push(`<rect class="bar ${cls}" x="${xa.toFixed(2)}" y="${Math.min(y0, y1).toFixed(2)}" width="${(xb - xa).toFixed(2)}" height="${Math.max(0.5, Math.abs(y0 - y1)).toFixed(2)}"${tip ? ` data-tip="${esc(tip)}"` : ''}/>`);
  }
  function hseg(p, x0, x1, y, cls, style) {
    p.front.push(`<line class="${cls}" x1="${p.sx(x0).toFixed(2)}" x2="${p.sx(x1).toFixed(2)}" y1="${p.sy(y).toFixed(2)}" y2="${p.sy(y).toFixed(2)}"${style ? ` style="${style}"` : ''}/>`);
  }
  // Données d'un plan complètement aléatoire
  function simGroups(mus, n, sigma) { return mus.map(m => S.rnorm(n, m, sigma)); }
  function anova(groups) {
    const k = groups.length, all = groups.flatMap(g => Array.from(g)), Nt = all.length, gm = S.mean(all);
    const means = groups.map(g => S.mean(g)), ns = groups.map(g => g.length);
    let sct = 0; for (const y of all) sct += (y - gm) ** 2;
    let scm = 0; means.forEach((m, j) => { scm += ns[j] * (m - gm) ** 2; });
    const scr = sct - scm, dl1 = k - 1, dl2 = Nt - k, mcm = scm / dl1, mcr = scr / dl2, F = mcm / mcr;
    return { k, N: Nt, gm, means, ns, sct, scm, scr, dl1, dl2, mcm, mcr, F, p: N.fP(F, dl1, dl2) };
  }
  // Fraction lisible pour un coefficient
  function frac(c) {
    if (Math.abs(c) < 1e-9) return '0';
    for (let d = 1; d <= 6; d++) { const u = c * d; if (Math.abs(u - Math.round(u)) < 1e-6) return (c < 0 ? '−' : '') + (d === 1 ? Math.abs(Math.round(u)) : Math.abs(Math.round(u)) + '/' + d); }
    return minus(+c.toFixed(3));
  }
  const vec = c => '(' + c.map(frac).join(', ') + ')';
  const jit = (j, w = 0.28) => j + (Math.random() - 0.5) * 2 * w;

  // ================================================================ 1. Révision de l'ANOVA
  demo('d-anova', {
    controls: [
      { k: 'eff', label: 'Effet', desc: 'écart entre les moyennes', min: 0, max: 4, step: 0.1, val: 1.5, dec: 1 },
      { k: 'sigma', label: 'σ', desc: 'écart-type dans chaque groupe', min: 1, max: 8, step: 0.5, val: 4, dec: 1 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 5, max: 60, step: 1, val: 20 }
    ],
    button: 'Nouvelle expérience',
    panels: [['A', 'Observations, moyennes des groupes et grande moyenne'], ['B', 'Distribution F sous l’hypothèse nulle']],
    note: 'Données simulées : quatre groupes dont les moyennes des populations valent −1, +1, +0.5 et −0.5 fois l’effet choisi.',
    draw(v, P, out) {
      const mus = [-1, 1, 0.5, -0.5].map(m => m * v.eff), g = simGroups(mus, v.n, v.sigma), a = anova(g);
      const all = g.flatMap(x => Array.from(x)), lo = Math.min(...all), hi = Math.max(...all), pad = (hi - lo) * 0.08;
      const p = new CatPlot({ cats: ['X₁', 'X₂', 'X₃', 'X₄'], y: [lo - pad, hi + pad], xlabel: 'Groupe', ylabel: 'Mesure' });
      g.forEach((grp, j) => {
        p.dots(Array.from(grp, () => jit(j + 1)), Array.from(grp), { cls: 'f-s1', r: 3 });
      });
      a.means.forEach((m, j) => hseg(p, j + 0.62, j + 1.38, m, 'st-ink', 'stroke-width:3'));
      hseg(p, 0.4, 4.6, a.gm, 'ref');
      p.legend('s1', 'Observations').legend('ink', 'Moyenne du groupe', 'ln').legend('ink', 'Grande moyenne', 'dash').into(P[0]);
      const fc = N.fInv(0.95, a.dl1, a.dl2), xmax = Math.min(40, Math.max(6, a.F * 1.15, fc * 1.6)), f = x => N.fPdf(x, a.dl1, a.dl2);
      let ym = 0; for (let x = 0.02; x < xmax; x += xmax / 200) ym = Math.max(ym, f(x));
      new Plot({ x: [0, xmax], y: [0, ym * 1.15], xlabel: 'Valeur de F', ylabel: 'Densité', mt: 22 })
        .curve(f, { from: fc, fill: 'f-bad', fillCls: 'wash2', n: 120 }).curve(f, { cls: 'st-s1', n: 300, from: 0.005 })
        .vline(fc, { cls: 'ref0' }).vline(Math.min(a.F, xmax * 0.999), { cls: 'ref', label: 'F observé', anchor: a.F > xmax * 0.8 ? 'end' : 'middle' })
        .legend('s1', `F(${a.dl1}, ${a.dl2})`, 'ln').legend('bad', '5 % des valeurs (zone de rejet)').legend('ink', 'Valeur critique', 'dash').into(P[1]);
      out.innerHTML = stat('SCT', fmt(a.sct, 1)) + stat('SCM', fmt(a.scm, 1)) + stat('SCR', fmt(a.scr, 1)) +
        stat('dl', `${a.dl1} et ${a.dl2}`) + stat('MCM = SCM / dl<sub>num</sub>', fmt(a.mcm, 2)) + stat('MCR = SCR / dl<sub>dén</sub>', fmt(a.mcr, 2)) +
        stat('F = MCM / MCR', fmt(a.F, 2)) + stat('Valeur <i>p</i>', fmtP(a.p));
    }
  });

  // ================================================================ 2. Construire un contraste
  (function () {
    const SIX = ['0', '1/6', '1/3', '1/2', '2/3', '5/6', '1'], six = s => (s < 0 ? '−' : '') + SIX[Math.abs(s)];
    const NAMES = ['TCC', 'THU', 'PHARMA', 'ATT'], MUS = [8, 6, 5, 2], SIG = 4, n = 20;
    const presets = [
      ['TCC vs les trois autres', [6, -2, -2, -2]],
      ['Psychothérapies vs pharmaco', [3, 3, -6, 0]],
      ['Traitements actifs vs attente', [2, 2, 2, -6]],
      ['TCC vs THU', [6, -6, 0, 0]],
      ['(1, −1, −1, 0)', [6, -6, -6, 0]]
    ];
    let data = null;
    const d = demo('d-contraste', {
      controls: NAMES.map((nm, j) => ({ k: 'c' + j, label: `c<sub>${j + 1}</sub>`, desc: nm, min: -6, max: 6, step: 1, val: [6, -3, -3, 0][j], fmt: six })),
      button: 'Nouvelles données',
      body: '<div class="presets" role="group" aria-label="Exemples de contrastes"><span>Exemples :</span>' + presets.map((p, i) => `<button type="button" data-p="${i}">${p[0]}</button>`).join('') + '</div>' +
        '<div class="panels"><figure class="panel"><figcaption><span><i class="l">A</i>Coefficients et conditions</span></figcaption><div class="svg"></div><div class="legend"></div></figure>' +
        '<figure class="panel"><figcaption><span><i class="l">B</i>Observations et moyennes des groupes</span></figcaption><div class="svg"></div><div class="legend"></div></figure>' +
        '<figure class="panel"><figcaption><span><i class="l">C</i>Calcul du contraste : produits c<sub>j</sub>Ȳ<sub>j</sub> et leur somme</span></figcaption><div class="svg"></div><div class="legend"></div></figure></div>',
      note: 'Données fictives : diminution des symptômes anxieux (points) dans quatre conditions, <i>n</i> = 20 par groupe. Les moyennes des populations valent 8 (TCC), 6 (THU), 5 (PHARMA) et 2 (ATT); σ = 4.',
      draw(v, _P, out, el) {
        if (!data || !el._same) data = simGroups(MUS, n, SIG);
        el._same = false;
        const P = [...el.querySelectorAll('.panel')], c = NAMES.map((_, j) => v['c' + j] / 6), sc = sum(c), sa = sum(c.map(Math.abs));
        const allZero = c.every(x => x === 0), valid = !allZero && Math.abs(sc) < 1e-9, conv = Math.abs(sa - 2) < 1e-9;
        // A : coefficients
        const pa = new CatPlot({ cats: ['c₁', 'c₂', 'c₃', 'c₄', 'Σc', 'Σ|c|'], y: [-1.2, Math.max(2.3, sa + 0.3)], ylabel: 'Valeur', h: 250 });
        c.forEach((x, j) => bar(pa, j + 1, x, 'f-s1', 0.62, `c${j + 1} = ${frac(x)}`));
        bar(pa, 5, sc, Math.abs(sc) < 1e-9 ? 'f-s3' : 'f-bad', 0.62, `Somme des coefficients = ${frac(sc)}`);
        bar(pa, 6, sa, conv ? 'f-s3' : 'f-s2', 0.62, `Somme des valeurs absolues = ${frac(sa)}`);
        hseg(pa, 5.5, 6.6, 2, 'ref0'); pa.vline(4.5, { cls: 'ref0' });
        pa.legend('s1', 'Coefficients').legend('s3', 'Condition respectée');
        if (Math.abs(sc) > 1e-9) pa.legend('bad', 'Σc ≠ 0 : invalide');
        if (!conv) pa.legend('s2', 'Σ|c| ≠ 2 : convention non suivie');
        pa.into(P[0]);
        // B : données
        const all = data.flatMap(x => Array.from(x)), lo = Math.min(...all), hi = Math.max(...all), means = data.map(g => S.mean(g));
        const pb = new CatPlot({ cats: NAMES, y: [lo - 1, hi + 1], ylabel: 'Diminution des symptômes', h: 250 });
        data.forEach((g, j) => pb.dots(Array.from(g, () => jit(j + 1)), Array.from(g), { cls: 'f-s1', r: 2.8 }));
        means.forEach((m, j) => hseg(pb, j + 0.62, j + 1.38, m, 'st-ink', 'stroke-width:3'));
        pb.legend('s1', 'Observations').legend('ink', 'Moyenne Ȳⱼ', 'ln').into(P[1]);
        // C : produits
        const prod = c.map((x, j) => x * means[j]), g = sum(prod), ymin = Math.min(0, ...prod, g), ymax = Math.max(0, ...prod, g), pad = Math.max(1, (ymax - ymin) * 0.12);
        const pc = new CatPlot({ cats: ['c₁Ȳ₁', 'c₂Ȳ₂', 'c₃Ȳ₃', 'c₄Ȳ₄', 'Σ cⱼȲⱼ'], y: [ymin - pad, ymax + pad], ylabel: 'Coefficient × moyenne', wide: true, h: 240 });
        prod.forEach((x, j) => bar(pc, j + 1, x, 'f-s1', 0.55, `${frac(c[j])} × ${fmt(means[j], 2)} = ${fmt(x, 2)}`));
        bar(pc, 5, g, 'f-s3', 0.55, `Valeur du contraste = ${fmt(g, 2)}`); pc.vline(4.5, { cls: 'ref0' });
        pc.legend('s1', 'Produits cⱼȲⱼ').legend('s3', 'Valeur estimée du contraste').into(P[2]);
        // Test du contraste avec la MCR
        const a = anova(data), es = Math.sqrt(a.mcr * sum(c.map(x => x * x / n))), t = g / es;
        const verdict = allZero ? 'Invalide : tous les c sont nuls' : !valid ? 'Invalide : Σc ≠ 0' : conv ? 'Valide' : 'Valide, mais Σ|c| ≠ 2';
        out.innerHTML = stat('Contraste', verdict) + stat('<span class="gh">γ</span> = Σ c<sub>j</sub>Ȳ<sub>j</sub>', fmt(g, 2)) +
          (valid ? stat('ES(<span class="gh">γ</span>) = √(MCR Σ c<sub>j</sub>²/n<sub>j</sub>)', fmt(es, 2)) + stat(`<i>t</i>(${a.dl2})`, fmt(t, 2)) + stat('Valeur <i>p</i> bilatérale', fmtP(S.tP2(t, a.dl2))) : '');
      }
    });
    const el = document.getElementById('d-contraste');
    if (el) el.querySelectorAll('[data-p]').forEach(b => b.addEventListener('click', () => {
      const pr = presets[+b.dataset.p][1];
      pr.forEach((x, j) => { const inp = el.querySelector(`#d-contraste-c${j}`); inp.value = x; inp.dispatchEvent(new Event('input')); });
      el._same = true;
    }));
    if (el) el.querySelectorAll('input[type=range]').forEach(inp => inp.addEventListener('input', () => { el._same = true; }));
  })();

  // ================================================================ 3. Orthogonalité et partition de la SCM
  (function () {
    const POSS = [[1, -1, 0, 0], [0.5, 0.5, -0.5, -0.5], [0.5, -0.5, 0.5, -0.5], [0, 0, 1, -1], [1, -1 / 3, -1 / 3, -1 / 3], [0, 1, -1, 0], [1, 0, 0, -1], [1, -0.5, -0.5, 0]];
    const MUS = [5, 7, 6, 9], n = 10, SIG = 2;
    let data = null, keep = false;
    function parse(s) {
      s = (s || '').trim(); if (!s) return null;
      const toks = s.includes(';') ? s.split(';').map(t => t.replace(',', '.')) : s.split(/[,\s]+/);
      const vals = toks.filter(t => t.trim() !== '').map(t => { t = t.trim().replace('−', '-'); if (t.includes('/')) { const [a, b] = t.split('/'); return +a / +b; } return +t; });
      return vals.length === 4 && vals.every(Number.isFinite) ? vals : null;
    }
    const dot = (a, b) => sum(a.map((x, i) => x * b[i]));
    const dd = demo('d-ortho', {
      controls: [{ k: 'q', label: 'Contraste de départ', desc: 'γ₀', min: 1, max: 8, step: 1, val: 1, fmt: i => vec(POSS[i - 1]) }],
      button: 'Nouvelles données',
      body: '<div class="ortho-in"><label>Votre contraste γ₁<input type="text" data-r="1" value="" placeholder="p. ex. 0; 0; 1; -1" autocomplete="off" spellcheck="false"></label>' +
        '<label>Votre contraste γ₂<input type="text" data-r="2" value="" placeholder="p. ex. 1/2; 1/2; -1/2; -1/2" autocomplete="off" spellcheck="false"></label>' +
        '<p class="small">Entrez quatre coefficients séparés par des points-virgules (les fractions comme 1/3 sont acceptées).</p></div>' +
        '<div class="panels"><figure class="panel"><figcaption><span><i class="l">A</i>Somme des carrés du modèle et somme des SCM des trois contrastes</span></figcaption><div class="svg"></div><div class="legend"></div></figure></div>',
      note: 'Données simulées : quatre groupes de <i>n</i> = 10 (moyennes des populations 5, 7, 6 et 9; σ = 2). Pour des groupes de même taille, la SCM d’un contraste vaut <i>n</i> <span class="gh">γ</span>² / Σ c<sub>j</sub>².',
      draw(v, _P, out, el) {
        if (!data || !keep) data = simGroups(MUS, n, SIG); keep = false;
        if (!el._wired) { el._wired = true; el.querySelectorAll('.ortho-in input').forEach(i => i.addEventListener('input', () => { keep = true; dd.redraw(); })); el.querySelector('input[type=range]').addEventListener('input', () => { keep = true; }); }
        const q = POSS[v.q - 1], r1 = parse(el.querySelector('[data-r="1"]').value), r2 = parse(el.querySelector('[data-r="2"]').value);
        const a = anova(data), means = a.means, tol = 0.02;
        const isValid = c => c && c.some(x => Math.abs(x) > 1e-9) && Math.abs(sum(c)) < tol;
        const scmC = c => n * dot(c, means) ** 2 / dot(c, c);
        const list = [['γ₀', q, 's1'], ['γ₁', r1, 's2'], ['γ₂', r2, 's3']].filter(x => isValid(x[1]));
        const parts = list.map(x => scmC(x[1])), tot = sum(parts);
        const p = new CatPlot({ cats: ['SCM du facteur', 'Somme des SCM des contrastes'], y: [0, Math.max(a.scm, tot) * 1.15 || 1], ylabel: 'Somme des carrés', wide: true, h: 260 });
        bar(p, 1, a.scm, 'f-mute', 0.42, `SCM du facteur = ${fmt(a.scm, 2)}`);
        let base = 0; list.forEach((x, i) => { bar(p, 2, parts[i], 'f-' + x[2], 0.42, `SCM de ${x[0]} ${vec(x[1])} = ${fmt(parts[i], 2)}`, base); base += parts[i]; });
        hseg(p, 0.6, 2.4, a.scm, 'ref');
        p.legend('mute', 'SCM du facteur (3 dl)'); list.forEach(x => p.legend(x[2], `SCM de ${x[0]}`)); p.legend('ink', 'Niveau de la SCM du facteur', 'dash');
        p.into(el.querySelector('.panel'));
        const chk = (c, lbl) => !c ? `${lbl} : à entrer` : !isValid(c) ? `${lbl} : invalide (Σc = ${fmt(sum(c), 2)})` : `${lbl} : valide`;
        const pr = (a1, b1) => (a1 && b1 ? minus(fmt(dot(a1, b1), 3)) : '–');
        const ok = isValid(r1) && isValid(r2) && Math.abs(dot(q, r1)) < tol && Math.abs(dot(q, r2)) < tol && Math.abs(dot(r1, r2)) < tol;
        out.innerHTML = stat('Validité', chk(r1, 'γ₁') + '<br>' + chk(r2, 'γ₂')) +
          stat('Σ c<sub>0j</sub>c<sub>1j</sub>', pr(q, r1)) + stat('Σ c<sub>0j</sub>c<sub>2j</sub>', pr(q, r2)) + stat('Σ c<sub>1j</sub>c<sub>2j</sub>', pr(r1, r2)) +
          stat('Verdict', ok ? 'Ensemble orthogonal complet' : 'Pas encore') + stat('SCM du facteur / somme des contrastes', fmt(a.scm, 1) + ' / ' + fmt(tot, 1));
      }
    });
  })();

  // ================================================================ 4. Inflation de l'erreur de type I
  demo('d-fwer', {
    controls: [
      { k: 'a', label: 'α', desc: 'seuil de chaque test', min: 0.01, max: 0.10, step: 0.01, val: 0.05, dec: 2 },
      { k: 'm', label: '<i>m</i>', desc: 'nombre de tests', min: 1, max: 45, step: 1, val: 6 }
    ],
    button: false,
    panels: [['', 'Probabilité de faire au moins une erreur de type I parmi m tests indépendants, lorsque toutes les hypothèses nulles sont vraies']],
    note: 'La formule 1 − (1 − α)<sup><i>m</i></sup> suppose des tests indépendants. Les comparaisons pairées d’un même plan ne le sont pas (elles partagent des moyennes et la MCR) : le taux réel est alors un peu plus faible, mais il augmente tout de même rapidement avec <i>m</i>.',
    draw(v, P, out) {
      const aB = v.a / v.m, aS = 1 - Math.pow(1 - v.a, 1 / v.m);
      new Plot({ wide: true, x: [1, 45], y: [0, 1], xlabel: 'Nombre de tests, m', ylabel: 'P(au moins une erreur)', mt: 22, xticks: 9, yticks: 5 })
        .curve(m => 1 - Math.pow(1 - v.a, m), { cls: 'st-s2', n: 200 })
        .curve(m => 1 - Math.pow(1 - v.a / m, m), { cls: 'st-s1', n: 200 })
        .curve(() => v.a, { cls: 'st-s3', dash: true, n: 2 })
        .vline(v.m, { cls: 'ref', label: `m = ${v.m}` })
        .legend('s2', 'Aucune correction : 1 − (1 − α)ᵐ', 'ln').legend('s1', 'Bonferroni : seuil α / m', 'ln').legend('s3', 'Šidák : seuil 1 − (1 − α)^(1/m)', 'dash').into(P[0]);
      const tri = [2, 3, 4, 5, 6, 7, 8, 9, 10].find(k => k * (k - 1) / 2 === v.m);
      out.innerHTML = stat('Sans correction', pct(1 - Math.pow(1 - v.a, v.m))) + stat('Seuil de Bonferroni, α / m', fmt(aB, 4)) +
        stat('Avec Bonferroni', pct(1 - Math.pow(1 - aB, v.m), 2)) + stat('Seuil de Šidák', fmt(aS, 4)) + stat('Avec Šidák', pct(1 - Math.pow(1 - aS, v.m), 2)) +
        (tri ? stat('Équivaut à', `toutes les paires de ${tri} groupes`) : '');
    }
  });

  // ================================================================ 5. Distribution de l'étendue studentisée
  demo('d-q', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'nombre de groupes', min: 2, max: 15, step: 1, val: 4 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 2, max: 100, step: 1, val: 10, log: true }
    ],
    button: 'Simuler 5000 expériences',
    panels: [['A', 'Dernière expérience simulée (H₀ globale vraie)'], ['B', 'Distribution de q sous l’hypothèse nulle globale']],
    note: 'Toutes les populations ont la même moyenne (10) et le même écart-type (2). Pour chaque expérience, q = (Ȳ<sub>max</sub> − Ȳ<sub>min</sub>) / √(MCR / n).',
    draw(v, P, out) {
      const k = v.k, n = v.n, df = k * n - k, R = 5000, qs = new Float64Array(R), se = 1 / Math.sqrt(n);
      for (let r = 0; r < R; r++) { // moyennes et SCR simulées directement (même distribution qu'avec les observations brutes)
        let mx = -Infinity, mn = Infinity; for (let j = 0; j < k; j++) { const m = se * S.randn(); if (m > mx) mx = m; if (m < mn) mn = m; }
        qs[r] = (mx - mn) / Math.sqrt(N.rchisq(df) / df / n);
      }
      const g = simGroups(new Array(k).fill(10), n, 2), means = g.map(x => S.mean(x)), iMax = means.indexOf(Math.max(...means)), iMin = means.indexOf(Math.min(...means));
      const all = g.flatMap(x => Array.from(x)), lo = Math.min(...all), hi = Math.max(...all);
      const pa = new CatPlot({ cats: Array.from({ length: k }, (_, j) => String(j + 1)), y: [lo - 0.5, hi + 0.5], xlabel: 'Groupe', ylabel: 'Observation' });
      g.forEach((x, j) => pa.dots(Array.from(x, () => jit(j + 1, Math.min(0.28, 0.9 / Math.sqrt(k)))), Array.from(x), { cls: (j === iMax || j === iMin) ? 'f-s2' : 'f-mute', r: k > 8 ? 2.2 : 2.8 }));
      means.forEach((m, j) => hseg(pa, j + 0.65, j + 1.35, m, 'st-ink', 'stroke-width:2.5'));
      pa.legend('s2', 'Groupes de Ȳ<sub>max</sub> et Ȳ<sub>min</sub>').legend('mute', 'Autres groupes').legend('ink', 'Moyennes', 'ln').into(P[0]);
      const qc = N.qtukey(0.95, k, df), tc = Math.SQRT2 * S.tInv(0.975, df), sorted = Array.from(qs).sort((a, b) => a - b), q95 = sorted[Math.floor(0.95 * R)];
      const xmax = Math.max(qc * 1.7, 5), h = S.hist(qs, 0, xmax, 60), dc = N.dtukeyCurve(k, df, +xmax.toFixed(3));
      const ymax = Math.max(h.max / (R * h.w), ...dc.d) * 1.12;
      const pb = new Plot({ x: [0, xmax], y: [0, ymax], xlabel: 'Valeur de q', ylabel: 'Densité', mt: 22 }).bars(h, { density: true, cls: 'f-s1', dec: 2, what: 'expériences' });
      let dpath = ''; dc.xs.forEach((x, i) => { dpath += (i ? 'L' : 'M') + pb.sx(x).toFixed(2) + ' ' + pb.sy(Math.min(ymax * 1.2, dc.d[i])).toFixed(2); });
      pb.front.push(`<path class="line st-ink" d="${dpath}"/>`);
      const close = Math.abs(qc - tc) < xmax * 0.12;
      pb.vline(tc, { cls: 'ref0', label: close ? '' : '√2 × t crit.', anchor: 'end' }).vline(qc, { cls: 'ref', label: 'q critique', anchor: close ? 'middle' : 'start' });
      pb.legend('s1', `q de ${R} expériences`).legend('ink', 'Densité théorique', 'ln').legend('ink', 'q critique (5 %)', 'dash').legend('ink', 'Critère non corrigé, √2 × t', 'dash');
      pb.into(P[1]);
      let over = 0; for (let r = 0; r < R; r++) if (qs[r] > tc) over++;
      out.innerHTML = stat(`q critique théorique (α = 0.05; k = ${k}; dl = ${df})`, fmt(qc, 3)) + stat('95<sup>e</sup> centile simulé', fmt(q95, 3)) +
        stat('√2 × t critique (test non corrigé)', fmt(tc, 3)) + stat(`Expériences avec au moins une des ${k * (k - 1) / 2} paires « significative » sans correction`, pct(over / R));
    }
  });

  // ================================================================ 6. Comparer les procédures post hoc
  demo('d-posthoc', {
    controls: [
      { k: 'k', label: '<i>k</i>', desc: 'nombre de groupes', min: 3, max: 8, step: 1, val: 4 },
      { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 5, max: 50, step: 1, val: 15 },
      { k: 'd', label: 'Effet réel', desc: 'groupe 1 vs autres, en σ', min: 0, max: 1.5, step: 0.05, val: 0, dec: 2 }
    ],
    button: 'Simuler 2000 expériences',
    panels: [['A', 'Taux d’erreur de type I au niveau de la famille'], ['B', 'Puissance : comparaisons où un effet réel existe']],
    note: 'Chaque expérience compare toutes les paires de groupes avec t = (Ȳ<sub>A</sub> − Ȳ<sub>B</sub>) / √(MCR (1/n + 1/n)), α = 0.05. Seul le groupe 1 diffère des autres; les paires sans effet réel servent à estimer le taux d’erreur, celles qui impliquent le groupe 1, la puissance.',
    draw(v, P, out) {
      const k = v.k, n = v.n, df = k * n - k, m = k * (k - 1) / 2, R = 2000, a = 0.05, se = 1 / Math.sqrt(n);
      const crit = {
        none: S.tInv(1 - a / 2, df), bonf: S.tInv(1 - a / (2 * m), df), sid: S.tInv(1 - (1 - Math.pow(1 - a, 1 / m)) / 2, df),
        tuk: N.qtukey(1 - a, k, df) / Math.SQRT2, F: N.fInv(1 - a, k - 1, df)
      };
      const keys = ['none', 'lsd', 'bonf', 'sid', 'tuk'], lab = ['Aucune', 'LSD', 'Bonferroni', 'Šidák', 'Tukey'];
      const fw = { none: 0, lsd: 0, bonf: 0, sid: 0, tuk: 0 }, pw = { none: 0, lsd: 0, bonf: 0, sid: 0, tuk: 0 };
      let fRej = 0, fNsButSig = 0; const mu = new Float64Array(k);
      for (let r = 0; r < R; r++) {
        let gm = 0; for (let j = 0; j < k; j++) { mu[j] = (j === 0 ? v.d : 0) + se * S.randn(); gm += mu[j]; } gm /= k;
        const mcr = N.rchisq(df) / df; let scm = 0; for (let j = 0; j < k; j++) scm += n * (mu[j] - gm) ** 2;
        const Fsig = (scm / (k - 1)) / mcr > crit.F; if (Fsig) fRej++;
        const sed = Math.sqrt(mcr * 2 / n), err = { none: false, lsd: false, bonf: false, sid: false, tuk: false }; let anyRaw = false;
        for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) {
          const t = Math.abs(mu[i] - mu[j]) / sed, isNull = v.d === 0 || i > 0;
          const rej = { none: t > crit.none, lsd: Fsig && t > crit.none, bonf: t > crit.bonf, sid: t > crit.sid, tuk: t > crit.tuk };
          if (rej.none) anyRaw = true;
          for (const kk of keys) { if (isNull) { if (rej[kk]) err[kk] = true; } else if (rej[kk]) pw[kk]++; }
        }
        for (const kk of keys) if (err[kk]) fw[kk]++;
        if (!Fsig && anyRaw) fNsButSig++;
      }
      const nNonNull = v.d === 0 ? 0 : (k - 1) * R;
      const pa = new CatPlot({ cats: lab, y: [0, Math.max(0.3, ...keys.map(kk => fw[kk] / R)) * 1.1], ylabel: 'Proportion des expériences', mt: 22 });
      keys.forEach((kk, i) => bar(pa, i + 1, fw[kk] / R, 'f-bad', 0.6, `${lab[i]} : ${pct(fw[kk] / R)}`));
      hseg(pa, 0.4, 5.6, a, 'ref'); pa.text(5.55, a, 'α = 0.05', { anchor: 'end', dy: -5 });
      pa.legend('bad', 'Au moins une erreur de type I').legend('ink', 'α nominal', 'dash').into(P[0]);
      const pb = new CatPlot({ cats: lab, y: [0, 1], ylabel: 'Proportion des comparaisons rejetées', mt: 22 });
      if (nNonNull) { keys.forEach((kk, i) => bar(pb, i + 1, pw[kk] / nNonNull, 'f-s3', 0.6, `${lab[i]} : ${pct(pw[kk] / nNonNull)}`)); pb.legend('s3', 'Puissance moyenne (paires avec le groupe 1)'); }
      else pb.text(3, 0.55, 'Effet réel nul : aucune comparaison', {}).text(3, 0.45, 'ne peut être correctement rejetée', {});
      pb.into(P[1]);
      out.innerHTML = stat('Comparaisons par expérience, m', m) + stat('F omnibus significatif', pct(fRej / R)) +
        stat('F non significatif, mais au moins une paire significative sans correction', pct(fNsButSig / R)) +
        stat('Valeurs critiques de |t| : aucune · Bonferroni · Šidák · Tukey', `${fmt(crit.none, 2)} · ${fmt(crit.bonf, 2)} · ${fmt(crit.sid, 2)} · ${fmt(crit.tuk, 2)}`);
    }
  });

  // ================================================================ 7. Analyse de tendance
  (function () {
    const X = [5, 10, 15, 20];
    const TR = { aucune: [6, 6, 6, 6], lin: [3, 5, 7, 9], quad: [2, 6, 6, 2], cub: [4, 8, 2, 6] };
    const C = [[-3, -1, 1, 3], [1, -1, -1, 1], [-1, 3, -3, 1]], CN = ['Linéaire', 'Quadratique', 'Cubique'];
    function polyfit(xs, ys, deg) { // moindres carrés, x centré-réduit
      const u = xs.map(x => (x - 12.5) / 5), M = deg + 1, A = [], b = [];
      for (let r = 0; r < M; r++) { A.push([]); for (let c = 0; c < M; c++) A[r].push(sum(u.map(x => x ** (r + c)))); b.push(sum(u.map((x, i) => ys[i] * x ** r))); }
      for (let i = 0; i < M; i++) { let piv = i; for (let r = i + 1; r < M; r++) if (Math.abs(A[r][i]) > Math.abs(A[piv][i])) piv = r; [A[i], A[piv]] = [A[piv], A[i]]; [b[i], b[piv]] = [b[piv], b[i]]; for (let r = i + 1; r < M; r++) { const f = A[r][i] / A[i][i]; for (let c = i; c < M; c++) A[r][c] -= f * A[i][c]; b[r] -= f * b[i]; } }
      const w = new Array(M).fill(0); for (let i = M - 1; i >= 0; i--) { let s = b[i]; for (let c = i + 1; c < M; c++) s -= A[i][c] * w[c]; w[i] = s / A[i][i]; }
      return x => { const t = (x - 12.5) / 5; return w.reduce((s, wi, i) => s + wi * t ** i, 0); };
    }
    let data = null, keep = false;
    demo('d-tendance', {
      controls: [
        { k: 'p', label: 'Contraste affiché', min: 1, max: 3, step: 1, val: 1, fmt: i => CN[i - 1].toLowerCase() },
        { k: 'n', label: '<i>n</i>', desc: 'unités par groupe', min: 5, max: 60, step: 1, val: 20 },
        { k: 'sigma', label: 'σ', desc: 'écart-type dans chaque groupe', min: 0.5, max: 5, step: 0.1, val: 1.5, dec: 1 }
      ],
      seg: { k: 'tr', val: 'lin', options: [['aucune', 'Aucune'], ['lin', 'Linéaire'], ['quad', 'Quadratique'], ['cub', 'Cubique']] },
      button: 'Nouvelles données',
      panels: [['A', 'Données et polynôme ajusté aux moyennes'], ['B', 'Calcul du contraste']],
      body: '<div class="scroll-x" style="padding:0 20px"><table class="t trend-t"></table></div>',
      note: 'Données simulées. Quantité de 5, 10, 15 et 20 mg; moyennes des populations : aucune (6, 6, 6, 6), linéaire (3, 5, 7, 9), quadratique (2, 6, 6, 2), cubique (4, 8, 2, 6). Chacun de ces profils ne contient qu’une seule composante polynomiale.',
      draw(v, P, out, el) {
        if (!el._wired) { el._wired = true; el.querySelector('input[type=range]').addEventListener('input', () => { keep = true; }); el.querySelector('[data-go]').addEventListener('click', () => { keep = false; }, true); }
        const sig = v.tr + '|' + v.n + '|' + v.sigma;
        if (!data || !keep || data.sig !== sig) data = { g: simGroups(TR[v.tr], v.n, v.sigma), sig };
        keep = false;
        const g = data.g, a = anova(g), means = a.means, c = C[v.p - 1];
        const all = g.flatMap(x => Array.from(x)), lo = Math.min(...all), hi = Math.max(...all), pad = (hi - lo) * 0.08;
        const fit = polyfit(X, means, v.p);
        const pa = new Plot({ x: [2, 23], y: [Math.min(lo, 0) - pad, hi + pad], xlabel: 'Quantité (mg)', ylabel: 'Observation' });
        g.forEach((x, j) => pa.dots(Array.from(x, () => X[j] + (Math.random() - 0.5) * 2.2), Array.from(x), { cls: 'f-s1', r: 2.6 }));
        pa.curve(fit, { cls: 'st-ink', from: 4, to: 21, n: 120 }).dots(X, means, { cls: 'f-ink', r: 4.5 });
        pa.legend('s1', 'Observations').legend('ink', 'Moyennes').legend('ink', `Polynôme de degré ${v.p}`, 'ln').into(P[0]);
        const prod = c.map((x, j) => x * means[j]), gh = sum(prod), ymin = Math.min(0, ...prod, gh), ymax = Math.max(0, ...prod, gh), pd = Math.max(1, (ymax - ymin) * 0.12);
        const pb = new CatPlot({ cats: ['c₁Ȳ₁', 'c₂Ȳ₂', 'c₃Ȳ₃', 'c₄Ȳ₄', 'Σ cⱼȲⱼ'], y: [ymin - pd, ymax + pd], ylabel: 'Coefficient × moyenne' });
        prod.forEach((x, j) => bar(pb, j + 1, x, 'f-s1', 0.55, `${c[j]} × ${fmt(means[j], 2)} = ${fmt(x, 2)}`));
        bar(pb, 5, gh, 'f-s3', 0.55, `Valeur du contraste = ${fmt(gh, 2)}`); pb.vline(4.5, { cls: 'ref0' });
        pb.legend('s1', 'Produits cⱼȲⱼ').legend('s3', 'Valeur du contraste').into(P[1]);
        P[1].querySelector('figcaption span').innerHTML = `<i class="l">B</i>Calcul du contraste ${CN[v.p - 1].toLowerCase()}, c = ${minus('(' + c.join(', ') + ')')}`;
        let rows = '<tr><th>Tendance</th><th>Coefficients</th><th><span class="gh">γ</span></th><th>SCM</th><th><i>F</i>(1, ' + a.dl2 + ')</th><th><i>p</i></th><th>ω²</th></tr>', tot = 0;
        C.forEach((cc, i) => {
          const gg = sum(cc.map((x, j) => x * means[j])), scm = v.n * gg * gg / sum(cc.map(x => x * x)), F = scm / a.mcr, w2 = (scm - a.mcr) / (a.mcr + a.sct); tot += scm;
          rows += `<tr${i === v.p - 1 ? ' class="on"' : ''}><td>${CN[i]}</td><td>${minus('(' + cc.join(', ') + ')')}</td><td>${minus(fmt(gg, 2))}</td><td>${fmt(scm, 1)}</td><td>${fmt(F, 2)}</td><td>${fmtP(N.fP(F, 1, a.dl2))}</td><td>${minus(fmt(w2, 3))}</td></tr>`;
        });
        rows += `<tr><td><b>Somme des trois</b></td><td></td><td></td><td><b>${fmt(tot, 1)}</b></td><td></td><td></td><td></td></tr>`;
        rows += `<tr><td><b>Facteur (omnibus)</b></td><td></td><td></td><td><b>${fmt(a.scm, 1)}</b></td><td><i>F</i>(3, ${a.dl2}) = ${fmt(a.F, 2)}</td><td>${fmtP(a.p)}</td><td></td></tr>`;
        el.querySelector('.trend-t').innerHTML = rows;
        out.innerHTML = stat('MCR', fmt(a.mcr, 2)) + stat('SCT', fmt(a.sct, 1)) + stat('<span class="gh">γ</span> du contraste affiché', minus(fmt(gh, 2)));
      }
    });
  })();
})();
