/* Cours 9 — Effets fixes et aléatoires; plans à mesures répétées à un facteur.
   Simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const pfmt = p => (p < 0.001 ? '&lt; 0.001' : fmt(p, 3));
  const peq = p => (p < 0.001 ? '&lt; 0.001' : '= ' + fmt(p, 3));

  // ================================================================ Outils statistiques propres à ce cours
  const lbeta = (a, b) => S.lgamma(a) + S.lgamma(b) - S.lgamma(a + b);
  const fCdf = (x, d1, d2) => (x <= 0 ? 0 : S.ibeta(d1 / 2, d2 / 2, d1 * x / (d1 * x + d2)));
  const fSf = (x, d1, d2) => (x <= 0 ? 1 : S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * x)));
  const fPdf = (x, d1, d2) => (x <= 0 ? 0 : Math.exp((d1 / 2) * Math.log(d1 / d2) + (d1 / 2 - 1) * Math.log(x) - ((d1 + d2) / 2) * Math.log(1 + d1 * x / d2) - lbeta(d1 / 2, d2 / 2)));
  const fInv = (p, d1, d2) => { let lo = 0, hi = 10; while (fCdf(hi, d1, d2) < p) hi *= 2; for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (fCdf(m, d1, d2) < p) lo = m; else hi = m; } return (lo + hi) / 2; };
  // Gamma incomplète régularisée P(a, x), pour la loi du khi-deux
  function gammaP(a, x) {
    if (x <= 0) return 0;
    const gln = S.lgamma(a);
    if (x < a + 1) { let ap = a, sum = 1 / a, del = sum; for (let n = 0; n < 300; n++) { ap++; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-14) break; } return sum * Math.exp(-x + a * Math.log(x) - gln); }
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i < 300; i++) { const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300; c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-14) break; }
    return 1 - Math.exp(-x + a * Math.log(x) - gln) * h;
  }
  const chi2Sf = (x, df) => 1 - gammaP(df / 2, x / 2);
  // Tirage gamma (Marsaglia et Tsang), pour simuler rapidement une somme de carrés intra-personne
  function rgamma(a) {
    if (a <= 0) return 0;
    if (a < 1) return rgamma(a + 1) * Math.pow(Math.random(), 1 / a);
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) { let x, v; do { x = S.randn(); v = 1 + c * x; } while (v <= 0); v = v * v * v; const u = Math.random(); if (u < 1 - 0.0331 * x ** 4 || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v; }
  }

  // ANOVA à mesures répétées pour une matrice Y[i][j] (i = personnes, j = conditions)
  function rmAnova(Y) {
    const n = Y.length, k = Y[0].length; let gm = 0;
    const cm = new Array(k).fill(0), sm = new Array(n).fill(0);
    for (let i = 0; i < n; i++) for (let j = 0; j < k; j++) { const y = Y[i][j]; gm += y; cm[j] += y; sm[i] += y; }
    gm /= n * k; for (let j = 0; j < k; j++) cm[j] /= n; for (let i = 0; i < n; i++) sm[i] /= k;
    let scm = 0, scs = 0, sct = 0;
    for (let j = 0; j < k; j++) scm += n * (cm[j] - gm) ** 2;
    for (let i = 0; i < n; i++) scs += k * (sm[i] - gm) ** 2;
    for (let i = 0; i < n; i++) for (let j = 0; j < k; j++) sct += (Y[i][j] - gm) ** 2;
    const scr = Math.max(1e-12, sct - scm - scs), dl1 = k - 1, dl2 = (k - 1) * (n - 1);
    const F = (scm / dl1) / (scr / dl2);
    return { n, k, gm, cm, sm, scm, scs, scr, sct, dl1, dl2, F, p: fSf(F, dl1, dl2) };
  }
  // Contrastes orthonormés de Helmert (k x (k-1))
  function helmert(k) {
    const C = [];
    for (let c = 1; c < k; c++) { const col = new Array(k).fill(0), nrm = Math.sqrt(c * (c + 1)); for (let j = 0; j < c; j++) col[j] = 1 / nrm; col[c] = -c / nrm; C.push(col); }
    return C; // C[c][j]
  }
  function det(M) { const A = M.map(r => r.slice()), n = A.length; let d = 1; for (let i = 0; i < n; i++) { let p = i; for (let r = i + 1; r < n; r++) if (Math.abs(A[r][i]) > Math.abs(A[p][i])) p = r; if (Math.abs(A[p][i]) < 1e-300) return 0; if (p !== i) { [A[p], A[i]] = [A[i], A[p]]; d = -d; } d *= A[i][i]; for (let r = i + 1; r < n; r++) { const f = A[r][i] / A[i][i]; for (let c = i; c < n; c++) A[r][c] -= f * A[i][c]; } } return d; }
  // Sphéricité : epsilons de Greenhouse-Geisser et de Huynh-Feldt, test de Mauchly
  function sphericity(Y) {
    const n = Y.length, k = Y[0].length, p = k - 1, C = helmert(k);
    const Z = Y.map(r => C.map(c => c.reduce((s, w, j) => s + w * r[j], 0)));
    const mz = new Array(p).fill(0); Z.forEach(z => z.forEach((v, a) => (mz[a] += v / n)));
    const Sc = Array.from({ length: p }, () => new Array(p).fill(0));
    Z.forEach(z => { for (let a = 0; a < p; a++) for (let b = 0; b < p; b++) Sc[a][b] += (z[a] - mz[a]) * (z[b] - mz[b]) / (n - 1); });
    let tr = 0, tr2 = 0; for (let a = 0; a < p; a++) { tr += Sc[a][a]; for (let b = 0; b < p; b++) tr2 += Sc[a][b] * Sc[b][a]; }
    const gg = Math.min(1, tr * tr / (p * tr2));
    const hf = Math.min(1, (n * p * gg - 2) / (p * (n - 1 - p * gg)));
    const W = Math.max(1e-300, det(Sc) / Math.pow(tr / p, p));
    const f = 1 - (2 * p * p + p + 2) / (6 * p * (n - 1)), chi = -(n - 1) * f * Math.log(W), df = p * (p + 1) / 2 - 1;
    return { gg, hf, lb: 1 / p, W, chi, df, pM: df > 0 ? chi2Sf(chi, df) : 1 };
  }
  const variance = a => S.variance(a);

  // ================================================================ Graphiques : extension de Plot
  class P9 extends Plot {
    seg(x1, y1, x2, y2, cls, o = {}) {
      (o.front ? this.front : this.mid).push(`<line class="${cls}" x1="${this.sx(x1).toFixed(2)}" y1="${this.sy(y1).toFixed(2)}" x2="${this.sx(x2).toFixed(2)}" y2="${this.sy(y2).toFixed(2)}" stroke-width="${o.w || 1.5}"${o.dash ? ` stroke-dasharray="${o.dash}"` : ''}${o.op != null ? ` opacity="${o.op}"` : ''} stroke-linecap="round"${o.tip ? ` data-tip="${o.tip}"` : ''}/>`);
      return this;
    }
    hline(y, cls = 'ref', o = {}) { if (y < this.y0 || y > this.y1) return this; const Y = this.sy(y).toFixed(2); this.front.push(`<line class="${cls}" x1="${this.o.ml}" x2="${this.o.ml + this.pw}" y1="${Y}" y2="${Y}"${o.style ? ` style="${o.style}"` : ''}/>`); return this; }
    poly(xs, ys, cls, o = {}) {
      let d = ''; for (let i = 0; i < xs.length; i++) d += (i ? 'L' : 'M') + this.sx(xs[i]).toFixed(2) + ' ' + this.sy(ys[i]).toFixed(2);
      this.mid.push(`<path class="line ${cls}" d="${d}" style="stroke-width:${o.w || 1.2}"${o.op != null ? ` opacity="${o.op}"` : ''}/>`); return this;
    }
    rect(x0, x1, y0, y1, cls, tip) { const a = this.sx(x0), b = this.sx(x1), c = this.sy(y1), d = this.sy(y0); this.mid.push(`<rect class="bar ${cls}" x="${a.toFixed(2)}" y="${c.toFixed(2)}" width="${Math.max(0, b - a).toFixed(2)}" height="${Math.max(0, d - c).toFixed(2)}"${tip ? ` data-tip="${tip}"` : ''}/>`); return this; }
    // Axe horizontal catégoriel : o.xcats = ['A', 'B', ...] aux positions 0, 1, 2...
    svg() {
      if (!this.o.xcats) return super.svg();
      const save = this.o.xlabel; const s = super.svg.call(Object.assign(Object.create(Object.getPrototypeOf(this)), this, { o: Object.assign({}, this.o, { xticks: 0, xlabel: '' }) }));
      // retirer les graduations numériques de l'axe x et ajouter les catégories
      const o = this.o, yb = o.mt + this.ph; let ax = '';
      o.xcats.forEach((c, i) => { const X = this.sx(i).toFixed(1); ax += `<line class="ax" x1="${X}" x2="${X}" y1="${yb}" y2="${yb + 4}"/><text x="${X}" y="${yb + 17}" text-anchor="middle">${c}</text>`; });
      if (save) ax += `<text class="lbl" x="${o.ml + this.pw / 2}" y="${o.h - 6}" text-anchor="middle">${save}</text>`;
      return s.replace(/<line class="ax" x1="[\d.]+" x2="[\d.]+" y1="[\d.]+" y2="[\d.]+"\/><text x="[\d.]+" y="[\d.]+" text-anchor="middle">[^<]*<\/text>/g, '').replace('</svg>', ax + '</svg>');
    }
  }
  const jit = (w = 0.22) => (Math.random() - 0.5) * 2 * w;

  // ================================================================ 1. Effet fixe et effet aléatoire
  const dFR = demo('d-fixealea', {
    controls: [
      { k: 'fixe', label: 'Effet fixe', desc: 'magnitude', min: 0, max: 5, step: 0.5, val: 2, dec: 1 },
      { k: 'sdA', label: 'σ<sub>A</sub>', desc: 'écart-type des effets aléatoires', min: 0, max: 5, step: 0.5, val: 2, dec: 1 },
      { k: 'err', label: 'σ<sub>ε</sub>', desc: 'erreur aléatoire', min: 0.1, max: 5, step: 0.1, val: 2, dec: 1 }
    ],
    button: 'Refaire les 10 expériences',
    panels: [['A', 'Effet fixe'], ['B', 'Effet aléatoire'], ['C', 'Effet fixe + effet aléatoire']],
    note: 'Chaque rangée est une expérience. L’axe horizontal donne l’effet observé, exprimé par rapport à la grande moyenne. En B et C, une nouvelle valeur de l’effet aléatoire est tirée pour chaque expérience (un niveau différent du facteur est échantillonné).',
    draw(v, P, out) {
      const K = 10, a = Array.from({ length: K }, () => v.sdA * S.randn()), e = Array.from({ length: K }, () => v.err * S.randn());
      const xr = [-10, 15], rows = Array.from({ length: K }, (_, i) => i + 1);
      const base = () => new P9({ x: xr, y: [0, 11], xlabel: 'Effet par rapport à la grande moyenne', ylabel: 'Expérience', yticks: 5, xticks: 5, mt: 6 });
      const pA = base(); pA.vline(v.fixe, { cls: 'ref' });
      rows.forEach((y, i) => { pA.seg(v.fixe, y, v.fixe + e[i], y, 'st-bad', { dash: '3 3' }); });
      pA.dots(rows.map((_, i) => v.fixe + e[i]), rows, { cls: 'f-s1', r: 4.5 });
      pA.legend('ink', 'Effet fixe', 'dash').legend('bad', 'Erreur aléatoire', 'dash').legend('s1', 'Effet observé').into(P[0]);
      const rnd = (shift, i) => {
        const p = base(), sd = Math.max(v.sdA, 0.05);
        if (v.sdA > 0) p.curve(x => 3 * Math.exp(-0.5 * ((x - shift) / sd) ** 2), { cls: 'st-s2', fill: 'f-s2', n: 300 });
        p.vline(shift, { cls: shift ? 'ref' : 'ref0' });
        rows.forEach((y, r) => { const c = shift + a[r]; p.seg(c, y - 0.38, c, y + 0.38, 'st-s2', { w: 3 }); p.seg(c, y, c + e[r], y, 'st-bad', { dash: '3 3' }); });
        p.dots(rows.map((_, r) => shift + a[r] + e[r]), rows, { cls: 'f-s1', r: 4.5 });
        if (i === 2) p.legend('ink', 'Effet fixe', 'dash');
        return p.legend('s2', 'Distribution des effets aléatoires', 'ln').legend('s2', 'Niveau échantillonné', 'ln').legend('bad', 'Erreur', 'dash').legend('s1', 'Effet observé');
      };
      rnd(0, 1).into(P[1]); rnd(v.fixe, 2).into(P[2]);
      const obsA = e.map(x => v.fixe + x), obsB = a.map((x, i) => x + e[i]);
      out.innerHTML = stat('Écart-type des effets observés (A)', fmt(S.sd(obsA), 2) + ' <small>attendu : ' + fmt(v.err, 1) + '</small>') +
        stat('Écart-type des effets observés (B, C)', fmt(S.sd(obsB), 2) + ' <small>attendu : ' + fmt(Math.sqrt(v.sdA ** 2 + v.err ** 2), 2) + '</small>') +
        stat('Sources de variation', 'A : 1 <small>· B, C : 2</small>');
    }
  });
  if (dFR) { const pc = document.querySelector('#d-fixealea .panels'); if (pc) pc.classList.add('tri'); }

  // ================================================================ 2. ANOVA avec un facteur aléatoire
  demo('d-alea', {
    controls: [
      { k: 'sdA', label: 'σ<sub>A</sub>', desc: 'écart-type entre modèles (s)', min: 0, max: 1.5, step: 0.05, val: 0.4, dec: 2 },
      { k: 'sde', label: 'σ<sub>ε</sub>', desc: 'écart-type entre personnes (s)', min: 0.3, max: 3, step: 0.1, val: 1.2, dec: 1 },
      { k: 'k', label: '<i>k</i>', desc: 'modèles échantillonnés', min: 3, max: 12, step: 1, val: 5 },
      { k: 'n', label: '<i>n</i>', desc: 'personnes par modèle', min: 2, max: 30, step: 1, val: 8 }
    ],
    button: 'Nouvelle étude',
    panels: [['A', 'Une étude : modèles tirés au hasard parmi 100'], ['B', 'Valeur <i>F</i> de 1000 études simulées']],
    note: 'Données simulées. Temps moyen d’un modèle de chaussure tiré de N(15 s, σ<sub>A</sub>²); temps d’une personne autour de la moyenne de son modèle tiré de N(0, σ<sub>ε</sub>²). L’estimation de σ<sub>A</sub>² provient des moyennes des carrés : (MCM − MCR) / <i>n</i>, ramenée à 0 si elle est négative.',
    draw(v, P, out) {
      const k = v.k, n = v.n, MU = 15;
      const one = (keep) => {
        const mods = S.shuffle(Array.from({ length: 100 }, (_, i) => i + 1)).slice(0, k).sort((x, y) => x - y);
        const ys = [], cm = []; let gm = 0;
        for (let j = 0; j < k; j++) { const a = v.sdA * S.randn(), r = []; for (let i = 0; i < n; i++) r.push(MU + a + v.sde * S.randn()); ys.push(r); cm.push(S.mean(r)); gm += cm[j] / k; }
        let scm = 0, scr = 0; for (let j = 0; j < k; j++) { scm += n * (cm[j] - gm) ** 2; for (const y of ys[j]) scr += (y - cm[j]) ** 2; }
        const mcm = scm / (k - 1), mcr = scr / (k * n - k), F = mcm / mcr;
        return keep ? { mods, ys, cm, gm, mcm, mcr, F } : F;
      };
      const st = one(true), d1 = k - 1, d2 = k * n - k, fc = fInv(0.95, d1, d2), p = fSf(st.F, d1, d2);
      const allY = st.ys.flat(), lo = Math.min(...allY), hi = Math.max(...allY), pad = (hi - lo) * 0.08 + 0.1;
      const pa = new P9({ x: [-0.5, k - 0.5], y: [lo - pad, hi + pad], xcats: st.mods.map(m => 'M' + m), xlabel: 'Modèle de chaussure', ylabel: 'Temps au 100 m (s)', ml: 56 });
      st.ys.forEach((r, j) => { pa.dots(r.map(() => j + jit(0.18)), r, { cls: 'f-s1', r: 3 }); pa.seg(j - 0.32, st.cm[j], j + 0.32, st.cm[j], 'st-ink', { w: 2.5, front: true }); });
      pa.hline(st.gm, 'ref').legend('s1', 'Personnes').legend('ink', 'Moyenne du modèle', 'ln').legend('ink', 'Grande moyenne', 'dash').into(P[0]);
      const R = 1000, Fs = new Float64Array(R); let rej = 0;
      for (let r = 0; r < R; r++) { Fs[r] = one(false); if (Fs[r] > fc) rej++; }
      const xm = Math.max(fc * 2.2, 6), h = S.hist(Fs, 0, xm, 60);
      let cmax = 0; for (let x = 0.05; x < xm; x += xm / 200) cmax = Math.max(cmax, fPdf(x, d1, d2) * R * h.w);
      new P9({ x: [0, xm], y: [0, Math.max(h.max, cmax) * 1.12], xlabel: 'Valeur F', ylabel: 'Fréquence' })
        .bars(h, { cls: c => (c > fc ? 'f-s2' : 'f-mute'), dec: 2, what: 'études' }).curve(x => fPdf(x, d1, d2) * R * h.w, { cls: 'st-ink', n: 300, from: 0.02 })
        .vline(fc, { cls: 'ref' }).legend('s2', 'H₀ rejetée (σ²<sub>A</sub> &gt; 0)').legend('mute', 'H₀ non rejetée').legend('ink', `F(${d1}, ${d2}) attendue si σ²<sub>A</sub> = 0`, 'ln').into(P[1]);
      const s2A = Math.max(0, (st.mcm - st.mcr) / n);
      out.innerHTML = stat(`<i>F</i>(${d1}, ${d2}) de cette étude`, fmt(st.F, 2) + ' <small><i>p</i> ' + peq(p) + '</small>') + stat('MCM · MCR', fmt(st.mcm, 2) + ' · ' + fmt(st.mcr, 2)) +
        stat('σ²<sub>A</sub> estimée', fmt(s2A, 3) + ' <small>réelle : ' + fmt(v.sdA ** 2, 3) + '</small>') + stat('Part de la variance due aux modèles', pct(s2A / (s2A + st.mcr), 0) + ' <small>réelle : ' + pct(v.sdA ** 2 / (v.sdA ** 2 + v.sde ** 2), 0) + '</small>') +
        stat('Études qui rejettent H₀ : σ²<sub>A</sub> = 0', pct(rej / R) + (v.sdA === 0 ? ' <small>erreurs de type I</small>' : ' <small>puissance</small>'));
    }
  });

  // ================================================================ 3. Pseudorépétition
  demo('d-pseudo', {
    controls: [
      { k: 's', label: 'Personnes', desc: 'par groupe', min: 2, max: 20, step: 1, val: 6 },
      { k: 'm', label: 'Mesures', desc: 'par personne', min: 1, max: 50, step: 1, val: 5 },
      { k: 'icc', label: 'Part de variance entre personnes', desc: 'corrélation intraclasse', min: 0, max: 0.95, step: 0.05, val: 0.6, fmt: x => fmt(x, 2) },
      { k: 'eff', label: 'Effet réel', desc: 'B − A (mm Hg)', min: 0, max: 15, step: 1, val: 0 }
    ],
    button: 'Refaire les expériences',
    panels: [['A', 'Une expérience : pression artérielle de chaque personne'], ['B', 'Proportion de rejets de H₀ sur 2000 expériences']],
    note: 'Données simulées. Variance totale fixée (écart-type de 10 mm Hg), répartie entre les personnes et les mesures selon la corrélation intraclasse. Test <i>t</i> bilatéral, α = 0.05.',
    draw(v, P, out) {
      const SD = 10, sP = SD * Math.sqrt(v.icc), sW = SD * Math.sqrt(1 - v.icc), s = v.s, m = v.m, MU = 130;
      // Une expérience détaillée pour l'affichage
      const grp = [0, 1].map(g => Array.from({ length: s }, () => { const pe = MU + g * v.eff + sP * S.randn(); return Array.from({ length: m }, () => pe + sW * S.randn()); }));
      const all = grp.flat(2), lo = Math.min(...all), hi = Math.max(...all), pad = (hi - lo) * 0.08 + 1;
      const pa = new P9({ x: [0.3, 2 * s + 0.7], y: [lo - pad, hi + pad], xlabel: 'Personne', ylabel: 'Pression (mm Hg)', xticks: Math.min(10, 2 * s), ml: 56 });
      grp.forEach((G, g) => G.forEach((r, i) => { const x = g * s + i + 1; pa.dots(r.map(() => x + jit(0.15)), r, { cls: g ? 'f-s2' : 'f-s1', r: 2.6 }); const mm = S.mean(r); pa.seg(x - 0.35, mm, x + 0.35, mm, 'st-ink', { w: 2.2, front: true }); }));
      pa.legend('s1', 'Médicament A').legend('s2', 'Médicament B').legend('ink', 'Moyenne de la personne', 'ln').into(P[0]);
      // 2000 expériences, simulées à partir des statistiques suffisantes
      const R = 2000, dfN = 2 * s * m - 2, dfC = 2 * s - 2; let rejN = 0, rejC = 0;
      for (let r = 0; r < R; r++) {
        const mean = [0, 0], ssW = [0, 0], pm = [[], []];
        for (let g = 0; g < 2; g++) for (let i = 0; i < s; i++) { const x = g * v.eff + sP * S.randn() + sW / Math.sqrt(m) * S.randn(); pm[g].push(x); mean[g] += x / s; ssW[g] += sW * sW * 2 * rgamma((m - 1) / 2); }
        let ssB = 0, ssC = 0; for (let g = 0; g < 2; g++) for (const x of pm[g]) { ssB += m * (x - mean[g]) ** 2; ssC += (x - mean[g]) ** 2; }
        const d = mean[1] - mean[0];
        const tN = d / Math.sqrt((ssW[0] + ssW[1] + ssB) / dfN * 2 / (s * m)); if (S.tP2(tN, dfN) < 0.05) rejN++;
        const tC = d / Math.sqrt(ssC / dfC * 2 / s); if (S.tP2(tC, dfC) < 0.05) rejC++;
      }
      const rN = rejN / R, rC = rejC / R;
      const pb = new P9({ x: [-0.5, 1.5], y: [0, Math.max(0.12, rN, rC) * 1.15], xcats: [`Mesures (${dfN} dl)`, `Moyennes (${dfC} dl)`], xlabel: 'Unité d’analyse du test t', ylabel: 'Proportion de rejets', yticks: 5 });
      pb.rect(-0.3, 0.3, 0, rN, 'f-s2', `Toutes les mesures : ${pct(rN)}`).rect(0.7, 1.3, 0, rC, 'f-s1', `Moyennes par personne : ${pct(rC)}`).hline(0.05, 'ref');
      pb.legend('s2', 'Pseudorépétition : mesures traitées comme indépendantes').legend('s1', 'Une moyenne par personne').legend('ink', 'α = 0.05', 'dash').into(P[1]);
      const lab = v.eff === 0 ? 'Erreurs de type I' : 'Puissance';
      out.innerHTML = stat(lab + ' : toutes les mesures', pct(rN)) + stat(lab + ' : moyennes par personne', pct(rC)) +
        stat('Effet de plan, 1 + (<i>m</i> − 1) × CCI', fmt(1 + (m - 1) * v.icc, 2)) + stat('Nombre réel d’unités expérimentales', 2 * s + ` <small>et non ${2 * s * m}</small>`);
    }
  });

  // ================================================================ Générateur commun : plan à mesures répétées (somato, occipital, factice)
  const CONDS = ['Somato.', 'Occipital', 'Factice'];
  function genRM(n, eff, add, sph) {
    const base = add === 0 ? 0.5 : 3, sd = [base, base, base + 3 * sph];
    const flip = new Set(add === 2 ? S.shuffle(Array.from({ length: n }, (_, i) => i)).slice(0, Math.floor(n / 2)) : []);
    return Array.from({ length: n }, (_, i) => {
      const si = 6 * S.randn();
      const y = [75 - eff + si + sd[0] * S.randn(), 75 + si + sd[1] * S.randn(), 75 + si + sd[2] * S.randn()];
      if (flip.has(i)) y[1] -= eff + 10;
      return y;
    });
  }
  const diffs = Y => [Y.map(r => r[0] - r[1]), Y.map(r => r[1] - r[2]), Y.map(r => r[0] - r[2])];
  const DLAB = ['S − O', 'O − F', 'S − F'];
  const CCLS = ['s1', 's2', 's3'];

  // ================================================================ 4. Additivité et sphéricité
  demo('d-postulats', {
    controls: [
      { k: 'eff', label: 'Effet somato.', desc: 'réduction de la douleur', min: 0, max: 30, step: 1, val: 10 },
      { k: 'add', label: 'Additivité', min: 0, max: 2, step: 1, val: 1, fmt: x => ['quasi parfaite', 'habituelle', 'sous-groupe'][x] },
      { k: 'sph', label: 'Non-respect de la sphéricité', min: 0, max: 3, step: 0.25, val: 0, dec: 2 },
      { k: 'n', label: '<i>n</i>', desc: 'participant·es', min: 5, max: 100, step: 1, val: 20 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Données : une ligne par personne'], ['B', 'Distribution des différences entre les conditions']],
    note: 'Données simulées. Le non-respect de la sphéricité est produit en augmentant la variabilité de la condition factice seulement. Additivité «\u00a0sous-groupe\u00a0» : pour la moitié des personnes, la stimulation occipitale réduit aussi la douleur.',
    draw(v, P, out) {
      const Y = genRM(v.n, v.eff, v.add, v.sph), a = rmAnova(Y), sp = sphericity(Y), D = diffs(Y);
      const all = Y.flat(), lo = Math.min(...all), hi = Math.max(...all), pad = (hi - lo) * 0.06 + 1;
      const pa = new P9({ x: [-0.4, 2.4], y: [lo - pad, hi + pad], xcats: CONDS, xlabel: 'Stimulation', ylabel: 'Intensité de la douleur', ml: 56 });
      Y.forEach(r => pa.poly([0, 1, 2], r, 'st-mute', { op: 0.8 }));
      for (let j = 0; j < 3; j++) pa.dots(Y.map(() => j), Y.map(r => r[j]), { cls: 'f-' + CCLS[j], r: 3.2 });
      pa.legend('mute', 'Une personne', 'ln').legend('s1', 'Somato.').legend('s2', 'Occipital').legend('s3', 'Factice').into(P[0]);
      const dall = D.flat(), dlo = Math.min(...dall, -1), dhi = Math.max(...dall, 1), dp = (dhi - dlo) * 0.08 + 0.5;
      const pb = new P9({ x: [-0.5, 2.5], y: [dlo - dp, dhi + dp], xcats: DLAB, xlabel: 'Comparaison (S : somato., O : occipital, F : factice)', ylabel: 'Différence (points)', ml: 56 });
      D.forEach((d, j) => { pb.dots(d.map(() => j + jit(0.2)), d, { cls: 'f-s4', r: 3 }); const m = S.mean(d), s = S.sd(d); pb.seg(j - 0.32, m, j + 0.32, m, 'st-ink', { w: 2.5, front: true }); pb.seg(j + 0.36, m - s, j + 0.36, m + s, 'st-ink', { w: 2, front: true }); });
      pb.hline(0, 'ref0').legend('s4', 'Différence d’une personne').legend('ink', 'Moyenne ± 1 écart-type', 'ln').into(P[1]);
      const vd = D.map(variance), ratio = Math.max(...vd) / Math.max(1e-9, Math.min(...vd));
      out.innerHTML = stat('Variances des différences <small>(S−O · O−F · S−F)</small>', vd.map(x => fmt(x, x < 10 ? 1 : 0)).join(' · ')) + stat('Rapport max / min', fmt(ratio, 1)) +
        stat('ε Greenhouse-Geisser · Huynh-Feldt', fmt(sp.gg, 2) + ' · ' + fmt(sp.hf, 2)) +
        stat('Test de Mauchly', '<i>W</i> = ' + fmt(sp.W, 2) + ' <small>χ²(2) = ' + fmt(sp.chi, 1) + ', <i>p</i> ' + peq(sp.pM) + '</small>') +
        stat(`ANOVA : <i>F</i>(${a.dl1}, ${a.dl2})`, (a.F > 999 ? '&gt; 999' : fmt(a.F, 2)) + ' <small><i>p</i> ' + peq(a.p) + '</small>');
    }
  });

  // ================================================================ 5. Correction de Greenhouse-Geisser
  demo('d-gg', {
    controls: [
      { k: 'sph', label: 'Non-respect de la sphéricité', min: 0, max: 3, step: 0.25, val: 2, dec: 2 },
      { k: 'n', label: '<i>n</i>', desc: 'participant·es', min: 5, max: 100, step: 1, val: 20 },
      { k: 'eff', label: 'Effet somato.', desc: 'pour le panneau A', min: 0, max: 10, step: 0.5, val: 3, dec: 1 }
    ],
    button: 'Nouvelles simulations',
    panels: [['A', 'Distribution <i>F</i> sans et avec correction (un échantillon)'], ['B', 'Valeurs <i>p</i> de 2000 expériences où H₀ est vraie']],
    note: 'Données simulées avec la même structure de variance que la simulation précédente (additivité habituelle). Panneau B : aucun effet réel, de sorte que chaque rejet est une erreur de type I.',
    draw(v, P, out) {
      const Y = genRM(v.n, v.eff, 1, v.sph), a = rmAnova(Y), sp = sphericity(Y), e = sp.gg;
      const d1 = a.dl1, d2 = a.dl2, c1 = fInv(0.95, d1, d2), c2 = fInv(0.95, d1 * e, d2 * e), xm = Math.max(8, Math.min(a.F * 1.15, 30));
      new P9({ x: [0, xm], y: [0, 1.05], xlabel: 'Valeur F', ylabel: 'Densité', mt: 20 })
        .curve(x => fPdf(x, d1, d2), { cls: 'st-s1', fill: 'f-s1', from: 0.01, n: 300 }).curve(x => fPdf(x, d1 * e, d2 * e), { cls: 'st-s2', from: 0.01, n: 300 })
        .vline(c1, { cls: 'ref', style: 'stroke:var(--s1)' }).vline(c2, { cls: 'ref', style: 'stroke:var(--s2)' }).vline(Math.min(a.F, xm), { cls: 'ref0', style: 'stroke:var(--ink);stroke-width:2.5', label: 'F observé' })
        .legend('s1', `F(${d1}, ${d2}) sans correction`, 'ln').legend('s2', `F(${fmt(d1 * e, 2)}, ${fmt(d2 * e, 1)}) corrigée`, 'ln').legend('ink', 'Valeurs critiques (tirets) et F observé (pointillé)', 'dash').into(P[0]);
      const R = 2000, pu = new Float64Array(R), pg = new Float64Array(R); let ru = 0, rg = 0, rh = 0, rl = 0, se = 0;
      for (let r = 0; r < R; r++) {
        const Y0 = genRM(v.n, 0, 1, v.sph), b = rmAnova(Y0), s0 = sphericity(Y0);
        pu[r] = b.p; pg[r] = fSf(b.F, d1 * s0.gg, d2 * s0.gg); se += s0.gg;
        if (pu[r] < 0.05) ru++; if (pg[r] < 0.05) rg++; if (fSf(b.F, d1 * s0.hf, d2 * s0.hf) < 0.05) rh++; if (fSf(b.F, 1, v.n - 1) < 0.05) rl++;
      }
      const hu = S.hist(pu, 0, 1, 20), hg = S.hist(pg, 0, 1, 20);
      new P9({ x: [0, 1], y: [0, Math.max(hu.max, hg.max, R / 20 * 1.6) * 1.12], xlabel: 'Valeur p', ylabel: 'Fréquence', xticks: 5 })
        .bars(hu, { cls: 'f-s1', half: true, dec: 2, what: 'expériences (sans correction)' }).bars(hg, { cls: 'f-s2', half: true, dec: 2, what: 'expériences (Greenhouse-Geisser)' })
        .hline(R / 20, 'ref0').vline(0.05, { cls: 'ref' }).legend('s1', 'Sans correction').legend('s2', 'Greenhouse-Geisser').legend('ink', 'α = 0.05', 'dash').into(P[1]);
      out.innerHTML = stat('ε (GG) de cet échantillon', fmt(e, 2) + ' <small>moyen sous H₀ : ' + fmt(se / R, 2) + '</small>') +
        stat('<i>p</i> de cet échantillon : sans correction', pfmt(a.p) + ' <small>corrigé : ' + pfmt(fSf(a.F, d1 * e, d2 * e)) + '</small>') +
        stat('Erreurs de type I : sans correction · Greenhouse-Geisser', pct(ru / R) + ' · ' + pct(rg / R)) +
        stat('Erreurs de type I : Huynh-Feldt · borne inférieure', pct(rh / R) + ' · ' + pct(rl / R));
    }
  });

  // ================================================================ 6. Décomposition de la variance
  const CONDS6 = ['Somato.', 'Occipital', 'Factice'];
  demo('d-decomp', {
    controls: [
      { k: 'eff', label: 'Effet somato.', desc: 'par rapport à occipital', min: -30, max: 0, step: 1, val: -20 },
      { k: 'sS', label: 'Différences individuelles', desc: 'σ<sub>S</sub>', min: 0, max: 15, step: 0.5, val: 10, dec: 1 },
      { k: 'sE', label: 'Erreur', desc: 'σ<sub>ε</sub>', min: 1, max: 10, step: 0.5, val: 5, dec: 1 },
      { k: 'n', label: '<i>n</i>', desc: 'participant·es', min: 5, max: 30, step: 1, val: 10 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Données'], ['B', 'Variation due aux participant·es'], ['C', 'Variation due au facteur'], ['D', 'Valeurs résiduelles selon le plan']],
    body: '<div class="aov9"></div>',
    note: 'Données simulées : Y<sub>ij</sub> = μ<sub>j</sub> + S<sub>i</sub> + ε<sub>ij</sub>, avec μ = 53, 73 et 68 points (au défaut) pour les stimulations somatosensorielle, occipitale et factice. Le plan complètement aléatoire est simulé en analysant les mêmes données comme si chaque observation provenait d’une personne différente.',
    draw(v, P, out, el) {
      const n = v.n, mu = [73 + v.eff, 73, 68];
      const Y = Array.from({ length: n }, () => { const si = v.sS * S.randn(); return mu.map(m => m + si + v.sE * S.randn()); });
      const a = rmAnova(Y), all = Y.flat(), lo = Math.min(0, ...all), hi = Math.max(100, ...all);
      const yl = 'Intensité de la douleur';
      const pa = new P9({ x: [-0.4, 2.4], y: [lo, hi], xcats: CONDS6, xlabel: 'Stimulation', ylabel: yl });
      Y.forEach(r => pa.poly([0, 1, 2], r, 'st-mute'));
      for (let j = 0; j < 3; j++) pa.dots(Y.map(() => j), Y.map(r => r[j]), { cls: 'f-s1', r: 3.2 });
      pa.dots([0, 1, 2], a.cm, { cls: 'f-ink', r: 5 }).legend('s1', 'Observations').legend('ink', 'Moyenne de la condition').into(P[0]);
      const pb = new P9({ x: [0.3, n + 0.7], y: [lo, hi], xlabel: 'Participant·e', ylabel: yl, xticks: Math.min(10, n) });
      a.sm.forEach((m, i) => pb.seg(i + 1, a.gm, i + 1, m, 'st-s3', { w: 3 }));
      pb.dots(a.sm.map((_, i) => i + 1), a.sm, { cls: 'f-s3', r: 3.5 }).hline(a.gm, 'ref').legend('s3', 'Écart de la moyenne de la personne').legend('ink', 'Grande moyenne', 'dash').into(P[1]);
      const pc = new P9({ x: [-0.4, 2.4], y: [lo, hi], xcats: CONDS6, xlabel: 'Stimulation', ylabel: yl });
      a.cm.forEach((m, j) => { pc.rect(j - 0.25, j + 0.25, Math.min(m, a.gm), Math.max(m, a.gm), 'f-s2'); });
      pc.hline(a.gm, 'ref').legend('s2', 'Écart de la moyenne de la condition').legend('ink', 'Grande moyenne', 'dash').into(P[2]);
      const rRM = Y.map((r, i) => r.map((y, j) => y - a.sm[i] - a.cm[j] + a.gm)), rCA = Y.map(r => r.map((y, j) => y - a.cm[j]));
      const rall = rRM.flat().concat(rCA.flat()), rm = Math.max(5, ...rall.map(Math.abs)) * 1.1;
      const pd = new P9({ x: [-0.5, 2.5], y: [-rm, rm], xcats: CONDS6, xlabel: 'Stimulation', ylabel: 'Valeur résiduelle' });
      for (let j = 0; j < 3; j++) { pd.dots(rCA.map(() => j + 0.17 + jit(0.08)), rCA.map(r => r[j]), { cls: 'f-mute', r: 3 }); pd.dots(rRM.map(() => j - 0.17 + jit(0.08)), rRM.map(r => r[j]), { cls: 'f-s2', r: 3 }); }
      pd.hline(0, 'ref0').legend('s2', 'Mesures répétées').legend('mute', 'Complètement aléatoire').into(P[3]);
      // Tableaux d'ANOVA
      const N = 3 * n, dCA = N - 3, scrCA = a.scs + a.scr, FCA = (a.scm / 2) / (scrCA / dCA), pCA = fSf(FCA, 2, dCA), sp = sphericity(Y);
      const row = (src, sc, dl, F, p) => `<tr><th>${src}</th><td>${fmt(sc, 1)}</td><td>${dl}</td><td>${dl ? fmt(sc / dl, 2) : ''}</td><td>${F != null ? fmt(F, 2) : ''}</td><td>${p != null ? pfmt(p) : ''}</td></tr>`;
      const head = '<tr><th>Source</th><th>SC</th><th>dl</th><th>MC</th><th><i>F</i></th><th><i>p</i></th></tr>';
      el.querySelector('.aov9').innerHTML = `<div class="cols9"><div><h5>Plan complètement aléatoire (${N} personnes)</h5><div class="scroll-x"><table class="t t9">${head}${row('Facteur', a.scm, 2, FCA, pCA)}${row('Erreur', scrCA, dCA)}${row('Total', a.sct, N - 1)}</table></div></div>` +
        `<div><h5>Plan à mesures répétées (${n} personnes)</h5><div class="scroll-x"><table class="t t9">${head}${row('Facteur', a.scm, 2, a.F, a.p)}${row('Sujets', a.scs, n - 1)}${row('Erreur', a.scr, a.dl2)}${row('Total', a.sct, N - 1)}</table></div></div></div>`;
      const d = Y.map(r => r[0] - r[1]), tC = S.mean(d) / (S.sd(d) / Math.sqrt(n)), tG = S.mean(d) / Math.sqrt(2 * (a.scr / a.dl2) / n);
      const mn = x => fmt(x, 2).replace('-', '−');
      out.innerHTML = stat('MCR : mesures répétées · compl. aléatoire', fmt(a.scr / a.dl2, 1) + ' · ' + fmt(scrCA / dCA, 1)) +
        stat('η²<sub>p</sub> · η² borne inférieure', fmt(a.scm / (a.scm + a.scr), 2) + ' · ' + fmt(a.scm / (a.scm + a.scs + a.scr), 2)) +
        stat('ε (GG)', fmt(sp.gg, 2)) +
        stat('Contraste somato. − occipital (erreur propre)', `<i>t</i>(${n - 1}) = ${mn(tC)}` + ` <small>avec la MCR globale : <i>t</i>(${a.dl2}) = ${mn(tG)}</small>`);
    }
  });
})();
