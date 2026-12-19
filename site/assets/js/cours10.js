/* Cours 10 — Plans factoriels à mesures répétées et plans mixtes.
   Simulations interactives. Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 0) => fmt(100 * v, d) + ' %';

  // ================================================================ Outils statistiques
  // Valeur p d'un test F (aire à droite), calculée par le complément de la bêta incomplète
  const fP = (F, d1, d2) => (F > 0 && Number.isFinite(F) ? S.ibeta(d2 / 2, d1 / 2, d2 / (d2 + d1 * F)) : (F === Infinity ? 0 : 1));
  const fCache = {};
  const fCrit = (alpha, d1, d2) => { // quantile 1 - alpha de la loi F, par bissection
    const key = alpha + '|' + d1 + '|' + d2; if (key in fCache) return fCache[key];
    let lo = 0, hi = 10; while (fP(hi, d1, d2) > alpha) hi *= 2;
    for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (fP(m, d1, d2) > alpha) lo = m; else hi = m; }
    return (fCache[key] = (lo + hi) / 2);
  };
  const fmtP = p => (p < 0.001 ? '< 0.001' : fmt(p, 3));
  const fmtF = F => (F > 999 ? '> 999' : fmt(F, 2));
  const tCI = (a) => { const n = a.length, m = S.mean(a); return [m, S.tInv(0.975, n - 1) * S.sd(a, m) / Math.sqrt(n)]; };

  // ---------------------------------------------------------------- ANOVA : plan factoriel à mesures répétées
  // Y[i][j][k] : sujet i, niveau j du facteur A (p niveaux), niveau k du facteur B (q niveaux)
  function anovaRM(Y) {
    const s = Y.length, p = Y[0].length, q = Y[0][0].length;
    let G = 0; const Mi = new Array(s).fill(0), Mj = new Array(p).fill(0), Mk = new Array(q).fill(0);
    const Mjk = [...Array(p)].map(() => new Array(q).fill(0)), Mij = [...Array(s)].map(() => new Array(p).fill(0)), Mik = [...Array(s)].map(() => new Array(q).fill(0));
    for (let i = 0; i < s; i++) for (let j = 0; j < p; j++) for (let k = 0; k < q; k++) {
      const y = Y[i][j][k]; G += y; Mi[i] += y; Mj[j] += y; Mk[k] += y; Mjk[j][k] += y; Mij[i][j] += y; Mik[i][k] += y;
    }
    G /= s * p * q; Mi.forEach((_, i) => { Mi[i] /= p * q; }); Mj.forEach((_, j) => { Mj[j] /= s * q; }); Mk.forEach((_, k) => { Mk[k] /= s * p; });
    for (let j = 0; j < p; j++) for (let k = 0; k < q; k++) Mjk[j][k] /= s;
    for (let i = 0; i < s; i++) { for (let j = 0; j < p; j++) Mij[i][j] /= q; for (let k = 0; k < q; k++) Mik[i][k] /= p; }
    let SST = 0, SSS = 0, SSA = 0, SSB = 0, SSAB = 0, SSAS = 0, SSBS = 0, SSABS = 0, SSWcr = 0;
    for (let i = 0; i < s; i++) SSS += p * q * (Mi[i] - G) ** 2;
    for (let j = 0; j < p; j++) SSA += s * q * (Mj[j] - G) ** 2;
    for (let k = 0; k < q; k++) SSB += s * p * (Mk[k] - G) ** 2;
    for (let j = 0; j < p; j++) for (let k = 0; k < q; k++) SSAB += s * (Mjk[j][k] - Mj[j] - Mk[k] + G) ** 2;
    for (let i = 0; i < s; i++) {
      for (let j = 0; j < p; j++) SSAS += q * (Mij[i][j] - Mi[i] - Mj[j] + G) ** 2;
      for (let k = 0; k < q; k++) SSBS += p * (Mik[i][k] - Mi[i] - Mk[k] + G) ** 2;
      for (let j = 0; j < p; j++) for (let k = 0; k < q; k++) {
        const y = Y[i][j][k];
        SST += (y - G) ** 2; SSWcr += (y - Mjk[j][k]) ** 2;
        SSABS += (y - Mij[i][j] - Mik[i][k] - Mjk[j][k] + Mi[i] + Mj[j] + Mk[k] - G) ** 2;
      }
    }
    const row = (src, ss, df, err, dfe) => { const ms = ss / df, mse = err / dfe, F = ms / mse; return { src, ss, df, ms, F, p: fP(F, df, dfe), dfe, sse: err, mse, eta: ss / (ss + err) }; };
    return {
      s, p, q, G, Mi, Mj, Mk, Mjk, Mij, Mik, SST, SSS, SSWcr,
      A: row('A', SSA, p - 1, SSAS, (p - 1) * (s - 1)),
      B: row('B', SSB, q - 1, SSBS, (q - 1) * (s - 1)),
      AB: row('A×B', SSAB, (p - 1) * (q - 1), SSABS, (p - 1) * (q - 1) * (s - 1)),
      // Même jeu de données analysé (à tort) comme un plan complètement aléatoire
      cr: (() => { const dfe = s * p * q - p * q, mse = SSWcr / dfe; return { dfe, sse: SSWcr, mse, rows: [['A', SSA, p - 1], ['B', SSB, q - 1], ['A×B', SSAB, (p - 1) * (q - 1)]].map(r => { const F = r[1] / r[2] / mse; return { src: r[0], ss: r[1], df: r[2], ms: r[1] / r[2], F, p: fP(F, r[2], dfe) }; }) }; })()
    };
  }

  // Epsilon de Greenhouse-Geisser à partir de scores transformés par des contrastes orthonormés (2 colonnes)
  function ggEps2(T) {
    const n = T.length; let m0 = 0, m1 = 0; for (const t of T) { m0 += t[0]; m1 += t[1]; } m0 /= n; m1 /= n;
    let a = 0, b = 0, c = 0; for (const t of T) { const x = t[0] - m0, y = t[1] - m1; a += x * x; b += x * y; c += y * y; }
    a /= n - 1; b /= n - 1; c /= n - 1;
    return Math.min(1, (a + c) ** 2 / (2 * (a * a + 2 * b * b + c * c)));
  }
  const C3 = [[-1 / Math.SQRT2, 0, 1 / Math.SQRT2], [1 / Math.sqrt(6), -2 / Math.sqrt(6), 1 / Math.sqrt(6)]];
  const tr3 = v => [C3[0][0] * v[0] + C3[0][1] * v[1] + C3[0][2] * v[2], C3[1][0] * v[0] + C3[1][1] * v[1] + C3[1][2] * v[2]];
  function ggRM(Y, R) { // pour un plan 2 × 3 : epsilon de B et de A×B (A a deux niveaux : epsilon = 1)
    R.B.eps = ggEps2(R.Mik.map(tr3));
    R.AB.eps = ggEps2(Y.map(y => tr3([0, 1, 2].map(k => (y[1][k] - y[0][k]) / Math.SQRT2))));
    R.A.eps = 1;
    for (const e of [R.A, R.B, R.AB]) e.pgg = fP(e.F, e.eps * e.df, e.eps * e.dfe);
  }

  // ---------------------------------------------------------------- Génération de données : douleur, site × intensité
  // mu[j][k] : j = 0 occipital, 1 somatosensoriel ; k = 0, 1, 2 pour 1, 2, 3 mA
  function genRM(s, mu, o) {
    const Y = [];
    for (let i = 0; i < s; i++) {
      const Si = o.sdS * S.randn(), u = o.sdSA * S.randn(), v = o.sdSB * S.randn();
      Y.push([0, 1].map(j => [0, 1, 2].map(k => {
        const sd = o.sdE * (j === 1 && k === 2 ? 1 + (o.het || 0) : 1);
        return mu[j][k] + Si + (j === 1 ? u / 2 : -u / 2) + v * (k - 1) + sd * S.randn();
      })));
    }
    return Y;
  }
  const MU0 = [[68, 74, 73], [62, 37, 12]];
  const SITES = ['Occipital', 'Somatosensoriel'], SCLS = ['s3', 's1'], INT = ['1 mA', '2 mA', '3 mA'];

  // ---------------------------------------------------------------- Graphiques : catégories, segments, rectangles
  class CatPlot extends Plot { // axe horizontal catégoriel : positions 1, 2, ..., n
    constructor(o) { super(Object.assign({ x: [0.5, o.cats.length + 0.5], xticks: o.cats.length }, o)); this.cats = o.cats; }
    svg() {
      const yy = this.o.mt + this.ph + 17;
      return super.svg().replace(new RegExp(`(<text x="[\\d.]+" y="${yy}" text-anchor="middle">)(-?[\\d.]+)(</text>)`, 'g'), (m, a, v, b) => {
        const i = Math.round(+v); return a + (Math.abs(+v - i) < 1e-6 && this.cats[i - 1] != null ? this.cats[i - 1] : '') + b;
      });
    }
  }
  const seg = (p, x0, y0, x1, y1, cls, w = 2, extra = '') => { p.front.push(`<line class="${cls}" x1="${p.sx(x0).toFixed(1)}" y1="${p.sy(y0).toFixed(1)}" x2="${p.sx(x1).toFixed(1)}" y2="${p.sy(y1).toFixed(1)}" stroke-width="${w}" stroke-linecap="round"${extra}/>`); };
  const poly = (p, xs, ys, cls, w = 2.2) => { p.front.push(`<path class="line ${cls}" style="stroke-width:${w}" d="${xs.map((x, i) => (i ? 'L' : 'M') + p.sx(x).toFixed(1) + ' ' + p.sy(ys[i]).toFixed(1)).join('')}"/>`); };
  const rect = (p, x0, x1, y0, y1, cls, tip) => { const X = p.sx(x0), W = p.sx(x1) - X, Y = p.sy(Math.max(y0, y1)), H = Math.abs(p.sy(y0) - p.sy(y1)); p.mid.push(`<rect class="bar ${cls}" x="${X.toFixed(1)}" y="${Y.toFixed(1)}" width="${Math.max(0.5, W).toFixed(1)}" height="${H.toFixed(1)}"${tip ? ` data-tip="${tip}"` : ''}/>`); };
  const pt = (p, x, y, cls, r = 3.4, op = 1, tip) => { p.front.push(`<circle class="dot ${cls}" cx="${p.sx(x).toFixed(1)}" cy="${p.sy(y).toFixed(1)}" r="${r}"${op < 1 ? ` style="opacity:${op}"` : ''}${tip ? ` data-tip="${tip}"` : ''}/>`); };
  const niceMax = v => { const m = Math.pow(10, Math.floor(Math.log10(v))); for (const f of [1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10]) if (f * m >= v) return f * m; return 10 * m; };
  const yRange = (vals, lo0 = 0, hi0 = 100) => { let lo = lo0, hi = hi0; for (const v of vals) { if (v < lo) lo = v; if (v > hi) hi = v; } return [lo < lo0 ? Math.floor(lo / 20) * 20 : lo0, hi > hi0 ? Math.ceil(hi / 20) * 20 : hi0]; };

  // Moyennes ± IC à 95 % pour un plan 2 × 3 (sites en séries, intensités en abscisse)
  function meansPanel(Y, o = {}) {
    const s = Y.length, all = [];
    Y.forEach(y => y.forEach(r => r.forEach(v => all.push(v))));
    const yr = o.y || yRange(all);
    const p = new CatPlot({ cats: INT, y: yr, xlabel: 'Intensité de la stimulation', ylabel: 'Intensité de la douleur (0-100)', h: o.h || 290 });
    [0, 1].forEach(j => {
      const off = (j ? 0.07 : -0.07), xs = [], ms = [];
      [0, 1, 2].forEach(k => {
        const col = Y.map(y => y[j][k]), [m, h] = tCI(col);
        if (o.points) col.forEach(v => pt(p, k + 1 + off * 2.6 + (Math.random() - 0.5) * 0.16, v, 'f-' + SCLS[j], 2.6, 0.28));
        seg(p, k + 1 + off, m - h, k + 1 + off, m + h, 'st-' + SCLS[j], 2.2);
        xs.push(k + 1 + off); ms.push(m);
      });
      poly(p, xs, ms, 'st-' + SCLS[j]);
      xs.forEach((x, k) => pt(p, x, ms[k], 'f-' + SCLS[j], 5, 1, `${SITES[j]}, ${INT[k]}\nmoyenne = ${fmt(ms[k], 1)}`));
    });
    return p.legend('s1', 'Somatosensoriel').legend('s3', 'Occipital (site contrôle)');
  }

  // Tableau HTML
  const table = (head, rows, cls = '') => `<div class="scroll-x"><table class="t ${cls}"><tr>${head.map(h => `<th>${h}</th>`).join('')}</tr>${rows.map(r => `<tr>${r.map((c, i) => i ? `<td class="num">${c}</td>` : `<th>${c}</th>`).join('')}</tr>`).join('')}</table></div>`;

  // ================================================================ 1. Des participants aux moyennes
  demo('d-participants', {
    controls: [
      { k: 'N', label: '<i>s</i>', desc: 'personnes participantes', min: 9, max: 100, step: 1, val: 20, log: true },
      { k: 'sdS', label: 'Différences individuelles', desc: 'niveau moyen de douleur (σ)', min: 0, max: 25, step: 1, val: 8 },
      { k: 'sdSB', label: 'Variabilité de l’effet', desc: 'pente propre à chaque personne (σ)', min: 0, max: 20, step: 1, val: 6 },
      { k: 'sdE', label: 'Erreur', desc: 'variabilité des observations (σ)', min: 0, max: 20, step: 1, val: 6 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Les neuf premières personnes participantes'], ['B', 'Moyennes du groupe (IC à 95 %)']],
    note: 'Données simulées. Les moyennes de la population reprennent l’exemple : occipital 68, 74 et 73; somatosensoriel 62, 37 et 12 à 1, 2 et 3 mA.',
    draw(v, P, out) {
      const Y = genRM(v.N, MU0, { sdS: v.sdS, sdSA: 0, sdSB: v.sdSB, sdE: v.sdE });
      const all = []; Y.forEach(y => y.forEach(r => r.forEach(x => all.push(x)))); const yr = yRange(all);
      let h = '<div class="mini">';
      for (let i = 0; i < 9; i++) {
        const p = new CatPlot({ cats: ['1', '2', '3'], y: yr, w: 170, h: 132, ml: 30, mb: 22, mt: 18, mr: 6, yticks: 2 });
        [0, 1].forEach(j => { poly(p, [1, 2, 3], Y[i][j], 'st-' + SCLS[j], 1.8); [0, 1, 2].forEach(k => pt(p, k + 1, Y[i][j][k], 'f-' + SCLS[j], 3, 1, `Personne ${i + 1}, ${SITES[j]}, ${INT[k]} : ${fmt(Y[i][j][k], 1)}`)); });
        p.front.push(`<text class="lbl ink" x="${p.o.ml + 4}" y="12">Personne ${i + 1}</text>`);
        h += p.svg();
      }
      P[0].querySelector('.svg').innerHTML = h + '</div>';
      P[0].querySelector('.legend').innerHTML = '<span><i class="bg-s1"></i><span>Somatosensoriel</span></span><span><i class="bg-s3"></i><span>Occipital</span></span><span><span>Abscisse : intensité (mA)</span></span>';
      meansPanel(Y, { y: yr }).into(P[1]);
      const d = Y.map(y => y[1][2] - y[1][0]);
      out.innerHTML = stat('Effet moyen de 1 à 3 mA (somatosensoriel)', fmt(S.mean(d), 1)) +
        stat('Écart-type de cet effet entre les personnes', fmt(S.sd(d), 1)) +
        stat('Personnes dont la douleur diminue de 1 à 3 mA (somatosensoriel)', d.filter(x => x < 0).length + ' <small>sur ' + v.N + '</small>');
    }
  });

  // ================================================================ 2. Partition de la variance et termes d'erreur
  demo('d-partition', {
    controls: [
      { k: 'N', label: '<i>s</i>', desc: 'personnes participantes', min: 5, max: 60, step: 1, val: 12 },
      { k: 'sdS', label: 'Différences individuelles', desc: 'σ des sujets', min: 0, max: 25, step: 1, val: 12 },
      { k: 'sdSA', label: 'Sujets × site', desc: 'σ de l’effet du site', min: 0, max: 25, step: 1, val: 4 },
      { k: 'sdSB', label: 'Sujets × intensité', desc: 'σ de la pente', min: 0, max: 15, step: 1, val: 2 },
      { k: 'sdE', label: 'Erreur', desc: 'σ des observations', min: 1, max: 20, step: 1, val: 6 },
      { k: 'het', label: 'Hétérogénéité', desc: 'σ multipliée à 3 mA (somato)', min: 0, max: 3, step: 0.25, val: 0, fmt: x => '×' + fmt(1 + x, 2) }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Résidus : modèle complètement aléatoire ou à mesures répétées'], ['B', 'Moyenne des carrés de l’erreur au dénominateur de chaque test F']],
    body: '<div class="tbl"></div>',
    note: 'Données simulées (même exemple). Le modèle « complètement aléatoire » analyse à tort les mêmes données comme si chaque observation provenait d’une personne différente.',
    draw(v, P, out, el) {
      const Y = genRM(v.N, MU0, v), R = anovaRM(Y); ggRM(Y, R);
      // A : résidus
      const cats = ['1', '2', '3', '1', '2', '3'];
      const resCR = [], resRM = [];
      Y.forEach((y, i) => [0, 1].forEach(j => [0, 1, 2].forEach(k => {
        resCR.push([j * 3 + k + 1, y[j][k] - R.Mjk[j][k]]);
        resRM.push([j * 3 + k + 1, y[j][k] - R.Mjk[j][k] - R.Mi[i] + R.G]);
      })));
      const ext = Math.max(10, ...resCR.map(r => Math.abs(r[1])), ...resRM.map(r => Math.abs(r[1]))) * 1.08;
      const p = new CatPlot({ cats, y: [-ext, ext], mt: 22, xlabel: 'Intensité de la stimulation (mA)', ylabel: 'Résidu (points)' });
      p.front.push(`<line class="ref0" x1="${p.sx(0.5)}" x2="${p.sx(6.5)}" y1="${p.sy(0)}" y2="${p.sy(0)}"/>`);
      p.front.push(`<line class="ax" x1="${p.sx(3.5)}" x2="${p.sx(3.5)}" y1="${p.o.mt}" y2="${p.o.mt + p.ph}"/>`);
      resCR.forEach(r => pt(p, r[0] - 0.18 + (Math.random() - 0.5) * 0.16, r[1], 'f-mute', 2.6, 0.85));
      resRM.forEach(r => pt(p, r[0] + 0.18 + (Math.random() - 0.5) * 0.16, r[1], 'f-s1', 2.6, 0.7));
      p.text(2, ext, 'Occipital', { dy: '-0.5em' }).text(5, ext, 'Somatosensoriel', { dy: '-0.5em' });
      p.legend('mute', 'Complètement aléatoire : Y − moyenne de la cellule').legend('s1', 'Mesures répétées : différences individuelles retirées').into(P[0]);
      // B : termes d'erreur
      const errs = [[R.cr.mse, R.A.mse], [R.cr.mse, R.B.mse], [R.cr.mse, R.AB.mse]];
      const ymax = niceMax(Math.max(...errs.flat()) * 1.1);
      const q = new CatPlot({ cats: ['Site (A)', 'Intensité (B)', 'Site × intensité'], y: [0, ymax], xlabel: 'Effet testé', ylabel: 'Moyenne des carrés de l’erreur', ml: 58 });
      const lab = ['MCR<sub>A×S</sub>', 'MCR<sub>B×S</sub>', 'MCR<sub>A×B×S</sub>'];
      errs.forEach((e, i) => {
        rect(q, i + 1 - 0.32, i + 1 - 0.02, 0, e[0], 'f-mute', `Plan complètement aléatoire\nMC erreur = ${fmt(e[0], 1)} (dl = ${R.cr.dfe})`);
        rect(q, i + 1 + 0.02, i + 1 + 0.32, 0, e[1], 'f-s1', `Mesures répétées\n${lab[i].replace(/<\/?sub>/g, '')} = ${fmt(e[1], 1)}`);
      });
      q.legend('mute', 'Complètement aléatoire : une seule erreur').legend('s1', 'Mesures répétées : une erreur par effet').into(P[1]);
      // Tableaux
      const rm = [R.A, R.B, R.AB], nm = ['Site (A)', 'Intensité (B)', 'Site × intensité (A×B)'], en = ['Erreur A×S', 'Erreur B×S', 'Erreur A×B×S'];
      const rowsRM = [['Sujets (S)', R.s - 1, fmt(R.SSS, 1), fmt(R.SSS / (R.s - 1), 1), '', '', '', '', '']];
      rm.forEach((e, i) => {
        rowsRM.push([nm[i], e.df, fmt(e.ss, 1), fmt(e.ms, 1), fmtF(e.F), fmtP(e.p), fmt(e.eps, 2), fmtP(e.pgg), fmt(e.eta, 2)]);
        rowsRM.push([en[i], e.dfe, fmt(e.sse, 1), fmt(e.mse, 1), '', '', '', '', '']);
      });
      rowsRM.push(['Total', R.s * 6 - 1, fmt(R.SST, 1), '', '', '', '', '', '']);
      const rowsCR = R.cr.rows.map((e, i) => [nm[i], e.df, fmt(e.ss, 1), fmt(e.ms, 1), fmtF(e.F), fmtP(e.p)]);
      rowsCR.push(['Erreur (intra-groupes)', R.cr.dfe, fmt(R.cr.sse, 1), fmt(R.cr.mse, 1), '', '']);
      rowsCR.push(['Total', R.s * 6 - 1, fmt(R.SST, 1), '', '', '']);
      el.querySelector('.tbl').innerHTML =
        '<h5>Analyse appropriée : plan factoriel à mesures répétées</h5>' + table(['Source', 'dl', 'SC', 'MC', '<i>F</i>', '<i>p</i>', 'ε<sub>GG</sub>', '<i>p</i> GG', 'η²<sub>p</sub>'], rowsRM, 'aov') +
        '<h5>Analyse inappropriée : mêmes données traitées comme un plan complètement aléatoire</h5>' + table(['Source', 'dl', 'SC', 'MC', '<i>F</i>', '<i>p</i>'], rowsCR, 'aov');
      out.innerHTML = stat('Part de SCT due aux sujets (SCS / SCT)', pct(R.SSS / R.SST)) +
        stat('<i>F</i> de l’intensité : mesures répétées', fmtF(R.B.F)) + stat('<i>F</i> de l’intensité : complètement aléatoire', fmtF(R.cr.rows[1].F)) +
        stat('ε<sub>GG</sub> intensité · interaction', fmt(R.B.eps, 2) + ' · ' + fmt(R.AB.eps, 2));
    }
  });

  // ================================================================ 3. Tests d'effets simples
  demo('d-simples', {
    controls: [
      { k: 'o1', label: 'Occipital 1 mA', min: 0, max: 100, step: 1, val: 68 },
      { k: 'o2', label: 'Occipital 2 mA', min: 0, max: 100, step: 1, val: 74 },
      { k: 'o3', label: 'Occipital 3 mA', min: 0, max: 100, step: 1, val: 73 },
      { k: 's1', label: 'Somatosensoriel 1 mA', min: 0, max: 100, step: 1, val: 62 },
      { k: 's2', label: 'Somatosensoriel 2 mA', min: 0, max: 100, step: 1, val: 37 },
      { k: 's3', label: 'Somatosensoriel 3 mA', min: 0, max: 100, step: 1, val: 12 },
      { k: 'sdS', label: 'Différences individuelles', desc: 'σ', min: 0, max: 25, step: 1, val: 10 },
      { k: 'sdE', label: 'Erreur', desc: 'σ', min: 1, max: 40, step: 1, val: 12 }
    ],
    seg: { k: 'mode', val: 'site', options: [['site', 'Effet du site à chaque intensité'], ['int', 'Effet de l’intensité pour chaque site']] },
    button: 'Nouvel échantillon',
    panels: [['A', 'Données (<i>s</i> = 20) et moyennes (IC à 95 %)'], ['B', 'Tests d’effets simples, chacun avec son propre terme d’erreur']],
    body: '<div class="tbl"></div>',
    note: 'Données simulées. Les curseurs fixent les moyennes de la population dans chaque condition.',
    draw(v, P, out, el) {
      const mu = [[v.o1, v.o2, v.o3], [v.s1, v.s2, v.s3]], n = 20;
      const Y = genRM(n, mu, { sdS: v.sdS, sdSA: 0, sdSB: 0, sdE: v.sdE }), R = anovaRM(Y);
      meansPanel(Y, { points: true }).into(P[0]);
      const res = [];
      if (v.mode === 'site') {
        [0, 1, 2].forEach(k => { // ANOVA à mesures répétées à un facteur (2 niveaux) à l'intensité k
          const Mk = R.Mjk[0][k] / 2 + R.Mjk[1][k] / 2; let ss = 0, sse = 0;
          for (let j = 0; j < 2; j++) ss += n * (R.Mjk[j][k] - Mk) ** 2;
          Y.forEach(y => { const mi = (y[0][k] + y[1][k]) / 2; for (let j = 0; j < 2; j++) sse += (y[j][k] - mi - R.Mjk[j][k] + Mk) ** 2; });
          res.push({ lab: 'Site à ' + INT[k], cat: INT[k], ss, df: 1, sse, dfe: n - 1 });
        });
      } else {
        [1, 0].forEach(j => { // ANOVA à mesures répétées à un facteur (3 niveaux) pour le site j
          const Mj = S.mean(R.Mjk[j]); let ss = 0, sse = 0;
          for (let k = 0; k < 3; k++) ss += n * (R.Mjk[j][k] - Mj) ** 2;
          Y.forEach(y => { const mi = S.mean(y[j]); for (let k = 0; k < 3; k++) sse += (y[j][k] - mi - R.Mjk[j][k] + Mj) ** 2; });
          res.push({ lab: 'Intensité, ' + SITES[j].toLowerCase(), cat: SITES[j], ss, df: 2, sse, dfe: 2 * (n - 1) });
        });
      }
      res.forEach(r => { r.mse = r.sse / r.dfe; r.F = r.ss / r.df / r.mse; r.p = fP(r.F, r.df, r.dfe); r.pb = Math.min(1, r.p * res.length); });
      const crit = fCrit(0.05 / res.length, res[0].df, res[0].dfe);
      const ymax = niceMax(Math.max(crit * 1.6, ...res.map(r => r.F)) * 1.08);
      const q = new CatPlot({ cats: res.map(r => r.cat), y: [0, ymax], mt: 18, xlabel: v.mode === 'site' ? 'Intensité de la stimulation' : 'Site de stimulation', ylabel: 'Statistique F', ml: 56 });
      res.forEach((r, i) => rect(q, i + 1 - 0.28, i + 1 + 0.28, 0, Math.min(r.F, ymax), r.pb < 0.05 ? 'f-s4' : 'f-mute', `${r.lab}\nF(${r.df}, ${r.dfe}) = ${fmt(r.F, 2)}`));
      q.front.push(`<line class="ref" x1="${q.o.ml}" x2="${q.o.ml + q.pw}" y1="${q.sy(crit)}" y2="${q.sy(crit)}"/>`);
      q.legend('s4', 'Significatif (Bonferroni)').legend('mute', 'Non significatif').legend('ink', `F critique, α = 0.05 / ${res.length}`, 'dash').into(P[1]);
      el.querySelector('.tbl').innerHTML = table(['Effet simple', 'SC effet', 'dl', 'SC erreur', 'dl erreur', 'MC erreur', '<i>F</i>', '<i>p</i>', '<i>p</i> Bonferroni'],
        res.map(r => [r.lab, fmt(r.ss, 1), r.df, fmt(r.sse, 1), r.dfe, fmt(r.mse, 1), fmtF(r.F), fmtP(r.p), fmtP(r.pb)]), 'aov');
      out.innerHTML = stat(`Interaction omnibus : <i>F</i>(${R.AB.df}, ${R.AB.dfe})`, fmtF(R.AB.F) + ' <small><i>p</i> ' + (R.AB.p < 0.001 ? '< 0.001' : '= ' + fmt(R.AB.p, 3)) + '</small>') +
        stat('MCR<sub>A×B×S</sub> de l’omnibus', fmt(R.AB.mse, 1)) +
        stat('Termes d’erreur des effets simples', res.map(r => fmt(r.mse, 0)).join(' · '));
    }
  });

  // ================================================================ Plan mixte : génération et analyse
  // Y[i][j] : sujet i, niveau j du facteur intra A (p niveaux) ; g[i] : groupe (facteur inter B, q groupes)
  function anovaMixed(Y, g, q) {
    const N = Y.length, p = Y[0].length, n = N / q;
    let G = 0; const Mi = Y.map(y => S.mean(y)), Mj = new Array(p).fill(0), Mk = new Array(q).fill(0), Mjk = [...Array(q)].map(() => new Array(p).fill(0));
    Y.forEach((y, i) => y.forEach((v, j) => { G += v; Mj[j] += v; Mk[g[i]] += v; Mjk[g[i]][j] += v; }));
    G /= N * p; for (let j = 0; j < p; j++) Mj[j] /= N; for (let k = 0; k < q; k++) { Mk[k] /= n * p; for (let j = 0; j < p; j++) Mjk[k][j] /= n; }
    let SST = 0, SSB = 0, SSSB = 0, SSA = 0, SSAB = 0, SSR = 0;
    for (let k = 0; k < q; k++) SSB += n * p * (Mk[k] - G) ** 2;
    for (let j = 0; j < p; j++) SSA += N * (Mj[j] - G) ** 2;
    for (let k = 0; k < q; k++) for (let j = 0; j < p; j++) SSAB += n * (Mjk[k][j] - Mj[j] - Mk[k] + G) ** 2;
    Y.forEach((y, i) => { const k = g[i]; SSSB += p * (Mi[i] - Mk[k]) ** 2; y.forEach((v, j) => { SST += (v - G) ** 2; SSR += (v - Mi[i] - Mjk[k][j] + Mk[k]) ** 2; }); });
    const dfSB = N - q, dfR = (N - q) * (p - 1), MCS = SSSB / dfSB, MCR = SSR / dfR;
    const mk = (ss, df, mse, dfe, sse) => { const F = ss / df / mse; return { ss, df, ms: ss / df, F, p: fP(F, df, dfe), dfe, eta: ss / (ss + sse) }; };
    return { N, n, p, q, G, Mjk, SST, SSSB, SSR, dfSB, dfR, MCS, MCR, A: mk(SSA, p - 1, MCR, dfR, SSR), AB: mk(SSAB, (p - 1) * (q - 1), MCR, dfR, SSR), B: mk(SSB, q - 1, MCS, dfSB, SSSB) };
  }
  // 2 (site, intra) × 2 (attentes, inter). site : −1 occipital, +1 somatosensoriel ; groupe : +1 fortes, −1 faibles
  function genMixed(n, o) {
    const Y = [], g = [];
    for (let k = 0; k < 2; k++) for (let i = 0; i < n; i++) {
      const gs = k === 0 ? 1 : -1, Si = o.sdS * S.randn();
      Y.push([-1, 1].map(ss => (o.base ?? 52) + o.site * ss / 2 + o.grp * gs / 2 + (o.inter || 0) * ss * gs / 4 + Si + o.sdE * S.randn()));
      g.push(k);
    }
    return { Y, g };
  }
  const GRP = ['Fortes attentes', 'Faibles attentes'], GCLS = ['s1', 's2'];

  // ================================================================ 4. Plan mixte : analyse de la variance
  demo('d-mixte', {
    controls: [
      { k: 'n', label: '<i>n</i>', desc: 'personnes par groupe', min: 5, max: 50, step: 1, val: 10 },
      { k: 'site', label: 'Effet du site', desc: 'somato. − occipital', min: -40, max: 40, step: 1, val: -30 },
      { k: 'grp', label: 'Effet des attentes', desc: 'fortes − faibles', min: -30, max: 30, step: 1, val: -12 },
      { k: 'inter', label: 'Interaction', desc: 'différence des effets du site', min: -50, max: 50, step: 1, val: -36 },
      { k: 'sdS', label: 'Différences individuelles', desc: 'σ', min: 0, max: 25, step: 1, val: 8 },
      { k: 'sdE', label: 'Erreur', desc: 'σ', min: 1, max: 20, step: 1, val: 8 }
    ],
    button: 'Nouvel échantillon',
    panels: [['A', 'Données et moyennes (IC à 95 %)'], ['B', 'Les deux termes d’erreur du plan mixte']],
    body: '<div class="tbl"></div>',
    note: 'Données simulées, inspirées de l’exemple (stimulation à 2 mA). L’interaction est la différence entre l’effet du site chez les personnes aux fortes attentes et chez celles aux faibles attentes. Les traits gris relient les deux observations d’une même personne.',
    draw(v, P, out, el) {
      const { Y, g } = genMixed(v.n, v), R = anovaMixed(Y, g, 2);
      const all = Y.flat(), yr = yRange(all);
      const p = new CatPlot({ cats: ['Occipital', 'Somatosensoriel'], y: yr, xlabel: 'Site de stimulation', ylabel: 'Intensité de la douleur (0-100)', h: 300 });
      const offs = [-0.17, 0.17];
      Y.forEach((y, i) => {
        const k = g[i], jx = (Math.random() - 0.5) * 0.12, x0 = 1 + offs[k] * 1.9 + jx, x1 = 2 + offs[k] * 1.9 + jx;
        if (v.n <= 25) seg(p, x0, y[0], x1, y[1], 'st-mute', 1, ' style="opacity:.55"');
        pt(p, x0, y[0], 'f-' + GCLS[k], 2.6, 0.35); pt(p, x1, y[1], 'f-' + GCLS[k], 2.6, 0.35);
      });
      [0, 1].forEach(k => {
        const ms = [0, 1].map(j => { const col = Y.filter((_, i) => g[i] === k).map(y => y[j]), [m, h] = tCI(col); seg(p, j + 1 + offs[k], m - h, j + 1 + offs[k], m + h, 'st-' + GCLS[k], 2.4); return m; });
        poly(p, [1 + offs[k], 2 + offs[k]], ms, 'st-' + GCLS[k], 2.6);
        ms.forEach((m, j) => pt(p, j + 1 + offs[k], m, 'f-' + GCLS[k], 5.2, 1, `${GRP[k]}, ${['occipital', 'somatosensoriel'][j]}\nmoyenne = ${fmt(m, 1)}`));
      });
      p.legend('s1', GRP[0]).legend('s2', GRP[1]).into(P[0]);
      const ymax = niceMax(Math.max(R.MCS, R.MCR) * 1.12);
      const q = new CatPlot({ cats: ['MCS/B (inter-sujets)', 'MCR A×S/B (intra-sujets)'], y: [0, ymax], xlabel: 'Terme d’erreur', ylabel: 'Moyenne des carrés', ml: 58, h: 300 });
      rect(q, 0.7, 1.3, 0, R.MCS, 'f-s2', `Erreur du facteur inter-sujets (attentes)\nMCS/B = ${fmt(R.MCS, 1)}, dl = ${R.dfSB}`);
      rect(q, 1.7, 2.3, 0, R.MCR, 'f-s1', `Erreur du facteur intra-sujets et de l’interaction\nMCR = ${fmt(R.MCR, 1)}, dl = ${R.dfR}`);
      q.legend('s2', 'Dénominateur du test des attentes (B)').legend('s1', 'Dénominateur des tests du site (A) et de A×B').into(P[1]);
      const r = (lab, e) => [lab, e.df, fmt(e.ss, 1), fmt(e.ms, 1), fmtF(e.F), fmtP(e.p), fmt(e.eta, 2)];
      el.querySelector('.tbl').innerHTML = table(['Source', 'dl', 'SC', 'MC', '<i>F</i>', '<i>p</i>', 'η²<sub>p</sub>'], [
        ['<i>Intra-sujets</i>', '', '', '', '', '', ''],
        r('Site (A)', R.A), r('Site × attentes (A×B)', R.AB),
        ['Erreur A×S/B', R.dfR, fmt(R.SSR, 1), fmt(R.MCR, 1), '', '', ''],
        ['<i>Inter-sujets</i>', '', '', '', '', '', ''],
        r('Attentes (B)', R.B),
        ['Sujets dans les groupes (S/B)', R.dfSB, fmt(R.SSSB, 1), fmt(R.MCS, 1), '', '', ''],
        ['Total', 2 * R.N - 1, fmt(R.SST, 1), '', '', '', '']
      ], 'aov');
      out.innerHTML = stat(`Site : <i>F</i>(1, ${R.dfR})`, fmtF(R.A.F)) + stat(`Interaction : <i>F</i>(1, ${R.dfR})`, fmtF(R.AB.F)) + stat(`Attentes : <i>F</i>(1, ${R.dfSB})`, fmtF(R.B.F)) +
        stat('Rapport MCS/B ÷ MCR', fmt(R.MCS / R.MCR, 1));
    }
  });

  // ================================================================ 5. Puissance : facteur intra-sujets ou inter-sujets
  demo('d-puissance', {
    controls: [
      { k: 'eff', label: 'Taille des deux effets', desc: 'différence entre niveaux (points)', min: 0, max: 20, step: 1, val: 6 },
      { k: 'sdS', label: 'Différences individuelles', desc: 'σ actuelle', min: 0, max: 30, step: 1, val: 12 },
      { k: 'sdE', label: 'Erreur', desc: 'σ', min: 2, max: 20, step: 1, val: 10 },
      { k: 'n', label: '<i>n</i>', desc: 'personnes par groupe', min: 5, max: 40, step: 1, val: 15 }
    ],
    button: 'Simuler à nouveau',
    panels: [['', 'Probabilité de rejeter H<sub>0</sub> (α = 0.05) selon l’ampleur des différences individuelles']],
    note: 'Simulation : 200 expériences par point (1000 pour les valeurs affichées sous la figure), plan 2 (intra) × 2 (inter) sans interaction. Les deux effets principaux ont exactement la même taille; seule la nature du facteur change.',
    draw(v, P, out) {
      const N = 2 * v.n, crit = fCrit(0.05, 1, N - 2); // dl identiques pour A et B lorsque p = q = 2
      const sim = (sdS, R) => {
        let rA = 0, rB = 0;
        for (let r = 0; r < R; r++) {
          const { Y, g } = genMixed(v.n, { site: v.eff, grp: v.eff, inter: 0, sdS, sdE: v.sdE }), M = anovaMixed(Y, g, 2);
          if (M.A.F > crit) rA++; if (M.B.F > crit) rB++;
        }
        return [rA / R, rB / R];
      };
      const xs = [], pa = [], pb = [];
      for (let s = 0; s <= 30; s += 2.5) { const r = sim(s, 200); xs.push(s); pa.push(r[0]); pb.push(r[1]); }
      const cur = sim(v.sdS, 1000);
      const p = new Plot({ wide: true, x: [0, 30], y: [0, 1], h: 300, xlabel: 'Écart-type des différences individuelles, σ des sujets (points)', ylabel: 'Puissance', xticks: 6 });
      p.front.push(`<line class="ref0" x1="${p.o.ml}" x2="${p.o.ml + p.pw}" y1="${p.sy(0.05)}" y2="${p.sy(0.05)}"/>`);
      p.text(0.4, 0.05, 'α = 0.05', { anchor: 'start', dy: '-0.4em' });
      poly(p, xs, pa, 'st-s1'); poly(p, xs, pb, 'st-s2');
      xs.forEach((x, i) => { pt(p, x, pa[i], 'f-s1', 3.6, 1, `σ = ${x} : puissance intra = ${pct(pa[i])}`); pt(p, x, pb[i], 'f-s2', 3.6, 1, `σ = ${x} : puissance inter = ${pct(pb[i])}`); });
      p.vline(v.sdS, { cls: 'ref' });
      p.legend('s1', 'Facteur intra-sujets (A)').legend('s2', 'Facteur inter-sujets (B)').legend('ink', 'σ actuelle', 'dash').into(P[0]);
      out.innerHTML = stat(`Puissance du facteur intra-sujets (σ = ${v.sdS})`, pct(cur[0])) + stat(`Puissance du facteur inter-sujets (σ = ${v.sdS})`, pct(cur[1])) +
        stat('Degrés de liberté des deux tests', `1 et ${N - 2}`);
    }
  });
})();
