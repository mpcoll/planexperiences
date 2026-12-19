/* Cours 3 — Modélisation statistique et modèle linéaire général. Simulations interactives.
   Dépend de stats.js et plot.js. */
(function () {
  'use strict';
  const { Plot, demo, fmt, stat, S } = window;
  const pct = (v, d = 1) => fmt(100 * v, d) + ' %';
  const sgn = (v, d = 1) => (v > 0 ? '+' : v < 0 ? '−' : '') + fmt(Math.abs(v), d);
  const pstr = p => (p < 0.001 ? '&lt; 0.001' : fmt(p, 3));

  // ---------------------------------------------------------------- Outils
  // Générateur pseudo-aléatoire à graine (mulberry32) : données fixes d'un exercice à l'autre
  function seeded(seed) {
    let a = seed >>> 0, spare = null;
    const u = () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    const n = () => { if (spare !== null) { const v = spare; spare = null; return v; } let x, y, s; do { x = 2 * u() - 1; y = 2 * u() - 1; s = x * x + y * y; } while (s >= 1 || s === 0); const m = Math.sqrt(-2 * Math.log(s) / s); spare = y * m; return x * m; };
    return { u, n };
  }
  const R = { u: Math.random, n: S.randn };

  // Moindres carrés par décomposition QR (Householder) : A = lignes de la matrice de devis
  function lstsq(A, y) {
    const n = A.length, p = A[0].length, M = A.map(r => r.slice()), b = Array.from(y);
    for (let k = 0; k < p; k++) {
      let nr = 0; for (let i = k; i < n; i++) nr += M[i][k] * M[i][k]; nr = Math.sqrt(nr);
      if (nr === 0) continue;
      const alpha = M[k][k] > 0 ? -nr : nr, v = []; for (let i = k; i < n; i++) v.push(M[i][k]); v[0] -= alpha;
      let vv = 0; for (const x of v) vv += x * x; if (vv === 0) continue;
      for (let j = k; j < p; j++) { let d = 0; for (let i = 0; i < v.length; i++) d += v[i] * M[k + i][j]; d = 2 * d / vv; for (let i = 0; i < v.length; i++) M[k + i][j] -= d * v[i]; }
      let d = 0; for (let i = 0; i < v.length; i++) d += v[i] * b[k + i]; d = 2 * d / vv; for (let i = 0; i < v.length; i++) b[k + i] -= d * v[i];
    }
    const beta = new Array(p).fill(0);
    for (let k = p - 1; k >= 0; k--) { let s = b[k]; for (let j = k + 1; j < p; j++) s -= M[k][j] * beta[j]; beta[k] = Math.abs(M[k][k]) < 1e-12 ? 0 : s / M[k][k]; }
    return beta;
  }
  // Ajustement polynomial de degré « deg » (base de Legendre sur [-s, s], numériquement stable)
  function legendre(u, deg) { const P = [1, u]; for (let k = 1; k < deg; k++) P.push(((2 * k + 1) * u * P[k] - k * P[k - 1]) / (k + 1)); return P.slice(0, deg + 1); }
  function polyFit(xs, ys, deg, s) {
    const beta = lstsq(Array.from(xs, x => legendre(x / s, deg)), ys);
    return x => { const P = legendre(x / s, deg); let v = 0; for (let k = 0; k <= deg; k++) v += beta[k] * P[k]; return v; };
  }
  const mse = (y, f, x) => { let s = 0; for (let i = 0; i < y.length; i++) { const e = y[i] - f(x ? x[i] : i); s += e * e; } return s / y.length; };
  const range = (a, pad = 0.08) => { let lo = Infinity, hi = -Infinity; for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v; } const p = (hi - lo) * pad || 1; return [lo - p, hi + p]; };

  // Graphique avec axe horizontal catégoriel (groupes)
  function ticks(lo, hi, target) {
    const span = hi - lo, raw = span / target, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / mag, step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return { ticks: out, dec: Math.max(0, -Math.floor(Math.log10(step) + 1e-9)) };
  }
  class CPlot extends Plot {
    svg() {
      const o = this.o; if (!o.xcat) return super.svg();
      const yt = ticks(this.y0, this.y1, o.yticks); let g = '';
      for (const v of yt.ticks) { const Y = this.sy(v).toFixed(1); if (v > this.y0) g += `<line class="gr" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`; g += `<text x="${o.ml - 7}" y="${Y}" text-anchor="end" dy="0.32em">${v.toFixed(Math.min(yt.dec, 4))}</text>`; }
      let ax = `<line class="ax" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph}"/>`;
      for (const [v, l] of o.xcat) { const X = this.sx(v).toFixed(1); ax += `<line class="ax" x1="${X}" x2="${X}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph + 4}"/><text x="${X}" y="${o.mt + this.ph + 17}" text-anchor="middle">${l}</text>`; }
      if (o.xlabel) ax += `<text class="lbl" x="${o.ml + this.pw / 2}" y="${o.h - 6}" text-anchor="middle">${o.xlabel}</text>`;
      if (o.ylabel) ax += `<text class="lbl" transform="translate(12 ${o.mt + this.ph / 2}) rotate(-90)" text-anchor="middle">${o.ylabel}</text>`;
      const clip = 'c' + Math.random().toString(36).slice(2, 8);
      return `<svg class="pl" viewBox="0 0 ${o.w} ${o.h}" role="img" aria-label="${o.aria || o.ylabel || 'Figure'}"><defs><clipPath id="${clip}"><rect x="${o.ml}" y="0" width="${this.pw}" height="${o.mt + this.ph}"/></clipPath></defs>${g}<g clip-path="url(#${clip})">${this.back.join('')}${this.mid.join('')}</g>${ax}<g clip-path="url(#${clip})">${this.front.join('')}</g></svg>`;
    }
    seg(x1, y1, x2, y2, cls, opt = {}) {
      (opt.back ? this.mid : this.front).push(`<line class="${cls}" x1="${this.sx(x1).toFixed(2)}" y1="${this.sy(y1).toFixed(2)}" x2="${this.sx(x2).toFixed(2)}" y2="${this.sy(y2).toFixed(2)}" stroke-width="${opt.w || 1.3}"${opt.dash ? ` stroke-dasharray="${opt.dash}"` : ''}${opt.op ? ` opacity="${opt.op}"` : ''}/>`);
      return this;
    }
  }
  // Le bouton « nouvel échantillonnage » est le seul à régénérer les données
  function freshOn(id, st) { const b = document.querySelector(`#${id} [data-go]`); if (b) b.addEventListener('click', () => { st.fresh = true; }); }

  // ================================================================ 1. Types de modèles
  (function () {
    const id = 'd-types', st = { fresh: true }, choice = [null, null, null], NAMES = ['Linéaire', 'Quadratique', 'Cubique'], TRUE = [1, 2, 0];
    let data;
    const gen = () => {
      const n = 150, a = 0, b = 5, c = 4, d = 6, mk = (f, sd) => { const x = S.rnorm(n, 0, 1); return { x, y: Array.from(x, v => f(v) + sd * R.n()) }; };
      data = [mk(x => a + b * x + c * x * x, 3), mk(x => a + b * x + c * x * x + d * x ** 3, 6), mk(x => a + b * x, 0.6)];
    };
    const h = demo(id, {
      button: 'Nouvelles données',
      body: '<div class="panels tri">' + [1, 2, 3].map(i => `<figure class="panel"><figcaption><span><i class="l">${'ABC'[i - 1]}</i>Données ${i}</span></figcaption><div class="svg"></div><div class="c03-seg" role="group" aria-label="Modèle pour les données ${i}" data-i="${i - 1}">${NAMES.map((t, k) => `<button type="button" data-k="${k}" aria-pressed="false">${t}</button>`).join('')}</div><div class="legend"></div></figure>`).join('') + '</div>',
      note: 'Données simulées. Le modèle choisi est ajusté aux données par la méthode des moindres carrés (valeurs de β qui minimisent la moyenne des carrés des erreurs).',
      draw(v, _p, out, el) {
        if (st.fresh || !data) { gen(); st.fresh = false; }
        const figs = el.querySelectorAll('.panel'); Plot.baseW = Math.max(240, Math.round(figs[0].clientWidth));
        const res = [];
        figs.forEach((fig, i) => {
          const D = data[i], yr = range(D.y, 0.06), p = new Plot({ x: [-3.2, 3.2], y: yr, xlabel: 'X', ylabel: 'y', h: 240, ml: 46 });
          p.dots(D.x, D.y, { cls: 'f-s1', r: 2.6 });
          if (choice[i] !== null) {
            const deg = choice[i] + 1, f = polyFit(D.x, D.y, deg, 3);
            p.curve(f, { cls: 'st-ink', n: 160 }); res.push({ i, m: mse(D.y, f, D.x) });
            p.legend('s1', 'Observations').legend('ink', 'Modèle ' + NAMES[choice[i]].toLowerCase(), 'ln');
          } else p.legend('s1', 'Observations');
          p.into(fig);
        });
        if (!el.dataset.bound) {
          el.dataset.bound = 1;
          el.querySelectorAll('.c03-seg').forEach(g => g.addEventListener('click', e => {
            const b = e.target.closest('button'); if (!b) return; const i = +g.dataset.i; choice[i] = +b.dataset.k;
            g.querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', x === b)); h.redraw();
          }));
        }
        let txt = res.map(r => stat(`MCE, données ${r.i + 1} (modèle ${NAMES[choice[r.i]].toLowerCase()})`, fmt(r.m, 2))).join('');
        if (choice.every(c => c !== null)) {
          const ok = choice.every((c, i) => c === TRUE[i]);
          txt += stat('Verdict', ok ? 'Bonnes réponses!' : 'Au moins une réponse à revoir');
        } else txt += stat('Choisissez un modèle', 'pour chaque jeu de données');
        out.innerHTML = txt;
      }
    });
    freshOn(id, st);
  })();

  // ================================================================ 2. Ajuster β0 et β1 à la main
  (function () {
    const rr = seeded(5), n = 30, X = [], Y = [];
    for (let i = 0; i < n; i++) { const x = rr.n(); X.push(x); Y.push(10 + 2 * x + rr.n()); }
    const ols = S.linreg(X, Y), best = mse(Y, x => ols.a + ols.b * x, X), my = S.mean(Y);
    const b0r = Math.round(ols.a), b1r = Math.round(ols.b);
    demo('d-mce', {
      controls: [
        { k: 'b0', label: 'β<sub>0</sub>', desc: 'ordonnée à l’origine', min: -5, max: 15, step: 1, val: 0 },
        { k: 'b1', label: 'β<sub>1</sub>', desc: 'pente', min: -6, max: 6, step: 1, val: 0 }
      ],
      button: false,
      panels: [['A', 'Données, modèle et erreurs'], ['B', 'Distribution des erreurs']],
      note: 'Données simulées (30 observations, toujours les mêmes).',
      draw(v, P, out) {
        const f = x => v.b0 + v.b1 * x, e = Y.map((y, i) => y - f(X[i]));
        const yr = [Math.min(-2, ...Y, f(-2.6), f(2.6)) - 1, Math.max(16, ...Y, f(-2.6), f(2.6)) + 1];
        const p = new CPlot({ x: [-2.6, 2.6], y: yr, xlabel: 'X', ylabel: 'y', ml: 46 });
        X.forEach((x, i) => p.seg(x, Y[i], x, f(x), 'st-s2', { back: true, dash: '3 3', w: 1.5 }));
        p.curve(f, { cls: 'st-ink', n: 2 }).dots(X, Y, { cls: 'f-s1', r: 3.6 });
        p.legend('s1', 'Observations').legend('ink', 'ŷ = β₀ + β₁X', 'ln').legend('s2', 'Erreurs', 'dash').into(P[0]);
        const lim = Math.max(4, ...e.map(Math.abs)) * 1.05, hst = S.hist(e, -lim, lim, 16);
        new Plot({ x: [-lim, lim], y: [0, Math.max(4, hst.max * 1.15)], xlabel: 'Erreur, y − ŷ', ylabel: 'Fréquence' })
          .bars(hst, { cls: 'f-s2', what: 'erreurs' }).vline(0, { cls: 'ref0' }).legend('s2', 'Erreurs des 30 observations').into(P[1]);
        const m = S.mean(e.map(x => x * x)), ok = v.b0 === b0r && v.b1 === b1r;
        out.innerHTML = stat('Moyenne des erreurs', fmt(S.mean(e), 2)) + stat('MCE', fmt(m, 2)) + stat('RMCE', fmt(Math.sqrt(m), 2)) +
          stat('MCE minimale possible', fmt(best, 2) + (ok ? ' <small>atteinte (à l’entier près)!</small>' : '')) + stat('Moyenne de <i>y</i>, <i>ȳ</i>', fmt(my, 2));
      }
    });
  })();

  // ================================================================ 3. Prédire le poids (données inventées)
  (function () {
    const id = 'd-poids', st = { fresh: true }; let D;
    const gen = () => {
      const n = 2000, sex = [], h = [], w = [];
      for (let i = 0; i < n; i++) {
        const m = i % 2, hh = m ? 176 + 7.5 * R.n() : 162 + 7 * R.n();
        sex.push(m); h.push(hh); w.push(82.7 + 0.9 * (hh - 169) + 46 * (Math.exp(0.4 * R.n()) - 1.083));
      }
      D = { sex, h, w, n };
    };
    const h = demo(id, {
      seg: { k: 'm', val: 'nul', options: [['nul', 'Moyenne (modèle nul)'], ['taille', 'Taille (continu)'], ['sexe', 'Sexe (catégoriel)']] },
      button: 'Nouvel échantillon',
      panels: [['A', 'Poids observé et valeurs prédites par le modèle'], ['B', 'Distribution des erreurs']],
      note: 'Données simulées (2000 adultes fictifs), inspirées d’un sondage sur le poids et la taille d’adultes américains. Le panneau A n’affiche que 500 personnes pour rester lisible; tous les calculs utilisent les 2000.',
      draw(v, P, out) {
        if (st.fresh || !D) { gen(); st.fresh = false; }
        const { sex, h: H, w: W, n } = D, my = S.mean(W), lr = S.linreg(H, W);
        const mF = S.mean(W.filter((_, i) => !sex[i])), mM = S.mean(W.filter((_, i) => sex[i]));
        const pred = v.m === 'nul' ? () => my : v.m === 'taille' ? i => lr.a + lr.b * H[i] : i => (sex[i] ? mM : mF);
        const e = W.map((w, i) => w - pred(i)), e0 = W.map(w => w - my);
        const sub = Array.from({ length: 500 }, (_, i) => i);
        if (v.m === 'sexe') {
          const jit = sub.map(i => sex[i] + (((i * 0.6180339887) % 1) - 0.5) * 0.5);
          const p = new CPlot({ x: [-0.6, 1.6], y: [20, 215], xcat: [[0, 'Femmes'], [1, 'Hommes']], xlabel: 'Sexe', ylabel: 'Poids (kg)', ml: 50 });
          p.dots(jit, sub.map(i => W[i]), { cls: 'f-s1', r: 2.2 });
          p.seg(-0.35, mF, 0.35, mF, 'st-ink', { w: 3 }).seg(0.65, mM, 1.35, mM, 'st-ink', { w: 3 });
          p.legend('s1', 'Personnes').legend('ink', 'Valeur prédite : moyenne du groupe', 'ln').into(P[0]);
        } else {
          const p = new Plot({ x: [135, 205], y: [20, 215], xlabel: 'Taille (cm)', ylabel: 'Poids (kg)', ml: 50 });
          p.dots(sub.map(i => H[i]), sub.map(i => W[i]), { cls: 'f-s1', r: 2.2 });
          if (v.m === 'nul') p.curve(() => my, { cls: 'st-ink', n: 2 }).legend('s1', 'Personnes').legend('ink', 'Valeur prédite : ŷ = ȳ', 'ln');
          else p.curve(x => lr.a + lr.b * x, { cls: 'st-ink', n: 2 }).legend('s1', 'Personnes').legend('ink', 'Valeur prédite : ŷ = β₀ + β₁ × taille', 'ln');
          p.into(P[0]);
        }
        const h1 = S.hist(e, -60, 130, 64), h0 = S.hist(e0, -60, 130, 64);
        const pb = new Plot({ x: [-60, 130], y: [0, Math.max(h1.max, h0.max) * 1.12], xlabel: 'Erreur, y − ŷ (kg)', ylabel: 'Fréquence' });
        if (v.m !== 'nul') pb.bars(h0, { cls: 'f-mute', half: true, unit: 'kg', what: 'personnes (modèle nul)' });
        pb.bars(h1, { cls: 'f-s2', half: v.m !== 'nul', unit: 'kg', what: 'personnes' }).vline(0, { cls: 'ref0' });
        pb.legend('s2', v.m === 'nul' ? 'Erreurs du modèle nul' : 'Erreurs du modèle choisi');
        if (v.m !== 'nul') pb.legend('mute', 'Erreurs du modèle nul');
        pb.into(P[1]);
        const m1 = S.mean(e.map(x => x * x)), m0 = S.mean(e0.map(x => x * x));
        out.innerHTML = stat('<i>ȳ</i>', fmt(my, 2) + ' <small>kg</small>') +
          (v.m === 'taille' ? stat('β<sub>0</sub> ; β<sub>1</sub> estimés', fmt(lr.a, 1) + ' ; ' + fmt(lr.b, 2) + ' <small>kg/cm</small>') : v.m === 'sexe' ? stat('Moyennes F ; H', fmt(mF, 1) + ' ; ' + fmt(mM, 1) + ' <small>kg</small>') : '') +
          stat('MCE du modèle', fmt(m1, 1)) + stat('RMCE du modèle', fmt(Math.sqrt(m1), 2) + ' <small>kg</small>') + stat('MCE du modèle nul', fmt(m0, 1)) +
          stat('Réduction de l’erreur par rapport au modèle nul', pct(1 - m1 / m0));
      }
    });
    freshOn(id, st);
  })();

  // ================================================================ 4. Surajustement
  (function () {
    const id = 'd-surajust', st = { fresh: true }, N = 50, xs = Array.from({ length: N }, (_, i) => -2 + 4 * i / (N - 1));
    let tr, te, curveTr, curveTe;
    const truth = x => x * x + 0.5 * x;
    const gen = () => {
      tr = xs.map(x => truth(x) + 0.8 * R.n()); te = xs.map(x => truth(x) + 0.8 * R.n());
      curveTr = []; curveTe = [];
      for (let p = 2; p <= 20; p++) { const f = polyFit(xs, tr, p - 1, 2); curveTr.push(Math.sqrt(mse(tr, f, xs))); curveTe.push(Math.sqrt(mse(te, f, xs))); }
    };
    demo(id, {
      controls: [{ k: 'p', label: 'Nombre de paramètres', desc: 'β<sub>0</sub> à β<sub>p−1</sub>', min: 2, max: 20, step: 1, val: 3 }],
      button: 'Nouveaux échantillons',
      panels: [['A', 'Modèle ajusté aux données d’entraînement'], ['B', 'Même modèle, nouvelles données'], ['C', 'Erreur selon le nombre de paramètres']],
      note: 'Données simulées : la vraie relation est quadratique (y = X² + 0.5X + erreur, écart-type de l’erreur = 0.8), donc 3 paramètres. Les nouvelles données proviennent de la même population.',
      draw(v, P, out) {
        if (st.fresh || !tr) { gen(); st.fresh = false; }
        const f = polyFit(xs, tr, v.p - 1, 2), yr = [-2.5, 7.5];
        const lbl = `Modèle à ${v.p} paramètres (degré ${v.p - 1})`;
        new Plot({ x: [-2.1, 2.1], y: yr, xlabel: 'X', ylabel: 'y', ml: 44 }).dots(xs, tr, { cls: 'f-s1', r: 3.4 }).curve(f, { cls: 'st-ink', n: 400 })
          .legend('s1', 'Données d’entraînement').legend('ink', lbl, 'ln').into(P[0]);
        new Plot({ x: [-2.1, 2.1], y: yr, xlabel: 'X', ylabel: 'y', ml: 44 }).dots(xs, te, { cls: 'f-s3', r: 3.4 }).curve(f, { cls: 'st-ink', n: 400 })
          .legend('s3', 'Nouvelles données').legend('ink', 'Même modèle', 'ln').into(P[1]);
        const ymax = Math.min(3, Math.max(1.6, ...curveTe) * 1.1), ps = Array.from({ length: 19 }, (_, i) => i + 2);
        const pc = new Plot({ wide: true, h: 240, x: [1.5, 20.5], y: [0, ymax], xlabel: 'Nombre de paramètres du modèle', ylabel: 'RMCE', xticks: 10 });
        pc.curve(x => 0.8, { cls: 'st-mute', dash: true, n: 2 });
        const line = (arr, cls) => { let d = ''; arr.forEach((r, i) => { d += (i ? 'L' : 'M') + pc.sx(i + 2).toFixed(1) + ' ' + pc.sy(Math.min(r, ymax * 1.5)).toFixed(1); }); pc.front.push(`<path class="line ${cls}" d="${d}"/>`); };
        line(curveTr, 'st-s1'); line(curveTe, 'st-s3');
        pc.dots(ps, curveTr.map(r => Math.min(r, ymax * 1.5)), { cls: 'f-s1', r: 3.2, tip: (x, y) => `${x} paramètres\nRMCE entraînement : ${fmt(y, 3)}` });
        pc.dots(ps, curveTe.map(r => Math.min(r, ymax * 1.5)), { cls: 'f-s3', r: 3.2, tip: (x, y) => `${x} paramètres\nRMCE nouvelles données : ${fmt(y, 3)}` });
        pc.vline(v.p, { cls: 'ref' });
        pc.legend('s1', 'Données d’entraînement', 'ln').legend('s3', 'Nouvelles données', 'ln').legend('mute', 'Écart-type réel de l’erreur (0.8)', 'dash').legend('ink', 'Modèle affiché', 'dash').into(P[2]);
        const rt = curveTr[v.p - 2], rte = curveTe[v.p - 2], best = ps[curveTe.indexOf(Math.min(...curveTe))];
        out.innerHTML = stat('RMCE, entraînement', fmt(rt, 3)) + stat('RMCE, nouvelles données', fmt(rte, 3)) + stat('Écart (nouvelles − entraînement)', sgn(rte - rt, 3)) +
          stat('Meilleure généralisation (cet échantillon)', best + ' <small>paramètres</small>');
      }
    });
    freshOn(id, st);
  })();

  // ================================================================ 5. Variables muettes : Matin et Soir
  (function () {
    const Y = [80, 70, 60, 90, 90, 65, 60, 75, 70, 80], G = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1];
    const jit = [-0.16, 0.04, -0.06, 0.14, -0.1, 0.12, -0.14, 0.02, 0.16, -0.04];
    demo('d-muettes', {
      controls: [
        { k: 'b0', label: 'β<sub>0</sub>', desc: 'valeur prédite, Matin', min: 50, max: 100, step: 1, val: 80 },
        { k: 'b1', label: 'β<sub>1</sub>', desc: 'écart Soir − Matin', min: -20, max: 20, step: 1, val: 2 }
      ],
      button: false,
      panels: [['A', 'Données, modèle et erreurs'], ['B', 'Valeurs prédites et erreurs']],
      draw(v, P, out) {
        const yh = G.map(g => v.b0 + v.b1 * g), e = Y.map((y, i) => y - yh[i]);
        const p = new CPlot({ x: [-0.5, 1.5], y: [45, 105], xcat: [[0, 'Matin (X₁ = 0)'], [1, 'Soir (X₁ = 1)']], xlabel: 'Moment de l’examen', ylabel: 'Résultat', ml: 46 });
        Y.forEach((y, i) => p.seg(G[i] + jit[i], y, G[i] + jit[i], yh[i], 'st-s2', { back: true, dash: '3 3', w: 1.5 }));
        p.seg(0, v.b0, 1, v.b0 + v.b1, 'st-ink', { w: 1.5, dash: '6 4' });
        p.seg(-0.3, v.b0, 0.3, v.b0, 'st-s1', { w: 3 }).seg(0.7, v.b0 + v.b1, 1.3, v.b0 + v.b1, 'st-s4', { w: 3 });
        p.dots(G.map((g, i) => g + jit[i]), Y, { cls: 'f-ink', r: 4 });
        p.legend('ink', 'Observations').legend('s1', 'β₀', 'ln').legend('s4', 'β₀ + β₁', 'ln').legend('ink', 'Pente β₁ entre les deux groupes', 'dash').legend('s2', 'Erreurs', 'dash').into(P[0]);
        const rows = Y.map((y, i) => `<tr><td>${i < 5 ? 'Matin' : 'Soir'}</td><td>${G[i]}</td><td>${y}</td><td>${yh[i]}</td><td>${e[i] > 0 ? '+' : ''}${e[i]}</td></tr>`).join('');
        P[1].querySelector('.svg').innerHTML = `<div class="scroll-x"><table class="t c03-mini"><tr><th>Groupe</th><th>X₁</th><th>y</th><th>ŷ</th><th>y − ŷ</th></tr>${rows}</table></div>`;
        const m = S.mean(e.map(x => x * x)), ok = v.b0 === 78 && v.b1 === -8;
        out.innerHTML = stat('Somme des carrés des erreurs', fmt(m * 10, 0)) + stat('MCE', fmt(m, 1)) + stat('Somme des erreurs', fmt(e.reduce((a, b) => a + b, 0), 0)) +
          stat('État', ok ? 'MCE minimale : bravo!' : 'La MCE peut encore diminuer');
      }
    });
  })();

  // ================================================================ 6. Distribution d'échantillonnage de β1
  (function () {
    const MU = 30, SIG = 10;
    demo('d-echb1', {
      controls: [
        { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 200, step: 1, val: 20, log: true },
        { k: 'effet', label: 'Effet réel', desc: 'μ<sub>Soir</sub> − μ<sub>Matin</sub>', min: 0, max: 20, step: 1, val: 0 },
        { k: 'N', label: 'Expériences', desc: 'répétitions', min: 100, max: 2000, step: 100, val: 1000, log: true }
      ],
      button: 'Répéter les expériences',
      panels: [['A', 'Populations des deux groupes et dernier échantillon'], ['B', 'Modèle ajusté au dernier échantillon'], ['C', 'Modèles ajustés aux 150 premières expériences'], ['D', 'Distribution d’échantillonnage de β<sub>1</sub> estimé']],
      note: 'Populations simulées : performance normale, μ<sub>Matin</sub> = 30, σ = 10 dans les deux groupes.',
      draw(v, P, out) {
        const n = v.n, N = v.N, b0 = new Float64Array(N), b1 = new Float64Array(N); let g1, g2;
        for (let k = 0; k < N; k++) { g1 = S.rnorm(n, MU, SIG); g2 = S.rnorm(n, MU + v.effet, SIG); b0[k] = S.mean(g1); b1[k] = S.mean(g2) - b0[k]; }
        const mu2 = MU + v.effet, lo = MU - 3.5 * SIG, hi = mu2 + 3.5 * SIG;
        const pa = new Plot({ x: [lo, hi], y: [0, 0.046], xlabel: 'Performance', ylabel: 'Densité', ml: 52 });
        pa.curve(x => S.normPdf(x, MU, SIG), { cls: 'st-s1', fill: 'f-s1' }).curve(x => S.normPdf(x, mu2, SIG), { cls: 'st-s4', fill: 'f-s4' });
        pa.dots(Array.from(g1).slice(0, 60), x => S.normPdf(x, MU, SIG), { cls: 'f-s1', r: 3.2 }).dots(Array.from(g2).slice(0, 60), x => S.normPdf(x, mu2, SIG), { cls: 'f-s4', r: 3.2 });
        pa.vline(MU, { cls: 'ref', style: 'stroke:var(--s1)' }).vline(mu2, { cls: 'ref', style: 'stroke:var(--s4)' });
        pa.legend('s1', 'Matin', 'ln').legend('s4', 'Soir', 'ln').into(P[0]);
        const B0 = b0[N - 1], B1 = b1[N - 1], yr = [Math.min(lo, 0), Math.max(hi, 70)];
        const pb = new CPlot({ x: [-0.5, 1.5], y: yr, xcat: [[0, 'Matin'], [1, 'Soir']], xlabel: 'Moment du test', ylabel: 'Performance', ml: 46 });
        const j = i => (((i * 0.6180339887) % 1) - 0.5) * 0.4;
        pb.dots(Array.from(g1, (_, i) => j(i)), g1, { cls: 'f-s1', r: 3 }).dots(Array.from(g2, (_, i) => 1 + j(i + 7)), g2, { cls: 'f-s4', r: 3 });
        pb.seg(0, B0, 1, B0 + B1, 'st-ink', { w: 2 }).seg(-0.3, B0, 0.3, B0, 'st-s1', { w: 3 }).seg(0.7, B0 + B1, 1.3, B0 + B1, 'st-s4', { w: 3 });
        pb.legend('ink', `ŷ = ${fmt(B0, 1)} ${B1 < 0 ? '−' : '+'} ${fmt(Math.abs(B1), 1)} X₁`, 'ln').into(P[1]);
        const pc = new CPlot({ x: [-0.5, 1.5], y: yr, xcat: [[0, 'Matin'], [1, 'Soir']], xlabel: 'Moment du test', ylabel: 'Performance', ml: 46 });
        for (let k = 0; k < Math.min(150, N); k++) pc.seg(0, b0[k], 1, b0[k] + b1[k], 'st-s3', { w: 1, op: 0.25, back: true });
        pc.legend('s3', 'β₀ + β₁X₁ estimés dans une expérience', 'ln').into(P[2]);
        const se = SIG * Math.sqrt(2 / n), mb = S.mean(b1), sb = S.sd(b1, mb), xr = [Math.min(0, v.effet) - 4.2 * se, Math.max(0, v.effet) + 4.2 * se], hst = S.hist(b1, xr[0], xr[1], 50);
        new Plot({ x: xr, y: [0, hst.max * 1.18], xlabel: 'Effet observé, β₁ estimé (Soir − Matin)', ylabel: 'Fréquence' })
          .bars(hst, { cls: 'f-s3', what: 'expériences', dec: 2 }).curve(x => S.normPdf(x, v.effet, se) * N * hst.w, { cls: 'st-ink', n: 300 })
          .vline(mb, { cls: 'ref' }).vline(mb - sb, { cls: 'ref0' }).vline(mb + sb, { cls: 'ref0' })
          .legend('s3', `β₁ estimés dans ${N} expériences`).legend('ink', 'Normale théorique', 'ln').legend('ink', 'Moyenne (tirets) ± 1 écart-type (pointillé)', 'dash').into(P[3]);
        const tc = S.tInv(0.975, 2 * n - 2);
        out.innerHTML = stat('Moyenne des β<sub>1</sub> estimés', fmt(mb, 2)) + stat('Écart-type des β<sub>1</sub> estimés (simulation)', fmt(sb, 2)) + stat('Erreur standard théorique, σ√(2/<i>n</i>)', fmt(se, 2)) +
          stat(`<i>t</i> critique (${2 * n - 2} dl, 95 %)`, fmt(tc, 3)) + stat('Expériences où |β<sub>1</sub>| ≤ <i>t</i> × ES (non-rejet de H<sub>0</sub>)', pct(Array.from(b1).filter(b => Math.abs(b) <= tc * se).length / N));
      }
    });
  })();

  // ================================================================ 7. Le test t comme un ratio : modèle et erreur
  (function () {
    const id = 'd-ratio', st = { fresh: true }; let z1, z2, jx;
    const gen = () => { z1 = S.rnorm(100, 0, 1); z2 = S.rnorm(100, 0, 1); jx = Array.from({ length: 100 }, () => (R.u() - 0.5) * 0.5); };
    demo(id, {
      controls: [
        { k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 5, max: 100, step: 1, val: 20, log: true },
        { k: 'effet', label: 'Effet', desc: 'μ<sub>Soir</sub> − μ<sub>Matin</sub>', min: 0, max: 50, step: 1, val: 10 },
        { k: 'err', label: 'Erreur', desc: 'écart-type σ dans chaque groupe', min: 1, max: 50, step: 1, val: 10 }
      ],
      button: 'Nouvel échantillon',
      panels: [['A', 'Échantillons aléatoires'], ['B', 'Modèle : variation expliquée'], ['C', 'Erreur expérimentale']],
      note: 'Données simulées (μ<sub>Matin</sub> = 0). Les curseurs déforment le même échantillon aléatoire; le bouton en tire un nouveau.',
      draw(v, P, out) {
        if (st.fresh || !z1) { gen(); st.fresh = false; }
        const n = v.n, g1 = Array.from(z1.slice(0, n), z => v.err * z), g2 = Array.from(z2.slice(0, n), z => v.effet + v.err * z);
        const m1 = S.mean(g1), m2 = S.mean(g2), gm = (m1 + m2) / 2, all = g1.concat(g2), yr = range(all, 0.1);
        const mk = () => new CPlot({ x: [-0.5, 1.5], y: yr, xcat: [[0, 'Matin'], [1, 'Soir']], xlabel: 'Groupe', ylabel: 'Mesure', ml: 46, h: 280 });
        const xa = g1.map((_, i) => jx[i]), xb = g2.map((_, i) => 1 + jx[i + 0] * -1);
        const pa = mk(); pa.dots(xa, g1, { cls: 'f-s1', r: 3.2 }).dots(xb, g2, { cls: 'f-s4', r: 3.2 }).legend('s1', 'Matin').legend('s4', 'Soir').into(P[0]);
        const pb = mk(); pb.curve(() => gm, { cls: 'st-mute', dash: true, n: 2 });
        pb.seg(0, gm, 0, m1, 'st-s1', { dash: '3 3', w: 1.5 }).seg(1, gm, 1, m2, 'st-s4', { dash: '3 3', w: 1.5 }).seg(-0.3, m1, 0.3, m1, 'st-s1', { w: 3 }).seg(0.7, m2, 1.3, m2, 'st-s4', { w: 3 });
        pb.legend('s1', 'Moyenne Matin (β₀)', 'ln').legend('s4', 'Moyenne Soir (β₀ + β₁)', 'ln').legend('mute', 'Grande moyenne', 'dash').into(P[1]);
        const pc = mk();
        g1.forEach((y, i) => pc.seg(xa[i], m1, xa[i], y, 'st-s2', { dash: '3 3', back: true, op: 0.8 })); g2.forEach((y, i) => pc.seg(xb[i], m2, xb[i], y, 'st-s2', { dash: '3 3', back: true, op: 0.8 }));
        pc.seg(-0.3, m1, 0.3, m1, 'st-ink', { w: 2.5 }).seg(0.7, m2, 1.3, m2, 'st-ink', { w: 2.5 }).dots(xa, g1, { cls: 'f-s2', r: 3 }).dots(xb, g2, { cls: 'f-s2', r: 3 });
        pc.legend('s2', 'Erreurs : écarts à la moyenne du groupe', 'dash').legend('ink', 'Valeurs prédites', 'ln').into(P[2]);
        const v1 = S.variance(g1, m1), v2 = S.variance(g2, m2), sp = Math.sqrt(((n - 1) * v1 + (n - 1) * v2) / (2 * n - 2)), se = sp * Math.sqrt(2 / n), t = (m2 - m1) / se, df = 2 * n - 2;
        let sce = 0; for (const y of g1) sce += (y - m1) ** 2; for (const y of g2) sce += (y - m2) ** 2;
        const scm = n * ((m1 - gm) ** 2 + (m2 - gm) ** 2);
        out.innerHTML = stat('β<sub>1</sub> = <i>Ȳ</i><sub>Soir</sub> − <i>Ȳ</i><sub>Matin</sub>', fmt(m2 - m1, 2)) + stat('<i>S</i><sub>combiné</sub>', fmt(sp, 2)) + stat('ES = <i>S</i><sub>combiné</sub>√(2/<i>n</i>)', fmt(se, 2)) +
          stat(`<i>t</i>(${df}) = β<sub>1</sub> / ES`, fmt(t, 2)) + stat('Valeur <i>p</i> bilatérale', pstr(S.tP2(t, df))) +
          stat('Part de la variation expliquée, <i>R</i>²', fmt(scm / (scm + sce), 3)) + stat('<i>F</i> = <i>t</i>² (cours 4)', fmt(t * t, 2));
      }
    });
    freshOn(id, st);
    const pr = document.querySelector('#d-ratio .panels'); if (pr) pr.classList.add('tri');
  })();

  // ================================================================ 8. Postulats : examiner les erreurs
  (function () {
    const id = 'd-postulats', st = { fresh: true }; let z1, z2, u1, u2;
    const gen = () => { z1 = S.rnorm(300, 0, 1); z2 = S.rnorm(300, 0, 1); u1 = S.rexp(300, 1); u2 = S.rexp(300, 1); };
    demo(id, {
      controls: [{ k: 'n', label: '<i>n</i>', desc: 'par groupe', min: 10, max: 300, step: 1, val: 40, log: true }],
      seg: { k: 'cas', val: 'ok', options: [['ok', 'Postulats respectés'], ['var', 'Variances inégales'], ['asym', 'Erreurs asymétriques']] },
      button: 'Nouvel échantillon',
      panels: [['A', 'Valeurs résiduelles selon le groupe'], ['B', 'Distribution de toutes les valeurs résiduelles']],
      note: 'Données simulées. Les valeurs résiduelles sont les écarts de chaque observation à la moyenne de son groupe (y − ŷ).',
      draw(v, P, out) {
        if (st.fresh || !z1) { gen(); st.fresh = false; }
        const n = v.n; let a, b;
        if (v.cas === 'ok') { a = z1.slice(0, n); b = z2.slice(0, n); }
        else if (v.cas === 'var') { a = Array.from(z1.slice(0, n), z => 0.5 * z); b = Array.from(z2.slice(0, n), z => 2 * z); }
        else { a = Array.from(u1.slice(0, n)); b = Array.from(u2.slice(0, n)); }
        const ma = S.mean(a), mb = S.mean(b), ra = Array.from(a, x => x - ma), rb = Array.from(b, x => x - mb), r = ra.concat(rb);
        const lim = Math.max(3.5, ...r.map(Math.abs)) * 1.05;
        const j = i => (((i * 0.6180339887) % 1) - 0.5) * 0.5;
        new CPlot({ x: [-0.5, 1.5], y: [-lim, lim], xcat: [[0, 'Groupe 1'], [1, 'Groupe 2']], xlabel: 'Groupe', ylabel: 'Valeur résiduelle', ml: 46 })
          .dots(ra.map((_, i) => j(i)), ra, { cls: 'f-s1', r: 2.8 }).dots(rb.map((_, i) => 1 + j(i + 3)), rb, { cls: 'f-s4', r: 2.8 })
          .curve(() => 0, { cls: 'st-ink', dash: true, n: 2 }).legend('s1', 'Groupe 1').legend('s4', 'Groupe 2').into(P[0]);
        const sd = S.sd(r, 0) * Math.sqrt((r.length - 1) / (r.length - 2)), hst = S.hist(r, -lim, lim, 30);
        new Plot({ x: [-lim, lim], y: [0, hst.max * 1.18], xlabel: 'Valeur résiduelle', ylabel: 'Fréquence' })
          .bars(hst, { cls: 'f-s2', what: 'résidus', dec: 2 }).curve(x => S.normPdf(x, 0, sd) * r.length * hst.w, { cls: 'st-ink', n: 200 })
          .legend('s2', 'Résidus').legend('ink', 'Normale de même écart-type', 'ln').into(P[1]);
        let m3 = 0, m2 = 0; for (const x of r) { m2 += x * x; m3 += x ** 3; } m2 /= r.length; m3 /= r.length;
        const sa = S.sd(ra, 0), sb = S.sd(rb, 0);
        out.innerHTML = stat('<i>S</i>, groupe 1', fmt(sa, 2)) + stat('<i>S</i>, groupe 2', fmt(sb, 2)) + stat('Rapport des variances (grande / petite)', fmt(Math.max(sa, sb) ** 2 / Math.min(sa, sb) ** 2, 2)) +
          stat('Asymétrie des résidus', fmt(m3 / Math.pow(m2, 1.5), 2) + ' <small>(0 si symétrique)</small>');
      }
    });
    freshOn(id, st);
  })();
})();
