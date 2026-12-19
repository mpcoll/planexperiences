/* Petite bibliothèque de graphiques SVG et de panneaux de contrôle
   pour les simulations interactives. Exposé sous window.Plot, window.demo, window.fmt. */
(function () {
  'use strict';

  const fmt = (v, d = 2) => (Number.isFinite(v) ? v.toFixed(d) : '–');
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/"/g, '&quot;');

  function niceTicks(lo, hi, target) {
    const span = hi - lo, raw = span / target, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / mag, step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    return { ticks: out, dec };
  }

  class Plot {
    constructor(o) {
      this.o = Object.assign({ w: (o.wide ? Plot.wideW : Plot.baseW) || 440, h: 270, mt: 10, mr: 14, mb: 44, ml: 50, xticks: 6, yticks: 4, yaxis: true }, o);
      this.x0 = o.x[0]; this.x1 = o.x[1]; this.y0 = o.y[0]; this.y1 = o.y[1];
      if (!(this.x1 > this.x0)) this.x1 = this.x0 + 1;
      if (!(this.y1 > this.y0)) this.y1 = this.y0 + 1;
      this.pw = this.o.w - this.o.ml - this.o.mr; this.ph = this.o.h - this.o.mt - this.o.mb;
      this.back = []; this.mid = []; this.front = []; this.leg = [];
    }
    sx(v) { return this.o.ml + (v - this.x0) / (this.x1 - this.x0) * this.pw; }
    sy(v) { return this.o.mt + this.ph - (v - this.y0) / (this.y1 - this.y0) * this.ph; }
    cx(v) { return Math.max(this.o.ml, Math.min(this.o.ml + this.pw, this.sx(v))); }
    legend(cls, label, kind) { this.leg.push({ cls, label, kind: kind || '' }); return this; }

    // Histogramme : h = S.hist(...). opt.cls : classe ou fonction (centre, gauche, droite) -> classe
    bars(h, opt = {}) {
      const dens = opt.density, scale = dens ? 1 / (h.n * h.w) : 1, base = this.sy(0);
      for (let i = 0; i < h.nb; i++) {
        if (!h.counts[i]) continue;
        const l = h.lo + i * h.w, r = l + h.w, xa = this.sx(l), xb = this.sx(r);
        if (xb < this.o.ml - 0.5 || xa > this.o.ml + this.pw + 0.5) continue;
        const y = this.sy(h.counts[i] * scale), gap = (xb - xa) > 4 ? 1 : 0.4;
        const cls = typeof opt.cls === 'function' ? opt.cls((l + r) / 2, l, r) : (opt.cls || 'f-s1');
        const tip = `${fmt(l, opt.dec ?? 1)} à ${fmt(r, opt.dec ?? 1)}${opt.unit ? ' ' + opt.unit : ''}\n${h.counts[i]} ${opt.what || 'observations'}`;
        this.mid.push(`<rect class="bar ${cls}${opt.half ? ' half' : ''}" x="${(xa + gap / 2).toFixed(2)}" y="${y.toFixed(2)}" width="${Math.max(0.6, xb - xa - gap).toFixed(2)}" height="${Math.max(0, base - y).toFixed(2)}" data-tip="${esc(tip)}"/>`);
      }
      return this;
    }
    // Courbe d'une fonction f(x) sur [a, b]; opt.fill pour remplir sous la courbe
    curve(f, opt = {}) {
      const a = Math.max(this.x0, opt.from ?? this.x0), b = Math.min(this.x1, opt.to ?? this.x1), n = opt.n || 160;
      if (!(b > a)) return this;
      let d = ''; for (let i = 0; i <= n; i++) { const x = a + (b - a) * i / n; d += (i ? 'L' : 'M') + this.sx(x).toFixed(2) + ' ' + this.sy(Math.min(this.y1 * 1.2, f(x))).toFixed(2); }
      if (opt.fill) this.back.push(`<path class="${opt.fill} ${opt.fillCls || 'wash'}" d="${d}L${this.sx(b).toFixed(2)} ${this.sy(0)}L${this.sx(a).toFixed(2)} ${this.sy(0)}Z"/>`);
      if (opt.cls) this.front.push(`<path class="line ${opt.cls}" d="${d}"${opt.dash ? ' stroke-dasharray="6 4"' : ''}/>`);
      return this;
    }
    vline(x, opt = {}) {
      if (x < this.x0 || x > this.x1) return this;
      const X = this.sx(x).toFixed(2);
      this.front.push(`<line class="${opt.cls || 'ref'}" x1="${X}" x2="${X}" y1="${this.o.mt}" y2="${this.o.mt + this.ph}"${opt.style ? ` style="${opt.style}"` : ''}/>`);
      if (opt.label) this.front.push(`<text class="lbl ink" x="${X}" y="${this.o.mt - 1}" text-anchor="${opt.anchor || 'middle'}" dy="${opt.dy || 0}">${opt.label}</text>`);
      return this;
    }
    band(a, b, cls) {
      const xa = this.cx(a), xb = this.cx(b);
      this.back.push(`<rect class="${cls} wash" x="${xa}" y="${this.o.mt}" width="${Math.max(0, xb - xa)}" height="${this.ph}"/>`); return this;
    }
    dots(xs, ys, opt = {}) {
      const r = opt.r || 4;
      for (let i = 0; i < xs.length; i++) {
        if (xs[i] < this.x0 || xs[i] > this.x1) continue;
        const y = typeof ys === 'function' ? ys(xs[i]) : ys[i];
        this.front.push(`<circle class="dot ${opt.cls || 'f-s1'}" cx="${this.sx(xs[i]).toFixed(2)}" cy="${this.sy(y).toFixed(2)}" r="${r}"${opt.tip ? ` data-tip="${esc(opt.tip(xs[i], y, i))}"` : ''}/>`);
      }
      return this;
    }
    // Intervalle horizontal avec point central
    interval(lo, hi, mid, y, cls, tip) {
      const Y = this.sy(y).toFixed(2);
      this.mid.push(`<g class="hit"${tip ? ` data-tip="${esc(tip)}"` : ''}><line class="st-${cls}" stroke-width="1.6" x1="${this.cx(lo).toFixed(2)}" x2="${this.cx(hi).toFixed(2)}" y1="${Y}" y2="${Y}"/><circle class="f-${cls}" cx="${this.cx(mid).toFixed(2)}" cy="${Y}" r="2.1"/><rect x="${this.o.ml}" y="${Y - 1.5}" width="${this.pw}" height="3" fill="transparent"/></g>`);
      return this;
    }
    text(x, y, s, opt = {}) { this.front.push(`<text class="lbl ink" x="${this.sx(x).toFixed(1)}" y="${this.sy(y).toFixed(1)}" text-anchor="${opt.anchor || 'middle'}" dy="${opt.dy || 0}">${s}</text>`); return this; }

    svg() {
      const o = this.o, xt = niceTicks(this.x0, this.x1, o.xticks), yt = niceTicks(this.y0, this.y1, o.yticks);
      let g = '';
      if (o.yaxis) for (const v of yt.ticks) {
        const Y = this.sy(v).toFixed(1);
        if (v > this.y0) g += `<line class="gr" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${Y}" y2="${Y}"/>`;
        g += `<text x="${o.ml - 7}" y="${Y}" text-anchor="end" dy="0.32em">${v.toFixed(Math.min(yt.dec, 4))}</text>`;
      }
      let ax = `<line class="ax" x1="${o.ml}" x2="${o.ml + this.pw}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph}"/>`;
      for (const v of xt.ticks) {
        const X = this.sx(v).toFixed(1);
        ax += `<line class="ax" x1="${X}" x2="${X}" y1="${o.mt + this.ph}" y2="${o.mt + this.ph + 4}"/><text x="${X}" y="${o.mt + this.ph + 17}" text-anchor="middle">${v.toFixed(xt.dec)}</text>`;
      }
      if (o.xlabel) ax += `<text class="lbl" x="${o.ml + this.pw / 2}" y="${o.h - 6}" text-anchor="middle">${o.xlabel}</text>`;
      if (o.ylabel) ax += `<text class="lbl" transform="translate(12 ${o.mt + this.ph / 2}) rotate(-90)" text-anchor="middle">${o.ylabel}</text>`;
      const clip = 'c' + Math.random().toString(36).slice(2, 8);
      return `<svg class="pl" viewBox="0 0 ${o.w} ${o.h}" role="img" aria-label="${esc(o.aria || o.xlabel || 'Figure')}"><defs><clipPath id="${clip}"><rect x="${o.ml}" y="0" width="${this.pw}" height="${o.mt + this.ph}"/></clipPath></defs>${g}<g clip-path="url(#${clip})">${this.back.join('')}${this.mid.join('')}</g>${ax}<g clip-path="url(#${clip})">${this.front.join('')}</g></svg>`;
    }
    into(panel) {
      panel.querySelector('.svg').innerHTML = this.svg();
      panel.querySelector('.legend').innerHTML = this.leg.map(l => `<span><i class="${l.kind} bg-${l.cls}"></i><span>${l.label}</span></span>`).join('');
    }
  }

  // ----- Infobulle partagée -----
  let tip;
  function showTip(e) {
    const t = e.target.closest && e.target.closest('[data-tip]');
    if (!tip) { tip = document.createElement('div'); tip.id = 'tip'; document.body.appendChild(tip); }
    if (!t) { tip.classList.remove('on'); return; }
    tip.textContent = t.getAttribute('data-tip'); tip.classList.add('on');
    const r = tip.getBoundingClientRect();
    tip.style.left = Math.max(6, Math.min(window.innerWidth - r.width - 6, e.clientX + 12)) + 'px';
    tip.style.top = Math.max(6, e.clientY - r.height - 10) + 'px';
  }
  document.addEventListener('pointermove', showTip);
  document.addEventListener('pointerdown', showTip);
  document.addEventListener('scroll', () => tip && tip.classList.remove('on'), true);

  // ----- Simulation interactive -----
  // spec : { controls:[{k,label,desc,min,max,step,val,log,dec}], seg:{k,options:[[val,label]],val},
  //          panels:[[lettre,titre]], button, draw(v, panels, out, el), body(html inséré avant readout) }
  function demo(id, spec) {
    const el = document.getElementById(id); if (!el) return;
    const v = {}; const title = el.dataset.title || '', num = el.dataset.num || '';
    let h = `<div class="demo-head"><span class="tag">Simulation${num ? ' ' + num : ''}</span><h4>${title}</h4></div><div class="controls">`;
    (spec.controls || []).forEach(c => {
      v[c.k] = c.val;
      h += `<div class="ctl"><label for="${id}-${c.k}"><span><b>${c.label}</b>${c.desc ? ' · ' + c.desc : ''}</span><output id="${id}-${c.k}-o"></output></label><input type="range" id="${id}-${c.k}" data-k="${c.k}" ${c.log ? `min="0" max="1000" step="1"` : `min="${c.min}" max="${c.max}" step="${c.step}"`}></div>`;
    });
    if (spec.seg) { v[spec.seg.k] = spec.seg.val; h += `<div class="seg" role="group">${spec.seg.options.map(o => `<button type="button" data-v="${o[0]}" aria-pressed="${o[0] === spec.seg.val}">${o[1]}</button>`).join('')}</div>`; }
    if (spec.button !== false) h += `<button type="button" class="btn" data-go>${spec.button || 'Nouvel échantillonnage'}</button>`;
    h += '</div>';
    if (spec.panels) h += `<div class="panels">${spec.panels.map(p => `<figure class="panel"><figcaption><span><i class="l">${p[0]}</i>${p[1]}</span></figcaption><div class="svg"></div><div class="legend"></div></figure>`).join('')}</div>`;
    if (spec.body) h += spec.body;
    h += '<div class="readout" aria-live="polite"></div>';
    if (spec.note) h += `<p class="demo-note">${spec.note}</p>`;
    el.innerHTML = h; el.classList.add('demo');
    const panels = [...el.querySelectorAll('.panel')], out = el.querySelector('.readout');
    const toSlider = (c, val) => c.log ? Math.round(1000 * Math.log(val / c.min) / Math.log(c.max / c.min)) : val;
    const fromSlider = (c, s) => { if (!c.log) return +s; const x = c.min * Math.pow(c.max / c.min, s / 1000); return Math.max(c.min, Math.min(c.max, Math.round(x / (c.step || 1)) * (c.step || 1))); };
    const show = c => { el.querySelector(`#${id}-${c.k}-o`).textContent = (c.fmt ? c.fmt(v[c.k]) : (c.dec != null ? v[c.k].toFixed(c.dec) : v[c.k])); };
    let pending = false;
    const measure = () => { const pc = el.querySelector('.panels'); if (!pc) return; const cs = getComputedStyle(pc); Plot.wideW = Math.max(300, Math.round(pc.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight))); Plot.baseW = panels[0] ? Math.max(300, Math.round(panels[0].clientWidth)) : Plot.wideW; };
    const redraw = () => { if (pending) return; pending = true; requestAnimationFrame(() => { pending = false; measure(); spec.draw(v, panels, out, el); }); };
    (spec.controls || []).forEach(c => {
      const inp = el.querySelector(`#${id}-${c.k}`); inp.value = toSlider(c, c.val); show(c);
      inp.addEventListener('input', () => { v[c.k] = fromSlider(c, inp.value); show(c); redraw(); });
    });
    el.querySelectorAll('.seg button').forEach(b => b.addEventListener('click', () => {
      const raw = b.dataset.v; v[spec.seg.k] = isNaN(+raw) ? raw : +raw;
      el.querySelectorAll('.seg button').forEach(x => x.setAttribute('aria-pressed', x === b)); redraw();
    }));
    const go = el.querySelector('[data-go]'); if (go) go.addEventListener('click', redraw);
    // Ne calcule qu'à l'approche de l'écran
    if ('IntersectionObserver' in window) {
      const io = new IntersectionObserver(es => { if (es.some(e => e.isIntersecting)) { io.disconnect(); redraw(); } }, { rootMargin: '400px' });
      io.observe(el);
    } else redraw();
    let rt; window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(() => { if (el.querySelector('svg')) redraw(); }, 250); });
    return { redraw, v };
  }

  const stat = (label, value) => `<div class="stat"><div class="l">${label}</div><div class="v">${value}</div></div>`;

  window.Plot = Plot; window.demo = demo; window.fmt = fmt; window.stat = stat;
})();
