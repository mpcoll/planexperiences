/* Mode présentation : transforme une page de cours en diaporama plein écran.
   Les éléments de la page sont déplacés (pas copiés) dans les diapositives,
   pour que les simulations restent interactives, puis remis en place à la sortie.
   Chargé automatiquement par site.js sur les pages de cours. */
(function () {
  'use strict';

  let deck = null, slides = [], cur = 0, moved = [];

  const isHeading = n => /^H[23]$/.test(n.tagName) || n.classList.contains('part');
  const isSolo = n => n.classList.contains('wide') || n.classList.contains('demo') || n.classList.contains('exo') || n.classList.contains('video');
  const skip = n => n.nodeType !== 1 || n.matches('script, style, .pager, footer.site, hr');

  // Liste à plat des blocs de contenu, dans l'ordre de la page
  function blocks() {
    const out = [];
    for (const c of document.querySelector('main').children) {
      if (c.classList.contains('prose')) { for (const k of c.children) if (!skip(k)) out.push(k); }
      else if (!skip(c)) out.push(c);
    }
    return out;
  }

  // Regroupe les blocs en diapositives
  function group(list) {
    const g = []; let s = null, closed = false, title = '';
    const open = kind => { s = { nodes: [], kind, title }; g.push(s); closed = false; };
    list.forEach((n, i) => {
      const prev = list[i - 1];
      if (n.tagName === 'H2' || n.tagName === 'H3') title = n.dataset.toc || n.textContent.replace('Hors examen', '').trim();
      if (!s) open('title');
      if (isSolo(n)) { open('solo'); s.nodes.push(n); closed = true; return; }
      if (isHeading(n)) { if (!(n.tagName === 'H2' && prev && prev.classList.contains('part') && !closed)) open(n.tagName === 'H3' ? 'sub' : 'section'); }
      else if (closed) open('cont');
      s.nodes.push(n);
    });
    return g.filter(x => x.nodes.length);
  }

  function build() {
    deck = document.createElement('div');
    deck.className = 'deck'; deck.setAttribute('role', 'dialog'); deck.setAttribute('aria-label', 'Mode présentation');
    deck.innerHTML = `<div class="deck-stage"></div>
      <div class="deck-bar">
        <button type="button" class="deck-btn" data-a="prev" aria-label="Diapositive précédente">←</button>
        <span class="deck-count" aria-live="polite"></span>
        <button type="button" class="deck-btn" data-a="next" aria-label="Diapositive suivante">→</button>
        <span class="deck-title"></span>
        <button type="button" class="deck-btn" data-a="full" title="Plein écran (F)">Plein écran</button>
        <button type="button" class="deck-btn" data-a="exit" title="Quitter (Échap)">Quitter</button>
      </div><div class="deck-progress"><i></i></div>`;
    document.body.appendChild(deck);
    const stage = deck.querySelector('.deck-stage');
    slides = group(blocks()).map(s => {
      const el = document.createElement('section'); el.className = 'slide slide-' + s.kind;
      const inner = document.createElement('div'); inner.className = 'slide-inner';
      if (s.kind === 'cont' && s.title && !(s.nodes[0] && isHeading(s.nodes[0]))) { const h = document.createElement('p'); h.className = 'slide-label'; h.textContent = s.title + ' (suite)'; inner.appendChild(h); }
      for (const n of s.nodes) { const ph = document.createComment('p'); n.parentNode.insertBefore(ph, n); moved.push([n, ph]); inner.appendChild(n); }
      el.appendChild(inner); stage.appendChild(el);
      return { el, title: s.title, kind: s.kind };
    });
    // Coupe en deux les diapositives trop longues pour l'écran
    for (let i = 0; i < slides.length; i++) {
      const sl = slides[i], inner = sl.el.querySelector('.slide-inner');
      if (sl.kind === 'solo') continue;
      sl.el.classList.add('on'); inner.style.setProperty('--fs', 0.86);
      const extra = [];
      while (sl.el.scrollHeight > sl.el.clientHeight + 2 && inner.children.length > 2) extra.unshift(inner.lastElementChild), extra[0].remove();
      sl.el.classList.remove('on'); inner.style.removeProperty('--fs');
      if (extra.length) {
        const el = document.createElement('section'); el.className = 'slide slide-cont';
        const ni = document.createElement('div'); ni.className = 'slide-inner';
        const h = document.createElement('p'); h.className = 'slide-label'; h.textContent = (sl.title || '') + ' (suite)'; ni.appendChild(h);
        extra.forEach(n => ni.appendChild(n)); el.appendChild(ni); sl.el.after(el);
        slides.splice(i + 1, 0, { el, title: sl.title, kind: 'cont' });
      }
    }
    // Les flèches des schémas SVG doivent rester accessibles quand leur diapositive d'origine est masquée
    const defs = [...document.querySelectorAll('.deck svg marker[id]')];
    if (defs.length) {
      const g = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
      g.setAttribute('width', 0); g.setAttribute('height', 0); g.setAttribute('aria-hidden', 'true'); g.style.position = 'absolute';
      const d = document.createElementNS('http://www.w3.org/2000/svg', 'defs');
      defs.forEach(m => d.appendChild(m.cloneNode(true))); g.appendChild(d); deck.prepend(g);
    }
    deck.addEventListener('click', e => {
      const a = e.target.closest('[data-a]'); if (!a) return;
      ({ prev: () => go(cur - 1), next: () => go(cur + 1), exit, full: fullscreen })[a.dataset.a]();
    });
  }

  // Réduit la taille du texte jusqu'à ce que la diapositive tienne à l'écran
  function fit(el) {
    const inner = el.querySelector('.slide-inner');
    if (el.classList.contains('slide-solo')) { // simulations : mise à l'échelle globale
      let z = 1; inner.style.zoom = 1;
      for (let k = 0; k < 8 && el.scrollHeight > el.clientHeight + 1 && z > 0.5; k++) {
        z = Math.max(0.5, z * (el.clientHeight - 6) / el.scrollHeight); inner.style.zoom = z.toFixed(3);
      }
      // Trop grand pour tenir lisiblement : on garde une taille lisible et la diapositive défile
      if (z < 0.6 && el.scrollHeight > el.clientHeight + 1) inner.style.zoom = 0.7;
      return;
    }
    let f = 1; inner.style.setProperty('--fs', f);
    while (el.scrollHeight > el.clientHeight + 2 && f > 0.62) { f -= 0.04; inner.style.setProperty('--fs', f.toFixed(2)); }
  }

  function go(i) {
    i = Math.max(0, Math.min(slides.length - 1, i));
    slides.forEach((s, k) => s.el.classList.toggle('on', k === i));
    cur = i;
    const s = slides[i];
    s.el.scrollTop = 0; fit(s.el);
    deck.querySelector('.deck-count').textContent = `${i + 1} / ${slides.length}`;
    deck.querySelector('.deck-title').textContent = s.title || '';
    deck.querySelector('.deck-progress i').style.width = (100 * (i + 1) / slides.length) + '%';
    history.replaceState(null, '', '#diapo-' + (i + 1));
    // Les graphiques se redessinent à la largeur de la diapositive
    window.dispatchEvent(new Event('resize'));
    setTimeout(() => fit(s.el), 350);
    // Les simulations se dessinent parfois après coup : on réajuste si le contenu déborde
    setTimeout(() => { if (cur === i && s.el.scrollHeight > s.el.clientHeight + 2) fit(s.el); }, 900);
    if (window.ResizeObserver) {
      if (ro) ro.disconnect();
      let t; ro = new ResizeObserver(() => { clearTimeout(t); t = setTimeout(() => {
        const inn = s.el.querySelector('.slide-inner');
        const atFloor = (+inn.style.zoom || 1) <= 0.7 || (+inn.style.getPropertyValue('--fs') || 1) <= 0.62;
        if (cur === i && !atFloor && s.el.scrollHeight > s.el.clientHeight + 2) fit(s.el);
      }, 120); });
      ro.observe(s.el.querySelector('.slide-inner'));
    }
  }
  let ro = null;

  function onHash() { const m = /^#diapo-(\d+)$/.exec(location.hash); if (m && +m[1] - 1 !== cur) go(+m[1] - 1); }

  function fullscreen() {
    if (document.fullscreenElement) document.exitFullscreen();
    else if (deck.requestFullscreen) deck.requestFullscreen().catch(() => {});
  }

  function key(e) {
    if (!deck) return;
    const t = document.activeElement, typing = t && (t.tagName === 'INPUT' || t.tagName === 'TEXTAREA' || t.tagName === 'SELECT');
    if (e.key === 'Escape') { if (!document.fullscreenElement) exit(); return; }
    if (typing) return;
    const onBtn = t && (t.tagName === 'BUTTON' || t.tagName === 'SUMMARY');
    const map = { ArrowRight: 1, ArrowDown: 1, PageDown: 1, ArrowLeft: -1, ArrowUp: -1, PageUp: -1 };
    if (e.key in map) { e.preventDefault(); go(cur + map[e.key]); }
    else if (e.key === ' ' && !onBtn) { e.preventDefault(); go(cur + (e.shiftKey ? -1 : 1)); }
    else if (e.key === 'Home') go(0);
    else if (e.key === 'End') go(slides.length - 1);
    else if (e.key === 'f' || e.key === 'F') fullscreen();
  }

  function enter() {
    if (deck) return;
    const heads = [...document.querySelectorAll('main h2[id], main h3[id]')]; let h = null;
    for (const x of heads) if (x.getBoundingClientRect().top < 140) h = x;
    build();
    const m = /^#diapo-(\d+)$/.exec(location.hash);
    const start = m ? +m[1] - 1 : (h ? Math.max(0, slides.findIndex(s => s.el.contains(h))) : 0);
    document.documentElement.classList.add('presenting');
    document.addEventListener('keydown', key);
    window.addEventListener('hashchange', onHash);
    go(start);
  }

  function exit() {
    if (!deck) return;
    if (ro) { ro.disconnect(); ro = null; }
    let anchor = null;
    for (let k = cur; k >= 0 && !anchor; k--) { const hs = slides[k].el.querySelectorAll('h2[id], h3[id]'); if (hs.length) anchor = hs[hs.length - 1]; }
    if (document.fullscreenElement) document.exitFullscreen();
    for (const [n, ph] of moved) { ph.parentNode.insertBefore(n, ph); ph.remove(); }
    moved = []; deck.remove(); deck = null; slides = [];
    document.documentElement.classList.remove('presenting');
    document.removeEventListener('keydown', key);
    window.removeEventListener('hashchange', onHash);
    history.replaceState(null, '', anchor ? '#' + anchor.id : location.pathname);
    window.dispatchEvent(new Event('resize'));
    if (anchor) anchor.scrollIntoView({ block: 'start' });
  }

  window.Present = { enter, exit };
  if (/^#diapo-\d+$/.test(location.hash) || new URLSearchParams(location.search).has('presentation')) {
    if (document.readyState === 'complete') setTimeout(enter, 50); else window.addEventListener('load', () => setTimeout(enter, 50));
  }
})();
