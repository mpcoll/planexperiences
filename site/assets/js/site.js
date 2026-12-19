/* Navigation, table des matières, thème et rendu des formules. */
(function () {
  'use strict';
  const root = document.documentElement.dataset.root || '.';

  // Liste des cours : ajouter `href` lorsqu'une leçon est publiée.
  const LESSONS = [
    { n: 1, t: 'Introduction et fondements de l’expérience', href: 'cours/01-fondements.html' },
    { n: 2, t: 'Planification de l’expérience' },
    { n: 3, t: 'Modèle linéaire général' },
    { n: 4, t: 'Plans complètement aléatoires I' },
    { n: 5, t: 'Plans complètement aléatoires II' },
    { n: 6, t: 'Plans factoriels à deux facteurs' },
    { n: 7, t: 'Plans factoriels à trois facteurs' },
    { n: 8, t: 'Plans en blocs aléatoires' },
    { n: 9, t: 'Effets fixes et aléatoires' },
    { n: 10, t: 'Plans factoriels à mesures répétées et mixtes' },
    { n: 11, t: 'Analyse de covariance' }
  ];
  window.LESSONS = LESSONS;

  // ----- Thème -----
  const saved = localStorage.getItem('theme');
  if (saved) document.documentElement.dataset.theme = saved;
  function toggleTheme() {
    const cur = document.documentElement.dataset.theme || (matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light');
    const next = cur === 'dark' ? 'light' : 'dark';
    document.documentElement.dataset.theme = next; localStorage.setItem('theme', next);
  }

  document.addEventListener('DOMContentLoaded', () => {
    const here = document.body.dataset.lesson ? +document.body.dataset.lesson : 0;

    // En-tête
    const top = document.createElement('header'); top.className = 'topbar';
    top.innerHTML = `<button class="iconbtn" id="menuBtn" aria-label="Ouvrir le menu">☰</button>
      <a class="brand" href="${root}/index.html"><b>PSY-7000</b><span>Analyse de plans d’expériences</span></a>
      <span class="grow"></span><button class="iconbtn" id="themeBtn" aria-label="Changer le thème clair ou sombre" title="Thème clair / sombre">Thème</button>`;
    document.body.prepend(top);
    top.querySelector('#themeBtn').addEventListener('click', toggleTheme);
    top.querySelector('#menuBtn').addEventListener('click', () => document.body.classList.toggle('menu-open'));

    // Menu des cours
    const side = document.querySelector('.sidebar');
    if (side) {
      side.innerHTML = `<h2>Cours</h2><ol>${LESSONS.map(l => l.href
        ? `<li><a href="${root}/${l.href}"${l.n === here ? ' aria-current="page"' : ''}><span class="num">${l.n}</span>${l.t}</a></li>`
        : `<li><span><span class="num">${l.n}</span>${l.t}<em>à venir</em></span></li>`).join('')}</ol>
        <h2>Le cours</h2><ol><li><a href="${root}/index.html"${here ? '' : ' aria-current="page"'}>Accueil et modalités</a></li></ol>`;
      side.addEventListener('click', e => { if (e.target.closest('a')) document.body.classList.remove('menu-open'); });
    }

    // Table des matières de la page
    const toc = document.querySelector('.toc');
    const heads = [...document.querySelectorAll('main h2[id], main h3[id]')];
    if (toc && heads.length) {
      toc.innerHTML = '<h2>Sur cette page</h2><ul>' + heads.map(h => `<li><a href="#${h.id}" class="${h.tagName === 'H3' ? 'sub' : ''}">${h.dataset.toc || h.textContent.replace(/Hors examen/, '').trim()}</a></li>`).join('') + '</ul>';
      const links = new Map(heads.map(h => [h, toc.querySelector(`a[href="#${h.id}"]`)]));
      const spy = () => {
        let cur = heads[0];
        for (const h of heads) if (h.getBoundingClientRect().top < 120) cur = h;
        links.forEach((a, h) => a.classList.toggle('on', h === cur));
        const on = links.get(cur); if (on && toc.scrollHeight > toc.clientHeight) on.scrollIntoView({ block: 'nearest' });
      };
      document.addEventListener('scroll', spy, { passive: true }); spy();
    }

    // Pagination entre les cours
    const pager = document.querySelector('.pager');
    if (pager && here) {
      const prev = LESSONS.find(l => l.n === here - 1 && l.href), next = LESSONS.find(l => l.n === here + 1);
      pager.innerHTML = (prev ? `<a href="${root}/${prev.href}">← Cours ${prev.n}</a>` : `<a href="${root}/index.html">← Accueil</a>`) +
        (next ? (next.href ? `<a href="${root}/${next.href}">Cours ${next.n} : ${next.t} →</a>` : `<span class="small">Cours ${next.n} : ${next.t} (à venir)</span>`) : '');
    }

    // Formules
    if (window.renderMathInElement) {
      renderMathInElement(document.body, {
        delimiters: [{ left: '$$', right: '$$', display: true }, { left: '\\(', right: '\\)', display: false }],
        throwOnError: false
      });
    }
  });
})();
