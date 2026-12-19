/* Navigation, table des matières, thème et rendu des formules. */
(function () {
  'use strict';
  const root = document.documentElement.dataset.root || '.';

  // Liste des cours : ajouter `href` lorsqu'une leçon est publiée.
  const LESSONS = [
    { n: 1, t: 'Introduction et fondements de l’expérience', href: 'cours/01-fondements.html' },
    { n: 2, t: 'Planification de l’expérience', href: 'cours/02-planification.html' },
    { n: 3, t: 'Modèle linéaire général', href: 'cours/03-modele-lineaire-general.html' },
    { n: 4, t: 'Plans complètement aléatoires I', href: 'cours/04-plans-aleatoires-1.html' },
    { n: 5, t: 'Plans complètement aléatoires II', href: 'cours/05-plans-aleatoires-2.html' },
    { n: 6, t: 'Plans factoriels I : deux facteurs', href: 'cours/06-factoriel-2-facteurs.html' },
    { n: 7, t: 'Plans factoriels II : effets simples et trois facteurs', href: 'cours/07-factoriel-3-facteurs.html' },
    { n: 8, t: 'Plans en blocs aléatoires', href: 'cours/08-blocs-aleatoires.html' },
    { n: 9, t: 'Effets aléatoires et mesures répétées', href: 'cours/09-effets-fixes-aleatoires.html' },
    { n: 10, t: 'Plans factoriels à mesures répétées et mixtes', href: 'cours/10-mesures-repetees-mixtes.html' },
    { n: 11, t: 'Analyse de la covariance', href: 'cours/11-ancova.html' }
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
      <span class="grow"></span>${here ? '<button class="iconbtn" id="presentBtn" title="Mode présentation (diaporama)">Présenter</button>' : ''}<button class="iconbtn" id="themeBtn" aria-label="Changer le thème clair ou sombre" title="Thème clair / sombre">Thème</button>`;
    document.body.prepend(top);
    top.querySelector('#themeBtn').addEventListener('click', toggleTheme);
    if (here) {
      const sc = document.createElement('script'); sc.src = root + '/assets/js/present.js'; document.body.appendChild(sc);
      top.querySelector('#presentBtn').addEventListener('click', () => window.Present && Present.enter());
    }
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
        if (cur === last) return;
        last = cur;
        links.forEach((a, h) => a.classList.toggle('on', h === cur));
        const on = links.get(cur);
        if (on && toc.scrollHeight > toc.clientHeight) {
          // Ne fait défiler que la table elle-même (scrollIntoView perturberait le défilement de la page)
          const r = on.getBoundingClientRect(), tr = toc.getBoundingClientRect();
          const t = r.top - tr.top + toc.scrollTop, b = t + r.height;
          if (t < toc.scrollTop) toc.scrollTop = t - 8;
          else if (b > toc.scrollTop + toc.clientHeight) toc.scrollTop = b - toc.clientHeight + 8;
        }
      };
      let last = null, ticking = false;
      document.addEventListener('scroll', () => { if (!ticking) { ticking = true; requestAnimationFrame(() => { ticking = false; spy(); }); } }, { passive: true });
      spy();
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

  // Bouton « Copier » sur les blocs de code SPSS et R
  document.querySelectorAll('.code-sol pre').forEach(pre => {
    const b = document.createElement('button'); b.type = 'button'; b.className = 'copy'; b.textContent = 'Copier';
    b.addEventListener('click', () => {
      navigator.clipboard.writeText(pre.innerText.replace(/\n$/, '')).then(() => { b.textContent = 'Copié'; setTimeout(() => b.textContent = 'Copier', 1500); });
    });
    pre.parentElement.appendChild(b);
  });
})();
