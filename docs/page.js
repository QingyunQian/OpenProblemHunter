// Builds the field sections from data.js.
const { fields, total, gradeA, problems } = window.RESULTS;

document.getElementById('stats').innerHTML = [
  [total, 'accepted results'], [problems, 'problems'], [gradeA, 'grade A'], [fields.length, 'fields'],
].map(([n, label]) => `<div><dt>${label}</dt><dd>${n}</dd></div>`).join('');

document.getElementById('nav').innerHTML = fields
  .map(f => `<a href="#${f.key}">${f.nav}</a>`).join('');

document.getElementById('field-drawer').innerHTML = fields
  .map(f => `<a href="#${f.key}"><span>${f.nav}</span><small>${f.accepted}</small></a>`).join('');

const card = r => `
  <a class="card" href="${r.url}" target="_blank" rel="noopener noreferrer">
    <h3>${r.title}</h3>
    <p>${r.text}</p>
    <div class="meta"><span>${r.id}</span><span>${r.status}</span></div>
  </a>`;

const row = r => `<li><a href="${r.url}" target="_blank" rel="noopener noreferrer"><span>${r.id}</span><div>${r.text}</div><span>${r.status}</span></a></li>`;

// Results arrive sorted by Physics Commons subfield; a heading opens each one.
const rows = list => list.map((r, i) => (i && list[i - 1].sub === r.sub ? '' : `<li class="sub">${r.sub}</li>`) + row(r)).join('');

const fieldsEl = document.getElementById('fields');
fieldsEl.innerHTML = fields.map(f => `
  <section class="field" id="${f.key}" data-shape="${f.key}">
    <h2>${f.name}</h2>
    <p class="count">${f.accepted} accepted${f.gradeA ? `, ${f.gradeA} grade A` : ''}</p>
    <p class="intro">${f.intro}</p>
    <div class="cards">${f.featured.map(card).join('')}</div>
    <details>
      <summary><span class="summary-open">All ${f.all.length} results</span><span class="summary-close">Hide all ${f.all.length} results</span></summary>
      <ul class="list">${rows(f.all)}</ul>
      <div class="list-foot"><button type="button" class="collapse-btn">↑ Collapse ${f.all.length} results</button></div>
    </details>
  </section>`).join('');

const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)');

// Bottom collapse button for long result lists.
fieldsEl.addEventListener('click', e => {
  const btn = e.target.closest('.collapse-btn');
  if (!btn) return;
  const details = btn.closest('details');
  if (!details) return;
  const summary = details.querySelector('summary');
  details.open = false;
  if (summary) {
    const rect = summary.getBoundingClientRect();
    if (rect.top < 88 || rect.bottom > innerHeight) {
      summary.scrollIntoView({
        block: 'center',
        behavior: reducedMotion.matches ? 'auto' : 'smooth',
      });
    }
    summary.focus({ preventScroll: true });
  }
});

// Compact field menu (shown at <= 1240px) and back-to-top button.
const menuToggle = document.getElementById('menu-toggle');
const menuLabel = menuToggle.querySelector('.menu-label');
const fieldDrawer = document.getElementById('field-drawer');
const backToTop = document.getElementById('back-to-top');
const navByKey = Object.fromEntries(fields.map(f => [f.key, f.nav]));
const navLinks = [...document.querySelectorAll('#nav a, #field-drawer a')];
const shapeSections = [...document.querySelectorAll('[data-shape]')];

const setMenuOpen = open => {
  fieldDrawer.hidden = !open;
  menuToggle.setAttribute('aria-expanded', String(open));
};

menuToggle.addEventListener('click', e => {
  e.stopPropagation();
  setMenuOpen(fieldDrawer.hidden);
});

fieldDrawer.addEventListener('click', e => {
  if (e.target.closest('a')) setMenuOpen(false);
});

document.addEventListener('click', e => {
  if (!fieldDrawer.hidden && !e.target.closest('.field-menu')) setMenuOpen(false);
});

document.addEventListener('keydown', e => {
  if (e.key === 'Escape' && !fieldDrawer.hidden) {
    setMenuOpen(false);
    menuToggle.focus();
  }
});

backToTop.addEventListener('click', () => {
  scrollTo({ top: 0, behavior: reducedMotion.matches ? 'auto' : 'smooth' });
});

function syncChrome() {
  const showTop = scrollY > innerHeight * 0.6;
  backToTop.hidden = !showTop;
  backToTop.classList.toggle('show', showTop);

  let active = 'wave';
  for (const s of shapeSections) {
    if (s.getBoundingClientRect().top < innerHeight * 0.55) active = s.dataset.shape;
  }
  navLinks.forEach(a => a.classList.toggle('on', a.hash === '#' + active));
  menuLabel.textContent = navByKey[active] || 'Fields';
}

addEventListener('scroll', syncChrome, { passive: true });
addEventListener('resize', syncChrome, { passive: true });
syncChrome();

function renderMath() {
  document.querySelectorAll('.list, .formula').forEach(el => renderMathInElement(el, {
    delimiters: [{ left: '$', right: '$', display: false }], throwOnError: false,
  }));
}
