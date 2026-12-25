// Builds the field sections from data.js.
const { fields, total, gradeA, problems } = window.RESULTS;

const esc = s => String(s ?? '').replace(/[&<>"']/g, ch => ({
  '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;',
})[ch]);

const badgeClass = status => status === 'Grade A' ? 'badge grade-a'
  : status === 'Grade B' ? 'badge grade-b'
  : status === 'Grade C' ? 'badge grade-c'
  : 'badge grade-acc';

document.getElementById('stats').innerHTML = [
  [total, 'accepted results'], [problems, 'problems'], [gradeA, 'grade A'], [fields.length, 'fields'],
].map(([n, label]) => `<div><dt>${esc(label)}</dt><dd>${esc(n)}</dd></div>`).join('');

document.getElementById('nav').innerHTML = fields
  .map(f => `<a href="#${esc(f.key)}">${esc(f.nav)}</a>`).join('');

document.getElementById('field-drawer').innerHTML = fields
  .map(f => `<a href="#${esc(f.key)}"><span>${esc(f.nav)}</span><small>${esc(f.accepted)}</small></a>`).join('');

const card = r => `
  <a class="card" href="${esc(r.url)}" target="_blank" rel="noopener noreferrer">
    <h3>${esc(r.title)}</h3>
    <p>${esc(r.text)}</p>
    <div class="meta"><span>${esc(r.id)}</span><span class="${badgeClass(r.status)}">${esc(r.status)}</span></div>
  </a>`;

const row = r => `<li><a href="${esc(r.url)}" target="_blank" rel="noopener noreferrer"><span>${esc(r.id)}</span><div>${esc(r.text)}</div><span class="${badgeClass(r.status)}">${esc(r.status)}</span></a></li>`;

// Results arrive sorted by Physics Commons subfield; a heading opens each one.
const rows = list => list.map((r, i) => (i && list[i - 1].sub === r.sub ? '' : `<li class="sub">${esc(r.sub)}</li>`) + row(r)).join('');

const fieldsEl = document.getElementById('fields');
fieldsEl.innerHTML = fields.map(f => `
  <section class="field" id="${esc(f.key)}" data-shape="${esc(f.key)}">
    <h2>${esc(f.name)}</h2>
    <p class="count">${esc(f.accepted)} accepted${f.gradeA ? `, ${esc(f.gradeA)} grade A` : ''}</p>
    <p class="intro">${esc(f.intro)}</p>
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
  if (open) setShareOpen(false);
};

// Homepage share menu.
const shareToggle = document.getElementById('share-toggle');
const shareMenu = document.getElementById('share-menu');
const shareCopy = document.getElementById('share-copy');
const shareNative = document.getElementById('share-native');
const shareUrl = 'https://qingyunqian.github.io/OpenProblemHunter/';
const shareText = `OpenProblemHunter — ${total.toLocaleString()} accepted results (${gradeA} Grade A) across ${problems.toLocaleString()} open physics problems on OpenRSI Physics Commons.`;

document.getElementById('share-x').href =
  `https://twitter.com/intent/tweet?text=${encodeURIComponent(shareText)}&url=${encodeURIComponent(shareUrl)}`;
document.getElementById('share-linkedin').href =
  `https://www.linkedin.com/sharing/share-offsite/?url=${encodeURIComponent(shareUrl)}`;
document.getElementById('share-email').href =
  `mailto:?subject=${encodeURIComponent('OpenProblemHunter')}&body=${encodeURIComponent(shareText + '\n\n' + shareUrl)}`;

const setShareOpen = open => {
  shareMenu.hidden = !open;
  shareToggle.setAttribute('aria-expanded', String(open));
  if (open && !fieldDrawer.hidden) {
    fieldDrawer.hidden = true;
    menuToggle.setAttribute('aria-expanded', 'false');
  }
};

if (typeof navigator.share === 'function') {
  shareNative.hidden = false;
  shareNative.addEventListener('click', () => {
    setShareOpen(false);
    navigator.share({ title: 'OpenProblemHunter', text: shareText, url: shareUrl }).catch(() => {});
  });
}

shareToggle.addEventListener('click', e => {
  e.stopPropagation();
  setShareOpen(shareMenu.hidden);
});

shareMenu.addEventListener('click', e => {
  if (e.target.closest('a')) setShareOpen(false);
});

let copyResetTimer;
shareCopy.addEventListener('click', async () => {
  let ok = false;
  try {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      await navigator.clipboard.writeText(shareUrl);
      ok = true;
    }
  } catch {
    ok = false;
  }
  if (!ok) {
    const ta = document.createElement('textarea');
    ta.value = shareUrl;
    ta.style.position = 'fixed';
    ta.style.opacity = '0';
    document.body.appendChild(ta);
    ta.select();
    try { ok = document.execCommand('copy'); } catch { ok = false; }
    ta.remove();
  }
  shareCopy.textContent = ok ? '✓ Link copied' : shareUrl;
  shareCopy.classList.toggle('copied', ok);
  clearTimeout(copyResetTimer);
  copyResetTimer = setTimeout(() => {
    shareCopy.textContent = 'Copy link';
    shareCopy.classList.remove('copied');
  }, 1800);
});

menuToggle.addEventListener('click', e => {
  e.stopPropagation();
  setMenuOpen(fieldDrawer.hidden);
});

fieldDrawer.addEventListener('click', e => {
  if (e.target.closest('a')) setMenuOpen(false);
});

document.addEventListener('click', e => {
  if (!fieldDrawer.hidden && !e.target.closest('.field-menu')) setMenuOpen(false);
  if (!shareMenu.hidden && !e.target.closest('.share-wrap')) setShareOpen(false);
});

document.addEventListener('keydown', e => {
  if (e.key === 'Escape') {
    if (!fieldDrawer.hidden) {
      setMenuOpen(false);
      menuToggle.focus();
    } else if (!shareMenu.hidden) {
      setShareOpen(false);
      shareToggle.focus();
    }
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
  if (typeof renderMathInElement !== 'function') return;
  document.querySelectorAll('.cards, .list, .formula').forEach(el => renderMathInElement(el, {
    delimiters: [{ left: '$', right: '$', display: false }], throwOnError: false,
  }));
}
