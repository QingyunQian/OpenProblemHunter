// Builds the field sections from data.js with lazy list hydration and quick search.
const { fields, total, gradeA, problems, base = '' } = window.RESULTS;

const esc = s => String(s ?? '').replace(/[&<>"']/g, ch => ({
  '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;',
})[ch]);

const href = u => (/^https?:\/\//.test(u) ? u : base + u);
const fieldByKey = Object.fromEntries(fields.map(f => [f.key, f]));

document.getElementById('stats').innerHTML = [
  [total, 'accepted results'], [problems, 'problems'], [gradeA, 'grade A'], [fields.length, 'fields'],
].map(([n, label]) => `<div><dt>${esc(label)}</dt><dd>${esc(n.toLocaleString('en-US'))}</dd></div>`).join('');

document.getElementById('nav').innerHTML = fields
  .map(f => `<a href="#${esc(f.key)}">${esc(f.nav)}</a>`).join('');

document.getElementById('field-drawer').innerHTML = fields
  .map(f => `<a href="#${esc(f.key)}"><span>${esc(f.nav)}</span><small>${esc(f.accepted)}</small></a>`).join('');

const card = r => `
  <a class="card" href="${esc(href(r.url))}" target="_blank" rel="noopener noreferrer">
    <h3>${esc(r.title)}</h3>
    <p>${esc(r.text)}</p>
    <div class="meta"><span>${esc(r.id)}</span><span>${esc(r.status)}</span></div>
  </a>`;

const row = r => `<li><a href="${esc(href(r.url))}" target="_blank" rel="noopener noreferrer"><span>${esc(r.id)}</span><div>${esc(r.text)}</div><span>${esc(r.status)}</span></a></li>`;

// Results arrive sorted by Physics Commons subfield; a heading opens each one.
const rows = list => list.map((r, i) => (i && list[i - 1].sub === r.sub ? '' : `<li class="sub">${esc(r.sub)}</li>`) + row(r)).join('');

const renderMathOn = el => {
  if (!el || typeof renderMathInElement !== 'function') return;
  renderMathInElement(el, {
    delimiters: [{ left: '$', right: '$', display: false }], throwOnError: false,
  });
};

const fieldsEl = document.getElementById('fields');
fieldsEl.innerHTML = fields.map(f => `
  <section class="field" id="${esc(f.key)}" data-shape="${esc(f.key)}">
    <h2>${esc(f.name)}</h2>
    <p class="count">${esc(f.accepted)} accepted${f.gradeA ? `, ${esc(f.gradeA)} grade A` : ''}</p>
    <p class="intro">${esc(f.intro)}</p>
    <div class="cards">${f.featured.map(card).join('')}</div>
    <details>
      <summary><span class="summary-open">All ${f.all.length} results</span><span class="summary-close">Hide all ${f.all.length} results</span></summary>
      <ul class="list" data-key="${esc(f.key)}"></ul>
      <div class="list-foot"><button type="button" class="collapse-btn">↑ Collapse ${f.all.length} results</button></div>
    </details>
  </section>`).join('');

// Hydrate each long result list and render its KaTeX only when expanded.
const hydrateList = details => {
  const ul = details.querySelector('.list');
  if (!ul || ul.dataset.hydrated === '1') return;
  const f = fieldByKey[ul.dataset.key];
  if (!f) return;
  ul.innerHTML = rows(f.all);
  ul.dataset.hydrated = '1';
  renderMathOn(ul);
};

fieldsEl.querySelectorAll('details').forEach(details => {
  details.addEventListener('toggle', () => {
    if (details.open) hydrateList(details);
  });
});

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

// Compact field menu (shown at <= 1380px) and back-to-top button.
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

// Quick search modal (Cmd/Ctrl+K or '/').
const searchToggle = document.getElementById('search-toggle');
const searchModal = document.getElementById('search-modal');
const searchInput = document.getElementById('search-input');
const searchGradeA = document.getElementById('search-grade-a');
const searchClose = document.getElementById('search-close');
const searchMeta = document.getElementById('search-meta');
const searchResults = document.getElementById('search-results');

let searchIndex = null;
let onlyGradeA = false;
let activeIdx = 0;
let lastFocus = null;
let currentMatches = [];
const SEARCH_CAP = 60;

const normPcNum = s => {
  const m = /^pc-?0*(\d+)$/i.exec(s.trim()) || /^0*(\d+)$/.exec(s.trim());
  return m ? m[1] : null;
};

const getSearchIndex = () => {
  if (searchIndex) return searchIndex;
  searchIndex = [];
  for (const f of fields) {
    for (const r of f.all) {
      const m = /^PC-0*(\d+)/i.exec(r.id);
      searchIndex.push({
        id: r.id,
        idNum: m ? m[1] : '',
        text: r.text,
        status: r.status,
        url: href(r.url),
        sub: r.sub,
        fieldKey: f.key,
        fieldNav: f.nav,
        haystack: `${r.id} ${r.text} ${r.sub} ${f.name} ${f.nav} ${r.status}`.toLowerCase(),
      });
    }
  }
  return searchIndex;
};

const setActiveRow = idx => {
  const items = searchResults.querySelectorAll('.search-row');
  if (!items.length) { activeIdx = 0; return; }
  activeIdx = ((idx % items.length) + items.length) % items.length;
  items.forEach((li, i) => {
    const on = i === activeIdx;
    li.classList.toggle('active', on);
    li.setAttribute('aria-selected', String(on));
    if (on) li.scrollIntoView({ block: 'nearest' });
  });
};

const runSearch = () => {
  const idx = getSearchIndex();
  const q = searchInput.value.trim();
  const tokens = q ? q.toLowerCase().split(/\s+/).filter(Boolean) : [];
  const qPcNum = tokens.length === 1 ? normPcNum(tokens[0]) : null;
  const scored = [];

  for (const e of idx) {
    if (onlyGradeA && e.status !== 'Grade A') continue;
    let score = 0;
    if (!tokens.length) {
      score = e.status === 'Grade A' ? 30 : 10;
    } else {
      let ok = true;
      for (const tok of tokens) {
        const tNum = normPcNum(tok);
        if (e.haystack.includes(tok)) continue;
        if (tNum && e.idNum && e.idNum.includes(tNum)) continue;
        ok = false;
        break;
      }
      if (!ok) continue;
      if (qPcNum && e.idNum) {
        if (e.idNum === qPcNum) score = 100;
        else if (e.idNum.startsWith(qPcNum)) score = 70;
        else score = 40;
      } else {
        score = 20;
      }
      if (e.status === 'Grade A') score += 15;
    }
    scored.push({ e, score });
  }

  if (tokens.length) {
    scored.sort((a, b) => b.score - a.score || (a.e.idNum && b.e.idNum ? Number(a.e.idNum) - Number(b.e.idNum) : a.e.id.localeCompare(b.e.id)));
  }

  currentMatches = scored.slice(0, SEARCH_CAP).map(s => s.e);
  const label = onlyGradeA ? 'Grade A result' : 'result';
  const totalLabel = `${scored.length.toLocaleString('en-US')} ${label}${scored.length === 1 ? '' : 's'}`;
  searchMeta.textContent = scored.length > SEARCH_CAP
    ? `Showing top ${SEARCH_CAP} of ${totalLabel}`
    : `${totalLabel}${q ? ` for “${q}”` : ''}`;

  if (!currentMatches.length) {
    searchResults.innerHTML = `<li class="search-empty">No matching results found.</li>`;
    activeIdx = 0;
    return;
  }

  searchResults.innerHTML = currentMatches.map((e, i) => `
    <li class="search-row${i === 0 ? ' active' : ''}" role="option" aria-selected="${i === 0}">
      <a href="${esc(e.url)}" target="_blank" rel="noopener noreferrer">
        <span class="sr-id">${esc(e.id)}</span>
        <div class="sr-body">${esc(e.text)}<span class="sr-sub">${esc(e.fieldNav)} · ${esc(e.sub)}</span></div>
        <span class="sr-st">${esc(e.status)}</span>
      </a>
    </li>`).join('');
  activeIdx = 0;
  renderMathOn(searchResults);
};

const setSearchOpen = open => {
  if (open) {
    lastFocus = document.activeElement;
    if (!fieldDrawer.hidden) setMenuOpen(false);
    if (!shareMenu.hidden) setShareOpen(false);
    searchModal.hidden = false;
    searchToggle.setAttribute('aria-expanded', 'true');
    runSearch();
    searchInput.focus();
    searchInput.select();
  } else {
    searchModal.hidden = true;
    searchToggle.setAttribute('aria-expanded', 'false');
    if (lastFocus && typeof lastFocus.focus === 'function') lastFocus.focus();
  }
};

searchToggle.addEventListener('click', () => setSearchOpen(true));
searchClose.addEventListener('click', () => setSearchOpen(false));
searchModal.addEventListener('click', e => {
  if (e.target === searchModal) setSearchOpen(false);
});
searchInput.addEventListener('input', runSearch);
searchGradeA.addEventListener('click', () => {
  onlyGradeA = !onlyGradeA;
  searchGradeA.setAttribute('aria-pressed', String(onlyGradeA));
  runSearch();
  searchInput.focus();
});
searchInput.addEventListener('keydown', e => {
  if (e.key === 'ArrowDown') {
    e.preventDefault();
    setActiveRow(activeIdx + 1);
  } else if (e.key === 'ArrowUp') {
    e.preventDefault();
    setActiveRow(activeIdx - 1);
  } else if (e.key === 'Enter' && currentMatches[activeIdx]) {
    e.preventDefault();
    const link = searchResults.querySelectorAll('.search-row a')[activeIdx];
    if (link) link.click();
  }
});
searchResults.addEventListener('mousemove', e => {
  const li = e.target.closest('.search-row');
  if (!li) return;
  const i = [...searchResults.children].indexOf(li);
  if (i >= 0 && i !== activeIdx) {
    searchResults.querySelectorAll('.search-row').forEach((el, k) => {
      el.classList.toggle('active', k === i);
      el.setAttribute('aria-selected', String(k === i));
    });
    activeIdx = i;
  }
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
  if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k') {
    e.preventDefault();
    setSearchOpen(searchModal.hidden);
    return;
  }
  if (e.key === '/' && searchModal.hidden && !e.metaKey && !e.ctrlKey && !e.altKey) {
    const tag = (document.activeElement && document.activeElement.tagName) || '';
    if (tag !== 'INPUT' && tag !== 'TEXTAREA' && tag !== 'SELECT' && !(document.activeElement && document.activeElement.isContentEditable)) {
      e.preventDefault();
      setSearchOpen(true);
      return;
    }
  }
  if (e.key === 'Escape') {
    if (!searchModal.hidden) {
      setSearchOpen(false);
    } else if (!fieldDrawer.hidden) {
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
  document.querySelectorAll('.cards, .formula, details[open] .list[data-hydrated="1"]').forEach(renderMathOn);
  if (!searchModal.hidden) renderMathOn(searchResults);
}
renderMath();
