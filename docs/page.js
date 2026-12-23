// Builds the field sections from data.js and wires client-side filtering.
const { fields, total, gradeA, problems } = window.RESULTS;

const escapeAttr = s => String(s ?? '').replace(/&/g, '&amp;').replace(/"/g, '&quot;');

document.getElementById('stats').innerHTML = [
  [total, 'accepted results'], [problems, 'problems'], [gradeA, 'grade A'], [fields.length, 'fields'],
].map(([n, label]) => `<div><dt>${label}</dt><dd>${n}</dd></div>`).join('');

document.getElementById('nav').innerHTML = fields
  .map(f => `<a href="#${f.key}">${f.nav}</a>`).join('');

const card = r => `
  <a class="card" href="${r.url}" data-status="${escapeAttr(r.status)}" data-search="${escapeAttr([r.id, r.title, r.text, r.sub, r.status].join(' ').toLowerCase())}">
    <h3>${r.title}</h3>
    <p>${r.text}</p>
    <div class="meta"><span>${r.id}</span><span>${r.status}</span></div>
  </a>`;

const row = r => `<li class="result-row" data-status="${escapeAttr(r.status)}" data-search="${escapeAttr([r.id, r.text, r.sub, r.status].join(' ').toLowerCase())}"><a href="${r.url}"><span>${r.id}</span><div>${r.text}</div><span>${r.status}</span></a></li>`;

// Results arrive sorted by Physics Commons subfield; a heading opens each one.
const rows = list => list.map((r, i) => (i && list[i - 1].sub === r.sub ? '' : `<li class="sub">${r.sub}</li>`) + row(r)).join('');

document.getElementById('fields').innerHTML = fields.map(f => `
  <section class="field" id="${f.key}" data-shape="${f.key}">
    <h2>${f.name}</h2>
    <p class="count">${f.accepted} accepted${f.gradeA ? `, ${f.gradeA} grade A` : ''}</p>
    <p class="intro">${f.intro}</p>
    <div class="cards">${f.featured.map(card).join('')}</div>
    <details>
      <summary>All ${f.all.length} results</summary>
      <ul class="list">${rows(f.all)}</ul>
    </details>
  </section>`).join('');

const searchInput = document.getElementById('search');
const filterButtons = [...document.querySelectorAll('.filter-btn')];
const matchCount = document.getElementById('match-count');
const fieldSections = [...document.querySelectorAll('#fields .field')];
let activeStatus = 'all';

function applyFilters() {
  const query = searchInput.value.trim().toLowerCase();
  const filtering = query.length > 0 || activeStatus !== 'all';
  let matchedRows = 0;
  let matchedFields = 0;

  for (const section of fieldSections) {
    const cards = [...section.querySelectorAll('.card')];
    const items = [...section.querySelectorAll('.list > li')];
    const details = section.querySelector('details');
    const summary = section.querySelector('summary');

    if (!filtering) {
      section.classList.remove('is-hidden');
      cards.forEach(c => c.classList.remove('is-hidden'));
      items.forEach(li => li.classList.remove('is-hidden'));
      if (details) details.open = false;
      if (summary) summary.textContent = `All ${items.filter(li => li.classList.contains('result-row')).length} results`;
      continue;
    }

    const matchesEl = el => {
      const statusOk = activeStatus === 'all' || el.dataset.status === activeStatus;
      const textOk = !query || (el.dataset.search || '').includes(query);
      return statusOk && textOk;
    };

    let visibleCards = 0;
    for (const c of cards) {
      const show = matchesEl(c);
      c.classList.toggle('is-hidden', !show);
      if (show) visibleCards++;
    }

    let visibleRows = 0;
    let currentSub = null;
    let subHasMatch = false;
    for (const li of items) {
      if (li.classList.contains('sub')) {
        if (currentSub) currentSub.classList.toggle('is-hidden', !subHasMatch);
        currentSub = li;
        subHasMatch = false;
      } else {
        const show = matchesEl(li);
        li.classList.toggle('is-hidden', !show);
        if (show) {
          visibleRows++;
          subHasMatch = true;
        }
      }
    }
    if (currentSub) currentSub.classList.toggle('is-hidden', !subHasMatch);

    const anyMatch = visibleCards > 0 || visibleRows > 0;
    section.classList.toggle('is-hidden', !anyMatch);
    if (details) details.open = visibleRows > 0;
    if (summary) summary.textContent = `${visibleRows} matching result${visibleRows === 1 ? '' : 's'}`;
    if (anyMatch) {
      matchedFields++;
      matchedRows += visibleRows;
    }
  }

  if (matchCount) {
    matchCount.textContent = filtering
      ? `Showing ${matchedRows} matching result${matchedRows === 1 ? '' : 's'} across ${matchedFields} field${matchedFields === 1 ? '' : 's'}`
      : '';
  }
}

if (searchInput) {
  searchInput.addEventListener('input', applyFilters);
}
for (const btn of filterButtons) {
  btn.addEventListener('click', () => {
    activeStatus = btn.dataset.status;
    for (const b of filterButtons) {
      const active = b === btn;
      b.classList.toggle('active', active);
      b.setAttribute('aria-pressed', String(active));
    }
    applyFilters();
  });
}

function renderMath() {
  document.querySelectorAll('.list, #formula').forEach(el => renderMathInElement(el, {
    delimiters: [{ left: '$', right: '$', display: false }], throwOnError: false,
  }));
}
