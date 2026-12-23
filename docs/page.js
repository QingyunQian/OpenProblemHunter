// Builds the field sections from data.js.
const { fields, total, gradeA, problems } = window.RESULTS;

document.getElementById('stats').innerHTML = [
  [total, 'accepted results'], [problems, 'problems'], [gradeA, 'grade A'], [fields.length, 'fields'],
].map(([n, label]) => `<div><dt>${label}</dt><dd>${n}</dd></div>`).join('');

document.getElementById('nav').innerHTML = fields
  .map(f => `<a href="#${f.key}">${f.nav}</a>`).join('');

const card = r => `
  <a class="card" href="${r.url}">
    <h3>${r.title}</h3>
    <p>${r.text}</p>
    <div class="meta"><span>${r.id}</span><span>${r.status}</span></div>
  </a>`;

const row = r => `<li><a href="${r.url}"><span>${r.id}</span><div>${r.text}</div><span>${r.status}</span></a></li>`;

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

function renderMath() {
  document.querySelectorAll('.list, .formula').forEach(el => renderMathInElement(el, {
    delimiters: [{ left: '$', right: '$', display: false }], throwOnError: false,
  }));
}
