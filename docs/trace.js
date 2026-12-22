const query = document.querySelector('#query');
const results = document.querySelector('#results');
const status = document.querySelector('#status');
const more = document.querySelector('#more');
let traces = [];
let limit = 20;
let ready = false;

function render() {
  if (!ready) return;
  const term = query.value.trim().toLowerCase();
  const matches = traces.filter(row =>
    [row.gene_symbol, row.gene_id, row.transcript_id, row.sibling]
      .some(value => value.toLowerCase().includes(term))
  );
  results.replaceChildren();
  status.textContent = matches.length
    ? `Showing ${Math.min(limit, matches.length)} of ${matches.length} pairs`
    : 'No matching network pair. Try a gene symbol or a stable ENST.';
  more.hidden = matches.length <= limit;
  for (const row of matches.slice(0, limit)) {
    const card = document.createElement('article');
    const title = document.createElement('h3');
    title.textContent = `${row.gene_symbol} · ${row.tissue}`;
    card.append(title);
    for (const value of [
      `Focal transcript ${row.transcript_id} · Male ${row.male} · Female ${row.female}`,
      `Sibling ${row.sibling} · ${row.group} · ${row.role}`,
      `Annotated starts: ${row.promoter.split(':').slice(1).join(':')} and ${row.sibling_promoter.split(':').slice(1).join(':')}`
    ]) {
      const line = document.createElement('p');
      line.textContent = value;
      card.append(line);
    }
    results.append(card);
  }
}
query.addEventListener('input', () => { limit = 20; render(); });
more.addEventListener('click', () => { limit += 20; render(); });
document.querySelector('#example').addEventListener('click', () => {
  query.value = 'ENST00000394618.9';
  limit = 20;
  render();
  query.focus();
});
fetch('traces.json').then(response => {
  if (!response.ok) throw new Error('Trace data unavailable');
  return response.json();
}).then(data => {
  traces = data;
  ready = true;
  render();
}).catch(() => { status.textContent = 'Trace data could not load. Open the site over HTTP or GitHub Pages.'; });
