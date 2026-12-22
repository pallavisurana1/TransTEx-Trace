const el = id => document.getElementById(id);
const controls = ['query', 'cohort', 'class', 'tissue', 'biotype', 'annotation'];
const genes = new Map();
const traces = new Map();
let rows = [];
let limit = 10;
const tissues = value => (value || '').split(';').map(x => x.trim()).filter(Boolean);
function add(parent, tag, text) {
  const node = document.createElement(tag);
  node.textContent = text;
  parent.append(node);
  return node;
}
function makeTable(parent, headers, label) {
  const wrap = add(parent, 'div', '');
  wrap.className = 'table-scroll';
  wrap.tabIndex = 0;
  wrap.setAttribute('role', 'region');
  wrap.setAttribute('aria-label', label);
  const table = add(wrap, 'table', '');
  const head = add(add(table, 'thead', ''), 'tr', '');
  headers.forEach(label => {add(head, 'th', label).scope = 'col';});
  return add(table, 'tbody', '');
}
function tableRow(body, values) {
  const tr = add(body, 'tr', '');
  values.forEach(value => add(tr, 'td', value || '—'));
  return tr;
}
function options(id, values) {
  const select = el(id);
  const previous = select.value;
  select.length = 1;
  for (const value of [...values].sort()) select.add(new Option(value, value));
  select.value = values.has(previous) ? previous : '';
}
function render() {
  const col = 4 + 2 * el('cohort').selectedIndex;
  const q = el('query').value.trim().toLowerCase();
  const annotation = el('annotation').value;
  let count = 0;
  let shown = 0;
  const fragment = document.createDocumentFragment();
  const body = makeTable(fragment, ['Gene', 'Transcript', 'Class', 'Assigned tissue', 'Biotype', 'Gene ID',
    'Overall class', 'Overall tissue', 'Pooled class', 'Pooled tissue',
    'Female class', 'Female tissue', 'Male class', 'Male tissue',
    'Sibling count', 'Sibling calls in selected cohort', 'Promoter traces'], 'Transcript search results');
  for (const row of rows) {
    const [id, gene, symbol, biotype] = row;
    if (q && ![id, gene, symbol].some(x => x.toLowerCase().includes(q))) continue;
    if (el('class').value && row[col] !== el('class').value) continue;
    if (el('tissue').value && !tissues(row[col+1]).includes(el('tissue').value)) continue;
    if (el('biotype').value && biotype !== el('biotype').value) continue;
    const siblings = genes.get(gene);
    if (annotation === 'trace' && !traces.has(id)) continue;
    if (annotation === 'siblings' && siblings.length < 2) continue;
    if (annotation === 'mixed' && !siblings.some(s => s[col] !== row[col])) continue;
    count++;
    if (shown >= limit) continue;
    shown++;
    const other = siblings.filter(s => s !== row);
    const siblingCalls = other.map(s => [s[0], s[col], s[col+1]].filter(Boolean).join(' · '));
    const locus = p => p.split(':').slice(1).join(':');
    const promoterCalls = (traces.get(id) || []).map(t =>
      `${t.tissue} · ${t.role}: ${t.transcript_id} (${locus(t.promoter)}) ↔ ${t.sibling} (${locus(t.sibling_promoter)})`);
    const tr = tableRow(body, [symbol || gene, id, row[col], row[col+1], biotype, gene,
      ...row.slice(4,12), String(other.length)]);
    for (const values of [siblingCalls, promoterCalls]) {
      const cell = add(tr, 'td', values.length ? '' : '—');
      cell.className = 'annotation-cell';
      for (const value of values) add(cell, 'div', value);
    }
  }
  el('results').replaceChildren(...(count ? [fragment] : []));
  el('status').textContent = `${shown.toLocaleString()} shown of ${count.toLocaleString()} matching transcripts`;
  el('more').hidden = shown >= count;
}
let pending;
for (const id of controls) el(id).addEventListener(id === 'query' ? 'input' : 'change', () => {
  clearTimeout(pending);
  pending = setTimeout(() => {limit = 10; if (rows.length) render();}, 120);
});
el('more').onclick = () => {limit += 10; render();};
el('example').onclick = () => {
  controls.slice(1).forEach(id => {el(id).selectedIndex = 0;});
  el('query').value = 'ENST00000394618.9';
  limit = 10;
  if (rows.length) render();
};
async function fetchFile(name) {
  const response = await fetch(name);
  if (!response.ok) throw Error(name);
  return response;
}
Promise.all([
  fetchFile('catalog.json.gz').then(r => new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).json()),
  fetchFile('traces.json').then(r => r.json())
]).then(([catalog, pairs]) => {
  const biotypes = new Set();
  const tissueNames = new Set();
  for (const row of catalog) {
    if (!genes.has(row[1])) genes.set(row[1], []);
    genes.get(row[1]).push(row);
    if (row[3]) biotypes.add(row[3]);
    for (const i of [5,7,9,11]) tissues(row[i]).forEach(t => tissueNames.add(t));
  }
  for (const pair of pairs) for (const id of new Set([pair.transcript_id,pair.sibling])) {
    if (!traces.has(id)) traces.set(id, []);
    traces.get(id).push(pair);
  }
  rows = catalog;
  options('biotype',biotypes);
  options('tissue',tissueNames);
  render();
}).catch(() => {el('status').textContent = 'Could not load transcripts. Serve the site over HTTP in a current browser.';});
