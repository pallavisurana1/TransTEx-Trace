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
  const body = makeTable(fragment, ['Gene', 'Transcript', 'Class', 'Assigned tissue', 'Biotype', 'Details'], 'Transcript search results');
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
    const tr = tableRow(body, [symbol || gene, id, row[col], row[col+1], biotype]);
    const toggle = add(add(tr, 'td', ''), 'button', 'Expand');
    toggle.type = 'button';
    toggle.className = 'row-toggle';
    const detail = add(body, 'tr', '');
    detail.className = 'detail-row';
    detail.hidden = true;
    detail.id = `details-${shown}`;
    toggle.setAttribute('aria-controls', detail.id);
    toggle.setAttribute('aria-expanded', 'false');
    const card = add(detail, 'td', '');
    card.colSpan = 6;
    toggle.addEventListener('click', () => {
      detail.hidden = !detail.hidden;
      toggle.textContent = detail.hidden ? 'Expand' : 'Collapse';
      toggle.setAttribute('aria-expanded', String(!detail.hidden));
      if (detail.hidden || card.childElementCount) return;
      add(card, 'p', `Gene ID: ${gene}`);
      const calls = makeTable(card, ['Cohort', 'Class', 'Assigned tissue'], 'Cohort classifications');
      ['Overall','Pooled shared','Female','Male'].forEach((name,i) =>
        tableRow(calls, [name,row[4+i*2],row[5+i*2]]));
      const other = siblings.filter(s => s !== row);
      const siblingList = add(card, 'details', '');
      add(siblingList, 'summary', `Sibling isoforms (${other.length})`);
      if (other.length) {
        const list = makeTable(siblingList, ['Transcript','Class','Assigned tissue','Biotype'], 'Sibling isoforms');
        for (const s of other) tableRow(list,[s[0],s[col],s[col+1],s[3]]);
      }
      for (const t of traces.get(id) || []) {
        const locus = p => p.split(':').slice(1).join(':');
        add(card, 'p', `Promoter trace · ${t.tissue} · ${t.role}: ${t.transcript_id} (${locus(t.promoter)}) ↔ ${t.sibling} (${locus(t.sibling_promoter)})`);
      }
    });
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
  if (rows.length) {render(); const match = el('results').querySelector('.row-toggle'); if (match) match.click();}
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
