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
    const card = add(fragment, 'details', '');
    add(card, 'summary', `${symbol || gene} · ${id} · ${row[col] || 'Unassigned'}${row[col+1] ? ' · '+row[col+1] : ''}`);
    card.addEventListener('toggle', () => {
      if (!card.open || card.childElementCount > 1) return;
      add(card, 'p', `${gene} · ${biotype || 'Biotype unavailable'}`);
      const calls = add(card, 'ul', '');
      ['Overall','Pooled shared','Female','Male'].forEach((name,i) => add(calls,'li',`${name}: ${row[4+i*2]} ${row[5+i*2]}`));
      const other = siblings.filter(s => s !== row);
      const siblingList = add(card, 'details', '');
      add(siblingList, 'summary', `Sibling isoforms (${other.length})`);
      const list = add(siblingList, 'ul', '');
      for (const s of other) add(list, 'li', `${s[0]} · ${s[col]} ${s[col+1]}`);
      for (const t of traces.get(id) || []) {
        const locus = p => p.split(':').slice(1).join(':');
        add(card, 'p', `Promoter trace · ${t.tissue} · ${t.role}: ${t.transcript_id} (${locus(t.promoter)}) ↔ ${t.sibling} (${locus(t.sibling_promoter)})`);
      }
    });
  }
  el('results').replaceChildren(fragment);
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
  if (rows.length) {render(); const match = el('results').querySelector('details'); if (match) match.open = true;}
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
