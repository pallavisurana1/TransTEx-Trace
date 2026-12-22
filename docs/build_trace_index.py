import csv,json,sys
from pathlib import Path
root=Path(sys.argv[1])
def read(path):
 with (root/path).open() as f:return list(csv.DictReader(f))
pairs=read('results/3_fig2_network_tf/all_tsp/netzoopy/network_candidate_pairs.csv')
keys='gene_id gene_symbol transcript_id sibling promoter sibling_promoter tissue male female group role'.split()
rows=[{k:r[k] for k in keys} for r in pairs]
assert rows and all(r['promoter'] and r['sibling_promoter'] for r in rows)
Path('docs/traces.json').write_text(json.dumps(rows,separators=(',',':')))
