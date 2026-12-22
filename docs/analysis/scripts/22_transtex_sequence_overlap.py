"""Find exact 75-nt windows shared with annotated transcripts, not read alignments."""
import csv
import gzip
import sys
from collections import defaultdict

fasta, pairs_file, output = sys.argv[1:]
with open(pairs_file) as handle:
    ids = {
        identifier
        for row in csv.DictReader(handle)
        if row["gene_symbol"] in ("NLGN4Y", "XIST")
        and row["reciprocal_supported"] == row["rank_reversal"] == "TRUE"
        for identifier in (row["anchor"], row["sibling"])
    }

def records():
    with gzip.open(fasta, "rb") as handle:
        header, seq = None, bytearray()
        for line in handle:
            if line.startswith(b">"):
                if header:
                    yield header, bytes(seq).upper()
                header, seq = line[1:].strip().decode().split("|"), bytearray()
            else:
                seq.extend(line.strip())
        if header:
            yield header, bytes(seq).upper()

k = 75
query = {h[0]:(h,seq) for h,seq in records() if h[0] in ids}
assert set(query) == ids, ids-set(query)
lookup = defaultdict(list)
words_by_query = {}
for tid,(h,seq) in query.items():
    windows = {seq[i:i+k] for i in range(len(seq)-k+1)}
    words_by_query[tid] = windows
    for word in windows:
        lookup[word].append(tid)

same_gene = defaultdict(set)
other_gene = defaultdict(set)
overlap = defaultdict(set)
for h,seq in records():
    for i in range(len(seq)-k+1):
        word = seq[i:i+k]
        for tid in lookup.get(word, ()):
            if h[0] == tid:
                continue
            if h[1] == query[tid][0][1]:
                same_gene[tid].add(word)
            else:
                other_gene[tid].add(word)
                overlap[tid,h[5]].add(word)

with open(output,"w",newline="") as handle:
    out = csv.writer(handle)
    out.writerow(["transcript_id","gene","window_length","distinct_windows",
                  "shared_with_sibling","shared_with_other_gene","other_gene_window_counts"])
    for tid in sorted(ids):
        matches = [(g,len(w)) for (t,g),w in overlap.items() if t == tid]
        matches.sort(key=lambda x:(-x[1],x[0]))
        out.writerow([tid,query[tid][0][5],k,len(words_by_query[tid]),len(same_gene[tid]),
                      len(other_gene[tid]),";".join(f"{g}:{n}" for g,n in matches)])
