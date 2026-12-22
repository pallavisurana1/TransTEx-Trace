"""Extract target gene rows and sum full RSEM libraries in one gzip pass."""
import gzip
import sys
from pathlib import Path

import numpy as np

source, folder = sys.argv[1:]
out = Path(folder)
samples = set((out / "samples.txt").read_bytes().splitlines())
genes = set((out / "genes.txt").read_bytes().splitlines())
with gzip.open(source, "rb") as counts, (out / "target_counts.tsv").open("wb") as selected:
    header = counts.readline().rstrip().split(b"\t")
    assert header[:2] == [b"transcript_id", b"gene_id"]
    idx = np.array([i for i, name in enumerate(header[2:]) if name in samples])
    assert len(idx) == len(samples)
    selected.write(b"\t".join(header[:2] + [header[i+2] for i in idx]) + b"\n")
    totals = np.zeros(len(header)-2)
    for row in counts:
        transcript, gene, rest = row.split(b"\t", 2)
        values = np.fromstring(rest, sep="\t")
        if len(values) != len(totals):
            raise ValueError(f"Wrong field count for {transcript!r}")
        totals += values
        if gene in genes:
            fields = rest.rstrip().split(b"\t")
            selected.write(b"\t".join([transcript, gene] + [fields[i] for i in idx]) + b"\n")
    assert np.isfinite(totals[idx]).all() and (totals[idx] > 0).all()
with (out / "library_sizes.tmp").open("w") as library:
    library.write("SAMPID\tlibrary_size\n")
    for i in idx:
        library.write(f"{header[i+2].decode()}\t{totals[i]:.15g}\n")
(out / "library_sizes.tmp").rename(out / "library_sizes.tsv")
