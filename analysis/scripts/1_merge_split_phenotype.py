"""Merge GTEx sample and subject tables and split samples with RIN >= 6 by sex."""
import csv
import math
import sys
from pathlib import Path
from collections import Counter

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
output = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "runs"
output.mkdir(parents=True, exist_ok=True)

def read_table(pattern):
    with next((root / "pheno").glob(pattern)).open(newline="") as source:
        reader = csv.reader(source, delimiter="\t", quoting=csv.QUOTE_NONE)
        return next(reader), list(reader)

sample_header, samples = read_table("*Sample*DS.txt")
donor_header, donors = read_table("*Subject*DS.txt")
donor_by_id = {row[donor_header.index("SUBJID")]: row for row in donors}
assert len(donor_by_id) == len(donors)
sample_index = sample_header.index("SAMPID")
rin_index = sample_header.index("SMRIN")
sex_index = donor_header.index("SEX")
groups = {"1": "male", "2": "female"}
assert set(sample_header).isdisjoint(donor_header)
selected = {group: {} for group in groups.values()}
unmatched = Counter()
for sample in samples:
    rin = float(sample[rin_index]) if sample[rin_index] else math.nan
    if not math.isfinite(rin) or rin < 6:
        continue
    sample_id = sample[sample_index]
    donor_id = "-".join(sample_id.split("-", 2)[:2])
    donor = donor_by_id.get(donor_id)
    if not donor:
        unmatched[donor_id] += 1
        continue
    selected[groups[donor[sex_index]]][sample_id] = sample + donor

for group, rows in selected.items():
    with (output / f"gtex_v11_pheno_{group}.csv").open("x", newline="") as destination:
        writer = csv.writer(destination)
        writer.writerow(sample_header + donor_header)
        writer.writerows(rows.values())
    print(group, "phenotype", len(rows), flush=True)
print("Qualifying sample rows lacking a donor match:", sum(unmatched.values()),
      "across", len(unmatched), "ID prefixes", flush=True)
print("Unmatched prefix types:", Counter(key.split("-")[0] for key in unmatched), flush=True)
