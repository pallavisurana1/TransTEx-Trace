"""Write phenotype rows in the sample-column order of each transcript TPM CSV."""
import csv
import sys
from pathlib import Path

runs = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]

for group in ("female", "male"):
    with (runs / f"gtex_v11_transcript_tpm_{group}.csv").open(newline="") as source:
        tpm_header = next(csv.reader(source))
    if tpm_header[:2] != ["transcript_id", "gene_id"]:
        raise ValueError("Unexpected TPM identifier columns")
    sample_ids = tpm_header[2:]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"Duplicate sample IDs in {group} TPM header")

    with (runs / f"gtex_v11_pheno_{group}.csv").open(newline="") as source:
        reader = csv.reader(source)
        columns = next(reader)
        sample_column = columns.index("SAMPID")
        by_id = {}
        for row in reader:
            sample_id = row[sample_column]
            if len(row) != len(columns) or sample_id in by_id:
                raise ValueError(f"Malformed phenotype row or duplicate sample ID: {sample_id}")
            by_id[sample_id] = row

    ordered_rows = [by_id[sample_id] for sample_id in sample_ids]
    output = runs / f"gtex_v11_pheno_tpm_matched_{group}.csv"
    with output.open("x", newline="") as destination:
        writer = csv.writer(destination)
        writer.writerow(columns)
        writer.writerows(ordered_rows)
    print(f"{group}: {len(ordered_rows):,} samples in {output}")
