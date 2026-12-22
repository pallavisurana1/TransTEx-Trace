"""Stream the source transcript TPM matrix into two CSVs using step 1 phenotypes."""
import csv
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

code_dir = Path(__file__).resolve().parent
root = Path(sys.argv[1]) if len(sys.argv) > 1 else code_dir.parents[1]
runs = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "runs"
source = next((root / "tpm").glob("*.txt.gz"))

groups = {}
for group in ("male", "female"):
    with (runs / f"gtex_v11_pheno_{group}.csv").open(newline="") as phenotype:
        for row in csv.DictReader(phenotype):
            sample = row["SAMPID"]
            if sample in groups:
                raise ValueError(f"Duplicate phenotype sample ID: {sample}")
            groups[sample] = group[0]

with gzip.open(source, "rt") as matrix:
    header = matrix.readline().rstrip("\r\n").split("\t")
if header[:2] != ["transcript_id", "gene_id"] or len(header) != len(set(header)):
    raise ValueError("Unexpected TPM header")

targets = [runs / f"gtex_v11_transcript_tpm_{group}.csv" for group in ("male", "female")]
for target in targets:
    if target.exists():
        raise FileExistsError(target)

with TemporaryDirectory(prefix=".tpm_split_", dir=runs) as working:
    working = Path(working)
    selection = working / "selection.txt"
    selection.write_text("\n".join(["b", "b"] + [groups.get(sample, "-") for sample in header[2:]]) + "\n")
    binary = working / "project"
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    flags = shlex.split(os.environ.get("CXXFLAGS", ""))
    subprocess.run(
        [*compiler, *flags, "-O3", "-std=c++17", str(code_dir / "2_split_tpm.cpp"), "-o", str(binary)],
        check=True,
    )
    staged = [working / target.name for target in targets]
    with subprocess.Popen(["gzip", "-dc", str(source)], stdout=subprocess.PIPE) as gzip_process:
        with gzip_process.stdout as matrix:
            subprocess.run([binary, selection, *staged], stdin=matrix, check=True)
        if gzip_process.wait():
            raise RuntimeError("Source TPM decompression failed")
    for temporary, target in zip(staged, targets):
        target.hardlink_to(temporary)
