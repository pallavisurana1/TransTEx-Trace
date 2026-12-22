"""Run official netZooPy PANDA/LIONESS for the matched R pipeline inputs."""
import sys
from pathlib import Path

import pandas as pd
from netZooPy.lioness.lioness import Lioness
from netZooPy.panda.panda import Panda

work = Path(sys.argv[1]).resolve()
panda = Panda(
    str(work / "expression.tsv"), str(work / "binding.tsv"), str(work / "ppi.tsv"),
    with_header=True, modeProcess="intersection", keep_expression_matrix=True,
    save_memory=False, precision="double",
)
lioness = Lioness(
    panda, ncores=1, save_dir=str(work), output="network",
    export_filename=str(work / "lioness.csv"), precision="double",
)
# Match edges by identifiers, using only prior-supported edges as in pandaR.
weights = lioness.export_lioness_results.copy()
weights = weights.rename(columns=dict(zip(weights.columns[:2], ["TF", "promoter"])))
binding = pd.read_csv(work / "binding.tsv", sep="\t", header=None,
                      names=["TF", "promoter", "prior"])
pooled = panda.export_panda_results[["tf", "gene", "force"]].rename(
    columns={"tf": "TF", "gene": "promoter", "force": "pooled_score"}
)
result = binding[["TF", "promoter"]].merge(pooled, validate="one_to_one")
result = result.merge(weights, validate="one_to_one")
assert len(result) == len(binding), "NetZoo did not return every prior-supported edge"
result.to_csv(work / "weights.csv", index=False)
