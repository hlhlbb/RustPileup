"""Compare the installed native backend with Cooltools after fetch.py."""
import json
from pathlib import Path

import cooler
import cooltools
import hicpileup
import numpy as np
import pandas as pd

bed = "data/CH12_loops_Rao.bed"
df = pd.read_csv(bed, sep="\t", header=None,
                 names="chrom1 start1 end1 chrom2 start2 end2".split())
rows = {}
for case in ["control", "KO"]:
    path = f"data/Scc1-{case}.10000.cool"
    result = hicpileup.pileup(path, bed, 100000, min_diag=2, backend="native")
    stack = cooltools.pileup(cooler.Cooler(path), df.copy(), flank=100000,
                             min_diag=2, clr_weight_name=None, nproc=1)
    mean = np.nanmean(stack, axis=0)
    np.testing.assert_array_equal(result["valid_counts"], np.isfinite(stack).sum(axis=0))
    np.testing.assert_allclose(result["mean"], mean, rtol=1e-10, atol=1e-12, equal_nan=True)
    rows[case] = dict(pairs=len(stack), max_abs_error=float(np.nanmax(abs(result["mean"]-mean))),
                      cooltools=cooltools.__version__, counts_equal=True)
    print(case, rows[case], flush=True)
Path("benchmarks/native_reference.json").write_text(json.dumps(rows, indent=2)+"\n")
