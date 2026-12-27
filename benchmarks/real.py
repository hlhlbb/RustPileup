"""Run from root after fetching the Coolpuppy example data."""

import os

for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, time, resource, subprocess, json, statistics
from pathlib import Path

if len(sys.argv) == 1:
    import numpy as np

    for case in ["control", "KO"]:
        rows = []
        for method in ["rust", "coolpuppy", "cooltools"]:
            p = subprocess.run(
                [sys.executable, __file__, case, method], capture_output=True, text=True
            )
            if p.returncode:
                print(p.stderr[-1100:], flush=True)
                continue
            r = json.loads(p.stdout.splitlines()[-1])
            m = np.array(r["mean"])
            if not rows:
                ref = m
            r["max_error"] = float(np.max(abs(m - ref)))
            print(
                case,
                method,
                r["pairs"],
                r["seconds"],
                r["rss"],
                r["max_error"],
                flush=True,
            )
            rows.append(r)
            Path("benchmarks/" + case + ".json").write_text(json.dumps(rows, indent=2))
        assert len(rows) == 3 and max(row["max_error"] for row in rows) < 1e-10
    sys.exit()
import numpy as np, pandas as pd, cooler

case, method = sys.argv[1:]
path = f"data/Scc1-{case}.10000.cool"
bed = "data/CH12_loops_Rao.bed"
if method == "rust":
    import hicpileup
elif method == "cooltools":
    import cooltools
else:
    from coolpuppy import coolpup


def run():
    if method == "rust":
        r = hicpileup.pileup(path, bed, 100000, min_diag=2)
        return r["mean"], int(r["n_pairs"])
    c = cooler.Cooler(path)
    df = pd.read_csv(
        bed,
        sep="\t",
        header=None,
        names="chrom1 start1 end1 chrom2 start2 end2".split(),
    )
    if method == "cooltools":
        stack = cooltools.pileup(
            c, df, flank=100000, min_diag=2, clr_weight_name=None, nproc=1
        )
        return np.nanmean(stack, axis=0), len(stack)
    r = coolpup.pileup(
        c,
        df,
        features_format="bedpe",
        flank=100000,
        mindist=0,
        nshifts=0,
        min_diag=2,
        nproc=1,
        clr_weight_name=False,
        coverage_norm=False,
    )
    return r.iloc[0]["data"], int(r.iloc[0]["n"])


run()
times = []
for _ in range(3):
    t = time.perf_counter()
    m, n = run()
    times.append(time.perf_counter() - t)
print(
    json.dumps(
        dict(
            method=method,
            pairs=n,
            seconds=times,
            rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            mean=m.tolist(),
        )
    )
)
