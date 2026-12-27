"""Run from project root with PYTHONPATH=python. Linux warm-cache aggregation."""

import os

for var in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[var] = "1"
import sys, time, json, resource, subprocess, statistics
from pathlib import Path
import numpy as np, pandas as pd, cooler

path = "data/CN.mm9.1000kb.cool"
if len(sys.argv) == 1:
    rows = []
    for method in ["rust1", "rust4", "coolpuppy", "cooltools"]:
        p = subprocess.run(
            [sys.executable, __file__, method], text=True, capture_output=True
        )
        if p.returncode:
            print(p.stderr[-1300:], flush=True)
            continue
        r = json.loads(p.stdout.splitlines()[-1])
        matrix = np.array(r["mean"])
        if not rows:
            ref = matrix
        np.testing.assert_allclose(matrix, ref, rtol=1e-8, atol=1e-10, equal_nan=True)
        r["max_error"] = float(np.nanmax(abs(matrix - ref)))
        print(method, r["median_s"], r["rss_MiB"], r["max_error"], flush=True)
        rows.append(r)
        Path("benchmarks/paired.json").write_text(json.dumps(rows, indent=2))
    assert len(rows) == 4
    sys.exit()
method = sys.argv[1]
if method.startswith("rust"):
    from hicpileup import pileup_cooler
elif method == "cooltools":
    import cooltools
else:
    from coolpuppy import coolpup
c = cooler.Cooler(path)
res = int(c.binsize)
rng = np.random.default_rng(474)
x = rng.integers(15, 110, 10000)
y = x + rng.integers(25, 70, len(x))
features = pd.DataFrame(
    dict(
        chrom1="chr1",
        start1=x * res,
        end1=(x + 1) * res,
        chrom2="chr1",
        start2=y * res,
        end2=(y + 1) * res,
    )
)


def run():
    df = features.copy()
    if method.startswith("rust"):
        pairs = df[["start1", "start2"]].to_numpy() // res
        return pileup_cooler(
            path, "chr1", pairs, 10, True, min_diag=2, threads=int(method[-1])
        )[0]
    if method == "cooltools":
        return np.nanmean(
            cooltools.pileup(c, df, flank=10 * res, min_diag=2, nproc=1), axis=0
        )
    result = coolpup.pileup(
        c,
        df,
        features_format="bedpe",
        flank=10 * res,
        mindist=0,
        nshifts=0,
        min_diag=2,
        nproc=1,
    )
    assert result.iloc[0]["n"] == len(df)
    return result.iloc[0]["data"]


run()
times = []
for _ in range(3):
    t = time.perf_counter()
    m = run()
    times.append(time.perf_counter() - t)
print(
    json.dumps(
        dict(
            method=method,
            seconds=times,
            median_s=statistics.median(times),
            rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            mean=m.tolist(),
        )
    )
)
