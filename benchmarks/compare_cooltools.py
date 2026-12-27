"""Compare identical same-chromosome pairs; timings are end-to-end, warm cache."""

import argparse, json, time, platform
import numpy as np, pandas as pd, cooler, cooltools
from hicpileup import pileup_cooler


def run(path):
    clr = cooler.Cooler(path)
    chrom = "chr1"
    n = len(clr.bins().fetch(chrom))
    res = clr.binsize
    rng = np.random.default_rng(42)
    count = 1000
    x = rng.integers(4, n - 30, count)
    y = x + rng.integers(5, 25, count)
    pairs = np.column_stack((x, y))
    features = pd.DataFrame(
        {
            "chrom1": chrom,
            "start1": x * res,
            "end1": (x + 1) * res,
            "chrom2": chrom,
            "start2": y * res,
            "end2": (y + 1) * res,
        }
    )
    view = pd.DataFrame(
        [{"chrom": chrom, "start": 0, "end": int(clr.chromsizes[chrom]), "name": chrom}]
    )
    exp = cooltools.expected_cis(
        clr, view_df=view, ignore_diags=0, smooth=False, nproc=1
    )
    e = exp.set_index("dist")["balanced.avg"].reindex(np.arange(n)).to_numpy()
    results = []
    for mode in ["raw", "balanced", "oe"]:

        def ours():
            return pileup_cooler(
                path,
                chrom,
                pairs,
                2,
                balance=mode != "raw",
                min_diag=2,
                expected=e if mode == "oe" else None,
            )

        def ref():
            kwargs = {
                "flank": 2 * res,
                "min_diag": 2,
                "view_df": view,
                "clr_weight_name": None if mode == "raw" else "weight",
                "nproc": 1,
            }
            if mode == "oe":
                kwargs["expected_df"] = exp
            stack = cooltools.pileup(clr, features.copy(), **kwargs)
            valid = np.isfinite(stack)
            num = valid.sum(axis=0)
            sums = np.nansum(stack, axis=0)
            out = np.full(num.shape, np.nan)
            np.divide(sums, num, out=out, where=num > 0)
            return out, num

        a, ac = ours()
        b, bc = ref()
        np.testing.assert_array_equal(ac, bc)
        np.testing.assert_allclose(a, b, rtol=1e-8, atol=1e-10, equal_nan=True)
        times = {}
        for name, func in [("rust_adapter", ours), ("cooltools", ref)]:
            samples = []
            for _ in range(3):
                t = time.perf_counter()
                func()
                samples.append(time.perf_counter() - t)
            times[name] = samples
        diff = float(np.nanmax(np.abs(a - b)))
        results.append(
            {
                "mode": mode,
                "pairs": count,
                "window": 5,
                "times_seconds": times,
                "max_abs_error": diff,
                "valid_counts_identical": True,
            }
        )
        print(mode, times, "max error", diff, flush=True)
    return {
        "dataset": path,
        "data_description": "Cooltools repository fixture CN.mm9.1000kb.cool; biological provenance not established",
        "chromosome": chrom,
        "resolution_bp": int(res),
        "features": "1000 seeded random cis pairs, not experimentally called loops",
        "software": {
            "python": platform.python_version(),
            "cooltools": cooltools.__version__,
            "cooler": cooler.__version__,
            "numpy": np.__version__,
        },
        "timing_scope": "warm-cache end-to-end Python call, includes chromosome materialization and input conversion; single process, excludes expected generation; not isolated peak RSS",
        "results": results,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("path")
    p.add_argument("--output", default="benchmarks/cooltools_results.json")
    a = p.parse_args()
    open(a.output, "w").write(json.dumps(run(a.path), indent=2) + "\n")
