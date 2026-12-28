"""Run from the repository root after fetch.py and depth.py generate."""
import json
import os
from pathlib import Path
import subprocess
import sys
import statistics

import numpy as np

env = dict(os.environ, PYTHONPATH="python", OMP_NUM_THREADS="1",
           OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
results = {}
for script in ("stream", "depth"):
    methods = ["chromosome", "native", "stream"]
    runs = {method: [] for method in methods}
    reference = None
    for k in range(3):
        for method in methods[k:] + methods[:k]:
            cmd = [sys.executable, f"benchmarks/{script}.py", method]
            result = json.loads(subprocess.check_output(cmd, env=env))
            if reference is None:
                reference = result
            np.testing.assert_array_equal(result["counts"], reference["counts"])
            np.testing.assert_allclose(result["mean"], reference["mean"],
                                       rtol=1e-10, atol=1e-12, equal_nan=True)
            runs[method].append([result["seconds"], result.get("peak_mib", result.get("rss_mib"))])
    results[script] = runs
    for method, rows in runs.items():
        print(script, method, *map(statistics.median, zip(*rows)), flush=True)
Path("benchmarks/native_results.json").write_text(json.dumps(results, indent=2)+"\n")
