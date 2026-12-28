"""Compare installed 0.3 and 0.4 directories. Run from source root."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import statistics
import numpy as np

if sys.argv[1] == "worker":
    import hicpileup as hp
    t = time.perf_counter()
    r = hp.pileup("data/Scc1-KO.10000.cool", "data/CH12-large.bedpe",
                  500000, min_diag=2, threads=int(sys.argv[2]))
    dt = time.perf_counter()-t
    print(json.dumps([dt, r["n_pairs"], r["mean"].tolist(), r["valid_counts"].tolist()]))
else:
    cases = {"0.3-1": sys.argv[1], "0.4-1": sys.argv[2], "0.4-4": sys.argv[2]}
    times = {k:[] for k in cases}
    ref = None
    for i in range(3):
        for k in list(cases)[i:]+list(cases)[:i]:
            raw = subprocess.check_output([sys.executable,__file__,"worker",k[-1]],
                    env=dict(os.environ,PYTHONPATH=cases[k],OPENBLAS_NUM_THREADS="1",
                             MKL_NUM_THREADS="1",OMP_NUM_THREADS="1"))
            dt,n,m,c=json.loads(raw)
            assert n==160430
            if ref is None:
                ref=m,c
            np.testing.assert_array_equal(c,ref[1])
            np.testing.assert_allclose(m,ref[0],rtol=1e-10,atol=1e-12,equal_nan=True)
            times[k].append(dt)
            print(k,dt,flush=True)
    print({k:statistics.median(v) for k,v in times.items()})
    Path("benchmarks/v040.json").write_text(json.dumps(times,indent=2)+"\n")
