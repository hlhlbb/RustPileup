"""Run from repo root with PYTHONPATH=python. Synthetic I/O stress only."""
import json
import resource
import sys
import time
from pathlib import Path

import cooler
import numpy as np
import pandas as pd

path = Path("data/depth.cool")
n = 12000
width = 1024


def pixels():
    for start in range(0, n, 128):
        i = np.arange(start, min(start + 128, n)).repeat(width)
        j = i + np.tile(np.arange(width), len(i) // width)
        yield pd.DataFrame(dict(bin1_id=i, bin2_id=j, count=1+(i*31+j*7)%97))


if sys.argv[1] == "generate":
    pos = np.arange(n+width) * 5000
    bins = pd.DataFrame(dict(chrom=["a"]*n+["b"]*width, start=pos, end=pos+5000))
    bins.loc[n:, ["start","end"]] -= n*5000
    cooler.create_cooler(str(path), bins, pixels(), ordered=True)
    sys.exit()

import hicpileup as hp
rng = np.random.default_rng(76)
x = rng.integers(0, n, 3000)
pairs = np.column_stack([x, np.minimum(n-1, x+rng.integers(0, 1500, len(x)))])
fn = hp.pileup_cooler_stream if sys.argv[1] == "stream" else hp.pileup_cooler
t = time.perf_counter()
m, c = fn(str(path), "a", pairs, 10, min_diag=2, **({"native": True} if sys.argv[1] == "native" else {}))
print(json.dumps(dict(seconds=time.perf_counter()-t,
                      peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
                      mean=m.tolist(), counts=c.tolist())))
