import sys, time, resource, json
from hicpileup import pileup

mode = sys.argv[1]
path = "data/Scc1-control.10000.cool"
start = time.perf_counter()
r = pileup(path, "data/CH12_loops_Rao.bed", 100000, min_diag=2, backend=mode)
print(
    json.dumps(
        dict(
            backend=mode,
            seconds=time.perf_counter() - start,
            rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            mean=r["mean"].tolist(),
            counts=r["valid_counts"].tolist(),
        )
    )
)
