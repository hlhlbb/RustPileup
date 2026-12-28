"""One Linux process per measurement. Time from opening inputs to aggregate."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import sys, time, json, resource
import numpy as np
import pandas as pd
import cooler

method, sample, norm = sys.argv[1:]
if method=="cooltools":
    import cooltools
elif method=="coolpuppy":
    from coolpuppy import coolpup
else:
    import hicpileup

if sample=="HFF":
    uri="data/HFF.mcool::/resolutions/1000"
    bed="data/HFF.bedpe"
    flank=10000
else:
    uri="data/Scc1-"+sample+".10000.cool"
    bed="data/CH12-large.bedpe"
    flank=100000
balanced=norm=="balanced"
start=time.perf_counter()
if method in ("cooltools","coolpuppy"):
    c=cooler.Cooler(uri)
    df=pd.read_csv(bed,sep="\t",header=None,names="chrom1 start1 end1 chrom2 start2 end2".split())
    if method=="cooltools":
        stack=cooltools.pileup(c,df,flank=flank,min_diag=2,nproc=1,
                               clr_weight_name="weight" if balanced else None)
        mean=np.nanmean(stack,axis=0)
        counts=np.isfinite(stack).sum(axis=0)
        n=len(stack)
    else:
        row=coolpup.pileup(c,df,features_format="bedpe",flank=flank,mindist=0,
                           nshifts=0,min_diag=2,nproc=1,coverage_norm=False,
                           clr_weight_name="weight" if balanced else False).iloc[0]
        mean=row["data"]
        n=int(row["n"])
        counts=None
else:
    result=hicpileup.pileup(uri,bed,flank,normalization=norm,min_diag=2,backend=method)
    mean,counts,n=result["mean"],result["valid_counts"],result["n_pairs"]
elapsed=time.perf_counter()-start
print(json.dumps(dict(method=method,sample=sample,norm=norm,seconds=elapsed,
    rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,n=n,
    mean=mean.tolist(),counts=None if counts is None else counts.tolist())))
