import os
for key in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:os.environ[key]="1"
import sys,time,json,resource,subprocess,statistics
import numpy as np,pandas as pd
from pathlib import Path
if len(sys.argv)==1:
 rows=[]
 for method in ['unsorted','sorted','row','chromosome']:
  p=subprocess.run([sys.executable,__file__,method],text=True,capture_output=True,check=True)
  r=json.loads(p.stdout.splitlines()[-1]); rows.append(r)
  print(method,r['seconds'],r['rss'],flush=True)
 for r in rows[1:]:
  np.testing.assert_allclose(rows[0]['mean'],r['mean'],rtol=1e-10,atol=1e-12,equal_nan=True)
  np.testing.assert_array_equal(rows[0]['counts'],r['counts'])
 Path('/tmp/row_results.json').write_text(json.dumps(rows,indent=2))
 sys.exit()
from hicpileup import pileup_cooler_stream,pileup_cooler
df=pd.read_csv('data/CH12_loops_Rao.bed',sep='\t',header=None)
df=df[df[0]=='chr1']
pairs=np.column_stack([(df[i]+(df[i+1]-df[i])//2)//10000 for i in [1,4]])
# Match same shuffled input on both algorithms.
pairs=pairs[np.random.default_rng(31).permutation(len(pairs))]
method=sys.argv[1]
def run():
 if method=='chromosome':return pileup_cooler('data/Scc1-control.10000.cool','chr1',pairs,10,min_diag=2)
 return pileup_cooler_stream('data/Scc1-control.10000.cool','chr1',pairs,10,min_diag=2,tile_bins=128,cache_bytes=2*1024*1024,sort_pairs=method!='unsorted',row_blocks=method=='row')
run();ts=[]
for _ in range(3):
 t=time.perf_counter();m,c=run();ts.append(time.perf_counter()-t)
print(json.dumps(dict(method=method,n=len(pairs),seconds=ts,median=statistics.median(ts),rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,mean=m.tolist(),counts=c.tolist())))
