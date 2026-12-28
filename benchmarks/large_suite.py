"""Fresh process per run. Pass an empty directory or resume an interrupted run."""
import json, subprocess, sys, statistics
from pathlib import Path
import numpy as np
out=Path(sys.argv[1])
out.mkdir(exist_ok=True)
methods=['chromosome','cooltools','coolpuppy']
report={}
for sample,norm,repeats in [('HFF','raw',3),('HFF','balanced',1),('KO','raw',3)]:
    key=f'{sample}-{norm}'
    report[key]={m:[] for m in methods}
    for r in range(repeats):
        for method in methods[r:]+methods[:r]:
            path=out/f'{key}-{r}-{method}.json'
            if not path.exists():
                cmd=[sys.executable,'benchmarks/large.py',method,sample,norm]
                result=subprocess.check_output(cmd,text=True)
                obj=json.loads(result.strip().splitlines()[-1])
                path.write_text(json.dumps(obj))
            d=json.loads(path.read_text())
            assert (d['method'],d['sample'],d['norm'])==(method,sample,norm)
            if r==0 and method==methods[0]:
                ref=d
            assert d['n']==ref['n']
            if d['counts'] is not None:
                np.testing.assert_array_equal(d['counts'],ref['counts'])
            err=float(np.nanmax(abs(np.subtract(d['mean'],ref['mean']))))
            print(path,d['n'],d['seconds'],d['rss_mib'],err,flush=True)
            np.testing.assert_allclose(d['mean'],ref['mean'],rtol=1e-10,atol=1e-12,equal_nan=True)
            report[key][method].append(dict(n=d['n'],seconds=d['seconds'],rss_mib=d['rss_mib'],
                max_abs_error=err,counts_checked=d['counts'] is not None))
            Path('benchmarks/large_results.json').write_text(json.dumps(report,indent=2)+'\n')
    for m,rows in report[key].items():
        print(key,m,[statistics.median(d[k] for d in rows) for k in ('seconds','rss_mib')],flush=True)
