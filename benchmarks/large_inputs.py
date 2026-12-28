"""Run fetch.py first. HFF and CTCF from Open2C external_test_files.tsv."""
from pathlib import Path
import hashlib
import shutil
import urllib.request
import pandas as pd
import numpy as np

for name, key, digest in [
    ("HFF.mcool","3h9js","a77252c0dffc38cdd31c0d8c05751f92f37c094dc462781e960df3fbd8594d14"),
    ("CTCF.bed.gz","c9pwe","0fd7de0da474ac35903edde537ff16f32b46f4407559902643e31a0eadaebb28"),
]:
    path=Path("data")/name
    src=path if path.exists() else path.with_suffix(".partial")
    if src!=path:
        with urllib.request.urlopen(f"https://osf.io/{key}/download",timeout=240) as r, src.open("wb") as out:
            shutil.copyfileobj(r,out)
    if hashlib.sha256(src.read_bytes()).hexdigest()!=digest:
        raise ValueError(name)
    if src!=path:
        src.rename(path)

def emit(f,chrom,x,res,lower,upper):
    for a in x:
        for b in x[np.searchsorted(x,a+lower):np.searchsorted(x,a+upper,'right')]:
            print(chrom,a*res,(a+1)*res,chrom,b*res,(b+1)*res,sep='\t',file=f)

df=pd.read_csv('data/CTCF.bed.gz',sep='\t',header=None)
with open('data/HFF.bedpe','w') as f:
    for chrom in ['chr2','chr17']:
        d=df[df[0]==chrom]
        emit(f,chrom,np.unique((d[1]+d[2])//2000),1000,100,500)
df=pd.read_csv('data/CH12_loops_Rao.bed',sep='\t',header=None)
with open('data/CH12-large.bedpe','w') as f:
    for chrom,d in df.groupby(0):
        x=np.unique(np.r_[d[1]+d[2],d[4]+d[5]]//20000)
        emit(f,chrom,x,10000,10,1000)
