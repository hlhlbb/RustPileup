"""Download the exact public Coolpuppy examples for real.py."""

from pathlib import Path
import urllib.request, hashlib

base = "https://raw.githubusercontent.com/open2c/coolpuppy/e7b8bb832b4e924869ff94e2f4ae180812e04460/docs/source/Examples/"
files = {
    "CH12_loops_Rao.bed": "d7a8472bff32e4d2219a6691df619762c9ef31b99e8101984e666e318416590f",
    "Scc1-control.10000.cool": "4dd0e383d2c4d58fe1d437453fa6e782398ad1908069365b2ee9637431490659",
    "Scc1-KO.10000.cool": "9bd61476c4f5b9a6d750938c79678adbe98202ad8515c5087d092b14246c4329",
}
Path("data").mkdir(exist_ok=True)
for name, digest in files.items():
    p = Path("data") / name
    data = (
        p.read_bytes()
        if p.exists()
        else urllib.request.urlopen(base + name, timeout=90).read()
    )
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(name)
    if not p.exists():
        p.write_bytes(data)
    print(name, "verified")
