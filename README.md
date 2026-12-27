# RustPileup 0.1.1

Fixed-window cis contact aggregation. The Python adapter reads one chromosome at a time. Explicit min_diag >= 0 selects indexed upper-triangle reads for symmetric-upper files. Other cases materialize both triangles. The Rust core searches each CSR row once per window then scans the interval. Python threads call the shared library via ctypes with private accumulators. The output retains the mean and per-pixel valid counts. No stack of individual windows is saved.

## Installation
Use Python 3.10+ with Rust stable and Cargo on PATH. From the source directory run `python -m pip install .`. The bundled wheel is tested on Linux x86-64 CPython 3.12 only. Other platforms need a source build. Windows is unsupported.

## Usage
```sh
hicpileup sample.mcool::/resolutions/5000 loops.bedpe result.npz --flank 50000 --normalization balanced --threads 4 --min-diag 2
```
Input is a headerless, tab-separated BEDPE file. Intervals are zero-based and half-open. Midpoint bins are computed with floor division. The first anchor is the row. Preserve duplicates and orientation. Trans rows are counted and skipped. Unknown chromosomes or invalid coordinates raise errors. Flank in bp must be divisible by bin size. Output NPZ contains mean, valid_counts, n_pairs, skipped_trans, resolution, flank, normalization, min_diag and threads.

```python
import hicpileup as hp
result = hp.pileup('sample.cool','loops.bedpe',50000,normalization='oe',
                   expected='expected.tsv',threads=4,min_diag=2)
print(result['mean'])
```
Raw is the default. Balanced uses multiplicative weight. O/E requires an unsmoothed, matched per-chromosome TSV containing region1, region2, dist (bins), balanced.avg. Check assembly, weights and resolution externally. No internal expected estimation. Nonpositive or missing expected values are excluded. Implicit sparse zeros count. Pixels outside the chromosome and nonfinite values are excluded. Missing observations yield NaN. The optional signed mask retains column minus row >= min_diag. Omitting it keeps both triangles. In-memory pileup_csr takes full logical square CSR, local integer bin pairs and half width in bins, returning (mean, counts). Supply full CSR rather than upper-only data. The file reader handles symmetric-upper storage.

## Reproduction
Install cooltools==0.7.1 and coolpuppy==1.2.0 for the comparison suite. Run from the project directory.
```sh
python -m unittest discover -s tests -v
mkdir -p data
curl -fL https://raw.githubusercontent.com/open2c/cooltools/master/tests/data/CN.mm9.1000kb.cool -o data/CN.mm9.1000kb.cool
tail -1 benchmarks/data.txt | sha256sum -c -
python benchmarks/compare_cooltools.py data/CN.mm9.1000kb.cool
python benchmarks/paired.py
```
See PROGRESS.md for results and limitations. This experimental build has no public release.

## 10 kb cross-tool check (0.1.1)
Run `python benchmarks/fetch.py` then `python benchmarks/real.py` from the source root after installing the wheel and both reference packages. The fetcher checks SHA-256 for three public example files at a pinned Open2C Coolpuppy commit. Data are not bundled. See PROGRESS.md for scope. The older paired.json is the 0.1.0 baseline on 1 Mb data.

## Experimental window-by-window backend
The optional `--backend stream` reads one window at a time through Python Cooler, without materializing a chromosome matrix. It supports raw, multiplicative weights, and a supplied expected vector. Use one thread. This is not a hard process memory cap: the BEDPE, expected, weights, HDF5 cache and one dense window remain in memory. It currently makes many HDF5 calls and can be much slower. Default remains chromosome. Do not claim bounded total RSS.

In v0.1.3 the streaming backend caches 256-by-256 dense contact tiles in an LRU cache capped at 32 MiB of array payload per chromosome. This cap is not a total-memory limit: temporary tiles, windows, Cooler/HDF5 buffers, Python, coordinates, weights and expected values are additional. The low-level pileup_cooler_stream function accepts tile_bins and cache_bytes. Cached matrices are copied into the working window before normalization. Streaming remains experimental and single-threaded.

The source checkpoint after 0.1.3 sorts pairs for cache locality. This may change floating-point rounding; duplicate pairs remain. Use sort_pairs=False on the low-level stream function to preserve input ordering. Results should be compared with a numerical tolerance. See benchmarks/locality.py. This source checkpoint contains no newly built wheel.
