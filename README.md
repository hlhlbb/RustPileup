# RustPileup 0.4.0

Fixed-window cis contact aggregation. The Python adapter reads one chromosome at a time. Explicit min_diag >= 0 selects indexed upper-triangle reads for symmetric-upper files. Other cases materialize both triangles. The Rust core searches CSR rows and assigns disjoint output rows to scoped Rust threads. The output retains the mean and per-pixel valid counts. No stack of individual windows is saved.

![HFF 1 kb benchmark comparing elapsed time and peak RSS](benchmarks/HFF.png)

See the [benchmark protocol and limitations](benchmarks/LARGE.md). The v0.1.4 plot covers single-threaded aggregate means on two chromosomes.

## Quick start

With Python 3.10+ and Rust stable, run from the repository root:

```sh
python -m pip install ".[plot]"
python benchmarks/fetch.py
hicpileup data/Scc1-control.10000.cool data/CH12_loops_Rao.bed result.npz --flank 100000 --min-diag 2 --threads 4
python -c 'import numpy as np, hicpileup as hp; hp.plot(np.load("result.npz"), "mean.png")'
```

## Installation
Use Python 3.10+ with Rust stable and Cargo on PATH. From the source directory run `python -m pip install .`. The v0.4.0 release wheel is tested on Linux x86-64 CPython 3.12 only. Other platforms need a source build. macOS and Windows source builds are experimental and unverified.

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
See PROGRESS.md for results and limitations. This project is experimental.

## 10 kb cross-tool check (0.1.1)
Run `python benchmarks/fetch.py` then `python benchmarks/real.py` from the source root after installing the wheel and both reference packages. The fetcher checks SHA-256 for three public example files at a pinned Open2C Coolpuppy commit. Data are not bundled. See PROGRESS.md for scope. The older paired.json is the 0.1.0 baseline on 1 Mb data.

## Experimental window-by-window backend
The optional `--backend stream` reads one window at a time using Cooler HDF5 indexes, without materializing a chromosome matrix. It supports raw, multiplicative weights, and a supplied expected vector. Use one thread. This is not a hard process memory cap: the BEDPE, expected, weights, HDF5 cache and one dense window remain in memory. Wide rows can be reread for multiple tiles. Default remains chromosome. Do not claim bounded total RSS.

In v0.1.3 the streaming backend caches 256-by-256 dense contact tiles in an LRU cache capped at 32 MiB of array payload per chromosome. This cap is not a total-memory limit: temporary tiles, windows, Cooler/HDF5 buffers, Python, coordinates, weights and expected values are additional. The low-level pileup_cooler_stream function accepts tile_bins and cache_bytes. Cached matrices are copied into the working window before normalization. Streaming remains experimental and single-threaded.

The source checkpoint after 0.1.3 sorts pairs for cache locality. This may change floating-point rounding; duplicate pairs remain. Use sort_pairs=False on the low-level stream function to preserve input ordering. Results should be compared with a numerical tolerance. See benchmarks/locality.py.

## 0.1.4 experimental native reader

```sh
hicpileup sample.cool loops.bedpe result.npz --flank 100000 --min-diag 2 --backend native
```

Use `backend="native"` in pileup or `native=True` in pileup_cooler. This requires symmetric-upper storage and an explicit nonnegative min_diag. Choose the mask for the analysis. Changing it changes which pixels contribute. For both triangles use the default chromosome backend. Choose stream for lower peak memory on large chromosomes.

Rust calls H5Dread for bin2_id and count in batches of up to 262144 pixels, compacts cis entries, and remaps row boundaries. Python still opens the file, selects batches, reads metadata, row offsets and weights, and manages arrays. Reader calls share h5py's HDF5 runtime and private phil lock. Tested on Linux x86-64 with CPython 3.12 and h5py 3.16.0. Other builds may hide H5Dread or change private APIs. In that case use chromosome. Threads parallelize aggregation only.

### Reproduce from source on Linux

```sh
cargo test --locked
cargo build --release --locked
python -m pip install . cooltools==0.7.1
python -m unittest discover -s tests
python benchmarks/fetch.py
python benchmarks/native_reference.py
python benchmarks/depth.py generate
python benchmarks/native.py
```

The reference check compares raw means and valid counts against Cooltools. The performance script rotates backend order across three fresh processes per backend. In native_results.json the outer keys stream and depth denote the real control and synthetic scripts respectively. Each measurement is [seconds, peak RSS in MiB]. File caches are uncontrolled. The dense synthetic band has regular contacts and compressible values. Real data are small 10 kb examples. Neither benchmark predicts speed on high-depth experimental maps.

## Large real-data comparison (0.1.4)

For a 21 × 21 raw mean over 55,886 CTCF site pairs on the two-chromosome HFF 1 kb Micro-C map, single-threaded median times were 5.59 s for the default RustPileup backend, 26.10 s for Cooltools 0.7.1 and 22.89 s for Coolpuppy 1.2.0. Peak RSS medians were 820, 4777 and 4802 MiB. All 441 mean values agreed exactly. These are aggregate-only results on one machine. See [protocol, scope, and reproduction](benchmarks/LARGE.md).

## Development

Copy `ci/tests.yml` to `.github/workflows/tests.yml` to enable Linux wheel tests in GitHub Actions.

## License

[MIT](LICENSE) covers the project code. External datasets retain their original terms.

## Expected table validation (0.1.5)

Region names are strings, including numeric chromosome names. Use identical names in the Cooler, BEDPE and expected table. Distances in `dist` are nonnegative integers in bins. The optional columns `resolution`, `binsize` and `bin_size` must equal the Cooler bin size in bp. If present, `dist_bp` must equal `dist` times that bin size. A four-column expected table cannot establish resolution or assembly. Verify these, the weights and the sample independently.

The [original v0.1.4 measurements](benchmarks/measured/) are included for audit. Run `python benchmarks/large_suite.py benchmarks/measured` from the repository root to recheck the archived comparisons without downloading inputs. Use a fresh directory for independent timing.

## Plotting

Install from source with `python -m pip install ".[plot]"`. Use `hp.plot(result, "mean.png")` or pass a Matplotlib axis. See [the mouse contact example](examples/loops.ipynb). Run `python benchmarks/fetch.py` first.

## Grouped and oriented features

```sh
hicpileup map.cool sites.bed sites.npz --format bed --flank 10000 --group-col 4 --orient
```

Python equivalents are `feature_format="bed", groupby=4, orient=True`. Group columns are **one-based** annotations after BED3 or BEDPE6. Inputs are tab-separated without headers. BED places a midpoint on both axes. Negative BED6 strand reverses both axes. BEDPE columns 9 and 10 independently reverse rows and columns for minus strands. Only + and - are accepted with orientation enabled. Apply the signed diagonal mask before reversal. Omit the mask for a full diagonal BED window.

Grouped output stores mean and valid_counts in (group, row, column) order with sorted string groups, group_sizes and a scalar total n_pairs. Groups containing only trans rows are omitted. Load with NumPy without pickle. The chromosome and native backends reuse a matrix across groups. Stream reads each group and orientation separately.

## Rust row aggregation (0.4.0)

For raw or balanced data with finite weights and no expected vector, record the valid span in each output row with two difference-array updates. Accumulate stored pixels only, subtract nonfinite entries from coverage, then reconstruct counts by prefix sums. With missing weights or O/E, fall back to checking each pixel. Each worker writes disjoint rows and visits pairs in input order. A single row or fewer than 64 pairs runs serially. Threads are capped by window width. Streaming remains single-threaded.

The wide-window test uses the Scc1-KO inputs from [the benchmark protocol](benchmarks/LARGE.md), 160,430 candidate pairs and a 500 kb flank (101 × 101). Run `python benchmarks/v040.py /path/to/installed-030 /path/to/installed-040` with directories containing the installed Python module and extension. Keys in v040.json identify version and requested threads. Three fresh processes per case rotate order and include loading, parsing and aggregation. Results depend on sparsity and I/O.
