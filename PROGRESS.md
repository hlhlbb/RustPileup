# Validation and performance

The previous near-diagonal mismatch was reproduced with seed 42 and distances 5–24 bins. In installed cooltools 0.7.1, api/snipping.py sets min_diag to 2 for unweighted pileup even when 0 is requested. The mask is signed. compare_cooltools.py now requests 2 for both sides and restores those distances. Raw, balanced and O/E valid counts match, maximum absolute error below 4e-16. The O/E comparison reuses cooltools expected values. Seeded regression tests cover the lower triangle, boundaries, duplicate pairs, masks and parallelism. Six unittest methods passed against the installed wheel. The CLI was checked against a direct balanced Cooler slice.

## Benchmark

Linux x86-64 Python 3.12. Cooltools repository CN.mm9.1000kb.cool fixture, chr1, 1 Mb bins. Biological provenance unknown. 10,000 seeded random cis pairs with replacement, 21 x 21 balanced windows. Separate processes, native math thread limits 1, one warm-up, three measured calls per method. Each starts with features in memory, reads contacts and returns the aggregate. Excludes imports, BEDPE parsing and serialization. Rust reopens the file. Competitors use an open Cooler selector. Cooltools builds a stack before reduction. Peak Linux RSS includes imports and warm-up. See paired.json for times and means.

| Method | Median seconds | Peak MiB |
|---|---:|---:|
| Rust 1 | 0.0971 | 120.1 |
| Rust 4 | 0.0819 | 120.3 |
| Coolpuppy 1.2.0 | 1.7940 | 310.7 |
| Cooltools 0.7.1 | 1.2532 | 362.1 |

Maximum mean error across methods under 3.3e-17. Coolpuppy comparison checks total windows and mean only. Differences include framework overhead. The small contact map fits in cache and anchors repeat. Do not extrapolate to high resolution. No verified experimental loop calls yet. Next priority is benchmarking large, independently sourced high-resolution chromosomes, especially I/O and peak memory. Whole-chromosome CSR copies and per-worker validation may limit scaling. No block streaming or bounded memory guarantee. Python package uses ctypes and a setuptools Cargo build. No remote CI or macOS testing.

## Version 0.1.1
The previous timings above describe v0.1.0. The new signed nonnegative min_diag path reuses the Cooler handle and reads contiguous HDF5 pixel rows by bin1 offsets. It removes trans entries, rebuilds the CSR offsets and avoids lower triangle expansion. Whole chromosome rows including trans contacts still enter memory temporarily. Use --min-diag 2 when appropriate for the analysis. This changes the mask, so do not enable it for speed if lower-triangle values are required.

Public fixture source: https://github.com/open2c/coolpuppy/tree/e7b8bb832b4e924869ff94e2f4ae180812e04460/docs/source/Examples
The two unweighted Scc1 maps are tested with the repository's CH12_loops_Rao.bed. These are external anchors, not loop calls derived from either input. No biological claim is made. No matched GM12878 or 5 kb test. All three methods read the full BEDPE and map from a warm filesystem each call, derive 21 x 21 raw means with signed min_diag 2 and no background correction, and return an in-memory matrix. Each process warms up once, times three single-worker calls and records process peak RSS including import overhead. Independent runs on a shared Linux host can vary. Timings exclude package import and writing results. Cooltools materializes a stack. All seven installed-wheel tests passed including trans filtering and fallback for signed negative cutoffs. The older baseline.log is an exploratory control run before the read optimization.

| Case | Tool | Pairs | Median seconds | Peak MiB | Max error |
|---|---|---:|---:|---:|---:|
| control | rust | 3331 | 0.2670 | 113.2 | 0 |
| control | coolpuppy | 3331 | 1.5615 | 276.4 | 0 |
| control | cooltools | 3331 | 1.3929 | 293.2 | 0 |
| KO | rust | 3331 | 0.3729 | 118.8 | 0 |
| KO | coolpuppy | 3331 | 1.3859 | 286.8 | 0 |
| KO | cooltools | 3331 | 1.3652 | 294.1 | 0 |

## Version 0.1.2
Added experimental per-window Cooler I/O, available via --backend stream. Eight unittest methods pass on the installed Linux wheel, covering masks, boundaries, duplicate pairs, weights and expected. For Scc1-control 10kb with the 3,331 public anchors and flank 100kb, separate processes, one un-warmed run each, stream returned identical counts and means within rtol 1e-10 compared to chromosome backend. Chromosome 0.710 seconds, peak RSS 112.1 MiB; stream 38.683 seconds, peak RSS 110.6 MiB. This data set is too small to demonstrate memory benefit. The 54x slowdown makes this implementation unsuitable for throughput-sensitive workloads. It does not provide a strict total process memory budget, does not bound loaded BEDPE or expected, and uses Python/Numpy rather than the Rust core for per-window work. No parallel stream. It is an exploratory implementation, not a completed optimized block engine. Future work should batch spatially nearby windows and track I/O buffer allocation, plus test high-depth data.

## Version 0.1.3
Streaming now reads fixed-size dense tiles using Cooler and retains an LRU cache with default payload cap 32 MiB. Cache is local to a chromosome. Windows spanning tile boundaries are reconstructed before per-pixel mask, weights and expected. Eight installed-wheel tests pass, including tile size 2 and 32 byte cache, covering eviction, boundaries, duplicates, O/E and signed masks.

Single un-warmed process on the same 10 kb Scc1-control input and 3331 loop list: cached stream 13.333s, RSS 131.6 MiB; previous un-cached window mode 38.683s, 110.6 MiB; whole-chromosome 0.710s, 112.1 MiB. The previous comparison was made in a different process/session; neither has repeats and import overhead is in peak RSS. Raw, min_diag=2, one worker. Counts identical and means agree with prior chromosome run at rtol 1e-10 and atol 1e-12. Cache accelerates this sample but increases peak memory, and is still much slower than chromosome mode. This is not a strict RSS budget. No high-depth or 5 kb benchmark, CLI exposes backend but tuning is through low-level Python API only. No macOS validation. More scalable work requires grouped, sparse block reads with bounded buffers and formal resource accounting.

## Locality experiment after 0.1.3
Streaming now sorts input pairs by row tile and then column before fetching. Duplicate pairs are preserved. Summation order changes; floating-point results are checked with tolerances. Low-level sort_pairs=False reproduces the former input order. With 230 chr1 pairs from the public Rao example shuffled with seed 31, flank 10 bins, 128-bin tiles, 2 MiB payload cache, one warmup and three repeats in separate processes, median unsorted 2.481 s and sorted 1.385 s. Chromosome mode 0.0327 s. Peak RSS including process/imports 110.9, 110.8, 110.4 MiB respectively. See benchmarks/locality_results.json. Input is small and warm cache, so these figures do not predict large datasets. Count arrays match and means meet rtol 1e-10/atol 1e-12. Eight tests pass including sorted versus unsorted with NaN, duplicates, boundary crossings and tiny cache. This is Python scheduling, still single-threaded and not a hard memory budget. No high-depth validation. No rebuilt wheel in this checkpoint.

## Cooler handle experiment
A persistent file handle prototype had no convincing gain in a repeated same-machine comparison. The prototype was reverted to avoid relying on a lower-level interface without evidence of improvement. See benchmarks/file_handle_experiment.md. Numerical comparisons and eight tests passed. No new wheel was built.

## Sparse row block experiment
A prototype reused sparse chromosome-wide row blocks instead of dense 2D cached tiles. It was tested on 230 shuffled chr1 anchors (seed 31), same 10kb control fixture, 21x21 window, 128-bin blocks, 2 MiB cache, min_diag=2, one warm-up and three timed repeats in independent processes. All count arrays agree and means agree within rtol=1e-10/atol=1e-12. Medians and peak RSS MiB: unsorted tile 2.507 s/110.6; sorted tile 1.359 s/110.8; sparse row blocks 1.676 s/114.4; whole chromosome 0.0286 s/110.4. Performance is input-specific; this tiny example is not evidence about high-depth datasets. The prototype loads all columns in each row block, potentially large temporary buffers, and does not provide a strict process memory budget. Prototype saved separately for study but not enabled in package, since no gain in this test and additional risks. Script refers to the prototype and is not runnable without explicitly copying it to a temporary import path. No new wheel.

## Direct tile I/O (source only)
Stream reads bin1 offsets once per chromosome, scanning at most 65,536 pixels per batch per tile. Symmetric-upper tiles are reflected, square storage retains orientation. Requires standard unique Cooler pixels. Extra memory includes O(chromosome bins) offsets. Wide rows may be scanned repeatedly.

See benchmarks/direct_io.json. Run PYTHONPATH=python python benchmarks/locality.py sorted on 81dbfb6 (old) and this revision (new), and use chromosome for chr. Scc1-control chr1, 230 shuffled pairs, 128-bin tiles, 2 MiB payload, warm median of three. For fullchromosome and fullstream use benchmarks/stream.py with the corresponding backend once each (default tiles/cache). Counts matched exactly and means matched at rtol=1e-10, atol=1e-12 with equal NaNs within each comparison. The small control map does not establish high-depth speed or memory savings. No Rust kernel changes.

## Chromosome memory stress test
For symmetric-upper and min_diag >= 0, filter cis entries in 262144-pixel batches. Allocate output capacity for the full row span including trans entries. Internal CSR buffers can be reused while public CSR inputs remain protected by a copy. No hard memory bound or native Rust HDF5 implementation.

Run PYTHONPATH=python python benchmarks/depth.py generate once, then replace generate with chromosome or stream in fresh Linux processes. depth_results.json records three runs (unsuffixed, 1, 2). Before uses python/hicpileup.py from 6b344cb. Deterministic synthetic 5 kb bins, 12000 rows of 1024 contacts extending into chromosome b, 3000 anchors. Highly compressible counts and regular row lengths are artificial. Median peak RSS 622.57 to 268.25 MiB, stream 156.96 MiB. Timing includes I/O, uncontrolled OS cache.

Real rows use benchmarks/stream.py on Scc1-control. The single fresh-process chromosome run slowed from 0.675 to 1.091 seconds. Alternating old/new calls in a shared process after one warmup each gave medians 0.403 and 0.308 seconds. Timing is variable. No reliable real-data speedup inferred. For each dataset counts matched exactly and means matched with equal NaNs, rtol=1e-10 and atol=1e-12.

## 0.1.4 native reader and distribution
Rust reads pixel batches using the HDF5 library loaded by h5py. Python handles file selection, weights, row offsets and allocation. Native is opt-in for nonnegative signed masks and symmetric-upper only. A Linux CPython 3.12 wheel passed 12 Python tests and a two-thread KO CLI comparison. Cargo passed one reader unit test. The workflow is supplied for future Linux CI runs.

Cooltools 0.7.1 matched both 3331-pair raw examples exactly in means and counts (native_reference.json). Balanced and O/E native comparisons used synthetic .mcool data. Median seconds / peak MiB from native_results.json:

| Dataset | chromosome | native | stream |
|---|---|---|---|
| Scc1-control | 0.552 / 114.5 | 0.551 / 111.9 | 0.884 / 127.7 |
| synthetic band | 0.771 / 267.4 | 0.805 / 264.7 | 1.324 / 157.1 |

Keep chromosome as default. A small memory reduction and variable timing do not establish a meaningful speed advantage. High-depth experimental validation remains open.
