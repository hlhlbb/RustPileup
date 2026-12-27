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
