# Large real contact-map comparison

This benchmark asks how much wall time and peak process memory are needed for a single aggregate mean. Individual snippets, rescaling, enrichment scores and significance estimates are outside this comparison. The RustPileup source tested is commit 61d1e0c, version 0.1.4. The chromosome backend uses Python and NumPy for indexed upper-triangle reads and Rust for CSR aggregation. The optional native reader was not used.

## Inputs

- [Open2C external test collection](https://raw.githubusercontent.com/open2c/cooltools/master/datasets/external_test_files.tsv), HFF_MicroC and HFF_CTCF_binding. The downloaded HFF map and CTCF file matched the published MD5 checksums. The fetch script additionally checks SHA-256. At 1 kb, the hg38 HFF Micro-C map contains 76,464,322 stored pixels and a count sum of 463,676,902. These figures describe the file resolution, including trans pixels. Only cis windows contribute. It contains chr2 and chr17. Bin the supplied CTCF midpoint positions, deduplicate bins, then pair all sites on the same chromosome 100–500 kb apart, inclusive, regardless of strand. This gives 27,864 and 28,022 unique pairs. These are candidate site pairs, not a loop call set.
- [Coolpuppy examples](https://github.com/open2c/coolpuppy/tree/e7b8bb832b4e924869ff94e2f4ae180812e04460/docs/source/Examples), Scc1-KO and CH12_loops_Rao. This 10 kb map has 3,973,096 stored pixels and a count sum of 9,192,043. Deduplicate the union of both anchor columns by midpoint bin and form all cis pairs 100 kb to 10 Mb apart, inclusive. The 160,430 unique pairs on 20 chromosomes test many windows on a small map, not deep whole-genome sequencing. They are not 160,430 experimentally identified loops.

## Protocol

All methods receive the same sorted BEDPE intervals aligned to whole bins. No input rows are repeated. Each window is 21 by 21 bins. Keep column minus row at least 2. No random control shifts. Multiplicative weight is used for the balanced comparison. The script times file opening, BEDPE parsing, pileup and mean aggregation, excluding imports, input preparation and output serialization. Cooltools also computes finite counts from its stack to match the RustPileup output. Coolpuppy supplies the mean and total number of windows here. Its per-pixel valid counts were not compared. Peak RSS is Linux ru_maxrss divided by 1024, including interpreter and imports. Tools run sequentially, each in a fresh process with one worker and numerical thread pools set to one. No CPU pinning or cache flushing. Both raw comparisons rotate execution order over three rounds. Balanced HFF was measured once. Do not interpret single runs as stable timings.

Each mean is compared to RustPileup with equal NaN masks and tolerance rtol=1e-10, atol=1e-12. Finite counts must match Cooltools exactly. The comparison is end-to-end for an aggregate. Cooltools returns an additional per-window stack, useful for other work. Both reference paths fetch sparse regions through Cooler. Avoiding a full symmetric chromosome CSR and a per-window stack can save memory. These runs do not isolate a programming-language effect.

## Reproduction

Linux x86-64, AMD EPYC 9V74 virtualized host, Python 3.12.16. Install Rust stable and use a fresh Python environment. From the project root run

```sh
python -m pip install . numpy==2.3.5 scipy==1.17.0 pandas==2.2.3 cooler==0.12.1 h5py==3.16.0 bioframe==0.8.0 cooltools==0.7.1 coolpuppy==1.2.0 matplotlib==3.10.8
python benchmarks/fetch.py
python benchmarks/large_inputs.py
python benchmarks/large_suite.py fresh-run
python benchmarks/large_plot.py
```

Use a new output directory for an independent run. An existing directory resumes cached measurements. The archive includes original per-run outputs in measured/ for audit. The input data are downloaded separately. The runner writes large_results.json and the plot script writes HFF.png in benchmarks/. The experiment does not cover multicore scaling, other resolutions, all-pairs trans queries, whole-genome deep Hi-C, or O/E.

## Primary outcome

| HFF raw, 3 processes each | Median seconds (min–max) | Median peak MiB | Maximum absolute mean difference |
|---|---:|---:|---:|
| RustPileup chromosome | 5.59 (4.93–6.25) | 820.3 | reference |
| Cooltools | 26.10 (20.70–27.23) | 4777.2 | 0 |
| Coolpuppy | 22.89 (21.10–23.96) | 4802.1 | 0 |

The ratio of median elapsed times was 4.67 for Cooltools and 4.10 for Coolpuppy relative to RustPileup. The slowest RustPileup run finished before the fastest comparison run. All three methods processed 55,886 pairs. All 441 mean cells agreed exactly for the raw data. All Cooltools valid counts agreed as well.

![Wall time and peak RSS](HFF.png)

## HFF balanced, single-run numerical check

| Tool | Seconds | Peak MiB | Maximum absolute mean difference |
|---|---:|---:|---:|
| RustPileup | 5.62 | 821.0 | reference |
| Cooltools | 27.54 | 5220.4 | 4.825e-18 |
| Coolpuppy | 27.12 | 5223.1 | 1.084e-19 |

The HFF balancing column contains 26,067 missing weights out of 325,452 bins. Per-pixel valid counts matched Cooltools exactly. Timing here is descriptive only.

## Additional Hi-C window-count stress test

On 160,430 distinct re-paired anchors, median time and peak RSS were 0.983 s and 148.0 MiB for RustPileup, 13.601 s and 1650.1 MiB for Cooltools, and 22.645 s and 446.2 MiB for Coolpuppy. The raw means agreed exactly across all nine processes. The large number of windows on a relatively small mouse map makes this a distinct workload from the HFF comparison.
