# Persistent Cooler HDF5 handle experiment

A prototype kept an HDF5 handle open and called cooler.api.matrix for each tile, while the baseline used Cooler's public matrix selector. Both used identical sorted 230 chr1 example anchors, 128 bin tiles, a 2 MiB payload cache and three warm measurements in separate processes. Both performed an initial unmeasured warmup. Scientific outputs passed allclose and count comparison within each run against chromosome mode. RSS includes process startup, Python and dependencies. Cooler 0.12.1, Linux x86_64. Times in seconds.

| Method | Prior public selector | Persistent handle prototype |
|---|---:|---:|
| Sorted streaming, three samples | 1.5665, 1.5066, 1.4149 | 1.4634, 1.3988, 1.5692 |
| Median | 1.5066 | 1.4634 |
| RSS MiB | 111.4 | 111.2 |

Single small input with three repeats and sequential non-interleaved runs. No convincing speedup; medians differ by 2.9% and samples overlap. Prototype was reverted. This experiment does not establish other datasets or I/O patterns cannot benefit. Large sparse block reads and high-depth testing remain outstanding.
