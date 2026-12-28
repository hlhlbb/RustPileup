# 0.4.0

- Move parallel aggregation into Rust with disjoint row ownership.
- Count implicit zeros by interval updates in eligible sparse windows. Retain pixel-level checks for O/E and missing weights.
- Rebuild the Python module and Rust library together. The private kernel ABI changed.

# 0.3.0

- Add BED, optional strand reversal and one-based group columns.
- Reuse one chromosome matrix for multiple groups in chromosome and native readers.

# 0.2.0

- Add plotting, mouse data notebook, package metadata and experimental Windows DLL handling.

# 0.1.5

- Preserve numeric chromosome labels when matching expected tables for O/E.
- Check required columns, distance units and optional resolution metadata. Four-column tables still require independent resolution verification.
- Reject empty pairs, invalid masks and invalid window sizes consistently across readers.
- Include the original 21 benchmark measurements from 0.1.4 for audit.
- Declare h5py as a direct dependency.

The Linux CPython 3.12 wheel passed 16 Python tests and raw native comparisons against Cooltools 0.7.1 on Scc1-control and KO. Each comparison used 3,331 pairs and matched both mean and valid counts exactly. The Rust reader test passed separately.
