"""Experimental single-chromosome CSR pileup."""

from pathlib import Path
import ctypes, sys
import numpy as np
from scipy.sparse import issparse

name = "libhic_pileup.dylib" if sys.platform == "darwin" else "libhic_pileup.so"
if sys.platform == "win32":
    name = "hic_pileup.dll"
import sysconfig

local = (
    Path(__file__)
    .resolve()
    .with_name("_hic_kernel" + sysconfig.get_config_var("EXT_SUFFIX"))
)
lib = ctypes.CDLL(
    str(
        local
        if local.exists()
        else Path(__file__).resolve().parents[1] / "target" / "release" / name
    )
)
f = lib.pileup_csr
f.argtypes = (
    [ctypes.c_void_p] * 6
    + [ctypes.c_size_t] * 5
    + [ctypes.c_int64]
    + [ctypes.c_void_p] * 2
)
f.restype = ctypes.c_int


def _validate_inputs(n, pairs, half_window, threads, min_diag):
    if type(half_window) is not int or half_window < 0:
        raise ValueError("half_window must be nonnegative integer")
    pairs = np.asarray(pairs)
    if pairs.ndim != 2 or pairs.shape[1] != 2 or pairs.dtype.kind not in "iu":
        raise ValueError("pairs must be integer (N,2)")
    if pairs.size and (np.any(pairs < 0) or np.any(pairs >= n)):
        raise ValueError("anchor out of bounds")
    if not len(pairs):
        raise ValueError("no pairs")
    if type(threads) is not int or not 1 <= threads <= 256:
        raise ValueError("invalid threads")
    if min_diag is None:
        min_diag = -(2**31)
    if isinstance(min_diag, bool) or not isinstance(min_diag, (int, np.integer)) or not -(2**31) <= min_diag < 2**31:
        raise ValueError("invalid min_diag")
    return pairs, int(min_diag)


def pileup_csr(
    matrix, pairs, half_window, weights=None, expected=None, *, min_diag=None, threads=1
):
    return _pileup_csr(matrix, pairs, half_window, weights, expected,
                       min_diag=min_diag, threads=threads, owned=False)


def _pileup_csr(matrix, pairs, half_window, weights, expected, *, min_diag, threads, owned):
    if (
        not issparse(matrix)
        or matrix.format != "csr"
        or matrix.shape[0] != matrix.shape[1]
    ):
        raise ValueError("matrix must be square CSR")
    if matrix.shape[0] > np.iinfo(np.int32).max:
        raise ValueError("matrix too large for int32 indices")
    pairs, min_diag = _validate_inputs(matrix.shape[0], pairs, half_window, threads, min_diag)
    if matrix.dtype.kind not in "fiu":
        raise TypeError("real matrix required")
    matrix = matrix.astype(np.float64, copy=not owned)
    matrix.check_format(full_check=True)
    matrix.sum_duplicates()
    matrix.sort_indices()
    n = matrix.shape[0]
    ptr = np.require(matrix.indptr, dtype=np.int64, requirements=["C", "A"])
    ix = np.require(matrix.indices, dtype=np.int32, requirements=["C", "A"])
    val = np.require(matrix.data, dtype=np.float64, requirements=["C", "A"])
    pairs = np.require(pairs, dtype=np.int64, requirements=["C", "A"])
    if weights is None:
        weights = np.ones(n)
    weights = np.require(weights, dtype=np.float64, requirements=["C", "A"])
    if weights.shape != (n,):
        raise ValueError("weights length must equal number of bins")
    use_expected = expected is not None
    if expected is None:
        expected = np.ones(n)
    expected = np.require(expected, dtype=np.float64, requirements=["C", "A"])
    if expected.shape != (n,):
        raise ValueError("expected must have one value per bin distance")
    w = 2 * half_window + 1

    def work(chunk):
        sums = np.zeros((w, w))
        counts = np.zeros((w, w), dtype=np.uint64)
        code = f(
            ptr.ctypes.data,
            ix.ctypes.data,
            val.ctypes.data,
            chunk.ctypes.data,
            weights.ctypes.data,
            expected.ctypes.data,
            n,
            len(val),
            len(chunk),
            half_window,
            int(use_expected),
            min_diag,
            sums.ctypes.data,
            counts.ctypes.data,
        )
        if code:
            raise ValueError(f"invalid input, Rust error {code}")
        return sums, counts

    if threads == 1:
        sums, counts = work(pairs)
    else:
        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(threads) as pool:
            results = pool.map(work, np.array_split(pairs, min(threads, len(pairs))))
            sums, counts = next(results)
            for s, c in results:
                sums += s
                counts += c
    mean = np.full_like(sums, np.nan)
    np.divide(sums, counts, out=mean, where=counts > 0)
    return mean, counts


def _read_upper(group, lo, hi, batch=262144):
    """Compact cis pixels into owned CSR buffers, including split and empty rows."""
    from scipy.sparse import csr_matrix

    ptr = group["indexes/bin1_offset"][lo:hi+1].astype(np.int64)
    columns, counts = group["pixels/bin2_id"], group["pixels/count"]
    capacity = int(ptr[-1] - ptr[0])
    dtype = np.int32 if max(capacity, hi-lo) <= np.iinfo(np.int32).max else np.int64
    indices = np.empty(capacity, dtype=dtype)
    data = np.empty(capacity, dtype=np.float64)
    compact = np.zeros_like(ptr)
    used = 0
    first = 0
    for start in range(int(ptr[0]), int(ptr[-1]), batch):
        stop = min(start + batch, int(ptr[-1]))
        col = columns[start:stop]
        keep = (col >= lo) & (col < hi)
        prefix = np.empty(len(col)+1, dtype=np.int64)
        prefix[0] = 0
        np.cumsum(keep, out=prefix[1:])
        # Every row boundary in this batch maps to its retained pixel count.
        last = np.searchsorted(ptr, stop, side="right")
        compact[first:last] = used + prefix[ptr[first:last]-start]
        first = last
        end = used + int(prefix[-1])
        indices[used:end] = col[keep] - lo
        data[used:end] = counts[start:stop][keep]
        used = end
    return csr_matrix((data[:used], indices[:used], compact), shape=(hi-lo, hi-lo))


def _read_native(group, lo, hi, batch=262144):
    """Use the HDF5 runtime already loaded by h5py, including its lock."""
    import h5py
    from h5py._objects import phil
    from scipy.sparse import csr_matrix

    if not (0 < batch <= 262144 and 0 <= lo < hi and hi-lo <= 2**31-1):
        raise ValueError("invalid native read dimensions")
    try:
        read = ctypes.CDLL(h5py.h5d.__file__).H5Dread
    except (OSError, AttributeError) as exc:
        raise RuntimeError("H5Dread unavailable, use backend='chromosome'") from exc
    fn = lib.read_cis_batch
    fn.restype = ctypes.c_int64
    fn.argtypes = ([ctypes.c_void_p] + [ctypes.c_int64]*8 +
                   [ctypes.c_size_t]*2 + [ctypes.c_void_p]*3)
    ptr = group["indexes/bin1_offset"][lo:hi+1].astype(np.int64)
    cols, vals = group["pixels/bin2_id"], group["pixels/count"]
    if (ptr.shape != (hi-lo+1,) or ptr[0] < 0 or np.any(ptr[1:] < ptr[:-1])
            or cols.ndim != 1 or vals.shape != cols.shape or ptr[-1] > len(cols)
            or cols.dtype.kind not in "iu" or vals.dtype.kind not in "iuf"):
        raise ValueError("invalid Cooler pixel arrays or offsets")
    capacity = int(ptr[-1]-ptr[0])
    ix = np.zeros(capacity, dtype=np.int32)
    data = np.zeros(capacity, dtype=np.float64)
    compact = np.zeros_like(ptr)
    used = first = 0
    file_space = cols.id.get_space()
    for start in range(int(ptr[0]), int(ptr[-1]), batch):
        stop = min(start+batch, int(ptr[-1]))
        size = stop-start
        last = np.searchsorted(ptr, stop, side="right")
        bounds = ptr[first:last]-start
        mem = h5py.h5s.create_simple((size,))
        file_space.select_hyperslab((start,), (size,))
        with phil:
            kept = fn(read, cols.id.id, vals.id.id, h5py.h5t.NATIVE_INT64.id,
                      h5py.h5t.NATIVE_DOUBLE.id, mem.id, file_space.id, lo, hi,
                      size, len(bounds), bounds.ctypes.data, ix[used:].ctypes.data,
                      data[used:].ctypes.data)
        if kept < 0:
            raise OSError(f"native HDF5 read failed at pixel {start}")
        compact[first:last] = used+bounds
        used += kept
        first = last
    return csr_matrix((data[:used], ix[:used], compact), shape=(hi-lo, hi-lo))


def _load_chrom(clr, chromosome, balance, min_diag, native):
    lo, hi = map(int, clr.extent(chromosome))
    # For a signed nonnegative cutoff the kernel never queries the lower triangle.
    # Read contiguous rows once and remove contacts outside this chromosome.
    if min_diag is not None and min_diag >= 0 and clr.storage_mode == "symmetric-upper":
        with clr.open() as group:
            reader = _read_native if native else _read_upper
            matrix = reader(group, lo, hi)
    elif native:
        raise ValueError("native requires symmetric-upper and min_diag >= 0")
    else:
        matrix = clr.matrix(balance=False, sparse=True).fetch(chromosome).tocsr()
    weights = clr.bins().fetch(chromosome)["weight"].to_numpy() if balance else None
    return matrix, weights


def pileup_cooler(
    uri,
    chromosome,
    pairs,
    half_window,
    balance=False,
    expected=None,
    *,
    min_diag=None,
    threads=1,
    native=False,
):
    """Read one chromosome into memory using cooler. Pairs are chromosome-local bin indices.
    Multiplicative 'weight' is supported; expected must match raw/balanced mode.
    """
    import cooler

    clr = uri if isinstance(uri, cooler.Cooler) else cooler.Cooler(uri)
    lo, hi = map(int, clr.extent(chromosome))
    pairs, min_diag = _validate_inputs(hi-lo, pairs, half_window, threads, min_diag)
    matrix, weights = _load_chrom(clr, chromosome, balance, min_diag, native)
    return _pileup_csr(
        matrix,
        pairs,
        half_window,
        weights,
        expected,
        min_diag=min_diag,
        threads=threads,
        owned=True,
    )


def pileup_cooler_stream(
    uri,
    chromosome,
    pairs,
    half_window,
    balance=False,
    expected=None,
    *,
    min_diag=None,
    threads=1,
    tile_bins=256, cache_bytes=32*1024*1024, sort_pairs=True,
):
    """Fetch one bounded window at a time; memory is not a process-wide limit."""
    import cooler

    clr = uri if isinstance(uri, cooler.Cooler) else cooler.Cooler(uri)
    base, stop = map(int, clr.extent(chromosome))
    n = stop - base
    pairs, min_diag = _validate_inputs(n, pairs, half_window, threads, min_diag)
    if expected is not None:
        expected = np.asarray(expected, dtype=np.float64)
    if threads != 1:
        raise ValueError("streaming currently supports threads=1")
    if expected is not None and np.asarray(expected).shape != (n,):
        raise ValueError("expected must have one value per bin distance")
    weights = (
        clr.bins().fetch(chromosome)["weight"].to_numpy() if balance else np.ones(n)
    )
    w = 2 * half_window + 1
    sums, counts = np.zeros((w, w)), np.zeros((w, w), dtype=np.uint64)
    from collections import OrderedDict
    if type(tile_bins) is not int or tile_bins < 1 or type(cache_bytes) is not int or cache_bytes < 0:
        raise ValueError("invalid tile or cache size")
    upper = clr.storage_mode == "symmetric-upper"
    with clr.open() as group:
        offsets = group["indexes/bin1_offset"][base:base+n+1]
        columns = group["pixels/bin2_id"]
        values = group["pixels/count"]

        def read_tile(tr, tc):
            if upper and tr > tc:
                return read_tile(tc, tr).T
            r, c = tr * tile_bins, tc * tile_bins
            height, width = min(tile_bins, n-r), min(tile_bins, n-c)
            tile = np.zeros((height, width), dtype=values.dtype)
            ptr = offsets[r:r+height+1]
            # Bound temporary pixel buffers even for very deep rows.
            for start in range(int(ptr[0]), int(ptr[-1]), 65536):
                span = slice(start, min(start+65536, int(ptr[-1])))
                col = columns[span]
                hits = np.flatnonzero((col >= base+c) & (col < base+c+width))
                if not hits.size:
                    continue
                i = np.searchsorted(ptr, start+hits, side="right")-1
                j = col[hits].astype(np.int64) - (base+c)
                tile[i, j] = values[span][hits]
                if upper and tr == tc:
                    tile[j, i] = tile[i, j]
            return tile

        cache = OrderedDict()
        used = 0
        def get_tile(tr, tc):
            nonlocal used
            key = (tr,tc)
            if key in cache:
                cache.move_to_end(key)
                return cache[key]
            arr = read_tile(tr, tc)
            if arr.nbytes <= cache_bytes:
                while used+arr.nbytes > cache_bytes:
                    _, old=cache.popitem(last=False)
                    used-=old.nbytes
                cache[key]=arr
                used+=arr.nbytes
            return arr
        # Group neighboring windows to improve locality; duplicate pairs are retained.
        # Stable sort yields reproducible summation for a fixed input.
        if sort_pairs:
            order = np.lexsort((pairs[:, 1], pairs[:, 0] // tile_bins))
            pairs = pairs[order]
        for x, y in pairs:
            x, y = int(x), int(y)
            r0, r1 = max(0, x - half_window), min(n, x + half_window + 1)
            c0, c1 = max(0, y - half_window), min(n, y + half_window + 1)
            a = np.empty((r1-r0,c1-c0),dtype=float)
            for tr in range(r0//tile_bins,(r1-1)//tile_bins+1):
                for tc in range(c0//tile_bins,(c1-1)//tile_bins+1):
                    rr0,cc0=tr*tile_bins,tc*tile_bins
                    ar,br=max(r0,rr0),min(r1,rr0+tile_bins)
                    ac,bc=max(c0,cc0),min(c1,cc0+tile_bins)
                    a[ar-r0:br-r0,ac-c0:bc-c0]=get_tile(tr,tc)[ar-rr0:br-rr0,ac-cc0:bc-cc0]
            rows, cols = np.arange(r0, r1), np.arange(c0, c1)
            a *= weights[rows, None] * weights[None, cols]
            delta = cols[None, :] - rows[:, None]
            if min_diag is not None:
                a[delta < min_diag] = np.nan
            if expected is not None:
                e = np.asarray(expected)[np.abs(delta)]
                with np.errstate(divide="ignore", invalid="ignore"):
                    a = np.where(np.isfinite(e) & (e > 0), a / e, np.nan)
            valid = np.isfinite(a)
            ri, ci = r0 - (x - half_window), c0 - (y - half_window)
            region = np.s_[ri : ri + r1 - r0, ci : ci + c1 - c0]
            sums[region] += np.where(valid, a, 0)
            counts[region] += valid
    mean = np.divide(sums, counts, out=np.full_like(sums, np.nan), where=counts > 0)
    return mean, counts


def _read_expected(source, resolution):
    import pandas as pd

    table = pd.read_csv(source, sep="\t", dtype={"region1": str, "region2": str},
                        keep_default_na=False,
                        na_values={"balanced.avg": ["", "NA", "NaN", "nan", "N/A", "<NA>"]})
    missing = {"region1", "region2", "dist", "balanced.avg"} - set(table)
    if missing:
        raise ValueError("missing expected columns: " + ", ".join(sorted(missing)))
    dist = pd.to_numeric(table["dist"], errors="raise")
    if not np.isfinite(dist).all() or (dist < 0).any() or (dist % 1 != 0).any():
        raise ValueError("expected dist must be a nonnegative integer in bins")
    table["dist"] = dist
    table["balanced.avg"] = pd.to_numeric(table["balanced.avg"], errors="raise")
    for key in ("resolution", "binsize", "bin_size"):
        if key in table and not (pd.to_numeric(table[key]) == resolution).all():
            raise ValueError("expected resolution disagrees with Cooler bin size")
    if "dist_bp" in table:
        if not (pd.to_numeric(table["dist_bp"]) == dist * float(resolution)).all():
            raise ValueError("expected dist_bp disagrees with Cooler bin size")
    return table


def pileup(
    contact_map,
    features,
    flank,
    normalization="raw",
    expected=None,
    threads=1,
    min_diag=None,
    backend="chromosome",
    *,
    feature_format="bedpe",
    groupby=None,
    orient=False,
):
    """Fixed-bin cis BEDPE. O/E expects balanced.avg by chromosome and dist."""
    import cooler, pandas as pd

    if backend not in ("chromosome", "stream", "native"):
        raise ValueError("unknown backend")
    c = cooler.Cooler(str(contact_map))
    res = c.binsize
    if not res or type(flank) is not int or flank < 0 or flank % res:
        raise ValueError("fixed bins and aligned flank required")
    if normalization not in ("raw", "balanced", "oe") or (normalization == "oe") != (
        expected is not None
    ):
        raise ValueError("supply expected only and always for oe")
    table = _read_expected(expected, res) if expected is not None else None
    if feature_format not in ("bed", "bedpe"):
        raise ValueError("feature_format must be bed or bedpe")
    bed = feature_format == "bed"
    width = 3 if bed else 6
    if groupby is not None and (type(groupby) is not int or groupby <= width):
        raise ValueError("groupby must be a one-based annotation column")
    extra = set()
    if groupby is not None:
        extra.add(groupby-1)
    if orient:
        extra.update([5] if bed else [8, 9])
    columns = sorted(set(range(width)) | extra)
    df = pd.read_csv(features, sep="\t", header=None, comment="#", usecols=columns,
                     dtype={k: str for k in {0, 3} | extra}, keep_default_na=False)
    df["group"] = df[groupby-1] if groupby is not None else "all"
    if (df["group"].str.strip() == "").any():
        raise ValueError("empty group label")
    for key, col in (("row", 5 if bed else 8), ("col", 5 if bed else 9)):
        df[key] = df[col] if orient else "+"
        if not df[key].isin(["+", "-"]).all():
            raise ValueError("orientation requires + or - strands")
    if bed:
        for k in range(3):
            df[k+3] = df[k]
    sizes = c.chromsizes.to_dict()
    for col in (0, 3):
        if not df[col].isin(sizes).all():
            raise ValueError("unknown chromosome")
        a, b = df[col + 1], df[col + 2]
        if (
            a.dtype.kind != "i"
            or b.dtype.kind != "i"
            or ((a < 0) | (b <= a) | (b > df[col].map(sizes))).any()
        ):
            raise ValueError("invalid BEDPE coordinates")
    cis = df[df[0] == df[3]]
    if cis.empty:
        raise ValueError("no cis pairs")
    totals = {}
    for chrom, part in cis.groupby(0, sort=True):
        e = None
        if table is not None:
            sub = table[(table.region1 == chrom) & (table.region2 == chrom)]
            if sub.empty or sub.dist.duplicated().any():
                raise ValueError("expected needs one series per chromosome")
            e = (
                sub.set_index("dist")["balanced.avg"]
                .reindex(range((sizes[chrom] + res - 1) // res))
                .to_numpy()
            )
        if backend != "stream":
            matrix, weights = _load_chrom(c, chrom, normalization != "raw",
                                          min_diag, backend == "native")
        for (group, row, col), chunk in part.groupby(["group", "row", "col"], sort=False):
            pairs = np.column_stack([
                (chunk[i] + (chunk[i+1] - chunk[i]) // 2) // res for i in (1, 4)
            ])
            half = int(flank // res)
            if backend == "stream":
                m, n = pileup_cooler_stream(c, chrom, pairs, half, normalization != "raw",
                                            e, min_diag=min_diag, threads=threads)
            else:
                m, n = _pileup_csr(matrix, pairs, half, weights, e, min_diag=min_diag,
                                   threads=threads, owned=True)
            sl = np.s_[::(-1 if row == "-" else 1), ::(-1 if col == "-" else 1)]
            if group not in totals:
                totals[group] = [np.zeros_like(m), np.zeros_like(n), 0]
            acc = totals[group]
            acc[0] += (np.where(n, m, 0) * n)[sl]
            acc[1] += n[sl]
            acc[2] += len(chunk)
        if backend != "stream":
            del matrix, weights

    labels = sorted(totals)
    metadata = dict(feature_format=feature_format, oriented=orient)
    if groupby is None:
        total, counts, _ = totals["all"]
    else:
        total = np.stack([totals[g][0] for g in labels])
        counts = np.stack([totals[g][1] for g in labels])
        metadata.update(groups=np.array(labels), group_sizes=np.array([totals[g][2] for g in labels]))
    mean = np.divide(total, counts, out=np.full_like(total, np.nan), where=counts > 0)
    return dict(
        mean=mean,
        valid_counts=counts,
        n_pairs=len(cis),
        skipped_trans=len(df) - len(cis),
        resolution=int(res),
        flank=flank,
        normalization=normalization,
        min_diag=str(min_diag),
        threads=threads,
        backend=backend,
        **metadata,
    )


def plot(result, path=None, *, ax=None, cmap="magma", **kwargs):
    """Plot a mean matrix, optionally saving a figure. Requires hicpileup[plot]."""
    import matplotlib.pyplot as plt

    mean = np.asarray(result["mean"])
    if mean.ndim != 2:
        raise ValueError("select a single group to plot")
    if ax is None:
        _, ax = plt.subplots(figsize=(5, 4), layout="constrained")
    limit = (float(result["flank"]) + float(result["resolution"]) / 2) / 1000
    im = ax.imshow(mean, extent=(-limit, limit, limit, -limit),
                   interpolation="nearest", cmap=cmap, **kwargs)
    ax.set(xlabel="Anchor 2 offset (kb)", ylabel="Anchor 1 offset (kb)",
           title=f'{int(result["n_pairs"]):,} windows')
    ax.figure.colorbar(im, ax=ax, label=str(result["normalization"]))
    if path is not None:
        ax.figure.savefig(path, dpi=180)
    return ax


def main():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("cool")
    p.add_argument("bedpe")
    p.add_argument("output")
    p.add_argument("--flank", type=int, required=True)
    p.add_argument("--normalization", choices=["raw", "balanced", "oe"], default="raw")
    p.add_argument("--expected")
    p.add_argument("--min-diag", type=int)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--backend", choices=["chromosome", "stream", "native"], default="chromosome")
    p.add_argument("--format", choices=["bedpe", "bed"], default="bedpe")
    p.add_argument("--group-col", type=int, help="one-based annotation column")
    p.add_argument("--orient", action="store_true")
    a = p.parse_args()
    np.savez(
        a.output,
        **pileup(
            a.cool,
            a.bedpe,
            a.flank,
            a.normalization,
            a.expected,
            a.threads,
            a.min_diag,
            a.backend,
            feature_format=a.format, groupby=a.group_col, orient=a.orient,
        ),
    )


if __name__ == "__main__":
    main()
