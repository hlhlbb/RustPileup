import unittest, tempfile
from pathlib import Path
import numpy as np, pandas as pd, cooler, cooltools
from hicpileup import pileup_cooler


class TestCooler(unittest.TestCase):
    def test_against_cooltools(self):
        with tempfile.TemporaryDirectory() as d:
            p = str(Path(d) / "small.cool")
            n = 12
            res = 1000
            bins = pd.DataFrame(
                {
                    "chrom": ["chr1"] * n,
                    "start": np.arange(n) * res,
                    "end": np.arange(1, n + 1) * res,
                    "weight": np.linspace(0.5, 1.5, n),
                }
            )
            rng = np.random.default_rng(32)
            i, j = np.triu_indices(n)
            values = rng.integers(0, 8, len(i))
            sel = values != 0
            pixels = pd.DataFrame(
                {"bin1_id": i[sel], "bin2_id": j[sel], "count": values[sel]}
            )
            cooler.create_cooler(p, bins, pixels, ordered=True)
            pairs = np.array([[2, 6], [3, 8], [4, 10]])
            features = pd.DataFrame(
                {
                    "chrom1": "chr1",
                    "start1": pairs[:, 0] * res,
                    "end1": (pairs[:, 0] + 1) * res,
                    "chrom2": "chr1",
                    "start2": pairs[:, 1] * res,
                    "end2": (pairs[:, 1] + 1) * res,
                }
            )
            clr = cooler.Cooler(p)
            for balance in [False, True]:
                ours, counts = pileup_cooler(p, "chr1", pairs, 1, balance=balance)
                stack = cooltools.pileup(
                    clr,
                    features,
                    flank=res,
                    min_diag=0,
                    clr_weight_name="weight" if balance else None,
                )
                reference = np.nanmean(stack, axis=0)
                np.testing.assert_allclose(
                    ours, reference, rtol=1e-12, atol=1e-12, equal_nan=True
                )
                np.testing.assert_array_equal(counts, np.isfinite(stack).sum(axis=0))

    def test_multichrom_mcool(self):
        from hicpileup import pileup

        with tempfile.TemporaryDirectory() as d:
            uri = str(Path(d) / "demo.mcool") + "::/resolutions/10"
            bins = pd.DataFrame(
                dict(
                    chrom=["a"] * 3 + ["b"] * 3,
                    start=[0, 10, 20] * 2,
                    end=[10, 20, 30] * 2,
                    weight=np.ones(6),
                )
            )
            pixels = pd.DataFrame(
                dict(bin1_id=[0, 1, 3], bin2_id=[2, 2, 5], count=[3, 6, 12])
            )
            cooler.create_cooler(uri, bins, pixels, ordered=True)
            bed = Path(d) / "x.bedpe"
            bed.write_text(
                "a\t0\t10\ta\t20\t30\na\t0\t10\ta\t20\t30\nb\t0\t10\tb\t20\t30\na\t0\t10\tb\t20\t30\n"
            )
            result = pileup(uri, bed, 10, threads=2, min_diag=2)
            self.assertEqual(result["skipped_trans"], 1)
            self.assertEqual(result["mean"][1, 1], 6)
            self.assertEqual(result["valid_counts"].sum(), 3)
            exp = Path(d) / "exp.tsv"
            exp.write_text(
                "region1\tregion2\tdist\tbalanced.avg\na\ta\t2\t3\nb\tb\t2\t6\n"
            )
            self.assertAlmostEqual(pileup(uri, bed, 0, "oe", exp)["mean"][0, 0], 4 / 3)

    def test_upper_reader_filters_trans(self):
        from hicpileup import pileup_csr

        with tempfile.TemporaryDirectory() as d:
            p = str(Path(d) / "trans.cool")
            bins = pd.DataFrame(
                dict(
                    chrom=["a"] * 4 + ["b"] * 4,
                    start=[0, 10, 20, 30] * 2,
                    end=[10, 20, 30, 40] * 2,
                    weight=[1, 2, 3, 4] * 2,
                )
            )
            pixels = pd.DataFrame(
                dict(
                    bin1_id=[0, 0, 1, 1, 4, 5],
                    bin2_id=[2, 5, 2, 6, 7, 6],
                    count=[4, 55, 2, 33, 7, 8],
                )
            )
            cooler.create_cooler(p, bins, pixels, ordered=True)
            c = cooler.Cooler(p)
            for chrom in ["a", "b"]:
                full = c.matrix(balance=False, sparse=True).fetch(chrom).tocsr()
                for k in [-1, 0, 2]:
                    pairs = [[0, 2], [2, 1], [1, 3]]
                    m, n = pileup_cooler(p, chrom, pairs, 2, True, min_diag=k)
                    x, y = pileup_csr(full, pairs, 2, [1, 2, 3, 4], min_diag=k)
                    np.testing.assert_allclose(m, x, equal_nan=True)
                    np.testing.assert_array_equal(n, y)

    def test_stream_vs_full(self):
        from hicpileup import pileup_cooler_stream

        with tempfile.TemporaryDirectory() as d:
            p = str(Path(d) / "stream.cool")
            bins = pd.DataFrame(
                dict(
                    chrom=["a"] * 5,
                    start=np.arange(5) * 10,
                    end=np.arange(1, 6) * 10,
                    weight=[1.0, 2.0, np.nan, 3.0, 1.0],
                )
            )
            i, j = np.triu_indices(5)
            pixels = pd.DataFrame(dict(bin1_id=i, bin2_id=j, count=np.arange(len(i))))
            cooler.create_cooler(p, bins, pixels, ordered=True)
            pairs = np.array([[0, 0], [1, 4], [4, 1], [4, 4], [1, 4]])
            expected = np.array([1, 2, 0, 3, 4.0])
            for mask in [None, 0, 2, -1]:
                for balanced in [False, True]:
                    for e in [None, expected]:
                        a, b = pileup_cooler(
                            p, "a", pairs, 2, balanced, e, min_diag=mask
                        )
                        c, f = pileup_cooler_stream(
                            p, "a", pairs, 2, balanced, e, min_diag=mask, tile_bins=2, cache_bytes=32
                        )
                        np.testing.assert_allclose(a, c, equal_nan=True)
                        np.testing.assert_array_equal(b, f)
                        unsorted, un_counts = pileup_cooler_stream(
                            p, "a", pairs, 2, balanced, e, min_diag=mask,
                            tile_bins=2, cache_bytes=32, sort_pairs=False,
                        )
                        np.testing.assert_allclose(unsorted, c, equal_nan=True)
                        np.testing.assert_array_equal(un_counts, f)

    def test_stream_chunk_and_chromosome_boundaries(self):
        from hicpileup import pileup_cooler_stream
        with tempfile.TemporaryDirectory() as d:
            n = 400
            bins = pd.DataFrame({
                "chrom": ["a"] + ["b"] * n + ["c"],
                "start": [0] + list(range(n)) + [0],
            })
            bins["end"] = bins.start + 1
            for upper in (True, False):
                p = str(Path(d) / f"{upper}.cool")
                i, j = np.indices((n+2, n+2)).reshape(2, -1)
                keep = (i != 7) & ((i <= j) if upper else True)
                i, j = i[keep], j[keep]
                pixels = pd.DataFrame(dict(bin1_id=i, bin2_id=j, count=i*1000+j))
                cooler.create_cooler(p, bins, pixels, ordered=True,
                                     symmetric_upper=upper, triucheck=upper)
                pairs = np.array([[0,399],[399,0],[6,10],[310,320],[399,399]])
                ref = pileup_cooler(p, "b", pairs, 4)
                for size in (370, 400):
                    got = pileup_cooler_stream(p, "b", pairs.astype(np.uint64),
                                               4, tile_bins=size)
                    np.testing.assert_allclose(got[0], ref[0], equal_nan=True)
                    np.testing.assert_array_equal(got[1], ref[1])

    def test_compact_batches(self):
        from hicpileup import _read_upper, pileup_csr
        from scipy.sparse import csr_matrix

        group = {
            "indexes/bin1_offset": np.array([0, 1, 6, 6, 6, 8, 8]),
            "pixels/bin2_id": np.array([0, 1, 2, 3, 4, 5, 4, 5]),
            "pixels/count": np.arange(8),
        }
        for batch in (1, 2, 5, 7, 10):
            m = _read_upper(group, 1, 5, batch)
            np.testing.assert_array_equal(m.indptr, [0, 4, 4, 4, 5])
            np.testing.assert_array_equal(m.indices, [0, 1, 2, 3, 3])
            np.testing.assert_array_equal(m.data, [1, 2, 3, 4, 6])
            self.assertEqual(_read_upper(group, 2, 4, batch).nnz, 0)
        # Public CSR callers retain their own unsorted, duplicate entries.
        m = csr_matrix(([1., 2., 3.], [1, 0, 1], [0, 3, 3]), shape=(2, 2))
        mean, _ = pileup_csr(m, [[0, 1]], 0)
        self.assertEqual(mean[0, 0], 4)
        np.testing.assert_array_equal(m.indices, [1, 0, 1])
        np.testing.assert_array_equal(m.data, [1, 2, 3])

    def test_native_batches_and_invalid_offsets(self):
        import h5py
        from hicpileup import _read_native, _read_upper

        with tempfile.TemporaryDirectory() as d:
            with h5py.File(Path(d)/"pixels.h5", "w") as g:
                g["indexes/bin1_offset"] = [0, 1, 6, 6, 6, 8, 8]
                g["pixels/bin2_id"] = [0, 1, 2, 3, 4, 5, 4, 5]
                g["pixels/count"] = np.array([0, 1.5, 0, 3, np.nan, 5, 6, 7], "f4")
                for lo, hi in [(1, 5), (2, 4), (4, 5)]:
                    ref = _read_upper(g, lo, hi)
                    for size in (1, 2, 3, 5, 8):
                        got = _read_native(g, lo, hi, size)
                        for attr in ("indptr", "indices", "data"):
                            np.testing.assert_array_equal(getattr(got, attr), getattr(ref, attr))
                g["indexes/bin1_offset"][5] = 99
                with self.assertRaises(ValueError):
                    _read_native(g, 1, 5)

    def test_native_randomized(self):
        rng = np.random.default_rng(216)
        with tempfile.TemporaryDirectory() as d:
            uri = str(Path(d)/"sample.mcool")+"::/resolutions/10"
            n = 75
            start = np.arange(n)*10
            weight = rng.random(n)
            weight[::11] = np.nan
            bins = pd.DataFrame(dict(chrom=["a"]*n, start=start, end=start+10,
                                     weight=weight))
            i, j = np.triu_indices(n)
            keep = rng.random(len(i)) < 0.15
            pix = pd.DataFrame(dict(bin1_id=i[keep], bin2_id=j[keep],
                                    count=rng.integers(0, 100, keep.sum())))
            cooler.create_cooler(uri, bins, pix, ordered=True)
            pairs = rng.integers(0, n, (230, 2))
            e = rng.random(n)
            e[::7] = 0
            e[::13] = np.nan
            for diag in (0, 2, 20):
                for balance, expected in [(False, None), (True, None), (True, e)]:
                    args = (uri, "a", pairs, 6, balance, expected)
                    ref = pileup_cooler(*args, min_diag=diag)
                    got = pileup_cooler(*args, min_diag=diag, native=True, threads=3)
                    np.testing.assert_allclose(got[0], ref[0], equal_nan=True, rtol=1e-10)
                    np.testing.assert_array_equal(got[1], ref[1])
            with self.assertRaisesRegex(ValueError, "native requires"):
                pileup_cooler(uri, "a", pairs, 1, native=True, min_diag=-1)
