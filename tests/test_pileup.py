import unittest
import numpy as np
from scipy.sparse import csr_matrix
from hicpileup import pileup_csr


def reference(a, pairs, h):
    w = 2 * h + 1
    s = np.zeros((w, w))
    n = np.zeros((w, w), dtype=np.uint64)
    for x, y in pairs:
        for i in range(w):
            for j in range(w):
                r = x + i - h
                c = y + j - h
                if 0 <= r < a.shape[0] and 0 <= c < a.shape[1] and np.isfinite(a[r, c]):
                    s[i, j] += a[r, c]
                    n[i, j] += 1
    out = np.full_like(s, np.nan)
    np.divide(s, n, out=out, where=n > 0)
    return out, n


class TestPileup(unittest.TestCase):
    def test_random_boundary_and_nan(self):
        rng = np.random.default_rng(5)
        for n in [3, 13, 40]:
            a = rng.integers(0, 8, (n, n)).astype(float)
            a[rng.random((n, n)) < 0.85] = 0
            a[0, 0] = np.nan
            pairs = np.array(
                [[0, 0], [n - 1, n - 1], [0, n - 1], [n // 2, n // 2], [0, 0]]
            )
            for h in [0, 1, 3]:
                actual = pileup_csr(csr_matrix(a), pairs, h)
                expected = reference(a, pairs, h)
                np.testing.assert_allclose(actual[0], expected[0], equal_nan=True)
                np.testing.assert_array_equal(actual[1], expected[1])

    def test_zero_and_invalid(self):
        m = csr_matrix((3, 3))
        mean, count = pileup_csr(m, [[0, 0]], 1)
        self.assertEqual(mean[1, 1], 0)
        self.assertEqual(count[1, 1], 1)
        self.assertTrue(np.isnan(mean[0, 0]))
        with self.assertRaises(ValueError):
            pileup_csr(m, [[4, 0]], 1)


if __name__ == "__main__":
    unittest.main()


class TestNormalization(unittest.TestCase):
    def test_balanced_and_expected(self):
        raw = np.array(
            [[1, 0, 2, 0], [0, 3, 0, 4], [2, 0, 5, 1], [0, 4, 1, 6]], dtype=float
        )
        weights = np.array([1.0, 2.0, np.nan, 3.0])
        expected = np.array([2.0, 3.0, 4.0, 0.0])
        transformed = raw * weights[:, None] * weights[None, :]
        for r in range(4):
            for c in range(4):
                e = expected[abs(r - c)]
                transformed[r, c] = transformed[r, c] / e if e > 0 else np.nan
        pairs = np.array([[0, 1], [1, 3], [2, 2]])
        actual = pileup_csr(csr_matrix(raw), pairs, 1, weights, expected)
        wanted = reference(transformed, pairs, 1)
        np.testing.assert_allclose(actual[0], wanted[0], equal_nan=True)
        np.testing.assert_array_equal(actual[1], wanted[1])

    def test_signed_mask_threads(self):
        rng = np.random.default_rng(18)
        a = rng.integers(0, 9, (17, 17)).astype(float)
        pairs = rng.integers(0, 17, (321, 2))
        for diag in [-2, 0, 2]:
            masked = a.copy()
            i, j = np.indices(a.shape)
            masked[j - i < diag] = np.nan
            m, c = reference(masked, pairs, 3)
            for t in [1, 4]:
                x, y = pileup_csr(csr_matrix(a), pairs, 3, min_diag=diag, threads=t)
                np.testing.assert_array_equal(c, y)
                np.testing.assert_allclose(m, x, equal_nan=True)
