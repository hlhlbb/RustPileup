import io
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path
import cooler
import pandas as pd
import numpy as np
import hicpileup as hp


class Groups(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.path = str(Path(d.name)/"g.cool")
        bins = pd.DataFrame(dict(chrom=["a"]*4, start=[0,10,20,30], end=[10,20,30,40]))
        i,j = np.triu_indices(4)
        cooler.create_cooler(self.path, bins, pd.DataFrame(dict(
            bin1_id=i, bin2_id=j, count=1+10*i+j)), ordered=True)

    def test_bed(self):
        s = "a\t0\t10\t01\t0\t-\na\t10\t20\t02\t0\t+\n"
        with patch.object(hp, "_load_chrom", wraps=hp._load_chrom) as read:
            r = hp.pileup(self.path, io.StringIO(s), 10, feature_format="bed", groupby=4, orient=True)
            self.assertEqual(read.call_count, 1)
        np.testing.assert_array_equal(r["groups"], ["01","02"])
        np.testing.assert_array_equal(r["group_sizes"], [1,1])
        np.testing.assert_array_equal(r["mean"][0,:2,:2], [[12,2],[2,1]])
        self.assertEqual(r["valid_counts"][0,2].sum(),0)
        bed = hp.pileup(self.path, io.StringIO("a\t10\t20\n"), 10, feature_format="bed")
        np.testing.assert_array_equal(r["mean"][1], bed["mean"])

    def test_oriented_masks(self):
        s = "a\t0\t10\ta\t20\t30\tx\t0\t-\t+\n"
        t = s.replace("-\t+", "+\t-")
        base = hp.pileup(self.path,io.StringIO(s),10,min_diag=2)
        n = base["valid_counts"]
        m = np.nan_to_num(base["mean"])
        expected = n[::-1]+2*n[:,::-1]
        for backend in ["chromosome","native","stream"]:
            r = hp.pileup(self.path,io.StringIO(s+t+t),10,min_diag=2,
                          orient=True,groupby=7,backend=backend)
            np.testing.assert_array_equal(r["valid_counts"][0], expected)
            np.testing.assert_allclose(np.nan_to_num(r["mean"][0])*expected, m[::-1]+2*m[:,::-1])

    def test_invalid_strand(self):
        with self.assertRaises(ValueError):
            hp.pileup(self.path,io.StringIO("a\t0\t10\tx\t0\t.\n"),10,
                      feature_format="bed",orient=True)
