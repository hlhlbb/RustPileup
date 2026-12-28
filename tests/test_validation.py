import io
import tempfile
import unittest
from pathlib import Path

import cooler
import numpy as np
import pandas as pd

from hicpileup import pileup, pileup_cooler, pileup_cooler_stream


class Validation(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.uri = str(Path(tmp.name) / "numeric.cool")
        bins = pd.DataFrame(dict(chrom=["1"]*3, start=[0,10,20], end=[10,20,30],
                                 weight=[1.,1.,2.]))
        pixels = pd.DataFrame(dict(bin1_id=[0], bin2_id=[2], count=[9]))
        cooler.create_cooler(self.uri, bins, pixels, ordered=True)
        self.bed = Path(tmp.name) / "loops.bedpe"
        self.bed.write_text("1\t0\t10\t1\t20\t30\n")

    def oe(self, extra="", value="", backend="chromosome", dist="2", avg="3"):
        table = io.StringIO(f"region1\tregion2\tdist\tbalanced.avg{extra}\n"
                            f"1\t1\t{dist}\t{avg}{value}\n")
        return pileup(self.uri, self.bed, 0, "oe", table, min_diag=2, backend=backend)

    def test_numeric_chromosome(self):
        for backend in ("chromosome", "native", "stream"):
            for col, value in [("", ""), ("\tresolution", "\t10"), ("\tdist_bp", "\t20")]:
                result = self.oe(col, value, backend)
                self.assertEqual(result["mean"].item(), 6)
                self.assertEqual(result["valid_counts"].item(), 1)

    def test_expected_metadata(self):
        for col in ("resolution", "binsize", "bin_size", "dist_bp"):
            with self.assertRaisesRegex(ValueError, "bin size"):
                self.oe("\t"+col, "\t100")
        for dist in ("-1", "0.5", "inf", ""):
            with self.assertRaises(ValueError):
                self.oe(dist=dist)
        with self.assertRaisesRegex(ValueError, "missing expected columns"):
            pileup(self.uri, self.bed, 0, "oe", io.StringIO("dist\n2\n"))

    def test_masked_expected(self):
        for avg in ("", "NaN", "NA", "0", "-1"):
            result = self.oe(avg=avg)
            self.assertTrue(np.isnan(result["mean"].item()))
            self.assertEqual(result["valid_counts"].item(), 0)

    def test_reader_parity(self):
        for fn in (pileup_cooler, pileup_cooler_stream):
            for kwargs in (dict(threads=True), dict(min_diag=1.5), dict(min_diag=2**31)):
                with self.assertRaises(ValueError):
                    fn(self.uri, "1", [[0,2]], 0, **kwargs)
            for pairs, half in [(np.empty((0,2), dtype=int),0), ([[0,2]],True),
                                ([[0,2]],0.5), ([[0,3]],0)]:
                with self.assertRaises(ValueError):
                    fn(self.uri, "1", pairs, half)
