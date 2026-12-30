from unittest import TestCase
from study import call, effects, load
from pathlib import Path


class SkinTest(TestCase):
    def test_boundaries(self):
        self.assertEqual(call([.35]*7+[0]*3)[2],"higher")
        self.assertEqual(call([-.35]*7+[0]*3)[2],"lower")
        self.assertEqual(call([.34]*10)[2],"abstain")
        self.assertEqual(call([.55]*6+[0]*4)[2],"abstain")

    def test_invalid(self):
        for data in [[.9]*9,[1.]*9+[float('nan')]]:
            with self.assertRaises(ValueError):
                call(data)

    def test_duplicate_samples(self):
        pairs=load({"pairs.json":Path("inputs/pairs.json")},"pairs")
        with self.assertRaises(ValueError):
            effects({"GSE53795_series_matrix.txt.gz":None},{},[pairs[0]]*10,"GSE53795",set())
