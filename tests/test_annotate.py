import unittest
from pathlib import Path

from annotate import Transcript, read_fasta, translate

GENOME = read_fasta(Path(__file__).resolve().parent.parent / "toy.fa")["toy"]


class AnnotateTests(unittest.TestCase):
    def setUp(self):
        self.t = Transcript(GENOME, [(4, 12), (23, 31)])

    def check(self, pos, ref, alt, consequence, protein="."):
        self.assertEqual(self.t.annotate(pos, ref, alt), (consequence, protein))

    def test_translation(self):
        self.assertEqual(translate(self.t.cds), "MAEWK*")

    def test_substitutions(self):
        self.check(8, "C", "T", "missense", "p.A2V")
        self.check(9, "T", "C", "synonymous", "p.A2=")
        self.check(10, "G", "T", "stop_gained", "p.E3*")
        self.check(4, "A", "G", "start_lost", "p.M1?")
        self.check(29, "T", "C", "stop_lost", "p.*6Q")

    def test_indels(self):
        self.check(23, "T", "TA", "frameshift", "p.4fs")
        self.check(26, "A", "AGCA", "inframe_insertion", "p.5")
        self.check(6, "GGCT", "G", "inframe_deletion", "p.2")

    def test_location(self):
        self.check(13, "G", "A", "splice_site")
        self.check(17, "G", "C", "non_coding")
        self.check(1, "C", "G", "non_coding")

    def test_wrong_reference_is_rejected(self):
        with self.assertRaises(ValueError):
            self.t.annotate(8, "G", "T")


if __name__ == "__main__":
    unittest.main()
