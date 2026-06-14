import unittest

from promoter_extractor.fasta import reverse_complement
from promoter_extractor.gff import CdsFeature, parse_attributes
from promoter_extractor.promoter import extract_promoter_row, find_motif_hits


class PromoterExtractorTests(unittest.TestCase):
    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ACGTN"), "NACGT")

    def test_parse_gff_attributes(self):
        attrs = parse_attributes("ID=cds1;gene=thrL;locus_tag=STM0001;product=hypothetical%20protein")
        self.assertEqual(attrs["gene"], "thrL")
        self.assertEqual(attrs["product"], "hypothetical protein")

    def test_plus_strand_upstream_extraction(self):
        genome = {"chr": "A" * 30 + "TTGACA" + "A" * 19 + "TATAAT" + "A" * 9 + "ATG" + "C" * 30}
        feature = CdsFeature("chr", start=71, end=100, strand="+", attributes={"gene": "x"})

        row = extract_promoter_row(feature, genome, upstream_bp=70)

        self.assertEqual(row["translational_start"], 71)
        self.assertEqual(row["upstream_start"], 1)
        self.assertIn("TATAAT", row["promoter_sequence_5to3"])
        self.assertIn("TTGACA", row["promoter_sequence_5to3"])
        self.assertTrue(row["best_tata_box"].startswith("TATAAT@"))
        self.assertTrue(row["best_minus35_box"].startswith("TTGACA@"))

    def test_minus_strand_upstream_extraction_is_gene_oriented(self):
        promoter = "A" * 30 + "TTGACA" + "A" * 19 + "TATAAT" + "A" * 9
        genome = {"chr": "C" * 20 + "CAT" + "G" * 30 + reverse_complement(promoter)}
        feature = CdsFeature("chr", start=21, end=53, strand="-", attributes={"gene": "y"})

        row = extract_promoter_row(feature, genome, upstream_bp=70)

        self.assertEqual(row["translational_start"], 53)
        self.assertEqual(row["promoter_sequence_5to3"], promoter)
        self.assertTrue(row["best_tata_box"].startswith("TATAAT@"))

    def test_find_overlapping_motif_hits(self):
        hits = find_motif_hits("TATAATAAT", "TATAAT")
        self.assertEqual([hit.position for hit in hits], [1])


if __name__ == "__main__":
    unittest.main()
