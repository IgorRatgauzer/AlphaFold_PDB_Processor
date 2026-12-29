"""
Tests for loading a real PDB file and extracting sequences by pLDDT.

Most tests use AF-A0A0A0MQA4 (119 residues, pLDDT from 28.03 to 51.05). Facts about it used below:
  - the only neighbouring residues with pLDDT below 30 are CYS 34 (29.82) and CYS 35 (28.03);
  - other residues below 30, each standing alone: CYS 14, CYS 24, GLN 31, SER 37;
  - the only neighbouring residues with pLDDT above 47 are VAL 83 (51.05) and SER 84 (47.09);
  - VAL 83 is the only residue with pLDDT of 50 or more.
"""
import operator
import unittest

from alphafold_protein import AlphaFoldProtein
from tests.helpers import LARGE_FILE, MEDIUM_FILE, SMALL_FILE

NAME = "A0A0A0MQA4"
RESIDUES_1_TO_50 = ("MET,CYS,HIS,THR,SER,CYS,SER,SER,GLY,CYS,GLN,PRO,SER,CYS,CYS,VAL,SER,SER,PRO,CYS,"
                    "GLN,PRO,SER,CYS,CYS,VAL,SER,ASN,PRO,CYS,GLN,SER,SER,CYS,CYS,VAL,SER,SER,SER,CYS,"
                    "GLN,SER,ALA,CYS,CYS,ARG,PRO,ALA,ILE,CYS")
RESIDUES_51_TO_100 = ("ILE,PRO,VAL,ARG,TYR,GLN,VAL,ALA,CYS,CYS,VAL,PRO,VAL,SER,CYS,ARG,PRO,THR,VAL,CYS,"
                      "MET,ALA,PRO,SER,CYS,GLN,SER,SER,VAL,CYS,MET,PRO,VAL,SER,CYS,ARG,PRO,VAL,CYS,VAL,"
                      "THR,SER,SER,CYS,GLN,SER,SER,GLY,GLY,CYS")


def sequences(length, threshold, *condition, path=SMALL_FILE):
    protein = AlphaFoldProtein(str(path))
    protein.get_sequences(length, threshold, *condition)
    return protein.sequences


class LoadTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.small = AlphaFoldProtein(str(SMALL_FILE))
        cls.medium = AlphaFoldProtein(str(MEDIUM_FILE))
        cls.large = AlphaFoldProtein(str(LARGE_FILE))

    def test_name_is_the_database_accession(self):
        self.assertEqual(self.small.name, "A0A0A0MQA4")
        self.assertEqual(self.medium.name, "A0A2I3BPT7")
        self.assertEqual(self.large.name, "Q8BYI9")

    def test_file_name(self):
        self.assertEqual(self.small.data_file_name, "AF-A0A0A0MQA4-F1-model_v4.pdb")

    def test_all_atoms_are_loaded(self):
        self.assertEqual(len(self.small.data), 813)
        self.assertEqual(len(self.medium.data), 2600)
        self.assertEqual(len(self.large.data), 10494)

    def test_atoms_of_one_residue_count_once(self):
        self.assertEqual(len(self.small.unique_atoms), 119)
        self.assertEqual(len(self.medium.unique_atoms), 344)
        self.assertEqual(len(self.large.unique_atoms), 1358)

    def test_descriptive_information(self):
        protein = self.small
        self.assertEqual(protein.title, "ALPHAFOLD MONOMER V2.0 PREDICTION FOR PREDICTED GENE 10024 (A0A0A0MQA4)")
        self.assertEqual(protein.compound, {"MOLECULE": "PREDICTED GENE 10024", "CHAIN": "A"})
        self.assertEqual(protein.source, {"ORGANISM_SCIENTIFIC": "MUS MUSCULUS", "ORGANISM_TAXID": "10090"})
        self.assertEqual(protein.doi, "10.1038/s41586-021-03819-2")
        self.assertEqual(protein.pmid, 34265844)
        self.assertEqual(protein.refn, "ISSN 0028-0836")
        self.assertEqual(protein.ref, {"JOURNALNAME": "NATURE", "VOLUME": 596, "PAGE": 583, "YEAR": 2021})

    def test_authors(self):
        authors = self.small.authors
        self.assertEqual(len(authors), 33)
        self.assertEqual(authors[0], "JOHN JUMPER")
        self.assertIn("TIM GREEN", authors)
        self.assertIn("KATHRYN TUNYASUVUNAKOOL", authors)
        self.assertEqual(authors[-1], "DEMIS HASSABIS")

    def test_database_reference(self):
        ref = self.small.db_ref
        self.assertEqual(ref.DbAccession, "A0A0A0MQA4")
        self.assertEqual(ref.DbIdCode, "A0A0A0MQA4_MOUSE")
        self.assertEqual((ref.SeqBegin, ref.SeqEnd), (1, 119))
        self.assertEqual(self.large.db_ref.DbIdCode, "TENR_MOUSE")


class SequenceTest(unittest.TestCase):

    def test_default_condition_selects_residues_below_the_threshold(self):
        # CYS 34 and CYS 35 are the only neighbours below 30.
        self.assertEqual(sequences(2, 30.0), [(NAME, "CYS,CYS")])

    def test_run_shorter_than_the_length_gives_nothing(self):
        # No three neighbours are below 30.
        self.assertEqual(sequences(3, 30.0), [])

    def test_a_residue_that_fails_the_condition_restarts_the_run(self):
        # With length 1 every residue below 30 is its own sequence:
        # CYS 14, CYS 24, GLN 31, CYS 34, CYS 35, SER 37.
        self.assertEqual(sequences(1, 30.0),
                         [(NAME, "CYS"), (NAME, "CYS"), (NAME, "GLN"), (NAME, "CYS"), (NAME, "CYS"), (NAME, "SER")])

    def test_one_break_splits_the_protein(self):
        # Below 50 only VAL 83 breaks the run: residues 1-50 fit, 51-82 and 84-119 are too short.
        self.assertEqual(sequences(50, 50.0), [(NAME, RESIDUES_1_TO_50)])

    def test_long_run_is_cut_into_sequences_that_do_not_overlap(self):
        # Every residue is below 60: residues 1-50 and 51-100 are saved, the last 19 are dropped.
        self.assertEqual(sequences(50, 60.0), [(NAME, RESIDUES_1_TO_50), (NAME, RESIDUES_51_TO_100)])

    def test_whole_protein_as_one_sequence(self):
        found = sequences(119, 60.0)
        self.assertEqual(len(found), 1)
        self.assertEqual(len(found[0][1].split(",")), 119)
        self.assertEqual(sequences(120, 60.0), [])

    def test_many_short_sequences(self):
        found = sequences(5, 50.0)
        self.assertEqual(len(found), 23)
        self.assertEqual(found[0], (NAME, "MET,CYS,HIS,THR,SER"))
        self.assertEqual(found[-1], (NAME, "CYS,ASN,PRO,SER,CYS"))

    def test_less_than_and_less_than_or_equal_differ_on_the_threshold_value(self):
        # The threshold is exactly the pLDDT of CYS 34 (29.82); CYS 35 (28.03) is below it.
        self.assertEqual(sequences(2, 29.82, operator.lt), [])
        self.assertEqual(sequences(2, 29.82, operator.le), [(NAME, "CYS,CYS")])

    def test_greater_than_and_greater_than_or_equal_differ_on_the_threshold_value(self):
        # The threshold is exactly the pLDDT of SER 84 (47.09); VAL 83 (51.05) is above it.
        self.assertEqual(sequences(2, 47.09, operator.gt), [])
        self.assertEqual(sequences(2, 47.09, operator.ge), [(NAME, "VAL,SER")])

    def test_greater_than_selects_residues_above_the_threshold(self):
        self.assertEqual(sequences(2, 47.0, operator.gt), [(NAME, "VAL,SER")])
        self.assertEqual(sequences(1, 50.0, operator.gt), [(NAME, "VAL")])

    def test_large_file_with_default_options_of_the_command_line(self):
        self.assertEqual(sequences(10, 30.0, path=LARGE_FILE), [
            ("Q8BYI9", "GLY,SER,MET,LEU,LYS,PRO,SER,GLU,CYS,ARG"),
            ("Q8BYI9", "LEU,GLU,VAL,THR,THR,GLU,ARG,ALA,GLN,ARG"),
            ("Q8BYI9", "GLN,THR,VAL,GLU,GLU,GLU,GLY,GLY,ALA,SER"),
            ("Q8BYI9", "SER,SER,GLY,LEU,GLU,ALA,SER,ALA,GLU,GLN"),
        ])


if __name__ == "__main__":
    unittest.main()
