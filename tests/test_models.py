"""Tests for the record parsers in the models package, on records of the real sample files."""
import unittest

from models.atom import Atom
from models.dbref import DataBaseReference
from models.protein import Protein
from tests.helpers import LARGE_FILE, SMALL_FILE, sample_records, sample_rows

AUTHORS = [
    "JOHN JUMPER", "RICHARD EVANS", "ALEXANDER PRITZEL", "TIM GREEN",
    "MICHAEL FIGURNOV", "OLAF RONNEBERGER", "KATHRYN TUNYASUVUNAKOOL",
    "RUSS BATES", "AUGUSTIN ZIDEK", "ANNA POTAPENKO", "ALEX BRIDGLAND",
    "CLEMENS MEYER", "SIMON A A KOHL", "ANDREW J BALLARD",
    "ANDREW COWIE", "BERNARDINO ROMERA-PAREDES", "STANISLAV NIKOLOV",
    "RISHUB JAIN", "JONAS ADLER", "TREVOR BACK", "STIG PETERSEN",
    "DAVID REIMAN", "ELLEN CLANCY", "MICHAL ZIELINSKI",
    "MARTIN STEINEGGER", "MICHALINA PACHOLSKA", "TAMAS BERGHAMMER",
    "DAVID SILVER", "ORIOL VINYALS", "ANDREW W SENIOR",
    "KORAY KAVUKCUOGLU", "PUSHMEET KOHLI", "DEMIS HASSABIS",
]


class AtomTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.small_atoms = sample_records(SMALL_FILE, "ATOM")
        cls.large_atoms = sample_records(LARGE_FILE, "ATOM")

    def test_first_atom_of_the_small_file(self):
        # ATOM      1  N   MET A   1     -14.067  18.915 -35.001  1.00 36.20           N
        atom = Atom(self.small_atoms[0])
        self.assertEqual(atom.SerialNumber, 1)
        self.assertEqual(atom.Name, "N")
        self.assertEqual(atom.ResidueName, "MET")
        self.assertEqual(atom.ChainID, "A")
        self.assertEqual(atom.ResidueSequenceNumber, 1)
        self.assertIsNone(atom.InsertCode)
        self.assertEqual(atom.X, -14.067)
        self.assertEqual(atom.Y, 18.915)
        self.assertEqual(atom.Z, -35.001)
        self.assertEqual(atom.Occupancy, 1.00)
        self.assertEqual(atom.TempFactor, 36.20)
        self.assertEqual(atom.Element, "N")

    def test_last_atom_of_the_small_file(self):
        # ATOM    813  OXT CYS A 119     -22.534 -23.428  -1.578  1.00 32.31           O
        atom = Atom(self.small_atoms[-1])
        self.assertEqual(atom.SerialNumber, 813)
        self.assertEqual(atom.Name, "OXT")
        self.assertEqual(atom.ResidueName, "CYS")
        self.assertEqual(atom.ResidueSequenceNumber, 119)
        self.assertEqual(atom.X, -22.534)
        self.assertEqual(atom.Y, -23.428)
        self.assertEqual(atom.Z, -1.578)
        self.assertEqual(atom.TempFactor, 32.31)
        self.assertEqual(atom.Element, "O")

    def test_wide_serial_and_residue_numbers_of_the_large_file(self):
        # ATOM  10494  OXT PHE A1358       2.700 -35.774  50.421  1.00 32.98           O
        atom = Atom(self.large_atoms[-1])
        self.assertEqual(atom.SerialNumber, 10494)
        self.assertEqual(atom.Name, "OXT")
        self.assertEqual(atom.ResidueName, "PHE")
        self.assertEqual(atom.ChainID, "A")
        self.assertEqual(atom.ResidueSequenceNumber, 1358)
        self.assertEqual(atom.X, 2.700)
        self.assertEqual(atom.Y, -35.774)
        self.assertEqual(atom.Z, 50.421)
        self.assertEqual(atom.TempFactor, 32.98)

    def test_atoms_of_the_same_residue_are_equal(self):
        # The first two atoms are N and CA of MET 1; both carry pLDDT 36.20.
        first, second = Atom(self.small_atoms[0]), Atom(self.small_atoms[1])
        self.assertNotEqual(first.Name, second.Name)
        self.assertEqual(first, second)
        self.assertEqual(hash(first), hash(second))

    def test_atoms_of_different_residues_are_not_equal(self):
        first, last = Atom(self.small_atoms[0]), Atom(self.small_atoms[-1])
        self.assertNotEqual(first, last)
        self.assertNotEqual(first, "MET")


class DataBaseReferenceTest(unittest.TestCase):

    def test_record_of_the_small_file(self):
        # DBREF  XXXX A    1   119  UNP    A0A0A0MQA4 A0A0A0MQA4_MOUSE     1    119
        ref = DataBaseReference(sample_records(SMALL_FILE, "DBREF")[0])
        self.assertEqual(ref.PDBID, "XXXX")
        self.assertEqual(ref.ChainID, "A")
        self.assertEqual(ref.SeqBegin, 1)
        self.assertEqual(ref.SeqEnd, 119)
        self.assertEqual(ref.Database, "UNP")
        self.assertEqual(ref.DbAccession, "A0A0A0MQA4")
        self.assertEqual(ref.DbIdCode, "A0A0A0MQA4_MOUSE")
        self.assertEqual(ref.DbSeqBegin, 1)
        self.assertEqual(ref.DbSeqEnd, 119)

    def test_record_of_the_large_file(self):
        # DBREF  XXXX A    1  1358  UNP    Q8BYI9   TENR_MOUSE       1   1358
        ref = DataBaseReference(sample_records(LARGE_FILE, "DBREF")[0])
        self.assertEqual(ref.SeqEnd, 1358)
        self.assertEqual(ref.DbAccession, "Q8BYI9")
        self.assertEqual(ref.DbIdCode, "TENR_MOUSE")
        self.assertEqual(ref.DbSeqEnd, 1358)


class ProteinHeaderTest(unittest.TestCase):
    """Feeds the header rows of a real file to Protein.process_header."""

    @staticmethod
    def load(path) -> Protein:
        protein = Protein(str(path))
        for row in sample_rows(path):
            if row[:6].strip() not in ("ATOM", "DBREF"):
                protein.process_header(row)
        return protein

    @classmethod
    def setUpClass(cls):
        cls.large = cls.load(LARGE_FILE)
        cls.small = cls.load(SMALL_FILE)

    def test_file_name_is_taken_from_the_path(self):
        self.assertEqual(self.large.data_file_path, str(LARGE_FILE))
        self.assertEqual(self.large.data_file_name, "AF-Q8BYI9-F1-model_v4.pdb")

    def test_title(self):
        self.assertEqual(self.large.title, "ALPHAFOLD MONOMER V2.0 PREDICTION FOR TENASCIN-R (Q8BYI9)")

    def test_title_written_on_two_rows(self):
        self.assertEqual(self.small.title, "ALPHAFOLD MONOMER V2.0 PREDICTION FOR PREDICTED GENE 10024 (A0A0A0MQA4)")

    def test_compound(self):
        self.assertEqual(self.large.compound, {"MOLECULE": "TENASCIN-R", "CHAIN": "A"})
        self.assertEqual(self.small.compound, {"MOLECULE": "PREDICTED GENE 10024", "CHAIN": "A"})

    def test_source(self):
        expected = {"ORGANISM_SCIENTIFIC": "MUS MUSCULUS", "ORGANISM_TAXID": "10090"}
        self.assertEqual(self.large.source, expected)
        self.assertEqual(self.small.source, expected)

    def test_authors_keep_their_full_names(self):
        self.assertEqual(self.large.authors, AUTHORS)
        self.assertEqual(self.small.authors, AUTHORS)

    def test_publication_reference(self):
        self.assertEqual(self.large.ref, {"JOURNALNAME": "NATURE", "VOLUME": 596, "PAGE": 583, "YEAR": 2021})
        self.assertEqual(self.large.refn, "ISSN 0028-0836")
        self.assertEqual(self.large.pmid, 34265844)
        self.assertEqual(self.large.doi, "10.1038/s41586-021-03819-2")


if __name__ == "__main__":
    unittest.main()
