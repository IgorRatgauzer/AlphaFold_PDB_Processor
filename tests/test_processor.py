"""
Tests for the processor.py command line on the real sample files: options, errors and the result file.

Facts about AF-A0A0A0MQA4 (119 residues, pLDDT from 28.03 to 51.05) used below:
  - the only neighbouring residues with pLDDT below 30 are CYS 34 (29.82) and CYS 35 (28.03);
  - other residues below 30, each standing alone: CYS 14, CYS 24, GLN 31, SER 37;
  - the only neighbouring residues with pLDDT above 47 are VAL 83 (51.05) and SER 84 (47.09).
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile
import unittest

from tests.helpers import LARGE_FILE, PROCESSOR, PROJECT_DIR, SAMPLE_DIR, SMALL_FILE

# Rows written for "-l 50 -p 50", one list per sample file.
LARGE_ROWS_LENGTH_50_THRESHOLD_50 = [
    "Q8BYI9,MET,GLY,ILE,ASP,GLY,GLU,THR,VAL,VAL,LEU,LYS,ASN,MET,LEU,ILE,GLY,VAL,ASN,LEU,ILE,LEU,LEU,GLY,SER,MET,"
    "LEU,LYS,PRO,SER,GLU,CYS,ARG,LEU,GLU,VAL,THR,THR,GLU,ARG,ALA,GLN,ARG,GLN,THR,VAL,GLU,GLU,GLU,GLY,GLY",
    "Q8BYI9,ALA,SER,SER,TYR,ASN,THR,SER,SER,LYS,GLU,GLN,PRO,MET,VAL,PHE,ASN,HIS,VAL,TYR,ASN,ILE,ASN,VAL,PRO,LEU,"
    "GLU,SER,LEU,CYS,SER,SER,GLY,LEU,GLU,ALA,SER,ALA,GLU,GLN,ASP,MET,SER,ALA,GLU,ASP,ASP,THR,LEU,ALA,GLU",
]
SMALL_ROWS_LENGTH_50_THRESHOLD_50 = [
    "A0A0A0MQA4,MET,CYS,HIS,THR,SER,CYS,SER,SER,GLY,CYS,GLN,PRO,SER,CYS,CYS,VAL,SER,SER,PRO,CYS,GLN,PRO,SER,CYS,"
    "CYS,VAL,SER,ASN,PRO,CYS,GLN,SER,SER,CYS,CYS,VAL,SER,SER,SER,CYS,GLN,SER,ALA,CYS,CYS,ARG,PRO,ALA,ILE,CYS",
]

# Rows written for the default options on all sample files.
ROWS_DEFAULT = [
    "Q8BYI9,GLY,SER,MET,LEU,LYS,PRO,SER,GLU,CYS,ARG",
    "Q8BYI9,LEU,GLU,VAL,THR,THR,GLU,ARG,ALA,GLN,ARG",
    "Q8BYI9,GLN,THR,VAL,GLU,GLU,GLU,GLY,GLY,ALA,SER",
    "Q8BYI9,SER,SER,GLY,LEU,GLU,ALA,SER,ALA,GLU,GLN",
]


class ProcessorTestCase(unittest.TestCase):

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = pathlib.Path(folder.name)
        self.work = self.folder / "work"
        self.work.mkdir()

    def run_processor(self, *args):
        """Run processor.py in the work folder, so the result file is written there."""
        return subprocess.run([sys.executable, str(PROCESSOR), *[str(a) for a in args]],
                              cwd=self.work, capture_output=True, text=True)

    def result_files(self):
        return sorted(self.work.glob("result_*.csv"))

    def result_text(self):
        files = self.result_files()
        self.assertEqual(len(files), 1, "expected exactly one result file")
        return files[0].read_text()

    def result_rows(self):
        return self.result_text().splitlines()


class ResultFileTest(ProcessorTestCase):

    def test_row_is_the_protein_name_followed_by_the_residues(self):
        run = self.run_processor("-d", SMALL_FILE, "-l", 2, "-p", 30)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(self.result_text(), "A0A0A0MQA4,CYS,CYS\n")

    def test_one_row_for_each_sequence(self):
        run = self.run_processor("-d", SMALL_FILE, "-l", 1, "-p", 30)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(self.result_text(),
                         "A0A0A0MQA4,CYS\nA0A0A0MQA4,CYS\nA0A0A0MQA4,GLN\n"
                         "A0A0A0MQA4,CYS\nA0A0A0MQA4,CYS\nA0A0A0MQA4,SER\n")

    def test_file_is_empty_when_nothing_is_found(self):
        run = self.run_processor("-d", SMALL_FILE, "-l", 3, "-p", 30)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(self.result_text(), "")

    def test_file_name_and_sequence_count_are_reported(self):
        run = self.run_processor("-d", SMALL_FILE, "-l", 2, "-p", 30)
        self.assertEqual(run.returncode, 0, run.stderr)
        name = self.result_files()[0].name
        self.assertRegex(name, r"^result_\d{2}_\d{2}_\d{4}_\d{6}\.csv$")
        self.assertIn(f"Saved 1 sequences to '{name}'.", run.stdout)

    def test_descriptive_information_is_printed(self):
        run = self.run_processor("-d", LARGE_FILE)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn("AF-Q8BYI9-F1-model_v4.pdb", run.stdout)
        self.assertIn("\tName: Q8BYI9", run.stdout)
        self.assertIn("\tTitle: ALPHAFOLD MONOMER V2.0 PREDICTION FOR TENASCIN-R (Q8BYI9)", run.stdout)
        self.assertIn("\tCompound: {'MOLECULE': 'TENASCIN-R', 'CHAIN': 'A'}", run.stdout)
        self.assertIn("\tDigital Object Identifier: 10.1038/s41586-021-03819-2", run.stdout)
        self.assertIn("\tPubMed ID: 34265844", run.stdout)


class InputPathTest(ProcessorTestCase):

    def test_directory_with_default_options(self):
        run = self.run_processor("-d", SAMPLE_DIR)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(sorted(self.result_rows()), sorted(ROWS_DEFAULT))

    def test_directory_collects_sequences_of_all_files(self):
        run = self.run_processor("-d", SAMPLE_DIR, "-l", 50, "-p", 50)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(sorted(self.result_rows()),
                         sorted(LARGE_ROWS_LENGTH_50_THRESHOLD_50 + SMALL_ROWS_LENGTH_50_THRESHOLD_50))

    def test_single_file(self):
        run = self.run_processor("-d", LARGE_FILE, "-l", 50, "-p", 50)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(self.result_rows(), LARGE_ROWS_LENGTH_50_THRESHOLD_50)

    def test_files_that_are_not_pdb_are_ignored(self):
        data = self.folder / "data"
        data.mkdir()
        shutil.copy(SMALL_FILE, data / SMALL_FILE.name)
        shutil.copy(LARGE_FILE, data / "AF-Q8BYI9-F1-model_v4.txt")
        run = self.run_processor("-d", data, "-l", 50, "-p", 50)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(self.result_rows(), SMALL_ROWS_LENGTH_50_THRESHOLD_50)

    def test_missing_path_is_an_error(self):
        run = self.run_processor("-d", SAMPLE_DIR / "missing.pdb")
        self.assertEqual(run.returncode, 1)
        self.assertIn("ERROR: Invalid path", run.stderr)
        self.assertEqual(self.result_files(), [])

    def test_file_that_is_not_pdb_is_an_error(self):
        run = self.run_processor("-d", PROJECT_DIR / "Readme.md")
        self.assertEqual(run.returncode, 1)
        self.assertIn("ERROR: Invalid path", run.stderr)
        self.assertEqual(self.result_files(), [])

    def test_directory_without_pdb_files_is_an_error(self):
        empty = self.folder / "empty"
        empty.mkdir()
        run = self.run_processor("-d", empty)
        self.assertEqual(run.returncode, 1)
        self.assertIn("not contains *.pdb files", run.stderr)
        self.assertEqual(self.result_files(), [])


class ConditionOptionTest(ProcessorTestCase):

    def rows_for(self, threshold, *condition_args):
        run = self.run_processor("-d", SMALL_FILE, "-l", 2, "-p", threshold, *condition_args)
        self.assertEqual(run.returncode, 0, run.stderr)
        return self.result_rows()

    # Threshold 29.82 is exactly the pLDDT of CYS 34; its neighbour CYS 35 (28.03) is below it.

    def test_default_is_less_than(self):
        self.assertEqual(self.rows_for(29.82), [])

    def test_less_than(self):
        self.assertEqual(self.rows_for(29.82, "-c", "lt"), [])

    def test_less_than_or_equal(self):
        self.assertEqual(self.rows_for(29.82, "-c", "le"), ["A0A0A0MQA4,CYS,CYS"])

    # Threshold 47.09 is exactly the pLDDT of SER 84; its neighbour VAL 83 (51.05) is above it.

    def test_greater_than(self):
        self.assertEqual(self.rows_for(47.09, "-c", "gt"), [])

    def test_greater_than_or_equal(self):
        self.assertEqual(self.rows_for(47.09, "--condition", "ge"), ["A0A0A0MQA4,VAL,SER"])

    def test_greater_than_selects_high_values(self):
        self.assertEqual(self.rows_for(47, "-c", "gt"), ["A0A0A0MQA4,VAL,SER"])

    def test_greater_than_on_all_sample_files(self):
        run = self.run_processor("-d", SAMPLE_DIR, "-l", 20, "-p", 90, "-c", "gt")
        self.assertEqual(run.returncode, 0, run.stderr)
        rows = self.result_rows()
        self.assertEqual(len(rows), 8)
        for row in rows:
            self.assertEqual(len(row.split(",")), 21)

    def test_unknown_condition_is_rejected(self):
        for value in ("<", "eq"):
            with self.subTest(value=value):
                run = self.run_processor("-d", SMALL_FILE, "-c", value)
                self.assertEqual(run.returncode, 2)
                self.assertIn("invalid choice", run.stderr)
                self.assertEqual(self.result_files(), [])


if __name__ == "__main__":
    unittest.main()
