"""Shared helpers: project paths and access to the real sample files in pdb_files."""
import pathlib

PROJECT_DIR = pathlib.Path(__file__).resolve().parent.parent
SAMPLE_DIR = PROJECT_DIR / "pdb_files"
PROCESSOR = PROJECT_DIR / "processor.py"

# Real AlphaFold files shipped with the project.
SMALL_FILE = SAMPLE_DIR / "AF-A0A0A0MQA4-F1-model_v4.pdb"   # 119 residues, pLDDT from 28.03 to 51.05
MEDIUM_FILE = SAMPLE_DIR / "AF-A0A2I3BPT7-F1-model_v4.pdb"  # 344 residues
LARGE_FILE = SAMPLE_DIR / "AF-Q8BYI9-F1-model_v4.pdb"       # 1358 residues


def sample_rows(path) -> list:
    """All rows of a sample file."""
    return pathlib.Path(path).read_text().splitlines()


def sample_records(path, record_name: str) -> list:
    """Rows of a sample file that hold the given record, for example ATOM or DBREF."""
    return [row for row in sample_rows(path) if row[:6].strip() == record_name]
