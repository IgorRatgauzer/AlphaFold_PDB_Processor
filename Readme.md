# AlphaFold monomer v2.0 sequence extraction

This package extracts amino acid sequences of a given length based on a pLDDT threshold value. In addition, this package can be used to pull partial descriptive information from PDB files. This can be used to extract sequences predicted to be disordered. 

pLDDT (predicted Local Distance Difference Test) is the per-residue confidence score, from 0 to 100, that AlphaFold stores in the temperature factor column of each `ATOM` record. PDB (Protein Data Bank) is the text file format that holds the predicted structure.

## Usage

Requirements: Python 3.9 or newer. Only the standard library is used, so there is nothing to install.

Clone the repository, then run from the project directory:

```bash
python processor.py -d pdb_files
```

### Tests

Run all automated tests from the project directory:

```bash
python -m unittest
```

The tests are in `tests/`. They use only the standard library and run on the real sample files in `pdb_files/`:

- `tests/test_models.py` — parsing of `ATOM`, `DBREF` and header records.
- `tests/test_alphafold_protein.py` — loading a file and extracting sequences, including every condition.
- `tests/test_processor.py` — the command line: options, errors and the result file.

To check the package by hand, run it with default options on the sample files shipped in `pdb_files/`:

```bash
python processor.py -d pdb_files
```

The run must end with exit code 0, and the output must end with these lines (the date and time in the file name will differ):

```
('Q8BYI9', 'GLY,SER,MET,LEU,LYS,PRO,SER,GLU,CYS,ARG')
('Q8BYI9', 'LEU,GLU,VAL,THR,THR,GLU,ARG,ALA,GLN,ARG')
('Q8BYI9', 'GLN,THR,VAL,GLU,GLU,GLU,GLY,GLY,ALA,SER')
('Q8BYI9', 'SER,SER,GLY,LEU,GLU,ALA,SER,ALA,GLU,GLN')
Saved 4 sequences to 'result_29_12_2026_111630.csv'.
```

### Examples

Process every `*.pdb` file in a directory with default options:

```bash
python processor.py -d pdb_files
```

Process a single file:

```bash
python processor.py -d pdb_files/AF-Q8BYI9-F1-model_v4.pdb
```

Show the built-in help:

```bash
python processor.py --help
```

### Load data

```bash
python processor.py -d <DIRECTORY> -l <SEQUENCE_LENGTH> -p <pLDDT_THRESHOLD> -c <CONDITION>
```

Options:

- `-d`, `--dir` — a single `*.pdb` file or a directory containing `*.pdb` files. Default: the current directory. Subdirectories are not searched.
- `-l`, `--length` — length of the sequences to extract, in residues. Default: `10`.
- `-p`, `--pLDDT` — pLDDT threshold value. Default: `30.0`.
- `-c`, `--condition` — how the pLDDT of a residue is compared with the threshold value: `lt` (less than), `le` (less than or equal), `gt` (greater than) or `ge` (greater than or equal). Default: `lt`.

If the path does not exist, is not a `*.pdb` file, or is a directory without `*.pdb` files, the program prints an error and ends with exit code 1.

For every loaded file the program reads these records:

- `TITLE` — title of the prediction.
- `COMPND` — molecule name and chain.
- `SOURCE` — organism name and taxonomy identifier.
- `REMARK 1` — authors, journal reference, reference number, PubMed identifier and Digital Object Identifier of the AlphaFold publication.
- `DBREF` — reference to the source database (UniProt accession, identifier code, sequence range). The accession is used as the protein name.
- `ATOM` — residue name, residue number, coordinates and pLDDT of every atom.

### Process data

1. Atoms are reduced to one entry per residue, because every atom of a residue carries the same pLDDT value.
2. Residues are scanned in chain order. A residue whose pLDDT satisfies the condition against the threshold (by default, pLDDT **below** the threshold) is added to the current sequence. A residue that does not satisfy it discards the current sequence.
3. When the current sequence reaches the requested length it is saved, and a new sequence starts from the next residue. Saved sequences therefore never overlap, and a matching stretch shorter than the requested length produces nothing.

The program prints the descriptive information of each file, followed by all saved sequences. Each sequence is printed as a pair: the protein name and the comma-separated three-letter residue names. 

The saved sequences are also written to a CSV (comma-separated values) file named `result_<DAY>_<MONTH>_<YEAR>_<TIME>.csv` in the current directory. Each row holds the protein name followed by the residues of one sequence:

```
Q8BYI9,GLY,SER,MET,LEU,LYS,PRO,SER,GLU,CYS,ARG
```

### Examples

Sequences of 5 residues with pLDDT below 50 from one file:

```bash
python processor.py -d pdb_files/AF-A0A0A0MQA4-F1-model_v4.pdb -l 5 -p 50
```

Output (author list and sequence list shortened):

```
Load data from 'pdb_files/AF-A0A0A0MQA4-F1-model_v4.pdb'...
AF-A0A0A0MQA4-F1-model_v4.pdb
	Name: A0A0A0MQA4
	Title: ALPHAFOLD MONOMER V2.0 PREDICTION FOR PREDICTED GENE 10024 (A0A0A0MQA4)
	Authors: ['JOHN JUMPER', 'RICHARD EVANS', ...]
	Compound: {'MOLECULE': 'PREDICTED GENE 10024', 'CHAIN': 'A'}
	Source: {'ORGANISM_SCIENTIFIC': 'MUS MUSCULUS', 'ORGANISM_TAXID': '10090'}
	Digital Object Identifier: 10.1038/s41586-021-03819-2
	PubMed ID: 34265844
	Reference Number: ISSN 0028-0836
	Reference: {'JOURNALNAME': 'NATURE', 'VOLUME': 596, 'PAGE': 583, 'YEAR': 2021}
	Database Reference: <class DataBaseReference; PDBID='XXXX', ChainID='A', SeqBegin=1, SeqEnd=119, Database='UNP', DbAccession='A0A0A0MQA4', DbIdCode='A0A0A0MQA4_MOUSE', DbSeqBegin=1, DbSeqEnd=119>
('A0A0A0MQA4', 'MET,CYS,HIS,THR,SER')
('A0A0A0MQA4', 'CYS,SER,SER,GLY,CYS')
('A0A0A0MQA4', 'GLN,PRO,SER,CYS,CYS')
...
```

Sequences of 10 residues with pLDDT below 30 (the defaults) from all sample files:

```bash
python processor.py -d pdb_files
```

Only one of the three sample proteins has such stretches:

```
('Q8BYI9', 'GLY,SER,MET,LEU,LYS,PRO,SER,GLU,CYS,ARG')
('Q8BYI9', 'LEU,GLU,VAL,THR,THR,GLU,ARG,ALA,GLN,ARG')
('Q8BYI9', 'GLN,THR,VAL,GLU,GLU,GLU,GLY,GLY,ALA,SER')
('Q8BYI9', 'SER,SER,GLY,LEU,GLU,ALA,SER,ALA,GLU,GLN')
```

Sequences of 20 residues with pLDDT above 90 from all sample files:

```bash
python processor.py -d pdb_files -l 20 -p 90 -c gt
```

This finds 8 high-confidence sequences across the sample proteins.

## Sample data

The three files in `pdb_files/` are mouse protein structure predictions from the [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk):

- `AF-A0A0A0MQA4-F1-model_v4.pdb` — predicted gene 10024 (UniProt A0A0A0MQA4).
- `AF-A0A2I3BPT7-F1-model_v4.pdb` — olfactory receptor (UniProt A0A2I3BPT7).
- `AF-Q8BYI9-F1-model_v4.pdb` — tenascin-R (UniProt Q8BYI9).

AlphaFold data, copyright (2021) DeepMind Technologies Limited, is available under the CC-BY 4.0 licence, as stated in the header of each file. The information is theoretical modelling only. If you use the data, cite:

Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. Nature 596, 583 (2021). [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)

## Authors

- Igor Ratgauzer
- Sofia Ratgauzer

## License

This project is distributed under the Creative Commons Attribution 4.0 International license. See [LICENSE](LICENSE).
