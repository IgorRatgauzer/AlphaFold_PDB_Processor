import operator

from models.atom import Atom
from models.dbref import DataBaseReference
from models.protein import Protein

class AlphaFoldProtein(Protein):

    def __init__(self, file: str):
        super(AlphaFoldProtein, self).__init__(file)
        self._load_data()
        self.unique_atoms = list(dict.fromkeys(self.data))
        self.sequences = []

    def _load_data(self) -> None:
        try:
            with open(self.data_file_path, 'r') as data_file:
                protein_data = data_file.read().splitlines()
        except Exception as e:
            raise e

        for row in protein_data:
            record_name = row[:6].strip()
            if record_name == 'DBREF':
                self.db_ref = DataBaseReference(row)
                self.name = self.db_ref.DbAccession
                continue
            if record_name == 'ATOM':
                atom = Atom(row)
                self.data.append(atom)
                continue

            self.process_header(row)

    def get_sequences(self, sequence_length: int, threshold: float, condition=operator.lt) -> None:
        sequence = []
        for atom in self.unique_atoms:
            if condition(atom.TempFactor, threshold):
                sequence.append(atom.ResidueName)
            else:
                sequence = []
            if len(sequence) == sequence_length:
                self.sequences.append((self.name, ",".join(sequence)))
                sequence = []
