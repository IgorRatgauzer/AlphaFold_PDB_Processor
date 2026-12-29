

class Atom(object):
    # Examples:
    #   ATOM     73  N   ARG A  11       9.272 -18.771 -32.604  1.00 32.16           N
    #   ATOM     49  OG  SER A   7     -28.386  27.948 -22.865  1.00 36.15           O

    def __init__(self, atom_string: str):
        self.SerialNumber: int = int(atom_string[6:11].strip())
        self.Name: str = atom_string[12:16].strip()
        self.ResidueName: str = atom_string[17:20].strip()
        self.ChainID: str = atom_string[21:22].strip()
        self.ResidueSequenceNumber: int = int(atom_string[22:26].strip())
        self.InsertCode: str = atom_string[26:27].strip() or None
        self.X: float = float(atom_string[30:38].strip())
        self.Y: float = float(atom_string[39:46].strip())
        self.Z: float = float(atom_string[47:54].strip())
        self.Occupancy: float = float(atom_string[55:60].strip())
        self.TempFactor: float = float(atom_string[61:66].strip())
        self.Element: str = atom_string[76:78].strip()

    def __eq__(self, other):
        if isinstance(other, Atom):
            return self.ResidueName == other.ResidueName \
                and self.ResidueSequenceNumber == other.ResidueSequenceNumber \
                and self.TempFactor == other.TempFactor
        return False

    def __hash__(self) -> int:
        return hash((self.ResidueName, self.ResidueSequenceNumber, self.TempFactor))

    def __repr__(self) -> str:
        return (f'<class {self.__class__.__name__};'
                f' SerialNumber={self.SerialNumber},'
                f' Name={self.Name!r},'
                f' ResidueName={self.ResidueName},'
                f' ChainID={self.ChainID},'
                f' ResidueSequenceNumber={self.ResidueSequenceNumber},'
                f' InsertCode={self.InsertCode},'
                f' X={self.X},'
                f' Y={self.Y},'
                f' Z={self.Z},'
                f' Occupancy={self.Occupancy},'
                f' TempFactor={self.TempFactor},'
                f' Element={self.Element}>'
                )