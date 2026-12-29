class DataBaseReference(object):
    # Examples:
    #     DBREF  2JHQ A    1   226  UNP    Q9KPK8   UNG_VIBCH        1    226
    #     DBREF  XXXX A    1   119  UNP    A0A0A0MQA4 A0A0A0MQA4_MOUSE     1    119
    #     DBREF  1UNJ X    6    11  NOR    NOR00228 NOR00228         6     11
    #     DBREF  XXXX A    1   344  UNP    A0A2I3BPT7 A0A2I3BPT7_MOUSE     1    344
    #     DBREF  AF-Q9Y261-F1 A    1   153  UNP    Q9Y261   Q9Y261_HUMAN       1    153

    def __init__(self, db_ref: str):
        fields = db_ref.split()
        self.PDBID = fields[1]
        self.ChainID = fields[2]
        self.SeqBegin = int(fields[3])
        self.SeqEnd = int(fields[4])
        self.Database = fields[5]
        self.DbAccession = fields[6]
        self.DbIdCode = fields[7]
        self.DbSeqBegin = int(fields[8])
        self.DbSeqEnd = int(fields[9])

    def __repr__(self) -> str:
        return (f'<class {self.__class__.__name__};'
                f' PDBID={self.PDBID!r},'
                f' ChainID={self.ChainID!r},'
                f' SeqBegin={self.SeqBegin!r},'
                f' SeqEnd={self.SeqEnd!r},'
                f' Database={self.Database!r},'
                f' DbAccession={self.DbAccession!r},'
                f' DbIdCode={self.DbIdCode!r},'
                f' DbSeqBegin={self.DbSeqBegin!r},'
                f' DbSeqEnd={self.DbSeqEnd!r}>'
                )
