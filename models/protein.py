import pathlib

class Protein(object):

    def __init__(self, file_path: str = None):
        self.data_file_path = file_path
        self.data_file_name = pathlib.Path(self.data_file_path).name
        self.name = ''
        self.title = ''
        self.db_ref = None
        self.compound = {}
        self.source = {}
        self.authors = []
        self.ref = {}
        self.doi = ''
        self.pmid = ''
        self.refn = ''
        self.data = []

    def process_header(self, row: str):
        record_name = row[:6].strip()
        record_num = int(row[6:10].strip()) if len(row[6:10].strip()) > 0 else 0
        if record_name == 'TITLE':
            self.title += row[10:].rstrip()
            return
        if record_name == 'COMPND' and record_num > 1:
            row_data = row[11:].strip()
            if row_data.endswith(';'):
                row_data = row_data[:-1]
            a = row_data.split(':')
            self.compound[a[0]] = a[1].strip()
            return
        if record_name == 'SOURCE' and record_num > 1:
            row_data = row[11:].strip()
            if row_data.endswith(';'):
                row_data = row_data[:-1]
            a = row_data.split(':')
            self.source[a[0]] = a[1].strip()
            return
        if record_name == 'REMARK' and record_num == 1:
            content = row[11:].strip()
            if content.startswith("AUTH"):
                author_line = content.split(maxsplit=1)[-1]
                author_line = " ".join(author_line.split()[1:]) if author_line.split()[0].isdigit() else author_line
                self.authors.extend(author_line.rstrip(",").replace(", ", ",").split(","))
                return
            if content.startswith("DOI"):
                self.doi = content.split(maxsplit=1)[-1]
                return
            if content.startswith("PMID"):
                self.pmid = int(content.split(maxsplit=1)[-1])
                return
            if content.startswith("REFN"):
                self.refn = content.split(maxsplit=1)[-1]
                return
            if row[12:15] == "REF":
                self.ref['JOURNALNAME'] = row[16:47].strip()
                self.ref['VOLUME'] = int(row[52:55].strip())
                self.ref['PAGE'] = int(row[58:61].strip())
                self.ref['YEAR'] = int(row[62:66].strip())

    def __repr__(self) -> str:
        return (f'<class {self.__class__.__name__}; '
                f'name={self.name},'
                f' title={self.title},'
                f' db_ref={self.db_ref},'
                f' data={self.data}>')

