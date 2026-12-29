import argparse
import operator
import os
import pathlib
import sys
from datetime import datetime
from sys import stderr

from alphafold_protein import AlphaFoldProtein

# Default values
OUTPUT_FILE_PREFIX = "result_"
DEFAULT_SEQ_LEN = 10
DEFAULT_PLDT = 30.0
DEFAULT_CONDITION = "lt"
CONDITIONS = {
    "lt": operator.lt,  # less than
    "le": operator.le,  # less than or equal
    "gt": operator.gt,  # greater than
    "ge": operator.ge,  # greater than or equal
}

def get_files_list(dir_name: str) -> list[str]:
    """
    Get list of all files in directory
    :param dir_name:
    :return:
    """
    result = []
    f_list = os.listdir(dir_name)
    for f in f_list:
        f_path = f'{dir_name}/{f}'
        if os.path.isfile(f_path) and pathlib.Path(f_path).suffix == ".pdb":
            result.append(f_path)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        prog="find_sequence",
        description="Process all *.pdb files in directory.",
    )
    parser.add_argument("-d", "--dir", type=str, default=".", help="A file name or directory containing *.pdb files.")
    parser.add_argument("-l", "--length", type=int, default=DEFAULT_SEQ_LEN, help="Sequence length. Default 10.")
    parser.add_argument("-p", "--pLDDT", type=float, default=DEFAULT_PLDT, help="pLDDT threshold value. Default 30.0")
    parser.add_argument("-c", "--condition", type=str, default=DEFAULT_CONDITION, choices=list(CONDITIONS),
                        help="How a residue pLDDT is compared with the threshold value: "
                             "lt (less than), le (less than or equal), "
                             "gt (greater than), ge (greater than or equal). Default lt.")
    args = parser.parse_args()

    SEQUENCE_LENGTH = args.length
    pLDDT = args.pLDDT
    CONDITION = CONDITIONS[args.condition]

    files_list = []
    if os.path.isdir(args.dir):
        files_list = get_files_list(args.dir)
        if len(files_list) == 0:
            print(f"ERROR: Directory {args.dir} not contains *.pdb files.", file=stderr)
            sys.exit(1)
    elif os.path.isfile(args.dir) and pathlib.Path(args.dir).suffix == ".pdb":
        files_list.append(args.dir)
    else:
        print(f"ERROR: Invalid path {args.dir}.", file=stderr)
        sys.exit(1)

    result = []
    for file in files_list:
        print(f"Load data from '{file}'...")
        protein = AlphaFoldProtein(file)
        protein.get_sequences(SEQUENCE_LENGTH, pLDDT, CONDITION)
        if len(protein.sequences) > 0:
            result.extend(protein.sequences)

        print(protein.data_file_name)
        print(f'\tName: {protein.name}')
        print(f'\tTitle: {protein.title}')
        print(f'\tAuthors: {protein.authors}')
        print(f'\tCompound: {protein.compound}')
        print(f'\tSource: {protein.source}')
        print(f'\tDigital Object Identifier: {protein.doi}')
        print(f'\tPubMed ID: {protein.pmid}')
        print(f'\tReference Number: {protein.refn}')
        print(f'\tReference: {protein.ref}')
        print(f'\tDatabase Reference: {protein.db_ref}')

    for r in result:
        print(r)
    now = datetime.now()
    date_time = now.strftime("%d_%m_%Y_%H%M%S")
    output_file_name = f'{OUTPUT_FILE_PREFIX}{date_time}.csv'
    with open(output_file_name, 'w') as output_file:
        for name, sequence in result:
            output_file.write(f'{name},{sequence}\n')
    print(f"Saved {len(result)} sequences to '{output_file_name}'.")

    sys.exit(0)