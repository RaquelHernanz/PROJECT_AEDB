"""
Shared helpers for the genetic MSA algorithm.

Contains the GAP constant, the substitution matrix builders/readers,
the FASTA reader and small MSA utilities (printing, gap-only column
detection, cleaning and validation) used by the other modules.
"""

#-------------------------------------------- IMPORTS -------------------------------------------
#Install biopython for the project (pip install biopython)
#import Bio
from Bio import SeqIO
import os
#-------------------------------------------- CONSTANTS -------------------------------------------

GAP = "-"
MUTATION = {0:"INSERT", 1:"DELETE", 2:"MOVE", 3: "MULTI_DELETE"}
MAX_INSERT_SIZE = 10

# Folders for the input files (matrix, FASTA) and the output files (best MSA).
# They are relative to the folder of this script, not to the folder from which
# the program is run, so `python main.py` works from any directory.
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
INPUT_DIR = os.path.join(BASE_DIR, "INPUT")
OUTPUT_DIR = os.path.join(BASE_DIR, "OUTPUT")

#-------------------------------------------- INPUT/OUTPUT FILE FUNCTIONS -------------------------------------------

def input_path(filename: str) -> str:
    """
    Return the path of an input file inside the INPUT folder.

    An absolute path is returned unchanged, so a file outside INPUT can
    still be used.

    Parameters
    - filename : str. File name (e.g. "cytochromes.fa") or absolute path.

    Returns: str. Path to the file.

    Example
      input_path("blosum62_withx.mat") -> ".../project/INPUT/blosum62_withx.mat"
      input_path("/home/me/seqs.fa")   -> "/home/me/seqs.fa"
    """
    if os.path.isabs(filename):
        return filename
    return os.path.join(INPUT_DIR, filename)


def output_path(filename: str) -> str:
    """
    Return the path of an output file inside the OUTPUT folder.

    The OUTPUT folder is created if it does not exist. An absolute path is
    returned unchanged.

    Parameters
    - filename : str. File name (e.g. "best_msa.fasta") or absolute path.

    Returns: str. Path to the file.

    Example
      output_path("best_msa.fasta") -> ".../project/OUTPUT/best_msa.fasta"
    """
    if os.path.isabs(filename):
        return filename
    # exist_ok=True: no error if the folder already exists
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    return os.path.join(OUTPUT_DIR, filename)

#-------------------------------------------- SUBMATRIX FUNCTIONS -------------------------------------------

"""
This functions were provided in class. Make_sub_matrix was used for 
testing the scoring functions in module 2 (Scoring_2) for example  
"""

def make_sub_matrix(match: int, mismatch: int, alphabet: str) -> dict:
    sub_matrix = {}
    for char1 in alphabet:
        sub_matrix[char1] = {}
        for char2 in alphabet:
            if char1 == char2:
                sub_matrix[char1][char2] = match
            else:
                sub_matrix[char1][char2] = mismatch
    return sub_matrix

def read_sub_matrix(path: str) -> dict:
    sub_matrix = {}
    with open(path, "r") as f:
        lines = f.readlines()
    alphabet = lines[0].split()
    for line in lines[1:]:
        fields = line.split()
        letter = fields[0]
        scores = fields[1:]
        sub_matrix[letter] = {}
        for i in range(len(alphabet)):
            sub_matrix[letter][alphabet[i]] = int(scores[i])
    return sub_matrix

#-------------------------------------------- FASTA FILE -------------------------------------------

def read_fasta(filename): 
    """
    Read a FASTA file and return its identifiers and sequences.

    Sequences are converted to uppercase so that they match the keys of
    the substitution matrix. The file may have any extension (.fa,
    .fasta, .txt) and sequences may have different lengths.

    Parameters
    - filename: str. Path to the FASTA file.

    Returns: tuple[list[str], list[str]].
    - ids: sequence identifiers, in the same order as in the file.
    - sequences: unaligned sequences, in the same order as in the file.

    Raises ValueError: if the file contains no sequences.
    """

    # SeqIO.parse lê qualquer extensão (.fasta, .txt, .fa) diretamente
    records = list(SeqIO.parse(filename, "fasta"))

    #Biopython stores sequences as Seq objects. When converting to str
    # We could also return the ids of the sequences.
    ids = [record.id for record in records]
    sequences = [str(record.seq).upper() for record in records]

    # Check if the FASTA file contains sequences.
    if not sequences:
        raise ValueError("No sequences found in the FASTA file.")

    return ids, sequences 

#-------------------------------------------- PRINT MSA -------------------------------------------

def print_msa(msa: list[str]) -> None:
    """
    Print an MSA, one sequence per line.

    Parameters
    msa: list[str]. Alignment to print, one string per sequence.
    """
    for sequence in msa:
        print(sequence)


#-------------------------------------------- LOAD_SEQUENCES -------------------------------------------

def load_sequences(path: str, sub_matrix: dict) -> tuple[list[str], list[str]]:
    """
    Read a FASTA file and check that its sequences can be aligned.

    Checks, in this order:
    1. the file exists;
    2. it has at least 2 sequences (sum_of_pairs needs two rows);
    3. no sequence contains gaps (the input must be unaligned);
    4. every residue is a key of the substitution matrix (so it can be scored).

    Parameters
    - path : str. Path to the FASTA file.
    - sub_matrix : dict. Substitution matrix used to score the alignment.

    Returns: tuple[list[str], list[str]]. (ids, sequences), in file order.

    Raises
    - FileNotFoundError: if the file does not exist.
    - ValueError: if any of checks 2-4 fails (the message names the sequence).

    Example (DNA matrix with alphabet "ACGT")
      >s1          load_sequences("ok.fa", dna)  -> (["s1", "s2"], ["ACGT", "AGT"])
      ACGT
      >s2          if s2 were "AG-T" -> ValueError: Sequence s2 contains gaps ...
      AGT          if s2 were "AGNT" -> ValueError: Character 'N' in sequence s2 ...
    """
    # 1. The file must exist
    if not os.path.isfile(path):
        raise FileNotFoundError(f"File not found: {path}")

    # 2. Read the file (read_fasta already raises ValueError if it is empty)
    ids, sequences = read_fasta(path)

    # 3. sum_of_pairs needs at least two sequences
    if len(sequences) < 2:
        raise ValueError("At least 2 sequences are needed to build an alignment.")

    for seq_id, sequence in zip(ids, sequences):
        # 4. The input must be unaligned
        if GAP in sequence:
            raise ValueError(f"Sequence {seq_id} contains gaps; the input must be unaligned.")

        # 5. Every residue must be in the substitution matrix
        for char in sequence:
            if char not in sub_matrix:
                raise ValueError(f"Character '{char}' in sequence {seq_id} is not in the substitution matrix.")

    # 6. Everything is correct
    return ids, sequences

#-------------------------------------------- WRITE MSA -------------------------------------------

def write_msa(path: str, ids: list[str], msa: list[str], score: int, seed: int) -> None:
    """
    Write an alignment to a text file in aligned FASTA format.

    Each header keeps the original id and adds the score of the MSA and the
    seed of the run, so the result can be reproduced. Rows are split into
    lines of 60 characters, as is usual in FASTA files. The file can be read
    again with read_fasta.

    Parameters
    - path : str. Output file (overwritten if it exists).
    - ids : list[str]. Sequence identifiers, in the same order as msa.
    - msa : list[str]. Alignment to write.
    - score : int. Sum-of-pairs score of the alignment.
    - seed : int. Seed used in the run.
    - path : str. Output file (overwritten if it exists). Its folder is
      created if needed; use output_path() to place it in OUTPUT.

    Raises ValueError: if ids and msa have different lengths.

    Example
      write_msa("best.fasta", ["s1", "s2"], ["ACGT", "A-GT"], 3, 42) writes:
        >s1 score=3 seed=42
        ACGT
        >s2 score=3 seed=42
        A-GT
    """
    # 1. One id per row
    if len(ids) != len(msa):
        raise ValueError("ids and msa must have the same length.")

    # 1.1 Create the destination folder if it does not exist (e.g. OUTPUT)
    folder = os.path.dirname(path)
    if folder:
        os.makedirs(folder, exist_ok=True)

    # 2. "w" creates the file or overwrites it; `with` closes it at the end
    with open(path, "w") as f:
        for seq_id, row in zip(ids, msa):
            # Header: original id + run information
            f.write(f">{seq_id} score={score} seed={seed}\n")

            # Sequence in lines of 60 characters
            for start in range(0, len(row), 60):
                f.write(row[start:start + 60] + "\n")


#-------------------------------------------- ASK_VALUE -------------------------------------------

def ask_value(prompt: str, default, cast, condition=None, error: str = "Invalid value."):
    """
    Ask the user for one value until a valid one is given.

    Pressing Enter returns the default value. Otherwise the answer is converted
    with `cast` (e.g. int or float) and checked with `condition`.

    AI Function: this function was develop with help of AI, in this case to ensure 
    the user introduces the proper values in the terminal console to run the GA

    Parameters
    - prompt : str. Text shown to the user (the default is added in brackets).
    - default : value returned if the user just presses Enter.
    - cast : function used to convert the answer (int, float, str).
    - condition : function that returns True if the value is valid (optional).
    - error : str. Message shown when the value is not valid.

    Returns: the converted, valid value (or the default).

    Example
      ask_value("Population size", 100, int, lambda v: v >= 2, "Must be an integer >= 2.")
      Population size [100]: abc  -> "Must be an integer >= 2." (asks again)
      Population size [100]: 1    -> "Must be an integer >= 2." (asks again)
      Population size [100]:      -> returns 100
    """
    while True:
        answer = input(f"{prompt} [{default}]: ").strip()

        # Enter: keep the default value
        if answer == "":
            return default

        # Convert the answer (int("abc") raises ValueError)
        try:
            value = cast(answer)
        except ValueError:
            print(error)
            continue

        # Check the extra condition, if there is one
        if condition is None or condition(value):
            return value
        print(error)

#-------------------------------------------- ASK_PARAMETERS -------------------------------------------

def ask_parameters() -> dict:
    """
    Ask the user for all the parameters of the genetic algorithm.

    Pressing Enter keeps the default value shown in brackets. Invalid values
    are asked again, so the returned parameters are always valid.

    AI Function: this function was develop with help of AI, in this case to ensure 
    the user introduces all the necessary values to run the GA.

    Returns: dict with keys ids, sequences, sub_matrix, seed, gap, pop_size,
             max_offset, elite_fraction, p_crossover, max_generations,
             patience and output.
    """
    # 1. Substitution matrix first, because load_sequences needs it
    #    to check that every residue can be scored (file read from INPUT)
    while True:
        matrix_name = input("Matrix file in INPUT [blosum62_withx.mat]: ").strip() or "blosum62_withx.mat"
        matrix_path = input_path(matrix_name)
        try:
            sub_matrix = read_sub_matrix(matrix_path)
            break
        except (OSError, ValueError, IndexError) as e:
            print(f"Could not read the matrix: {e}")

    # 2. FASTA file in INPUT (no default): ask until load_sequences raises no error
    while True:
        fasta_name = input("FASTA file in INPUT: ").strip()
        if not fasta_name:
            print("Please write the name of the FASTA file.")
            continue
        fasta_path = input_path(fasta_name)
        try:
            ids, sequences = load_sequences(fasta_path, sub_matrix)
            break
        except (OSError, ValueError) as e:      # OSError includes FileNotFoundError
            print(e)

    # 3. Numerical parameters (Enter keeps the default)
    seed = ask_value("Seed", 42, int, error="The seed must be an integer.")
    gap = ask_value("Gap penalty", -8, int, lambda v: v <= 0,
                    "The gap penalty must be an integer <= 0.")
    pop_size = ask_value("Population size", 100, int, lambda v: v >= 2,
                         "Must be an integer >= 2.")
    max_offset = ask_value("Maximum initial offset", 10, int, lambda v: v >= 0,
                           "Must be an integer >= 0.")
    elite_fraction = ask_value("Elite fraction", 0.5, float, lambda v: 0 <= v < 1,
                               "Must be a number in [0, 1).")
    p_crossover = ask_value("Crossover probability", 0.5, float, lambda v: 0 <= v <= 1,
                            "Must be a number in [0, 1].")
    max_generations = ask_value("Maximum generations", 500, int, lambda v: v >= 1,
                                "Must be an integer >= 1.")
    patience = ask_value("Patience (generations without improvement)", 50, int,
                         lambda v: v >= 1, "Must be an integer >= 1.")

    # 4. Output file, written in OUTPUT
    output_name = input("Output file in OUTPUT [best_msa.fasta]: ").strip() or "best_msa.fasta"
    output = output_path(output_name)

    # 5. Everything in one dictionary
    return {
        "ids": ids,
        "sequences": sequences,
        "sub_matrix": sub_matrix,
        "seed": seed,
        "gap": gap,
        "pop_size": pop_size,
        "max_offset": max_offset,
        "elite_fraction": elite_fraction,
        "p_crossover": p_crossover,
        "max_generations": max_generations,
        "patience": patience,
        "output": output,
    }

#-------------------------------------------- GAP VERIFICATION IN MSA COLUMNS -------------------------------------------

def is_all_gaps(msa: list[str], column: int) -> bool:
    """
    Check whether a column of an MSA is composed solely of gaps.

    Parameters
    msa: list[str]. Rectangular alignment.
    column: int. Index of the column to check (0-based).

    Returns
    bool: True if every sequence has a gap at `column`, False otherwise.
    """
    for sequence in msa:
        if sequence[column] != GAP:
            return False
    return True


#-------------------------------------------- CLEAN ALIGNMENT -------------------------------------------

def clean_alignment(msa: list[str]) -> list[str]:
    """
    Remove the columns composed solely of gaps from an MSA.

    Parameters
    msa: list[str]. Rectangular alignment, possibly with gap-only columns.

    Returns
    list[str]. New alignment without gap-only columns.

    Example
    We have a column made of -
    ATC-GG---TT
    A-C-CGCA-TC
    A-C---CGATC

    ATCGG---TT
    A-CCGCA-TC
    A-C--CGATC

    """
    if not msa:
        return []

    kept_columns: list[int] = []
    for column in range(len(msa[0])):
        #We check which index columns are not full of gaps with is_all_gaps()
        if not is_all_gaps(msa, column):
            kept_columns.append(column)

    cleaned: list[str] = []
    #Ad we add the nucleotides to the cleaned sequence, without the gap columns
    for sequence in msa:
        new_sequence = ""
        for column in kept_columns:
            new_sequence += sequence[column]
        cleaned.append(new_sequence)
    return cleaned


#-------------------------------------------- MSA VALIDATION -------------------------------------------

def is_valid_msa(msa: list[str], original_sequences: list[str]) -> bool:
    """
    Check that an MSA is valid for a given set of sequences.

    An MSA is valid if:
    - it has one row per original sequence;
    - all rows have the same length;
    - there are no gap-only columns;
    - removing the gaps from each row gives back the original sequence
      (same order).

    Use it after initialization, after each mutation and, from the
    tests, on the crossover offspring.

    Parameters
    msa : list[str]. Alignment to check.
    original_sequences : list[str]. Unaligned sequences the MSA should contain.

    Returns
    bool
        True if the MSA is valid, False otherwise.
    """
    if len(msa) != len(original_sequences):
        return False
    if not msa:
        return True

    # All rows with the same length
    length: int = len(msa[0])
    for row in msa:
        if len(row) != length:
            return False

    # No gap-only columns
    for column in range(length):
        only_gaps: bool = True
        for row in msa:
            if row[column] != GAP:
                only_gaps = False
                break
        if only_gaps:
            return False

    # Same residues, in the same order
    for i in range(len(msa)):
        if msa[i].replace(GAP, "") != original_sequences[i]:
            return False

    return True

if __name__ == "__main__":
    FILE = input_path("cytochromes.fa")   # <- Our file (in INPUT)
    matrix = read_sub_matrix(input_path("blosum62.mat"))
    ids, seqs = read_fasta(FILE)
    print(len(seqs))                                   # nº of expected seqs
    print([len(s) for s in seqs])                      # expected lenght
    print(all(s == s.upper() for s in seqs))           # True
    print(all(GAP not in s for s in seqs))             # True (without gaps)
    print(all(set(s) <= set("ACGT") for s in seqs))    # True if ADN (for proteínas, FALSE)

    """
    13
    [105, 105, 105, 105, 105, 105, 104, 104, 104, 104, 105, 104, 104]
    True
    True
    False
    """