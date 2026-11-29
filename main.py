"""
Genetic algorithm for multiple sequence alignment (MSA).

This main module serves as an entry point that gathers the building-block modules of the genetic
algorithm (based on SAGA, Notredame & Higgins, 1996):
    - utils.py                        : GAP constant, FASTA/matrix reading, MSA helpers and validation
    - Population_initialization_1.py  : random MSAs and initial population
    - Scoring_2.py                    : sum-of-pairs score
    - Crossover_3.py                  : one-point crossover operator
    - Mutations_4.py                  : mutation operators

+ Each module has its own tests in its `if __name__ == "__main__":` block.
+ An MSA is represented as a list of strings, one per sequence, where
gaps are indicated by '-'. 
+ A population is a list of MSAs.
+ Substitution matrices are nested dictionaries: matrix["A"]["C"] is the
score of aligning A with C.

"""

import random as r
import Population_initialization_1 as init
import Scoring_2 as sc
import Mutations_4 as mt
import Crossover_3 as cso
import utils
from utils import GAP

### TESTS (only run when the file is executed directly)

if __name__ == "__main__":
    dna_matrix = utils.make_sub_matrix(2, -2, "ACGT")

    # is_valid_msa
    original = ["ATCGGTT", "ACCGCATC", "ACCGATC"]
    print(utils.is_valid_msa(["ATC-G-G-TT", "A-CCGC-ATC", "A-CCG--ATC"], original))  # True
    print(utils.is_valid_msa(["ATC-GG-TT", "A-CCGC-ATC", "A-CCG--ATC"], original))   # False (lengths)
    print(utils.is_valid_msa(["-ATCGGTT", "-ACCGCATC", "-ACCGATC"], original))      # False (lengths)
    print(utils.is_valid_msa(["-ATCGGTT-", "-ACCGCATC", "-ACCGATC-"], original))    # False (gap-only column)

<<<<<<< HEAD
    sequences = utils.read_fasta("cytochromes.fa")
    blosum62 = utils.read_sub_matrix("blosum62.mat")
    print (sequences)
    print(blosum62)
=======
    # Uncomment when the files are in the same folder:
    # identifiers, sequences = utils.read_fasta("cytochromes.fa") 
    # blosum62 = utils.read_sub_matrix("blosum62.mat")
>>>>>>> 2cf8535c17b56e5cf736a103c69b9e3ba7e00c26
