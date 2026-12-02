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


def make_child(parents: list[list[str]], sub_matrix: dict, gap: int, p_crossover: float, rng: r.Random) -> tuple[list[str], int, str]:
    """Create one child with a single operator. Return (msa, score, operator name)."""
    # 1. If rng.random() < p_crossover: pick two different parents and call crossover
    # 2. Otherwise: pick one parent, call mutate, score the child with sum_of_pairs
    #    and translate the operator number with utils.MUTATION

def next_generation(population: list[list[str]], scores: list[int], sub_matrix: dict, gap: int, elite_fraction: float, p_crossover: float, rng: r.Random) -> tuple[list[list[str]], list[int], dict]:
    """Build the next generation: elite + children. Population size is constant."""
    # 1. select_elite
    # 2. scores_to_fitness + stochastic_remainder_selection (N - len(elite) parents)
    # 3. Call make_child until N - len(elite) children; count each operator's uses
    # 4. Return the new population, its scores and the operator counts

def run_ga(sequences: list[str], sub_matrix: dict, gap: int, pop_size: int, max_offset: int, elite_fraction: float, p_crossover: float, max_generations: int, patience: int, seed: int, verbose: bool = True) -> tuple[list[str], int, list[dict]]:
    """Main loop of the genetic algorithm. Return (best MSA, best score, history). No input() here."""
    # 1. rng = r.Random(seed), a single generator for everything
    # 2. initialize_population + evaluate_population
    # 3. Best initial MSA (also keep its score to compare at the end)
    # 4. Loop: next_generation -> update_best -> append to history
    #    (generation, best, mean, operator counts) -> should_stop
    # 5. Return the best MSA, its score and the history

#def main() -> None:
    # 1. params = ask_parameters()
    # 2. Run run_ga and measure the time
    # 3. Print: seed, initial and final best score, generations, stop reason, time
    # 4. Check is_valid_msa(best_msa, sequences)
    # 5. write_msa


### TESTS (only run when the file is executed directly)

if __name__ == "__main__":
    dna_matrix = utils.make_sub_matrix(2, -2, "ACGT")

    # is_valid_msa
    original = ["ATCGGTT", "ACCGCATC", "ACCGATC"]
    print(utils.is_valid_msa(["ATC-G-G-TT", "A-CCGC-ATC", "A-CCG--ATC"], original))  # True
    print(utils.is_valid_msa(["ATC-GG-TT", "A-CCGC-ATC", "A-CCG--ATC"], original))   # False (lengths)
    print(utils.is_valid_msa(["-ATCGGTT", "-ACCGCATC", "-ACCGATC"], original))      # False (lengths)
    print(utils.is_valid_msa(["-ATCGGTT-", "-ACCGCATC", "-ACCGATC-"], original))    # False (gap-only column)


    ids, sequences = utils.read_fasta("cytochromes.fa")
    blosum62 = utils.read_sub_matrix("blosum62_withx.mat")
    print (sequences)
    print(blosum62)
