"""
Genetic algorithm for multiple sequence alignment (MSA).

This main module serves as an entry point that gathers the building-block modules of the genetic
algorithm (based on SAGA, Notredame & Higgins, 1996):
    - utils.py                        : GAP constant, FASTA/matrix reading, reading input commands, MSA helpers and validation
    - Population_initialization_1.py  : random MSAs and initial population
    - Scoring_2.py                    : sum-of-pairs score
    - Crossover_3.py                  : one-point crossover operator
    - Mutations_4.py                  : mutation operators (INSERTION, DELETION, MOVE,...)
    - Selection_5.py                  : selection based on fitness (Elitism and Stochastic remainder selection of MSAs)
    - Termination_6.py                : update of the "best" MSAs population and stop criteria (generations without improvements or maximum iteration).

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
import Selection_5 as sl
import Termination_6 as tr
import utils
import time

def make_child(parents: list[list[str]], sub_matrix: dict, gap: int, p_crossover: float, rng: r.Random) -> tuple[list[str], int, str]:
    """
    Create one child from MSA with a single operator (crossover or mutation).

    With probability p_crossover (and if there are at least 2 parents), two
    different MSA `parents` are drawn and combined with crossover,
    which already returns the score of the best MSA offspring. Otherwise one
    parent is drawn, mutated with mutate (insert, delete or move a gap block,
    chosen at random) and the child is scored with sum_of_pairs.

    Parameters
    - parents : list[list[str]]. Parents chosen by stochastic remainder
      selection (an MSA may appear more than once).
    - sub_matrix : dict. Substitution matrix (sub_matrix["A"]["C"]).
    - gap : int. Gap penalty (negative value).
    - p_crossover : float. Probability of using crossover, in [0, 1].
    - rng : random.Random. Seeded random generator (reproducibility).

    Returns: tuple[list[str], int, str].
    - child: new MSA (valid, without gap-only columns).
    - score: its sum-of-pairs score.
    - operator: "CROSSOVER", "INSERT", "DELETE" or "MOVE" (from utils.MUTATION).

    Example (p_crossover = 0.5)
      rng.random() = 0.31 < 0.5  -> crossover of two parents -> (child, 12, "CROSSOVER")
      rng.random() = 0.74 >= 0.5 -> mutate one parent        -> (child, 9, "MOVE")
    """

    # The crossover is only done if we have two parent sequences available to do the crossover
    if (rng.random() < p_crossover and len(parents) >= 2):
        p1,p2 = rng.sample(parents, 2)
        child, score = cso.crossover(p1,p2, sub_matrix, gap, rng)
        return child, score, "CROSSOVER"
    # If not we have to produce a mutation in the 
    else:
        #We have to choose randomly a mutation 
        p = rng.choice(parents)
        child, i = mt.mutate(p, rng)
        score = sc.sum_of_pairs(child, sub_matrix, gap)
        return child, score, utils.MUTATION[i]

def next_generation(population: list[list[str]], scores: list[int], sub_matrix: dict, gap: int, elite_fraction: float, p_crossover: float, rng: r.Random) -> tuple[list[list[str]], list[int], dict]:
    """
    Build the next generation: elite + children. The population size is constant.

    1. Elitism: the best ceil(N * elite_fraction) MSAs are copied unchanged.
    2. Selection: scores are turned into positive fitness values and
       N - len(elite) parents are chosen from the whole population with
       stochastic remainder selection (see the module Selection_5).
    3. Reproduction: one child is created per remaining place with make_child,
       and the number of times each operator is used is counted.
    The elite keeps its scores and every child is scored when it is created,
    so the new population does not need to be evaluated again.

    Parameters
    - population : list[list[str]]. Current population (N = len(population)).
    - scores : list[int]. scores[i] is the score of population[i].
    - sub_matrix : dict. Substitution matrix.
    - gap : int. Gap penalty (negative value).
    - elite_fraction : float. Fraction of the best MSAs kept unchanged, in [0, 1).
    - p_crossover : float. Probability of creating a child by crossover.
    - rng : random.Random. Seeded random generator.

    Returns: tuple[list[list[str]], list[int], dict].
    - new_population: elite (best first) followed by the children, N MSAs.
    - new_scores: their scores, in the same order.
    - counts: uses of each operator in this generation,
      e.g. {"CROSSOVER": 26, "INSERT": 8, "DELETE": 7, "MOVE": 9}.

    Example (N = 100, elite_fraction = 0.5)
      elite = 50 best MSAs, 50 parents selected, 50 children created
      -> new population of 100 MSAs: [elite_1 ... elite_50, child_1 ... child_50]
    """

    # 1. Obtain the elite MSAs from the current population
    elite, elite_score = sl.select_elite(population, scores, elite_fraction)
    # 2. Calculate the number of children MSAs we will need to fill the new population 
    n_children = len(population) - len(elite) #n_children = n_parents

    # 3. Calculate the fitness of the current population and obatin the parent MSA
    fitness = sl.scores_to_fitness(scores)
    parents = sl.stochastic_remainder_selection(population, fitness, n_children, rng)

    children: list[list[str]] = []
    children_scores: list[int] = []

    #Count the contribution of each mechanism (CROSSOVER, INSERTION, DELETION, MOVE)
    counts = {"CROSSOVER": 0}

    for name in utils.MUTATION.values():
        counts[name] = 0

    # 4. Create the children MSAs with Crossover or Mutation, also obtain their scores
    for _ in range(n_children):
        child, score, op = make_child(parents, sub_matrix, gap, p_crossover, rng)
        children.append(child)
        children_scores.append(score)
        counts[op] += 1

    return elite+ children, elite_score+ children_scores, counts 


def run_ga(sequences: list[str], sub_matrix: dict, gap: int, pop_size: int, max_offset: int, elite_fraction: float, p_crossover: float, max_generations: int, patience: int, seed: int, verbose: bool = True) -> tuple[list[str], int, list[dict]]:
    """
    Run the genetic algorithm and return the best MSA found.

    One random generator (seeded) is used for everything, so the same
    parameters and seed always give the same result. No input() here. 

    Each generation: next_generation -> generation += 1 -> update_best ->
    save statistics -> should_stop. The loop ends when should_stop returns True
    (max_generations reached, or patience generations without improvement).

    Parameters
    - sequences : list[str]. Unaligned sequences.
    - sub_matrix : dict. Substitution matrix.
    - gap : int. Gap penalty (negative value).
    - pop_size : int. Number of MSAs in the population (constant).
    - max_offset : int. Maximum number of leading gaps in the initial MSAs.
    - elite_fraction : float. Fraction of the best MSAs copied unchanged.
    - p_crossover : float. Probability of creating a child by crossover (else mutation).
    - max_generations : int. Maximum number of generations.
    - patience : int. Generations without improvement allowed before stopping.
    - seed : int. Seed of the random generator.
    - verbose : bool. If True, print the progress every 10 generations.

    Returns: tuple[list[str], int, list[dict], int, str].
    - best_msa: best MSA found.
    - best_score: its score.
    - history: one dict per generation with keys generation, best, mean, counts.
    - initial_best_score: best score of the initial population.
    - reason: why the algorithm stopped.
    """
    # 0. Check the parameters (run_ga can be called without ask_parameters in the test.py)
    if pop_size < 2:
        raise ValueError("pop_size must be >= 2.")
    if max_generations < 1:
        raise ValueError("max_generations must be >= 1.")
    if patience < 1:
        raise ValueError("patience must be >= 1.")
    if max_offset < 0:
        raise ValueError("max_offset must be >= 0.")
    if not 0 <= p_crossover <= 1:
        raise ValueError("p_crossover must be in [0, 1].")
    if gap > 0:
        raise ValueError("gap must be <= 0.")

    # 1. A single random generator for the whole run (reproducibility)
    rng = r.Random(seed)

    # 2. Initial population and its scores
    population = init.initialize_population(sequences, pop_size, max_offset, rng)
    scores = sl.evaluate_population(population, sub_matrix, gap)

    # 3. Best MSA of the initial population
    best_score = max(scores)
    best_index = scores.index(best_score)
    best_msa = population[best_index].copy()
    initial_best_score = best_score

    # These threshold and counters are neccesary for the termination criteria
    gens_without_improvement = 0
    generation = 0
    history = []

    # Which is the initial score of the initial population
    if verbose:
        print(f"Initial best score: {initial_best_score}")

    # 4. Main loop: ends when should_stop function returns True
    stop = False
    reason = ""
    while not stop:
        # 4.1 New population of MSAs: elite + children
        population, scores, counts = next_generation(population, scores, sub_matrix, gap,
                                                     elite_fraction, p_crossover, rng)
        generation += 1

        # 4.2 Update the best MSA and the counter of generations without improvement
        best_msa, best_score, gens_without_improvement = tr.update_best(
            best_msa, best_score, population, scores, gens_without_improvement)

        # 4.3 Statistics of this generation while running the GA (will be shown in the terminal
        # if verbose is TRUE)
        mean_score = sum(scores) / len(scores)
        history.append({"generation": generation, "best": best_score,
                        "mean": mean_score, "counts": counts})

        if verbose and generation % 10 == 0:
            print(f"Generation run {generation}: Best score of the MSAs = {best_score}, Mean score of the MSAs population = {mean_score:.1f}")

        # 4.4 Stopping criteria
        stop, reason = tr.should_stop(generation, max_generations, gens_without_improvement, patience)

    # 5. Results 
    return best_msa, best_score, history, initial_best_score, reason

def main() -> None:
    """
    Ask for the parameters, run the genetic algorithm and save the best MSA.

    Prints the seed, the initial and final best scores, the number of
    generations, the stop reason, the running time and how many times each
    operator was used. Checks that the best MSA is valid before writing it.
    """
    # 1. Parameters from the user
    params = utils.ask_parameters()

    # 2. Run the algorithm and measure the time
    start = time.perf_counter()
    best_msa, best_score, history, initial_best_score, reason = run_ga(
        sequences=params["sequences"],
        sub_matrix=params["sub_matrix"],
        gap=params["gap"],
        pop_size=params["pop_size"],
        max_offset=params["max_offset"],
        elite_fraction=params["elite_fraction"],
        p_crossover=params["p_crossover"],
        max_generations=params["max_generations"],
        patience=params["patience"],
        seed=params["seed"],
        verbose=True,
    )
    elapsed = time.perf_counter() - start

    # 3. Total uses of each operator over the whole run
    total_counts = {}
    for entry in history:
        for operator, n in entry["counts"].items():
            total_counts[operator] = total_counts.get(operator, 0) + n

    # 4. Summary
    print("\n----- RESULTS -----")
    print(f"Seed: {params['seed']}") #Seed used
    print(f"Initial best score: {initial_best_score}")
    print(f"Final best score: {best_score}")
    print(f"Improvement: {best_score - initial_best_score}") #How much it improved the score from the initial
    print(f"Generations: {len(history)}") #The generations we have produced
    print(f"Stop reason: {reason}") #Why it stopped early
    print(f"Time: {elapsed:.2f} s") #How long does it take to the algorithm to obtain the 
    print(f"Operator uses: {total_counts}") # The operators, how many times have been used

    # 5. The best MSA must be valid (if not, there is a bug in an operator)
    if not utils.is_valid_msa(best_msa, params["sequences"]):
        print("WARNING: the best MSA is not valid.")

    # 6. Save the alignment in a fasta file
    utils.write_msa(params["output"], params["ids"], best_msa, best_score, params["seed"])
    print(f"Alignment written to {params['output']}")

    # Optional: show the alignment in the console
    utils.print_msa(best_msa)


if __name__ == "__main__":
    main()
