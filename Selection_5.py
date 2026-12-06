"""
Selection of the next generation for the genetic MSA algorithm.

Selection decides which MSAs survive and which ones become parents of the
next generation. As in SAGA (Notredame & Higgins, 1996), each generation is
built in two parts:
    1. Elitism: a fraction with the best MSA score is copied unchanged (SAGA keeps the best half)
    for our new population, so the best MSA is never lost. These are elite individuals or MSA.
    2. Stochastic remainder selection: for the rest of the new population, we select parent MSA
    from the old population and later they undergo crossover/mutations. These parent individuals are chosen with a 
    probability proportional to their fitness, and could be from the elite population or not. 

NOTE: Scores and fitness are two different things:
    - score: sum-of-pairs value of an MSA. Higher is better, and it can be negative.
    - fitness: the score shifted so that it is strictly positive. Selection needs
  it because a probability cannot be built from negative numbers.
       
"""

#-------------------------------------------- IMPORTS -------------------------------------------
import random as r
import math
from Scoring_2 import sum_of_pairs

#-------------------------------------------- FUNCTIONS -------------------------------------------


###################### EVALUATE POPULATION ################################

def evaluate_population(population: list[list[str]], sub_matrix: dict, gap: int) -> list[int]:
    """
    Compute the sum-of-pairs score of every MSA of a population.

    It is only needed for the initial population: in later generations the
    elite individuals keeps its score and every child is scored when it is created
    (crossover already returns the score of the child).

    Parameters
    - population : list[list[str]]. List of MSAs.
    - sub_matrix : dict. Substitution matrix (sub_matrix["A"]["C"]).
    - gap : int. Gap penalty (negative value).

    Returns: list[int]. scores[i] is the score of population[i] (same order).

    Example (DNA matrix match = 2, mismatch = -2, gap = -3)
      population = [["ACGT", "A-GT"],    ->  3
                    ["ACGT", "-AGT"],    -> -1
                    ["A-GT", "AC-T"],    -> -2
                    ["---A", "CGT-"]]    -> -12
      returns [3, -1, -2, -12]

    """
    scores = []

    # 1. Loop over the population and call sum_of_pairs on each MSA
    for msa in population:
        # Calculate the sum-of-pairs score for each alignment in the population.
        score = sum_of_pairs(msa, sub_matrix, gap)
        scores.append(score)

    return scores
    

###################### CONVERT SCORES TO FITNESS ################################

def scores_to_fitness(scores: list[int]) -> list[float]:
    """
    Turn scores (which may be negative) into strictly positive fitness values for the MSAs.

    Each score is shifted so that the worst one becomes a small positive value:
        fitness_i = score_i - min_score + offset
    where offset is 1% of the score range (max - min). If all scores are
    equal, offset = 1.0, so every MSA gets the same fitness (same chance).
    The order is kept: a better score always gives a higher fitness.

    The offset is needed so that the worst MSA does not get fitness 0
    (it would then have no chance at all of being chosen as a parent).

    Parameters
    - scores : list[int]. Sum-of-pairs scores of the population.

    Returns: list[float]. fitness[i] > 0 for every i, same order as scores.
             An empty list if scores is empty.

    Example
      scores  = [3, -1, -2, -12]
      min = -12, max = 3, range = 15, offset = 0.15
      fitness = [3 + 12 + 0.15, -1 + 12 + 0.15, -2 + 12 + 0.15, -12 + 12 + 0.15]
              = [15.15, 11.15, 10.15, 0.15]
    """

    if not scores:
        return []

    #1. Select the minimum and maximum score value.
    min_score = min(scores)
    max_score = max(scores)

    # 2. Calculate a small positive offset (1% of the score range). If all scores are equal, use 1.0.
    #    This ensures that all fitness values are strictly positive.

    offset = (max_score - min_score) * 0.01 if max_score != min_score else 1.0

    fitness = []

    for s in scores:
        value = s - min_score + offset
        fitness.append(value)

    return fitness




###################### SELECT ELITE ################################

def select_elite(population: list[list[str]], scores: list[int], elite_fraction: float) -> tuple[list[list[str]], list[int]]:
    """
    Return the best MSAs and their scores unchanged (with (ceil(N * elite_fraction)).

    The elite is copied as it is to the next generation (elitism), so the
    best MSA found is never lost. SAGA keeps the best half (elite_fraction = 0.5).
    math.ceil rounds up, so any elite_fraction > 0 keeps at least the best MSA.

    Parameters
    - population : list[list[str]]. List of MSAs (N = len(population)).
    - scores : list[int]. scores[i] is the score of population[i].
    - elite_fraction : float. Fraction of the population to keep, between 0 and 1.

    Returns: tuple[list[list[str]], list[int]].
    - elite_population: copies of the best MSAs, from best to worst.
    - elite_scores: their scores, in the same order.

    Raises ValueError: if population and scores have different lengths,
    elite_fraction is not in [0, 1), or ceil(N * elite_fraction) >= N
    (no place left for children).

    Example (N = 4, elite_fraction = 0.5 -> ceil(2.0) = 2 MSAs)
    We have population of 4 sequences and we will keep the best two MSA sequences (0.5 the elitism fraction)
      scores = [3, -1, -2, -12]
      indexes sorted by score (best first): [0, 1, 2, 3]
      returns ([population[0], population[1]], [3, -1])
    
    """
    
    # 1. Check if everything is correct.
    if len(population) != len(scores):
        raise ValueError("Population and scores must have the same length.")


    # 2. Check if elite_fraction is between 0 and 1., because elite_fraction represents a fraction of the population, 
    #     (the percentage of individuals we want to preserve through elitism).
    if not 0 <= elite_fraction < 1:
        raise ValueError("elite_fraction must be between 0 and 1.")

    # 3. Calculate the number of elite MSAs to preserve.
    n_elite = math.ceil(len(population) * elite_fraction)

    if n_elite >= len(population):
        raise ValueError(f"elite_fraction = {elite_fraction} keeps the whole "
                         f"population (N = {len(population)}); use a smaller value.")
 
    # 4. Positions of the MSAs sorted by score, from highest to lowest (AI-assisted).
    #    - range(len(population)): positions 0 .. N-1 (e.g. [0, 1, 2, 3] for N = 4)
    #    - key=lambda i: scores[i]: positions are compared by their score
    #    - reverse=True: descending order (best score first)
    #   Example: scores = [-1, 3, -12, -2] -> sorted_indexes = [1, 0, 3, 2]
    sorted_indexes = sorted(range(len(population)), key=lambda i: scores[i], reverse=True)


    elite_population = []
    elite_scores = []

    # 5. Select and store the best individuals and their corresponding scores.
    # From AI - How to make a copy of the list of strings (msa.copy()) avoid modifying the original population).
    for i in sorted_indexes[:n_elite]:
        elite_population.append(population[i].copy()) #Add the elite individuals
        elite_scores.append(scores[i]) # Add their scores

    return elite_population, elite_scores


###################### STOCHASTIC REMAINDER SELECTION ################################

def stochastic_remainder_selection(population: list[list[str]], fitness: list[float], n_parents: int, rng: r.Random) -> list[list[str]]:
    """
    Select n_parents MSA parents with stochastic remainder selection. The idea
    is to select several parent individuals (MSAs) that later undergo
    mutations or crossover processes. This parents can come from the elite or non-elite population.

    Each MSA has an expected number of copies proportional to its fitness:
        e_i = fitness_i / sum(fitness) * n_parents
    1. Deterministic part: each MSA from the popultaion is copied int(e_i) times (integer part).
    2. Stochastic part: the remaining places are filled by a weighted random
       draw (with replacement) where the weight of each MSA is its remainder
       e_i - int(e_i).
    Better MSAs get more copies, but every MSA keeps some chance.

    Parameters
    - population : list[list[str]]. Candidate parents.
    - fitness : list[float]. Strictly positive fitness (from scores_to_fitness),
      fitness[i] belongs to population[i].
    - n_parents : int. Number of parents to select. It should be len(population) or N − n_elite 
    - rng : random.Random. Random number generator (seeded, for reproducibility).

    Returns: list[list[str]]. n_parents copies of MSAs (an MSA may appear
             several times). An empty list if n_parents is 0.

    Raises ValueError: if population and fitness have different lengths,
    n_parents is negative, the population is empty or the total fitness is not positive.

    Example (We neeed n_parents = 4 from A, B and C sequences)
      fitness  = [3, 2, 1]                  sum = 6
      e_i      = [3/6*4, 2/6*4, 1/6*4] = [2.0, 1.33, 0.67]
      int(e_i) = [2, 1, 0]   -> parents: A, A, B   (3 places filled)
      remainders = [0.0, 0.33, 0.67]
      1 place left: drawn with weights [0.0, 0.33, 0.67] -> B (1/3) or C (2/3)
    """

    # 1. Check if population and fitness have the same length.
    if len(population) != len(fitness):
        raise ValueError("Population and fitness must have the same length.")


    # 2. Check if the number of parents is valid.
    if n_parents < 0:
        raise ValueError("n_parents cannot be negative.")

    if n_parents == 0:
        return []

    # 3. Check if the population is not empty.
    if not population:
        raise ValueError("Population cannot be empty.")


    total_fitness = sum(fitness)

    # 4. Check that total fitness is finite and strictly positive.           
    if total_fitness <= 0 or any(f < 0 for f in fitness):
        raise ValueError("Total fitness must be strictly positive.")
    
    
    # 5.Expected copies for each individual: e_i = fitness_i / sum(fitness) * n_parents 
    expected_copies = [(f / total_fitness) * n_parents for f in fitness]

    parents = []
    remainders = []


    # 6. Add floor(e_i) copies of each individual: 
    #    - e_i is a variable that stores the expected number of copies.

    for i, e_i in enumerate(expected_copies):
        int_part = int(e_i)  #Truncates the decimal part and keeps only the integer.
        
        for _ in range(int_part):
            parents.append(population[i].copy())

        #each individual has exactly one remainder
        remainder = e_i - int_part
        remainders.append(remainder)


    # 7. Calculate how many parent positions are still available.
    remaining_slots = n_parents - len(parents)


    # 8. Select the remaining parents using stochastic selection.
    if remaining_slots > 0:
        selected = rng.choices(population, weights=remainders, k=remaining_slots)

        for parent in selected:
            parents.append(parent.copy()) #We add that parent sequence without modifications

    return parents


#-------------------------------------------- TESTS -------------------------------------------
if __name__ == "__main__":
    import utils
    
    # Create a dummy population of 4 MSAs.
    dna_matrix = utils.make_sub_matrix(2, -2, "ACGT")
    pop = [
        ["ACGT", "A-GT"],  # Top score
        ["ACGT", "-AGT"],  
        ["A-GT", "AC-T"],  
        ["---A", "CGT-"]   # Highly negative score
    ]
    
    # 1. Test evaluation
    scores = evaluate_population(pop, dna_matrix, gap=-3)
    print("Scores:", scores)
    
    # 2. Test fitness conversion
    fit = scores_to_fitness(scores)
    print("Fitness:", fit)
    
    # 3. Test elitism (keep the top 50% = 2 MSAs).
    elite, elite_scores = select_elite(pop, scores, elite_fraction=0.5)
    print("Elite scores:", elite_scores)
    
    # 4. Test stochastic remainder selection (choose 4 parents with fixed seed).
    rng = r.Random(42)
    parents = stochastic_remainder_selection(pop, fit, n_parents=4, rng=rng)
    print(f"Selected {len(parents)} parents.")
