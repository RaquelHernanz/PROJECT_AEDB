"""Selection of the next generation: 
evaluation, fitness, elitism and stochastic remainder selection."""

#-------------------------------------------- IMPORTS -------------------------------------------
import random as r
import math
from Scoring_2 import sum_of_pairs


#-------------------------------------------- FUNCTIONS -------------------------------------------


###################### EVALUATE POPULATION ################################

def evaluate_population(population: list[list[str]], sub_matrix: dict, gap: int) -> list[int]:
    """Return the sum-of-pairs score of every MSA (used only for the initial population)."""
    scores = []

    # 1. Loop over the population and call sum_of_pairs on each MSA
    for msa in population:
        # Calculate the sum-of-pairs score for each alignment in the population.
        score = sum_of_pairs(msa, sub_matrix, gap)
        scores.append(score)

    return scores
    

###################### CONVERT SCORES TO FITNESS ################################

def scores_to_fitness(scores: list[int]) -> list[float]:
    """Turn scores (which may be negative) into strictly positive fitness values."""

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
    """Return the best round(N * elite_fraction) MSAs and their scores, unchanged."""
    # 1. Sort the indexes by score, highest first
    # 2. Return the MSAs and scores of the first ones


    #1. Check if everything is correct.
    if len(population) != len(scores):
        raise ValueError("Population and scores must have the same length.")


    ## 2. Check if elite_fraction is between 0 and 1., because because elite_fraction represents a fraction of the population, 
    #     that is, the percentage of individuals we want to preserve through elitism.
    if not 0 <= elite_fraction <= 1:
        raise ValueError("elite_fraction must be between 0 and 1.")

    # 3. Calculate the number of individuals to preserve.
    n_elite = round(len(population) * elite_fraction)


    ## 4. Sort the indexes by score, from highest to lowest. 
    # I used AI for this part.
    # - range(len(population)- Creates a sequence of positions from 0 up to the population size minus 1 
    #                         (e.g., for 4 alignments in the population, this generates [0, 1, 2, 3])); 
    # - key=lambda i: scores[i] - Takes i and returns its score (scores[i]); 
    # - reverse= True- sorted() sorts from smallest to largest (ascending). With reverse=True, it sorts from the highest score to the lowest (descending).
    sorted_indexes = sorted(range(len(population)), key=lambda i: scores[i], reverse=True)


    elite_population = []
    elite_scores = []

    # 5. Select the best individuals and their corresponding scores.
    for i in sorted_indexes[:n_elite]:
        #I used AI for this part- Make a copy of the list of strings (msa.copy()) avoid modifying the original population).
        elite_population.append(population[i].copy())       

        elite_scores.append(scores[i])

    return elite_population, elite_scores



###################### STOCHASTIC REMAINDER SELECTION ################################

def stochastic_remainder_selection(population: list[list[str]], fitness: list[float], n_parents: int, rng: r.Random) -> list[list[str]]:
    """Select n_parents parents with stochastic remainder selection (as in SAGA)."""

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

    # 4. Check that total fitness is finite and strictly positive.           #################### VERIFICA ESTO, NO TENGO CLARO SI ES NECESARIO
    if total_fitness <= 0:
        raise ValueError("Total fitness must be strictly positive.")
    
    
    # 6.Expected copies for each individual: e_i = fitness_i / sum(fitness) * n_parents 
    expected_copies = [(f / total_fitness) * n_parents for f in fitness]

    parents = []
    remainders = []


    # 7. Add floor(e_i) copies of each individual: 
    #    - e_i is a variable that stores the expected number of copies.

    for i, e_i in enumerate(expected_copies):
        int_part = int(e_i)  #Truncates the decimal part and keeps only the integer.
        
        for _ in range(int_part):
            parents.append(population[i].copy())

        #each individual has exactly one remainder
        remainder = e_i - int_part
        remainders.append(remainder)


    # 8. Calculate how many parent positions are still available.
    remaining_slots = n_parents - len(parents)


    # 9. Select the remaining parents using stochastic selection.
    if remaining_slots > 0:
        selected = rng.choices(population, weights=remainders, k=remaining_slots)

        for parent in selected:
            parents.append(parent.copy())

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
    
    # 1. est evaluation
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
