"""
Stopping criteria of the genetic MSA algorithm.

The Geneteic Algorithm stops when either:
    1. the maximum number of generations is reached, or...
    2. the best score has not improved for consecutive generations (the `patience` variable).
    
"""

# -------------------------------------------- FUNCTIONS -------------------------------------------


###################### UPDATE BEST ################################

def update_best(best_msa: list[str], best_score: int, population: list[list[str]], scores: list[int], gens_without_improvement: int) -> tuple[list[str], int, int]:
    """
    Update the best MSA found so far and serves as the counter of generations without improvement.

    Only a strictly higher score counts as an improvement: a tie with the
    current best also adds 1 to the counter.

    Parameters
    - best_msa : list[str]. Best MSA found in previous generations.
    - best_score : int. Its score.
    - population : list[list[str]]. MSAs of the current generation.
    - scores : list[int]. scores[i] is the score of population[i].
    - gens_without_improvement : int. Current value of the counter.

    Returns: tuple[list[str], int, int]. (best_msa, best_score, gens_without_improvement),
             updated.

    Raises ValueError: if population and scores have different lengths or the population is empty.

    Examples (With best_score = 3 and counter = 2)
      scores = [2, 5, 4] -> 5 > 3: best = population[1], best_score = 5, counter = 0 
      (we have to reset the counter of generations without improvement)
      scores = [1, 3, 0] -> 3 is not > 3 (tie): best unchanged, counter = 3
    """

    #1. Check if population and scores have the same length.
    if len(population) != len(scores):
        raise ValueError("Population and scores must have the same length.")

    if not population:
        raise ValueError("Population cannot be empty.")


    # 2. Find the highest score of this generation
    current_best_score = max(scores)


    # 3. If it beats best_score: update best_msa and best_score, reset the counter to 0
    if current_best_score > best_score:
        best_index = scores.index(current_best_score)

        #Update the best MSA and its score.
        #- #create a copy of the best MSA to avoid modifying the original population
        best_msa = population[best_index].copy()   

        best_score = current_best_score

        #Reset the counter because an improvement was found.
        gens_without_improvement = 0

    # 4. Otherwise: add 1 to the counter- If there is no improvement, increment the counter.
    else:
        gens_without_improvement += 1

    # 5. Return the updated best MSA, score and counter.
    return best_msa, best_score, gens_without_improvement



###################### SHOULD STOP ################################

def should_stop(generation: int, max_generations: int, gens_without_improvement: int, patience: int) -> tuple[bool, str]:
    """
    Decide whether the genetic algorithm must stop, either because surpass the limit of generations without 
    improvement threshold (the `patient` variable) or because we hit the limit of maximum generation runs

    Parameters
    - generation : int. Number of generations done so far (counted from 1).
    - max_generations : int. Maximum number of generations.
    - gens_without_improvement : int. Consecutive generations without a better score.
    - patience : int. Generations without improvement allowed before stopping.

    Returns: tuple[bool, str]. (True, reason) if the algorithm must stop,
             (False, "") otherwise. The reason can be printed at the end of the run.

    Examples (max_generations = 100, patience = 20)
      should_stop(100, 100, 5, 20)  -> (True, "Maximum generations (100) reached.")
      should_stop(40, 100, 20, 20)  -> (True, "Stopped early after 20 generations without improvement.")
      should_stop(40, 100, 7, 20)   -> (False, "")
    """

    # 1. Check if the maximum number of generations has been reached.
    if generation >= max_generations:
        return True,  f"Maximum generations ({max_generations}) reached."

    # 2. Check if the number of generations without improvement has reached the patience limit.
    if gens_without_improvement >= patience:
        return True, f"Stopped early after {patience} generations without improvement."
    # 3. If neither condition is met, continue the algorithm, return False and an empty string.
    return False, ""    
