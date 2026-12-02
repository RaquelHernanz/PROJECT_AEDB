"""Selection of the next generation: 
evaluation, fitness, elitism and stochastic remainder selection."""

#-------------------------------------------- IMPORTS -------------------------------------------
import random as r
from Scoring_2 import sum_of_pairs


#-------------------------------------------- FUNCTIONS -------------------------------------------

def evaluate_population(population: list[list[str]], sub_matrix: dict, gap: int) -> list[int]:
    """Return the sum-of-pairs score of every MSA (used only for the initial population)."""
    # 1. Loop over the population and call sum_of_pairs on each MSA

def scores_to_fitness(scores: list[int]) -> list[float]:
    """Turn scores (which may be negative) into strictly positive fitness values."""
    # 1. Subtract the minimum score and add a small constant (or use ranks)

def select_elite(population: list[list[str]], scores: list[int], elite_fraction: float) -> tuple[list[list[str]], list[int]]:
    """Return the best round(N * elite_fraction) MSAs and their scores, unchanged."""
    # 1. Sort the indexes by score, highest first
    # 2. Return the MSAs and scores of the first ones

def stochastic_remainder_selection(population: list[list[str]], fitness: list[float], n_parents: int, rng: r.Random) -> list[list[str]]:
    """Select n_parents parents with stochastic remainder selection (as in SAGA)."""
    # 1. Expected copies: e_i = fitness_i / sum(fitness) * n_parents
    # 2. Add floor(e_i) copies of each individual
    # 3. Fill the remaining slots by roulette with weights e_i - floor(e_i) (rng.choices)