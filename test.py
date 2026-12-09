"""
Experiments for the report (question 9).

Asks for the same parameters as main.py (utils.ask_parameters) and runs four
experiments on the same sequences, matrix and gap penalty. Everything is
printed in the terminal.

1. GA with several seeds
   To sse if the result depends on luck. The GA is run with
   N_SEEDS different seeds and nothing else changed. A small standard
   deviation means the GA is robust; a large one means the final score
   depends on the starting population.

2. Random search baseline
   Whether the GA is better than chance. For each seed, the
   same number of MSAs that the GA scored (initial population of MSAs + children of
   every generation) are created at random with random_msa, and the best
   one is kept. 

3. Ablation study
   The contribution of each kind of operator. The GA is run
   again with p_crossover = 1.0 (only crossover, no mutation) and
   p_crossover = 0.0 (only mutation, no crossover). If removing an operator
   makes the result worse, that operator contributes to the search.
   The operator counts show how often each mutation was used.

4. Evolution of one run
   How the search progresses over time. For the seed chosen
   by the user, the best and mean score are printed every PRINT_EVERY
   generations (and plotted if matplotlib is installed). It shows when the
   GA converges and whether the population loses diversity (mean close to
   best).

Everything is printed in the terminal so the results can be read directly.
"""

import math
import random as r
import statistics as st
import time

import Population_initialization_1 as init
import Scoring_2 as sc
import utils
from main import run_ga

N_SEEDS = 10          # number of seeds per experiment (seeds 0 .. N_SEEDS-1)
PRINT_EVERY = 10      # rows of the history table (one every PRINT_EVERY generations)


def ga_evaluations(pop_size: int, elite_fraction: float, generations: int) -> int:
    """
    Number of MSAs scored by the GA: initial population + children of each generation.

    Example: pop_size = 100, elite_fraction = 0.5, 80 generations
             -> 100 + 80 * 50 = 4100 evaluations
    """
    n_elite = math.ceil(pop_size * elite_fraction)
    return pop_size + generations * (pop_size - n_elite)


def run_seeds(params: dict, p_crossover: float, seeds: list[int]) -> list[dict]:
    """
    Run the GA once per seed (verbose=False) and return one dict per run with
    keys seed, best, initial, generations, evaluations, time, reason, counts, history.
    """
    results = []
    for seed in seeds:
        start = time.perf_counter()
        best_msa, best, history, initial, reason = run_ga(
            sequences=params["sequences"], sub_matrix=params["sub_matrix"],
            gap=params["gap"], pop_size=params["pop_size"],
            max_offset=params["max_offset"], elite_fraction=params["elite_fraction"],
            p_crossover=p_crossover, max_generations=params["max_generations"],
            patience=params["patience"], seed=seed, verbose=False)
        elapsed = time.perf_counter() - start

        # Total uses of each operator over the run
        counts = {}
        for entry in history:
            for op, n in entry["counts"].items():
                counts[op] = counts.get(op, 0) + n

        results.append({
            "seed": seed, "best": best, "initial": initial,
            "generations": len(history),
            "evaluations": ga_evaluations(params["pop_size"], params["elite_fraction"], len(history)),
            "time": elapsed, "reason": reason, "counts": counts, "history": history,
        })
    return results


def random_search(params: dict, n_evaluations: int, seed: int) -> int:
    """Best sum-of-pairs score among n_evaluations random MSAs."""
    rng = r.Random(seed)
    best = None
    for _ in range(n_evaluations):
        msa = init.random_msa(params["sequences"], params["max_offset"], rng)
        score = sc.sum_of_pairs(msa, params["sub_matrix"], params["gap"])
        if best is None or score > best:
            best = score
    return best


def summarize(values: list[float]) -> str:
    """'mean ± sd (min - max)' of a list of numbers."""
    sd = st.stdev(values) if len(values) > 1 else 0.0
    return f"{st.mean(values):10.1f} ± {sd:7.1f}   (min {min(values)}, max {max(values)})"


def print_runs(title: str, results: list[dict]) -> None:
    """Print one line per run and the summary of the experiment."""
    print(f"\n=== {title} ===")
    print(f"{'seed':>4} {'initial':>9} {'best':>9} {'gain':>8} {'gens':>5} {'evals':>7} {'time(s)':>8}  reason")
    for res in results:
        print(f"{res['seed']:>4} {res['initial']:>9} {res['best']:>9} "
              f"{res['best'] - res['initial']:>8} {res['generations']:>5} "
              f"{res['evaluations']:>7} {res['time']:>8.2f}  {res['reason']}")
    print(f"best score  : {summarize([res['best'] for res in results])}")
    print(f"initial best: {summarize([res['initial'] for res in results])}")
    print(f"generations : {summarize([res['generations'] for res in results])}")


def print_history(history: list[dict]) -> None:
    """Print best and mean score every PRINT_EVERY generations (and the last one)."""
    print(f"{'gen':>5} {'best':>9} {'mean':>11}")
    for entry in history:
        g = entry["generation"]
        if g == 1 or g % PRINT_EVERY == 0 or g == len(history):
            print(f"{g:>5} {entry['best']:>9} {entry['mean']:>11.1f}")


def plot_history(history: list[dict], filename: str) -> None:
    """Save a figure with the best and mean score per generation (needs matplotlib)."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: figure not saved (pip install matplotlib).")
        return
    gens = [e["generation"] for e in history]
    plt.figure(figsize=(7, 4))
    plt.plot(gens, [e["best"] for e in history], label="best")
    plt.plot(gens, [e["mean"] for e in history], label="mean")
    plt.xlabel("Generation")
    plt.ylabel("Sum-of-pairs score")
    plt.legend()
    plt.tight_layout()
        # The figure is saved in the OUTPUT folder (created if it does not exist)
    path = utils.output_path(filename)
    plt.savefig(path, dpi=150)
    plt.close()
    print(f"Figure saved in {path}")


def main() -> None:
    params = utils.ask_parameters()
    seeds = list(range(N_SEEDS))
    p_default = params["p_crossover"]

    print(f"\nRunning {N_SEEDS} seeds per experiment "
          f"(pop_size={params['pop_size']}, gap={params['gap']}, "
          f"elite_fraction={params['elite_fraction']}, p_crossover={p_default}, "
          f"max_generations={params['max_generations']}, patience={params['patience']})")

    # ---------------------------------------------------------------------
    # EXPERIMENT 1: GA with several seeds
    # Same parameters, only the seed changes. Shows the mean and standard
    # deviation of the best score: is the result robust or does it depend
    # on the random initial population?
    # ---------------------------------------------------------------------
    ga = run_seeds(params, p_default, seeds)
    print_runs(f"1. GA (p_crossover = {p_default})", ga)

    # ---------------------------------------------------------------------
    # EXPERIMENT 2: random search with the same number of evaluations
    # For each GA run, generate as many random MSAs as the GA scored and
    # keep the best one. Answers: does the GA improve over random MSAs?
    # (first part of question 9)
    # ---------------------------------------------------------------------
    print("\n=== 2. Random search (same evaluations as each GA run) ===")
    print(f"{'seed':>4} {'evals':>7} {'random':>9} {'GA':>9} {'GA - random':>12}")
    random_best = []
    for res in ga:
        rb = random_search(params, res["evaluations"], res["seed"])
        random_best.append(rb)
        print(f"{res['seed']:>4} {res['evaluations']:>7} {rb:>9} {res['best']:>9} {res['best'] - rb:>12}")
    print(f"random best : {summarize(random_best)}")
    print(f"GA best     : {summarize([res['best'] for res in ga])}")
    wins = sum(res["best"] > rb for res, rb in zip(ga, random_best))
    print(f"GA better than random in {wins}/{len(ga)} seeds")

    # ---------------------------------------------------------------------
    # EXPERIMENT 3: ablation (only crossover / only mutation)
    # Same seeds, but one kind of operator is switched off:
    #   p_crossover = 1.0 -> every child comes from crossover
    #   p_crossover = 0.0 -> every child comes from a mutation
    # Comparing with experiment 1 shows what each operator contributes
    # (second part of question 9).
    # ---------------------------------------------------------------------
    only_cx = run_seeds(params, 1.0, seeds)
    print_runs("3a. Only crossover (p_crossover = 1.0)", only_cx)
    only_mut = run_seeds(params, 0.0, seeds)
    print_runs("3b. Only mutation (p_crossover = 0.0)", only_mut)

    print("\n=== Summary of best scores ===")
    rows = [("random search", random_best),
            (f"GA (p = {p_default})", [x["best"] for x in ga]),
            ("only crossover", [x["best"] for x in only_cx]),
            ("only mutation", [x["best"] for x in only_mut]),
            ("generations", [x["generations"] for x in ga])]
    for label, values in rows:
        print(f"{label:<18}: {summarize(values)}")

    # Operator uses in experiment 1 (all seeds): how often each mutation
    # was applied, to discuss their contribution in the report
    total = {}
    for res in ga:
        for op, n in res["counts"].items():
            total[op] = total.get(op, 0) + n
    n_total = sum(total.values())
    print("\nOperator uses (GA, all seeds):")
    for op, n in total.items():
        print(f"  {op:<10} {n:>7}  ({100 * n / n_total:.1f} %)")

    # ---------------------------------------------------------------------
    # EXPERIMENT 4: evolution of one run (Population evolution)
    # Best and mean score per generation for the seed chosen by the user.
    # Shows when the GA converges and whether the population loses
    # diversity (mean very close to best).
    # ---------------------------------------------------------------------
    print(f"\n=== 4. Evolution of the GA (seed {params['seed']}) ===")
    run = run_seeds(params, p_default, [params["seed"]])[0]
    print_history(run["history"])
    plot_history(run["history"], f"history_seed{params['seed']}.png")


if __name__ == "__main__":
    main()
