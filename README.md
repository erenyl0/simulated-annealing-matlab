# Simulated Annealing in MATLAB

Final project for the **Scientific Programming** course.

Simulated Annealing (SA) is written from scratch in MATLAB, without `simulannealbnd` or any toolbox. The main goal is to find the **global minimum of a landscape with many local minima**. A simple greedy search (hill climbing) gets stuck in the first valley it finds. SA can escape because it sometimes accepts a worse move.

![Hill climbing vs simulated annealing on the Rastrigin landscape](figures/fig1_rastrigin_paths.png)

## How SA works

SA starts from a random point and repeatedly tries a small random step to a neighbour:

- If the neighbour is better (ΔF ≤ 0), it is always accepted.
- If it is worse (ΔF > 0), it is accepted with probability **p = exp(−ΔF / T)**. This is the Metropolis rule.

The temperature **T** starts high and is lowered step by step with **T = α · T**:

- **When T is high:** SA accepts many worse moves and explores the whole landscape.
- **When T is low:** SA accepts almost only better moves and fine-tunes the solution.
- **When T₀ = 0:** a worse move is never accepted, so SA becomes plain hill climbing. Hill climbing is used as the baseline.

The core of [`src/sa.m`](src/sa.m):

```matlab
for k = 1:nTemps                                % one pass per temperature level
    for m = 1:nMoves                            % moves at the same temperature
        xNew = x + sigma .* randn(1, nVar);     % random neighbour
        xNew = max(min(xNew, ub), lb);          % keep inside the bounds
        dF   = fitnessFcn(xNew) - F;
        if dF <= 0 || rand < exp(-dF / T)       % Metropolis rule
            x = xNew;  F = F + dF;
            if F < bestF, bestX = x; bestF = F; end
        end
    end
    T = alpha * T;                              % cooling
end
```

The code above is simplified. In the real file the step size `sigma` also shrinks every level, and the function returns the **best point it has seen**, not the last one.

![Acceptance probability for different temperatures](figures/fig3_acceptance_probability.png)

## Experiments

### 1. Main problem: global minimum of the Rastrigin landscape

`f(x) = 20 + Σ (xᵢ² − 10 cos(2π xᵢ))` has a grid of local minima. The global minimum is f = 0 at (0, 0).

Setup:
- Both methods start from (4, 4).
- Both use the same constant step size and 10,000 moves.
- The **only difference is the temperature**.
- Each method is run 30 times (seeds 1–30).

| Method | Runs that reached the global minimum |
|---|---|
| Hill climbing (T = 0) | 13 / 30 |
| Simulated annealing (T₀ = 20, α = 0.974) | **28 / 30** |

The figure below follows one SA run. The current solution jumps up and down while T is high, and the best-so-far value only goes down. The acceptance rate falls from about 80% to almost 0% as T cools.

![Inside one SA run](figures/fig2_sa_inside_one_run.png)

### 2. Comparison benchmark: spring design (vs. PSO)

To compare SA with another algorithm, the same constrained engineering problem from my midterm PSO project is used again: the **tension/compression spring design**. The goal is to minimize the spring weight `f = (N + 2) · D · d²` under 4 constraints. Infeasible designs get a penalty fitness of `100 + total violation`.

The comparison is fair:
- **Same evaluation budget:** SA uses 1 + 150 × 100 = 15,001 evaluations and PSO uses 30 × 501 = 15,030.
- **Same fitness function** for all three methods.
- **Same random seeds:** 30 runs for each method.
- **PSO code unchanged** from the midterm.

| Method | Best | Median | Mean | Std | Runs with f > 0.015 |
|---|---|---|---|---|---|
| Hill climbing | 0.012665 | 0.012736 | 0.013505 | 1.50e-3 | 5 / 30 |
| Simulated annealing | 0.012666 | **0.012722** | 0.013223 | 1.15e-3 | 3 / 30 |
| PSO (midterm) | 0.012668 | 0.012785 | **0.012857** | **0.22e-3** | **0 / 30** |

The best value known from the literature is 0.012665.

- **Best result:** SA's best design is only 0.006% above the literature value.
- **Median:** SA has the best median of the three methods.
- **Consistency:** PSO is more consistent. It moves 30 particles that share information, while SA moves only one point.

<p float="left">
  <img src="figures/fig4_spring_convergence.png" width="49%" />
  <img src="figures/fig5_spring_boxplot.png" width="49%" />
</p>

### 3. Parameter study (T₀ and α)

![Effect of T0 and alpha](figures/fig6_parameters.png)

- **Too hot (T₀ ≥ 0.1):** almost every move is accepted. The search becomes a random walk and the results get worse.
- **Cooling too slowly (α = 0.99):** T is still high at the end, so the final result is not precise.
- **Good range:** T₀ between 1e-4 and 1e-2 with α between 0.90 and 0.94.

## Repository structure

```
src/
  sa.m               simulated annealing (from scratch)
  pso.m              particle swarm optimization (from my midterm, used for comparison)
  spring_design.m    spring objective and constraints
  spring_fitness.m   penalty fitness for the spring problem
  run_experiments.m  runs all experiments, saves figures and CSV results
  concept_figure.m   draws the local-minimum concept figure (fig0)
  results_*.csv      result tables
figures/             all generated figures
```

## How to run

1. Open MATLAB and set the current folder to `src`.
2. Run `run_experiments.m` (F5). It recreates all figures in `figures/` and all CSV files in `src/`.

Tested with MATLAB R2026b. No toolboxes are needed.

## References

- Metropolis N. et al. (1953). Equation of state calculations by fast computing machines. *J. Chem. Phys.* 21, 1087–1092.
- Kirkpatrick S., Gelatt C. D., Vecchi M. P. (1983). Optimization by simulated annealing. *Science* 220, 671–680.
- Hajek B. (1988). Cooling schedules for optimal annealing. *Mathematics of Operations Research* 13, 311–329.
- Arora J. S. (1989). *Introduction to Optimum Design*. McGraw-Hill (spring design problem).

## Author

Mustafa Eren Yılmaz
