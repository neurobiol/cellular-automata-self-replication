# Self-Replication in Modulo-Prime Cellular Automata

A computational study of exact pattern replication in one- and two-dimensional cellular automata (CA) over finite fields, and of the deviations from exact replication caused by random cell-state replacements.

Completed in May 2026 as a programming assignment with additional investigations of alternative neighborhoods, two-dimensional dynamics and stochastic perturbations.

## Overview

The automata evolve synchronously by summing neighboring cell states modulo a prime $p$. The central question is how a finite initial pattern can reappear as multiple translated copies at special times $t=p^m$.

Four deterministic update rules are investigated for $p=2,5,11$. A fifth set of experiments introduces noise into the one-dimensional left-plus-self rule. The simulations are checked against independently constructed analytical target arrays rather than relying on visual similarity alone.

## Representative simulations

### Exact replication in two dimensions

![Initial pattern, modulo 5](modprime_ca_outputs/problem6b_2d_von_neumann_p5_initial.png)

![Five translated copies at step 125, modulo 5](modprime_ca_outputs/problem6b_2d_von_neumann_p5_final_t125.png)

The von Neumann rule including the central cell produces five copies of the initial pattern at step 125: the original at the center and four translated copies along the coordinate axes.

### One-dimensional dynamics with noise

![Noisy one-dimensional cellular automaton, modulo 5](modprime_ca_outputs/problem7_noisy_1d_left_self_p5.png)

Space–time diagram for the left-plus-self rule with $p=5$. After each deterministic update, each cell is independently selected for random replacement with probability $10^{-4}$. In this realization, 38 of 145 final cells differ from the noiseless theoretical target.

## Mathematical model

Each cell takes values in the finite field $\mathbb{F}_p$. Let $X$ and $Y$ denote spatial translation operators (right and down, respectively). On an infinite lattice, or when the finite lattice is large enough to avoid truncation, the Frobenius identity in characteristic $p$ gives

$$
(1+X)^{p^m}=1+X^{p^m}.
$$

Consequently, at $t=p^m$, the left-plus-self automaton has the original pattern and its right-shifted copy. The analogous identity for sums of commuting translation operators yields the other replication configurations.

| Experiment | Neighborhood (including self) | Copies at $t=p^m$ |
|---|---|---:|
| 5a: 1D left + self | Self, left | 2 |
| 5b: 1D radius 1 | Left, self, right | 3 |
| 6a: 2D directional | Self, left, above | 3 |
| 6b: 2D von Neumann | Self, left, right, above, below | 5 |

All default demonstrations use zero-filled boundaries and sufficiently large lattices. Copies are counted as distinct patterns when their supports do not overlap.

## Results

All 12 deterministic cases match their analytical target arrays exactly (100% cell agreement).

| Prime $p$ | Power $m$ | Time $p^m$ | Deterministic checks passed |
|---:|---:|---:|---:|
| 2 | 6 | 64 | 4/4 |
| 5 | 3 | 125 | 4/4 |
| 11 | 2 | 121 | 4/4 |

For the noisy 1D rule, a single seeded realization was performed for each prime:

| $p$ | Time | Final cells | Mismatched cells | Agreement with noiseless target |
|---:|---:|---:|---:|---:|
| 2 | 64 | 84 | 2 | 97.62% |
| 5 | 125 | 145 | 38 | 73.79% |
| 11 | 121 | 141 | 48 | 65.96% |

These are full-array agreement scores, including background cells, not replication probabilities. The noisy experiments are illustrative and do not establish a statistically supported dependence of robustness on the prime modulus. Noise and exact copying alone do not establish Darwinian evolution.

Full results: [checks_summary.csv](modprime_ca_outputs/checks_summary.csv) and [Darwinian-evolution assessment](modprime_ca_outputs/darwinian_assessment.txt).

## Installation and execution

Python 3 is required. The following environment has been tested in a clean working directory with the original script: Python 3.13.5, NumPy 2.3.5, Matplotlib 3.10.8. These are reproduction versions, not necessarily the original May 2026 environment or minimum supported versions.

From the repository root:

```bash
python -m venv .venv
```

Activate the environment:

```bash
# Linux / macOS
source .venv/bin/activate

# Windows PowerShell (run this instead on Windows)
.venv\Scripts\Activate.ps1
```

Install the dependencies and execute:

```bash
python -m pip install -r requirements.txt
python modulo_prime_self_replication.py
```

For a headless machine, set `MPLBACKEND=Agg` before running if necessary. By default the script saves figures without displaying them.

The script writes into `modprime_ca_outputs/` relative to the current working directory. Existing generated files with the same names will be overwritten. To preserve the archived outputs, run the script from a separate empty working directory using its absolute path.

## Repository layout

```text
.
├── README.md
├── requirements.txt
├── DOCUMENTATION.md
├── modulo_prime_self_replication.py
└── modprime_ca_outputs/
    ├── checks_summary.csv
    ├── darwinian_assessment.txt
    ├── problem5a_*             # 1D left + self
    ├── problem5b_*             # 1D radius 1
    ├── problem6a_*             # 2D directional
    ├── problem6b_*             # 2D von Neumann
    └── problem7_*              # Noisy 1D runs
```

The archived output directory contains 62 files: 21 PNG figures, 39 numerical array CSV files, one summary CSV and one text assessment.

## Reproducibility

The original script was rerun in a separate directory. All 39 numerical arrays matched the archived arrays element by element, the 15-row summary CSV matched byte for byte, and the text assessment matched after normalizing line endings. All 21 figures were regenerated with the same image dimensions; PNG byte equality was not obtained and pixel-level equivalence was not established.

The random seed is `20260521`. The default noisy experiments share one random-number generator, so changing the order of primes or the random draws may change individual outcomes.

See [DOCUMENTATION.md](DOCUMENTATION.md) for the update equations, parameters, output conventions, verification procedure and limitations.

## Project scope

This repository demonstrates scientific computing, finite-field dynamics, deterministic numerical verification and a seeded stochastic experiment. It does not implement machine learning, natural selection or an adaptive evolutionary algorithm.
