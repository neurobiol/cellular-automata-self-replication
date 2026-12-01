# Technical documentation

This document describes `modulo_prime_self_replication.py` and the accompanying May 2026 output archive. It documents the implementation as supplied; no simulation code or original numerical results have been changed.

## 1. Mathematical formulation

Let $a_i(t)\in\mathbb F_p$ be the state of a one-dimensional lattice cell and $b_{y,x}(t)\in\mathbb F_p$ the state of a two-dimensional cell. Each step is synchronous and all sums are reduced modulo the prime $p$.

### 5a — One-dimensional left + self

$$
a_i(t+1)=a_i(t)+a_{i-1}(t)\pmod p.
$$

With $X$ the right-shift operator, the update is $I+X$. At $s=p^m$ the ideal final state is $(I+X^s)a(0)$: two translated copies, including the unshifted pattern.

### 5b — One-dimensional radius 1

$$
a_i(t+1)=a_{i-1}(t)+a_i(t)+a_{i+1}(t)\pmod p.
$$

The ideal target at $s=p^m$ is $(X^{-s}+I+X^s)a(0)$.

### 6a — Two-dimensional self + left + above

$$
b_{y,x}(t+1)=b_{y,x}(t)+b_{y,x-1}(t)+b_{y-1,x}(t)\pmod p.
$$

With $Y$ the down-shift operator, the ideal target is $(I+X^s+Y^s)b(0)$.

### 6b — Two-dimensional von Neumann + self

$$
b_{y,x}(t+1)=b_{y,x}(t)+b_{y,x-1}(t)+b_{y,x+1}(t)+b_{y-1,x}(t)+b_{y+1,x}(t)\pmod p.
$$

The ideal target is $(I+X^s+X^{-s}+Y^s+Y^{-s})b(0)$.

### Why exact replication occurs

The binomial and multinomial identities in characteristic $p$ imply that for commuting operators $T_j$,

$$
\left(\sum_j T_j\right)^{p^m}=\sum_j T_j^{p^m}.
$$

The argument holds for lattice translations on an infinite or periodic lattice. Finite zero-boundary shifts in opposite directions need not commute at the edges; the default demonstrations avoid boundary truncation of the deterministic evolving support by suitable placement and padding. The shifted-copy formula does not guarantee distinct copies if their supports overlap.

## 2. Configuration and initial conditions

Configuration constants are at the top of the Python script. All five `RUN_*` switches are enabled by default. No command-line argument parser is implemented: change these constants to customize the experiments.

| Parameter | Default |
|---|---|
| `PRIMES` | `[2, 5, 11]` |
| `REPLICATION_POWER_BY_P` | `{2: 6, 5: 3, 11: 2}` |
| `LEFT_SELF_MARGIN` / `RADIUS1_MARGIN` | 12 / 12 |
| `TWO_D_MARGIN` | 10 |
| `NOISE_PROBABILITY` | 0.0001 |
| `NOISE_STEPS_MULTIPLIER` | 1 |
| `NOISE_RANDOM_SEED` | 20260521 |
| `SAVE_FIGURES` / `SHOW_FIGURES` | True / False |
| `FIG_DPI` | 180 |
| `SAVE_ARRAY_CSVS` | True |
| `OUTPUT_DIR` | `modprime_ca_outputs` |

The initial 1D pattern is `[1, 2, 4, 0, 3, 1, 0, 2]`. The initial 2D pattern is

```text
1 0 2 0
0 3 1 0
4 0 0 2
0 1 0 0
```

Both are reduced modulo the selected prime. The code ensures a nonzero seed if reduction produces an all-zero pattern. The directional rules place the pattern at the beginning/top-left; the symmetric rules center it with enough padding.

| Prime | Time | 5a / 7 length | 5b length | 6a shape | 6b shape |
|---:|---:|---:|---:|---|---|
| 2 | 64 | 84 | 160 | 78 × 78 | 152 × 152 |
| 5 | 125 | 145 | 282 | 139 × 139 | 274 × 274 |
| 11 | 121 | 141 | 274 | 135 × 135 | 266 × 266 |

The step functions also accept `wrap=True` for periodic boundaries; the default demonstrations use `wrap=False`. The expected-array helpers use zero-boundary shifts, so a periodic experiment requires an appropriately periodic reference target if wrapping affects the state.

## 3. Implementation

| Function(s) | Responsibility |
|---|---|
| `pattern_1d_for_prime`, `pattern_2d_for_prime` | Construct initial seed patterns |
| `place_1d_pattern`, `place_2d_pattern` | Embed seeds in zero-filled lattices |
| `step_1d_left_self`, `step_1d_radius1` | Synchronous 1D updates |
| `step_2d_left_above_self`, `step_2d_von_neumann_self` | Synchronous 2D updates |
| `run_1d`, `run_2d` | Evolve the lattice and retain the trajectory, including the initial state |
| `expected_1d_*`, `expected_2d_*` | Build analytical target arrays by translating the seed and summing modulo $p$ |
| `apply_noise` | Perform independent cell selection and random state replacement |
| `fraction_equal` | Compute the fraction of equal cells |
| `plot_1d_history`, `plot_2d_state` | Render space–time diagrams or 2D snapshots |
| `demo_*` | Configure, execute and record the five experiment groups |
| `write_checks_summary`, `print_summary`, `main` | Export results and orchestrate execution |

NumPy performs the array operations and random sampling. Matplotlib generates figures. `pathlib`, `csv` and `textwrap` are Python standard-library imports; `textwrap` is unused in the supplied script.

The code retains all time slices in memory; for a lattice of $N$ cells and $T$ steps, both computation and trajectory storage scale as $O(NT)$ per run (excluding rendering and disk output).

## 4. Noise and interpretation

After each deterministic update, every lattice cell is independently selected with probability $q=10^{-4}$. Selected cells are assigned a value drawn uniformly from $\{0,\ldots,p-1\}$. A replacement may draw the existing value, so the probability of an actual immediate state change is $q(1-1/p)$, not necessarily $q$. Perturbations may also propagate through subsequent deterministic updates.

One NumPy generator is initialized with `NOISE_RANDOM_SEED` before the loop through the three primes. The reference target is the corresponding noiseless replication state at $s=p^m$.

The default noise multiplier is 1. If it is changed, the code still compares the final noisy state to the noiseless target at $p^m$, and the summary time field still reports $p^m$. Thus the default comparison is valid; a different multiplier requires updating the reference-time logic for a same-time comparison.

Noisy results:

| Prime | Cells differing | Total cells | Agreement |
|---:|---:|---:|---:|
| 2 | 2 | 84 | 0.9761904762 |
| 5 | 38 | 145 | 0.7379310345 |
| 11 | 48 | 141 | 0.6595744681 |

The mismatch count refers to the final state, not the number of random replacement events. Agreement includes the background, and does not quantify the number of intact copies.

The text assessment considers variation, heredity, differential reproductive success and adaptive accumulation. The current model does not implement or demonstrate selection or open-ended adaptation. An explicit fitness function is not universally necessary for Darwinian evolution; the relevant missing evidence here is differential reproduction of heritable variants.

## 5. Output reference

All 62 archived outputs are under `modprime_ca_outputs/`.

| Prefix | Figures | Array CSVs | Description |
|---|---:|---:|---|
| `problem5a_1d_left_self_` | 3 | 9 | 1D space–time diagrams and initial/final/expected arrays |
| `problem5b_1d_radius1_` | 3 | 9 | Same for symmetric 1D rule |
| `problem6a_2d_left_above_self_` | 6 | 9 | Initial/final snapshots and arrays |
| `problem6b_2d_von_neumann_` | 6 | 9 | Initial/final snapshots and arrays |
| `problem7_noisy_1d_left_self_` | 3 | 3 | Noisy trajectories and final arrays |

In addition, `checks_summary.csv` contains 15 experiment rows and `darwinian_assessment.txt` provides the conceptual discussion.

Filenames encode the prime (`p2`, `p5`, `p11`) and, where appropriate, the final step (`t64`, `t125`, `t121`). Numerical arrays have no header: 1D arrays are stored one integer per line, and 2D arrays are comma-separated rows. All states lie between 0 and $p-1$.

The summary columns are:

- `problem`: experiment label
- `p`: prime modulus
- `replication_power_m`: exponent
- `time_checked_p_to_m`: reference time
- `array_shape`: lattice dimensions
- `exact_match_to_theory`: exact array equality
- `fraction_equal_to_theory`: fraction of equal cells, including zeros
- `interpretation`: plain-language result

## 6. Verification and reproducibility

The theoretical target is constructed from translated initial arrays without iterating the update rule. Each deterministic final array is checked with `np.array_equal`, and all cases use `np.mean(actual == expected)` as the cell agreement measure.

A separate rerun used Python 3.13.5, NumPy 2.3.5 and Matplotlib 3.10.8, with `MPLBACKEND=Agg`. It produced all 62 expected files. The archived summary and numerical arrays were checked against the rerun:

- 12/12 deterministic cases achieved exact equality.
- All three noisy-case mismatch counts and agreement values were reproduced.
- 39/39 array CSVs matched element by element; original CRLF versus regenerated LF line endings account for byte differences.
- The summary CSV matched byte for byte.
- The text assessment matched after normalizing line endings.
- 21/21 PNGs were regenerated with matching dimensions, but not identical bytes. No pixel-level equivalence claim is made.

To perform your own check, first preserve the original `modprime_ca_outputs/` directory. Run the script in an empty directory and compare the resulting CSVs to the originals. For example, from the repository root, after installing dependencies, save the following as a temporary Python file and run it. It is an illustrative verification procedure, not a required addition to the repository:

```python
from pathlib import Path
import csv
import os
import subprocess
import sys
import tempfile

import numpy as np

repo = Path.cwd()
archive = repo / "modprime_ca_outputs"
script = repo / "modulo_prime_self_replication.py"
with tempfile.TemporaryDirectory() as temp:
    subprocess.run(
        [sys.executable, str(script)], cwd=temp, check=True,
        env={**os.environ, "MPLBACKEND": "Agg"},
    )
    fresh = Path(temp) / archive.name
    original_files = {p.name for p in archive.iterdir() if p.is_file()}
    generated_files = {p.name for p in fresh.iterdir() if p.is_file()}
    assert original_files == generated_files

    with (archive / "checks_summary.csv").open(newline="") as a, \
         (fresh / "checks_summary.csv").open(newline="") as b:
        assert list(csv.DictReader(a)) == list(csv.DictReader(b))

    for p in archive.glob("*.csv"):
        if p.name == "checks_summary.csv":
            continue
        np.testing.assert_array_equal(
            np.loadtxt(p, delimiter=",", dtype=int),
            np.loadtxt(fresh / p.name, delimiter=",", dtype=int),
        )

    assert (archive / "darwinian_assessment.txt").read_text() == (
        fresh / "darwinian_assessment.txt"
    ).read_text()

print("Archived numerical outputs and assessment reproduced.")
```

## 7. Scope and limitations

The exact replication property follows from finite-field algebra; these experiments verify its implementation for selected primes, seeds and times. They do not establish a new mathematical theorem or validate every possible lattice configuration.

Noise experiments use one realization per prime and different lattice sizes and observation times. A controlled robustness study would require multiple seeds, matched exposure or explicitly defined controls, and measures of intact copies or seed support in addition to global cell agreement.

There is no learning, fitness optimization, resource competition or formal evolutionary model. No original package-version record was supplied, so the requirements file records the tested rerun environment rather than asserting the original May 2026 versions.
