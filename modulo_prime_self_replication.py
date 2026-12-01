#!/usr/bin/env python3
"""
Modulo-prime cellular automata self-replication demo.

Assignment 2 programming task:
    5a. Required 1D CA: neighborhood = {cell, left neighbor}; new cell = sum mod p.
    5b. Optional 1D radius-1 CA: neighborhood = {left, cell, right}.
    6a. Optional 2D CA: neighborhood = {cell, left, above}.
    6b. Optional 2D von Neumann CA including the cell itself.
    7a,b. Optional noise + Darwinian-evolution assessment.

How to run:
    python modulo_prime_self_replication.py

Main outputs:
    ./modprime_ca_outputs/
        checks_summary.csv
        darwinian_assessment.txt
        PNG figures showing required and optional sample runs.

Core mathematical check:
    For prime p, over arithmetic modulo p:
        (1 + x)^(p^m) = 1 + x^(p^m)
    so the 1D left+self CA makes two separated copies at times p^m,
    provided the array is large enough so the copies do not overlap or hit boundaries.

    Similarly:
        (1 + x + x^{-1})^(p^m) = 1 + x^(p^m) + x^(-p^m)
        (1 + x + y)^(p^m) = 1 + x^(p^m) + y^(p^m)
    giving copy tests for the extra-credit versions.
"""

# =============================================================================
# SWITCHES / CONFIGURATION
# =============================================================================

# Required problem 5a
RUN_REQUIRED_1D_LEFT_SELF = True

# Optional extra credit
RUN_OPTIONAL_1D_RADIUS1 = True
RUN_OPTIONAL_2D_LEFT_ABOVE_SELF = True
RUN_OPTIONAL_2D_VON_NEUMANN = True
RUN_OPTIONAL_NOISE_AND_DARWINIAN_ASSESSMENT = True

# Prime moduli to illustrate. The assignment explicitly asks for 2, 5, 11.
PRIMES = [2, 5, 11]

# To exhibit replication, check the automaton at time p^m.
# Larger m gives larger separation between copies.
REPLICATION_POWER_BY_P = {
    2: 6,    # t = 64
    5: 3,    # t = 125
    11: 2,   # t = 121
}

# Output folder
OUTPUT_DIR = "modprime_ca_outputs"

# Figure settings
SAVE_FIGURES = True
SHOW_FIGURES = False
FIG_DPI = 180

# 1D settings
BASE_PATTERN_1D = [1, 2, 4, 0, 3, 1, 0, 2]  # reduced modulo p for each prime
LEFT_SELF_MARGIN = 12
RADIUS1_MARGIN = 12

# 2D settings
BASE_PATTERN_2D = [
    [1, 0, 2, 0],
    [0, 3, 1, 0],
    [4, 0, 0, 2],
    [0, 1, 0, 0],
]  # reduced modulo p for each prime
TWO_D_MARGIN = 10

# Noise settings for problem 7
NOISE_PROBABILITY = 0.0001
NOISE_STEPS_MULTIPLIER = 1       # run noisy case to p^m * this value
NOISE_RANDOM_SEED = 20260521

# If True, save final states as CSV arrays as extra evidence.
SAVE_ARRAY_CSVS = True

# =============================================================================
# IMPORTS
# =============================================================================

from pathlib import Path
import csv
import textwrap
import numpy as np
import matplotlib.pyplot as plt


# =============================================================================
# BASIC UTILITIES
# =============================================================================

def ensure_outdir(path=OUTPUT_DIR):
    out = Path(path)
    out.mkdir(parents=True, exist_ok=True)
    return out


def pattern_1d_for_prime(p):
    """Return a small nonzero 1D pattern with entries in {0,...,p-1}."""
    arr = np.array([x % p for x in BASE_PATTERN_1D], dtype=int)
    if np.all(arr == 0):
        arr[0] = 1
    return arr


def pattern_2d_for_prime(p):
    """Return a small nonzero 2D pattern with entries in {0,...,p-1}."""
    arr = np.array(BASE_PATTERN_2D, dtype=int) % p
    if np.all(arr == 0):
        arr[0, 0] = 1
    return arr


def right_shift_1d(arr, shift):
    """Zero-boundary right shift."""
    out = np.zeros_like(arr)
    if shift == 0:
        return arr.copy()
    if shift > 0:
        out[shift:] = arr[:-shift]
    else:
        out[:shift] = arr[-shift:]
    return out


def shift_2d(arr, dy=0, dx=0):
    """
    Zero-boundary 2D shift.
    dy > 0 shifts down; dy < 0 shifts up.
    dx > 0 shifts right; dx < 0 shifts left.
    """
    out = np.zeros_like(arr)

    y_src_start = max(0, -dy)
    y_src_end = arr.shape[0] - max(0, dy)
    x_src_start = max(0, -dx)
    x_src_end = arr.shape[1] - max(0, dx)

    y_dst_start = max(0, dy)
    y_dst_end = arr.shape[0] - max(0, -dy)
    x_dst_start = max(0, dx)
    x_dst_end = arr.shape[1] - max(0, -dx)

    if y_src_start < y_src_end and x_src_start < x_src_end:
        out[y_dst_start:y_dst_end, x_dst_start:x_dst_end] = arr[y_src_start:y_src_end, x_src_start:x_src_end]
    return out


def place_1d_pattern(length, pattern, start_index):
    state = np.zeros(length, dtype=int)
    end = start_index + len(pattern)
    if start_index < 0 or end > length:
        raise ValueError("1D pattern placement is outside array bounds.")
    state[start_index:end] = pattern
    return state


def place_2d_pattern(shape, pattern, top, left):
    state = np.zeros(shape, dtype=int)
    h, w = pattern.shape
    if top < 0 or left < 0 or top + h > shape[0] or left + w > shape[1]:
        raise ValueError("2D pattern placement is outside array bounds.")
    state[top:top+h, left:left+w] = pattern
    return state


def save_array_csv(path, arr):
    np.savetxt(path, arr, fmt="%d", delimiter=",")


def fraction_equal(a, b):
    return float(np.mean(a == b))


# =============================================================================
# 1D CELLULAR AUTOMATA
# =============================================================================

def step_1d_left_self(state, p, wrap=False):
    """
    Required problem 5a:
        new[i] = old[i] + old[i-1] mod p.
    """
    if wrap:
        left = np.roll(state, 1)
    else:
        left = np.zeros_like(state)
        left[1:] = state[:-1]
    return (state + left) % p


def step_1d_radius1(state, p, wrap=False):
    """
    Optional problem 5b:
        new[i] = old[i-1] + old[i] + old[i+1] mod p.
    """
    if wrap:
        left = np.roll(state, 1)
        right = np.roll(state, -1)
    else:
        left = np.zeros_like(state)
        left[1:] = state[:-1]
        right = np.zeros_like(state)
        right[:-1] = state[1:]
    return (left + state + right) % p


def run_1d(initial, p, steps, step_func, wrap=False, noise_probability=0.0, rng=None):
    """
    Run a 1D CA and return full history of shape (steps+1, length).
    """
    history = np.zeros((steps + 1, len(initial)), dtype=int)
    history[0] = initial
    state = initial.copy()

    for t in range(1, steps + 1):
        state = step_func(state, p, wrap=wrap)
        if noise_probability > 0:
            state = apply_noise(state, p, noise_probability, rng)
        history[t] = state

    return history


def expected_1d_left_self(initial, p, shift):
    """
    Expected exact replication state for the required 1D left+self CA
    at t = p^m:
        initial + initial shifted right by p^m, modulo p.
    """
    return (initial + right_shift_1d(initial, shift)) % p


def expected_1d_radius1(initial, p, shift):
    """
    Expected exact replication state for the radius-1 CA at t = p^m:
        left-shifted copy + original copy + right-shifted copy, modulo p.
    """
    return (right_shift_1d(initial, -shift) + initial + right_shift_1d(initial, shift)) % p


# =============================================================================
# 2D CELLULAR AUTOMATA
# =============================================================================

def step_2d_left_above_self(state, p, wrap=False):
    """
    Optional problem 6a:
        new[y,x] = old[y,x] + old[y,x-1] + old[y-1,x] mod p.
    """
    if wrap:
        left = np.roll(state, 1, axis=1)
        above = np.roll(state, 1, axis=0)
    else:
        left = np.zeros_like(state)
        left[:, 1:] = state[:, :-1]
        above = np.zeros_like(state)
        above[1:, :] = state[:-1, :]
    return (state + left + above) % p


def step_2d_von_neumann_self(state, p, wrap=False):
    """
    Optional problem 6b:
        von Neumann neighborhood including self:
        new[y,x] = self + left + right + above + below mod p.
    """
    if wrap:
        left = np.roll(state, 1, axis=1)
        right = np.roll(state, -1, axis=1)
        above = np.roll(state, 1, axis=0)
        below = np.roll(state, -1, axis=0)
    else:
        left = np.zeros_like(state)
        left[:, 1:] = state[:, :-1]

        right = np.zeros_like(state)
        right[:, :-1] = state[:, 1:]

        above = np.zeros_like(state)
        above[1:, :] = state[:-1, :]

        below = np.zeros_like(state)
        below[:-1, :] = state[1:, :]

    return (state + left + right + above + below) % p


def run_2d(initial, p, steps, step_func, wrap=False, noise_probability=0.0, rng=None):
    """
    Run a 2D CA and return a list of states, including initial state.
    """
    states = [initial.copy()]
    state = initial.copy()

    for _ in range(steps):
        state = step_func(state, p, wrap=wrap)
        if noise_probability > 0:
            state = apply_noise(state, p, noise_probability, rng)
        states.append(state.copy())

    return states


def expected_2d_left_above_self(initial, p, shift):
    """
    Expected exact replication at t = p^m:
        original + right-shifted copy + down-shifted copy, modulo p.
    """
    return (initial + shift_2d(initial, dx=shift) + shift_2d(initial, dy=shift)) % p


def expected_2d_von_neumann(initial, p, shift):
    """
    Expected exact replication at t = p^m:
        center + left + right + up + down copies, modulo p.
    This requires the starting pattern to be centered away from boundaries.
    """
    return (
        initial
        + shift_2d(initial, dx=shift)
        + shift_2d(initial, dx=-shift)
        + shift_2d(initial, dy=shift)
        + shift_2d(initial, dy=-shift)
    ) % p


# =============================================================================
# NOISE AND DARWINIAN-EVOLUTION ASSESSMENT
# =============================================================================

def apply_noise(state, p, probability, rng):
    """
    Replace each cell with low probability by a random state in {0,...,p-1}.
    """
    if rng is None:
        rng = np.random.default_rng()
    out = state.copy()
    mask = rng.random(size=state.shape) < probability
    out[mask] = rng.integers(0, p, size=np.count_nonzero(mask))
    return out


def assess_darwinian_evolution_text(noise_probability):
    """
    Conceptual assessment for problem 7b.
    """
    return f"""
Darwinian-evolution assessment for the modulo-prime CA with noise probability {noise_probability:g}

Criteria usually needed for Darwinian evolution:
1. Variation: partly yes. Random cell replacements introduce variation/mutations.
2. Heredity: partly yes. Because the CA replicates configurations at special times p^m,
   some local changes can be propagated into later copies.
3. Differential reproductive success/selection: no, not in this basic model. The update rule
   is fixed and linear modulo p. It does not give some variants higher survival or reproduction
   because of a fitness function, resource competition, death, or selection.
4. Open-ended adaptive accumulation: no evidence from this basic noisy CA alone.

Conclusion:
Noise plus self-replication gives variation and some inheritance-like copying, but it does
not by itself establish Darwinian evolution. To make it Darwinian, one would need to add an
explicit selection mechanism, for example limited space/resources, death/removal, competition
between patterns, and a fitness criterion that changes which patterns persist or replicate.
""".strip()


# =============================================================================
# PLOTTING
# =============================================================================

def plot_1d_history(history, p, title, outpath=None):
    fig, ax = plt.subplots(figsize=(10, 5))
    im = ax.imshow(history, interpolation="nearest", aspect="auto", vmin=0, vmax=max(1, p - 1))
    ax.set_title(title)
    ax.set_xlabel("Cell index")
    ax.set_ylabel("Time step")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(f"State modulo {p}")
    fig.tight_layout()

    if outpath:
        fig.savefig(outpath, dpi=FIG_DPI)
    if SHOW_FIGURES:
        plt.show()
    plt.close(fig)


def plot_2d_state(state, p, title, outpath=None):
    fig, ax = plt.subplots(figsize=(6, 6))
    im = ax.imshow(state, interpolation="nearest", vmin=0, vmax=max(1, p - 1))
    ax.set_title(title)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(f"State modulo {p}")
    fig.tight_layout()

    if outpath:
        fig.savefig(outpath, dpi=FIG_DPI)
    if SHOW_FIGURES:
        plt.show()
    plt.close(fig)


# =============================================================================
# DEMONSTRATIONS / CHECKS
# =============================================================================

def demo_required_1d_left_self(outdir):
    """
    Required problem 5a:
    Demonstrate p=2,5,11 and verify exact replication at t=p^m.
    """
    rows = []

    for p in PRIMES:
        m = REPLICATION_POWER_BY_P[p]
        shift = p ** m
        pattern = pattern_1d_for_prime(p)

        length = shift + len(pattern) + LEFT_SELF_MARGIN
        initial = place_1d_pattern(length, pattern, start_index=0)

        history = run_1d(
            initial=initial,
            p=p,
            steps=shift,
            step_func=step_1d_left_self,
            wrap=False,
        )

        final = history[-1]
        expected = expected_1d_left_self(initial, p, shift)
        exact = bool(np.array_equal(final, expected))

        rows.append({
            "problem": "5a required 1D left+self",
            "p": p,
            "replication_power_m": m,
            "time_checked_p_to_m": shift,
            "array_shape": str(final.shape),
            "exact_match_to_theory": exact,
            "fraction_equal_to_theory": fraction_equal(final, expected),
            "interpretation": "replicates into original plus a right-shifted copy" if exact else "check failed",
        })

        if SAVE_FIGURES:
            plot_1d_history(
                history,
                p,
                title=f"Required 1D left+self CA, p={p}, checked at t={shift}",
                outpath=outdir / f"problem5a_1d_left_self_p{p}.png",
            )

        if SAVE_ARRAY_CSVS:
            save_array_csv(outdir / f"problem5a_1d_left_self_p{p}_initial.csv", initial)
            save_array_csv(outdir / f"problem5a_1d_left_self_p{p}_final_t{shift}.csv", final)
            save_array_csv(outdir / f"problem5a_1d_left_self_p{p}_expected_t{shift}.csv", expected)

    return rows


def demo_optional_1d_radius1(outdir):
    """
    Optional problem 5b:
    Demonstrate radius-1 rule. Use centered initial pattern so both left and right copies fit.
    """
    rows = []

    for p in PRIMES:
        m = REPLICATION_POWER_BY_P[p]
        shift = p ** m
        pattern = pattern_1d_for_prime(p)

        length = 2 * shift + len(pattern) + 2 * RADIUS1_MARGIN
        start = shift + RADIUS1_MARGIN
        initial = place_1d_pattern(length, pattern, start_index=start)

        history = run_1d(
            initial=initial,
            p=p,
            steps=shift,
            step_func=step_1d_radius1,
            wrap=False,
        )

        final = history[-1]
        expected = expected_1d_radius1(initial, p, shift)
        exact = bool(np.array_equal(final, expected))

        rows.append({
            "problem": "5b optional 1D radius1",
            "p": p,
            "replication_power_m": m,
            "time_checked_p_to_m": shift,
            "array_shape": str(final.shape),
            "exact_match_to_theory": exact,
            "fraction_equal_to_theory": fraction_equal(final, expected),
            "interpretation": (
                "replicates into left-shifted, original, and right-shifted copies"
                if exact else
                "check failed; boundary or overlap may be the cause"
            ),
        })

        if SAVE_FIGURES:
            plot_1d_history(
                history,
                p,
                title=f"Optional 1D radius-1 CA, p={p}, checked at t={shift}",
                outpath=outdir / f"problem5b_1d_radius1_p{p}.png",
            )

        if SAVE_ARRAY_CSVS:
            save_array_csv(outdir / f"problem5b_1d_radius1_p{p}_initial.csv", initial)
            save_array_csv(outdir / f"problem5b_1d_radius1_p{p}_final_t{shift}.csv", final)
            save_array_csv(outdir / f"problem5b_1d_radius1_p{p}_expected_t{shift}.csv", expected)

    return rows


def demo_optional_2d_left_above_self(outdir):
    """
    Optional problem 6a:
    2D neighborhood = self + left + above.
    """
    rows = []

    for p in PRIMES:
        m = REPLICATION_POWER_BY_P[p]
        shift = p ** m
        pattern = pattern_2d_for_prime(p)

        h, w = pattern.shape
        shape = (shift + h + TWO_D_MARGIN, shift + w + TWO_D_MARGIN)
        initial = place_2d_pattern(shape, pattern, top=0, left=0)

        states = run_2d(
            initial=initial,
            p=p,
            steps=shift,
            step_func=step_2d_left_above_self,
            wrap=False,
        )

        final = states[-1]
        expected = expected_2d_left_above_self(initial, p, shift)
        exact = bool(np.array_equal(final, expected))

        rows.append({
            "problem": "6a optional 2D self+left+above",
            "p": p,
            "replication_power_m": m,
            "time_checked_p_to_m": shift,
            "array_shape": str(final.shape),
            "exact_match_to_theory": exact,
            "fraction_equal_to_theory": fraction_equal(final, expected),
            "interpretation": "replicates into original, right-shifted, and down-shifted copies" if exact else "check failed",
        })

        if SAVE_FIGURES:
            plot_2d_state(
                initial,
                p,
                title=f"2D self+left+above initial, p={p}",
                outpath=outdir / f"problem6a_2d_left_above_self_p{p}_initial.png",
            )
            plot_2d_state(
                final,
                p,
                title=f"2D self+left+above final, p={p}, t={shift}",
                outpath=outdir / f"problem6a_2d_left_above_self_p{p}_final_t{shift}.png",
            )

        if SAVE_ARRAY_CSVS:
            save_array_csv(outdir / f"problem6a_2d_left_above_self_p{p}_initial.csv", initial)
            save_array_csv(outdir / f"problem6a_2d_left_above_self_p{p}_final_t{shift}.csv", final)
            save_array_csv(outdir / f"problem6a_2d_left_above_self_p{p}_expected_t{shift}.csv", expected)

    return rows


def demo_optional_2d_von_neumann(outdir):
    """
    Optional problem 6b:
    2D von Neumann neighborhood including self.
    Initial pattern is centered so all five copies fit.
    """
    rows = []

    for p in PRIMES:
        m = REPLICATION_POWER_BY_P[p]
        shift = p ** m
        pattern = pattern_2d_for_prime(p)

        h, w = pattern.shape
        shape = (2 * shift + h + 2 * TWO_D_MARGIN, 2 * shift + w + 2 * TWO_D_MARGIN)
        top = shift + TWO_D_MARGIN
        left = shift + TWO_D_MARGIN
        initial = place_2d_pattern(shape, pattern, top=top, left=left)

        states = run_2d(
            initial=initial,
            p=p,
            steps=shift,
            step_func=step_2d_von_neumann_self,
            wrap=False,
        )

        final = states[-1]
        expected = expected_2d_von_neumann(initial, p, shift)
        exact = bool(np.array_equal(final, expected))

        rows.append({
            "problem": "6b optional 2D von Neumann+self",
            "p": p,
            "replication_power_m": m,
            "time_checked_p_to_m": shift,
            "array_shape": str(final.shape),
            "exact_match_to_theory": exact,
            "fraction_equal_to_theory": fraction_equal(final, expected),
            "interpretation": (
                "replicates into center plus four von-Neumann-direction copies"
                if exact else
                "check failed; boundary/overlap or implementation should be checked"
            ),
        })

        if SAVE_FIGURES:
            plot_2d_state(
                initial,
                p,
                title=f"2D von Neumann+self initial, p={p}",
                outpath=outdir / f"problem6b_2d_von_neumann_p{p}_initial.png",
            )
            plot_2d_state(
                final,
                p,
                title=f"2D von Neumann+self final, p={p}, t={shift}",
                outpath=outdir / f"problem6b_2d_von_neumann_p{p}_final_t{shift}.png",
            )

        if SAVE_ARRAY_CSVS:
            save_array_csv(outdir / f"problem6b_2d_von_neumann_p{p}_initial.csv", initial)
            save_array_csv(outdir / f"problem6b_2d_von_neumann_p{p}_final_t{shift}.csv", final)
            save_array_csv(outdir / f"problem6b_2d_von_neumann_p{p}_expected_t{shift}.csv", expected)

    return rows


def demo_noise_and_darwinian(outdir):
    """
    Optional problem 7:
    Add low-probability random noise to the required 1D CA and compare noisy final
    state to the noiseless theoretical replication state.
    """
    rows = []
    rng = np.random.default_rng(NOISE_RANDOM_SEED)

    for p in PRIMES:
        m = REPLICATION_POWER_BY_P[p]
        shift = p ** m
        steps = shift * NOISE_STEPS_MULTIPLIER
        pattern = pattern_1d_for_prime(p)

        length = shift + len(pattern) + LEFT_SELF_MARGIN
        initial = place_1d_pattern(length, pattern, start_index=0)

        noisy_history = run_1d(
            initial=initial,
            p=p,
            steps=steps,
            step_func=step_1d_left_self,
            wrap=False,
            noise_probability=NOISE_PROBABILITY,
            rng=rng,
        )

        noiseless_expected = expected_1d_left_self(initial, p, shift)
        noisy_final = noisy_history[-1]
        match_score = fraction_equal(noisy_final, noiseless_expected)
        changed_cells = int(np.count_nonzero(noisy_final != noiseless_expected))

        rows.append({
            "problem": "7 optional noisy 1D left+self",
            "p": p,
            "replication_power_m": m,
            "time_checked_p_to_m": shift,
            "array_shape": str(noisy_final.shape),
            "exact_match_to_theory": bool(np.array_equal(noisy_final, noiseless_expected)),
            "fraction_equal_to_theory": match_score,
            "interpretation": f"noise changed {changed_cells} cells relative to exact noiseless replication",
        })

        if SAVE_FIGURES:
            plot_1d_history(
                noisy_history,
                p,
                title=f"Noisy required 1D CA, p={p}, noise={NOISE_PROBABILITY:g}",
                outpath=outdir / f"problem7_noisy_1d_left_self_p{p}.png",
            )

        if SAVE_ARRAY_CSVS:
            save_array_csv(outdir / f"problem7_noisy_1d_left_self_p{p}_final_t{steps}.csv", noisy_final)

    assessment = assess_darwinian_evolution_text(NOISE_PROBABILITY)
    (outdir / "darwinian_assessment.txt").write_text(assessment + "\n", encoding="utf-8")

    return rows


def write_checks_summary(outdir, rows):
    """
    Save all verification rows to CSV.
    """
    path = outdir / "checks_summary.csv"
    fieldnames = [
        "problem",
        "p",
        "replication_power_m",
        "time_checked_p_to_m",
        "array_shape",
        "exact_match_to_theory",
        "fraction_equal_to_theory",
        "interpretation",
    ]
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return path


def print_summary(rows, outdir):
    print("\nModulo-prime CA self-replication checks")
    print("=" * 48)
    for row in rows:
        print(
            f"{row['problem']} | p={row['p']} | "
            f"t={row['time_checked_p_to_m']} | "
            f"exact={row['exact_match_to_theory']} | "
            f"fraction_equal={row['fraction_equal_to_theory']:.6f}"
        )
        print(f"  {row['interpretation']}")
    print("=" * 48)
    print(f"Outputs saved in: {outdir.resolve()}")
    print(f"Check table: {(outdir / 'checks_summary.csv').resolve()}")

    assessment_path = outdir / "darwinian_assessment.txt"
    if assessment_path.exists():
        print(f"Darwinian assessment: {assessment_path.resolve()}")


def main():
    outdir = ensure_outdir()
    all_rows = []

    if RUN_REQUIRED_1D_LEFT_SELF:
        all_rows.extend(demo_required_1d_left_self(outdir))

    if RUN_OPTIONAL_1D_RADIUS1:
        all_rows.extend(demo_optional_1d_radius1(outdir))

    if RUN_OPTIONAL_2D_LEFT_ABOVE_SELF:
        all_rows.extend(demo_optional_2d_left_above_self(outdir))

    if RUN_OPTIONAL_2D_VON_NEUMANN:
        all_rows.extend(demo_optional_2d_von_neumann(outdir))

    if RUN_OPTIONAL_NOISE_AND_DARWINIAN_ASSESSMENT:
        all_rows.extend(demo_noise_and_darwinian(outdir))

    write_checks_summary(outdir, all_rows)
    print_summary(all_rows, outdir)


if __name__ == "__main__":
    main()
