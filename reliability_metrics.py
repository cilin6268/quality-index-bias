"""
Reliability metrics for repeated-stimulus imaging, and the bias in one of them.

The response quality index used throughout the retinal imaging literature,

    Qi = Var_t[ mean_r C ] / mean_r[ Var_t C ]

is often read as the fraction of a response that is real signal. It is not.
Averaging R repetitions divides the noise variance by R rather than removing
it, so Qi carries a floor of 1/R: pure noise scores 1/R, not 0.

Writing a terminal's response as C_r(t) = s(t) + n_r(t), with signal variance
S and noise variance N, and rho = S / (S + N):

    Qi   = (S + N/R) / (S + N) = rho * (1 - 1/R) + 1/R
    rho  = (Qi - 1/R) / (1 - 1/R)

Two consequences follow, and both change conclusions rather than just numbers.

A threshold on Qi is more permissive than it appears. With five repetitions,
Qi > 0.5 admits everything above rho = 0.375, not 0.5.

A threshold on Qi is not portable between protocols. The floor moves with the
repetition count, so a criterion of Qi > 0.3 is meaningful on five repetitions
and sits below the noise floor on three, where it excludes nothing at all.

Data: Franke et al. 2017, Dryad doi:10.5061/dryad.rs2qp,
      FrankeEtAl_BCs_2017_chirp_byrepeat.mat (1.75 GB).
"""

from __future__ import annotations

import argparse

import h5py
import numpy as np

N_REPEATS = 5
CHUNK = 1000


def quality_index(C: np.ndarray) -> np.ndarray:
    """Qi for a block of terminals, shaped (terminals, repetitions, time)."""
    return C.mean(axis=1).var(axis=1) / C.var(axis=2).mean(axis=1)


def signal_fraction(qi: np.ndarray, n_repeats: int = N_REPEATS) -> np.ndarray:
    """Remove the 1/R floor from Qi to get S / (S + N)."""
    return (qi - 1 / n_repeats) / (1 - 1 / n_repeats)


def mean_repeat_correlation(C: np.ndarray) -> np.ndarray:
    """Mean pairwise correlation between repetitions — an alternative statistic."""
    z = C - C.mean(axis=2, keepdims=True)
    z /= np.sqrt(np.einsum("nrt,nrt->nr", z, z))[:, :, None] + 1e-12
    R = np.einsum("nrt,nst->nrs", z, z)
    rows, cols = np.triu_indices(C.shape[1], k=1)
    return R[:, rows, cols].mean(axis=1)


def load_and_measure(path: str, variable: str = "lchirp_byrepeat") -> dict:
    with h5py.File(path, "r") as f:
        d = f[variable]
        n_terminals, n_repeats, _ = d.shape
        qi = np.empty(n_terminals)
        corr = np.empty(n_terminals)
        for start in range(0, n_terminals, CHUNK):
            block = d[start : start + CHUNK]
            qi[start : start + CHUNK] = quality_index(block)
            corr[start : start + CHUNK] = mean_repeat_correlation(block)

    return {
        "n_repeats": n_repeats,
        "qi": qi,
        "rho": signal_fraction(qi, n_repeats),
        "repeat_correlation": corr,
    }


def report(m: dict) -> None:
    qi, rho, corr = m["qi"], m["rho"], m["repeat_correlation"]
    floor = 1 / m["n_repeats"]

    print(f"{len(qi)} terminals, {m['n_repeats']} repetitions")
    print(f"noise floor of Qi = 1/R = {floor:.3f}\n")

    print(f"{'statistic':<26}{'min':>8}{'median':>9}{'max':>8}")
    for name, a in (("Qi", qi), ("signal fraction", rho),
                    ("repeat correlation", corr)):
        print(f"{name:<26}{a.min():>8.3f}{np.median(a):>9.3f}{a.max():>8.3f}")

    print(f"\nthe same number used as a threshold on each statistic")
    print(f"{'threshold':<12}{'Qi':>10}{'signal frac':>14}{'repeat corr':>14}")
    for th in (0.3, 0.4, 0.5, 0.6):
        print(f"{th:<12.1f}{(qi > th).mean():>10.4f}"
              f"{(rho > th).mean():>14.4f}{(corr > th).mean():>14.4f}")

    print("\nQi is the most permissive of the three at every threshold, by")
    print("construction: it cannot fall below 1/R however poor the response.")

    print("\nwhat a given Qi threshold really admits")
    print(f"{'Qi >':<10}{'equivalent signal fraction':>30}")
    for th in (0.3, 0.4, 0.5, 0.6):
        print(f"{th:<10.1f}{signal_fraction(np.array([th]))[0]:>30.3f}")

    print("\nthe same criterion at other repetition counts")
    print(f"{'R':<6}{'floor = 1/R':>14}{'Qi > 0.3 admits rho >':>26}")
    for r in (3, 5, 10, 20):
        equivalent = (0.3 - 1 / r) / (1 - 1 / r)
        note = "  (below the noise floor)" if equivalent < 0 else ""
        print(f"{r:<6}{1/r:>14.3f}{equivalent:>26.3f}{note}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mat_file", help="FrankeEtAl_BCs_2017_chirp_byrepeat.mat")
    parser.add_argument("--var", default="lchirp_byrepeat")
    args = parser.parse_args()

    report(load_and_measure(args.mat_file, args.var))


if __name__ == "__main__":
    main()
