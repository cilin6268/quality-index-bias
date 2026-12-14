"""
Figures for: the quality index is not a signal fraction.

Produces two figures from the Franke et al. 2017 deposit:

  fig1_floor.png        the mapping between the two statistics, and what it
                        does to the same dataset
  fig2_portability.png  how the floor moves with the repetition count, and
                        why a threshold cannot be carried between protocols

    python make_figures.py FrankeEtAl_BCs_2017_chirp_byrepeat.mat
"""

from __future__ import annotations

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

QI_COLOUR = "#d1495b"      # the optimistic statistic
RHO_COLOUR = "#2e86ab"     # the corrected one
GREY = "#8d8d8d"

R_DEFAULT = 5
THRESHOLD = 0.5


def load_qi(path: str, variable: str = "lchirp_byrepeat", chunk: int = 1000):
    import h5py

    with h5py.File(path, "r") as f:
        d = f[variable]
        n, n_repeats, _ = d.shape
        qi = np.empty(n)
        for s in range(0, n, chunk):
            C = d[s : s + chunk]
            qi[s : s + chunk] = C.mean(axis=1).var(axis=1) / C.var(axis=2).mean(axis=1)
    return qi, n_repeats


def to_signal_fraction(qi: np.ndarray, R: int) -> np.ndarray:
    return (qi - 1 / R) / (1 - 1 / R)


# ---------------------------------------------------------------- figure 1
def figure_floor(qi: np.ndarray, R: int, out: str) -> None:
    rho = to_signal_fraction(qi, R)
    floor = 1 / R
    equivalent = (THRESHOLD - floor) / (1 - floor)

    fig = plt.figure(figsize=(11.5, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.15], hspace=0.18, wspace=0.26)
    ax1 = fig.add_subplot(gs[:, 0])
    axq = fig.add_subplot(gs[0, 1])
    axr = fig.add_subplot(gs[1, 1], sharex=axq)

    # --- left: the mapping -------------------------------------------------
    x = np.linspace(0, 1, 200)
    ax1.fill_between([0, 1], 0, floor, color=GREY, alpha=0.13, lw=0)
    ax1.plot(x, x * (1 - floor) + floor, color=QI_COLOUR, lw=2.2)
    ax1.plot([0, 1], [0, 1], color=GREY, lw=1, ls=":")

    ax1.hlines(THRESHOLD, 0, equivalent, color="k", lw=1.1, ls="--")
    ax1.vlines(equivalent, 0, THRESHOLD, color="k", lw=1.1, ls="--")
    ax1.plot([equivalent], [THRESHOLD], "o", color="k", ms=5)

    ax1.text(0.5, floor / 2, f"Qi can never go below 1/R = {floor:g}",
             ha="center", va="center", fontsize=9, color="#555")
    ax1.annotate(f"a cut at Qi = {THRESHOLD}\nis really a cut at {equivalent:.3f}",
                 xy=(equivalent, THRESHOLD), xytext=(0.58, 0.28),
                 fontsize=9, ha="left",
                 arrowprops=dict(arrowstyle="->", lw=1, color="k"))
    ax1.text(0.03, 0.92, "Qi", color=QI_COLOUR, fontsize=12)
    ax1.text(0.73, 0.65, "identity", color=GREY, fontsize=9, rotation=38)

    ax1.set_xlabel("true signal fraction   S / (S + N)")
    ax1.set_ylabel("quality index   Qi")
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.set_title("Qi overstates the signal fraction, always", fontsize=11)

    # --- right: same data, two scales, stacked -----------------------------
    bins = np.linspace(0, 1, 70)
    for ax, values, colour, label in (
        (axq, qi, QI_COLOUR, "quality index  Qi"),
        (axr, rho, RHO_COLOUR, "signal fraction  S / (S + N)"),
    ):
        ax.hist(values, bins=bins, color=colour, alpha=0.35, lw=0)
        ax.hist(values[values > THRESHOLD], bins=bins, color=colour, lw=0)
        ax.axvline(THRESHOLD, color="k", lw=1.1, ls="--")
        ax.set_xlim(0, 1)
        ax.set_yticks([])
        ax.spines[["top", "right", "left"]].set_visible(False)

        top = ax.get_ylim()[1]
        ax.set_ylim(0, top * 1.30)
        ax.text(0.015, top * 1.08, label, fontsize=10, color=colour)
        ax.text(0.99, top * 1.08, f"{(values > THRESHOLD).mean():.1%} pass",
                fontsize=11, color=colour, ha="right")

    axq.axvspan(0, floor, color=GREY, alpha=0.13, lw=0)
    axq.text(floor / 2, axq.get_ylim()[1] * 0.12, "unreachable",
             ha="center", fontsize=8, color="#666")
    axq.set_title(f"the same {len(qi):,} terminals, cut at {THRESHOLD}",
                  fontsize=11)
    plt.setp(axq.get_xticklabels(), visible=False)
    axr.set_xlabel("statistic")

    fig.savefig(out, dpi=160, bbox_inches="tight")
    print(f"wrote {out}")


# ---------------------------------------------------------------- figure 2
def figure_portability(out: str, published_threshold: float = 0.3) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))
    repeats = [3, 5, 10, 20]
    shades = plt.cm.viridis(np.linspace(0.15, 0.82, len(repeats)))

    x = np.linspace(0, 1, 200)
    for R, c in zip(repeats, shades):
        ax1.plot(x, x * (1 - 1 / R) + 1 / R, color=c, lw=2, label=f"R = {R}")
        ax1.plot([0], [1 / R], "o", color=c, ms=4)
    ax1.axhline(published_threshold, color="k", lw=1.1, ls="--")
    ax1.text(0.98, published_threshold + 0.025,
             f"published criterion  Qi > {published_threshold}",
             ha="right", fontsize=9)
    ax1.annotate("at R = 3 the curve starts above the line,\n"
                 "so every terminal passes, noise included",
                 xy=(0.004, 1 / 3), xytext=(0.07, 0.80), fontsize=9,
                 color="#8a2b2b",
                 arrowprops=dict(arrowstyle="->", lw=1, color="#8a2b2b"))

    ax1.set_xlabel("true signal fraction   S / (S + N)")
    ax1.set_ylabel("quality index   Qi")
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.legend(frameon=False, fontsize=9, loc="lower right")
    ax1.set_title("the floor is 1/R, so the curve starts higher\n"
                  "the fewer repetitions you ran", fontsize=11)

    equiv = [(published_threshold - 1 / R) / (1 - 1 / R) for R in repeats]
    colours = ["#b3b3b3" if e < 0 else RHO_COLOUR for e in equiv]
    bars = ax2.bar([str(R) for R in repeats], [max(e, 0) for e in equiv],
                   color=colours, width=0.58)
    ax2.axhline(0, color="k", lw=0.8)

    for bar, e, R in zip(bars, equiv, repeats):
        if e < 0:
            ax2.text(bar.get_x() + bar.get_width() / 2, 0.012,
                     "excludes\nnothing", ha="center", va="bottom",
                     fontsize=9, color="#8a2b2b", weight="medium")
        else:
            ax2.text(bar.get_x() + bar.get_width() / 2, e + 0.008,
                     f"{e:.3f}", ha="center", fontsize=9)

    ax2.set_xlabel("repetitions in the experiment")
    ax2.set_ylabel("signal fraction the criterion really demands")
    ax2.set_ylim(0, 0.33)
    ax2.set_title(f"the same number, Qi > {published_threshold},\n"
                  "is four different criteria", fontsize=11)

    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(out, dpi=160)
    print(f"wrote {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mat_file", help="FrankeEtAl_BCs_2017_chirp_byrepeat.mat")
    ap.add_argument("--var", default="lchirp_byrepeat")
    args = ap.parse_args()

    qi, R = load_qi(args.mat_file, args.var)
    print(f"{len(qi)} terminals, {R} repetitions, Qi median {np.median(qi):.4f}")

    figure_floor(qi, R, "fig1_floor.png")
    figure_portability("fig2_portability.png")


if __name__ == "__main__":
    main()
