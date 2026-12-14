# The quality index is not a signal fraction

A short note on a measurement convention in repeated-stimulus imaging, and on
two conclusions that change when you take its bias seriously.

## The statistic

Functional imaging experiments repeat a stimulus and ask which recorded units
responded reliably enough to keep. The usual statistic in retinal work is the
response quality index

```
Qi = Var_t[ mean_r C ] / mean_r[ Var_t C ]
```

where `C` is a unit's response matrix over time `t` and repetitions `r`. It is
commonly read, and sometimes described in print, as a signal-to-noise ratio.

It is not one, and the gap is not small.

## The bias

Write a response as `C_r(t) = s(t) + n_r(t)`, with signal variance `S`, noise
variance `N`, and `rho = S / (S + N)` the share of variance that is real.

Averaging `R` repetitions divides the noise variance by `R`. It does not
remove it. So

```
Qi  = (S + N/R) / (S + N) = rho * (1 - 1/R) + 1/R
rho = (Qi - 1/R) / (1 - 1/R)
```

`Qi` therefore has a **floor of 1/R**. A unit with no stimulus-locked response
at all scores `1/R`, not zero, because averaging five noise traces leaves a
trace that still wiggles — with one fifth the variance of a single one.

Mean pairwise correlation between repetitions does not have this floor; it
estimates `rho` directly. The two statistics are routinely used
interchangeably, and they are not interchangeable.

![the floor](fig1_floor.png)

*Left: the mapping between the two statistics at five repetitions. The grey
band is unreachable — no response, however poor, scores below 0.2. Right: the
same 11,101 terminals on each scale, cut at the same number. Where you put the
cut has not changed; what it selects has.*

## What it costs

**A threshold on `Qi` is more permissive than it looks.** With five
repetitions, `Qi > 0.5` admits everything above `rho = 0.375`. On the data
below that is the difference between 42% of units passing and 20%.

**A threshold on `Qi` is not portable between protocols.** The floor moves
with the repetition count:

| repetitions | floor `1/R` | `Qi > 0.3` really admits |
|---|---|---|
| 3 | 0.333 | *below the noise floor — excludes nothing* |
| 5 | 0.200 | `rho > 0.125` |
| 10 | 0.100 | `rho > 0.222` |
| 20 | 0.050 | `rho > 0.263` |

A criterion carried from a five-repetition experiment to a three-repetition
one is not a strict criterion or a lax one. It is no criterion: every unit
passes, including units that are pure noise. Nothing errors, nothing warns,
and the pass rate looks excellent.

![portability](fig2_portability.png)

*The published criterion `Qi > 0.3` is a different criterion at every
repetition count, and at three repetitions it is not a criterion at all.*

**The cost is invisible on clean data and severe on dirty data.** This is the
part worth internalising. On a well-filtered dataset the units that an
optimistic statistic lets through are mostly fine anyway, so the choice of
statistic appears not to matter — and the habit survives. On a noisy
recording the same gap is populated by units that are genuinely mostly noise,
and they enter the analysis silently.

## Numbers

Measured on Franke et al. (2017), 11,101 bipolar cell axon terminals imaged
with iGluSnFR in mouse inner plexiform layer, five repetitions of a local
chirp stimulus:

```
statistic                      min   median     max
Qi                           0.175    0.471   0.877
signal fraction             -0.031    0.339   0.846
```

Thresholding at 0.5: **42.5%** of terminals pass on `Qi`, **20.1%** on the
corrected signal fraction. The optimistic statistic reports twice as much
usable data.

## Usage

```bash
python reliability_metrics.py FrankeEtAl_BCs_2017_chirp_byrepeat.mat   # the numbers
python make_figures.py        FrankeEtAl_BCs_2017_chirp_byrepeat.mat   # the figures
```

Data from Dryad, [doi:10.5061/dryad.rs2qp](https://datadryad.org/dataset/doi:10.5061/dryad.rs2qp)
(1.75 GB). Requires numpy, h5py and matplotlib.

The implementation of `Qi` here reproduces the values distributed with the
paper exactly (correlation 1.00000, maximum absolute difference 0.00000
against `lchirp_qi` in `FrankeEtAl_BCs_2017_v1.mat`).

## Two things that did not work

Both of the following predicted that an over-permissive threshold would admit
units that fail an independent check. Both were tested on this dataset and
neither held, which is the clean-data point above, demonstrated.

**Polarity against stratification.** Bipolar cell terminals stratify by
response polarity, so a unit admitted by lax quality control should sometimes
appear on the anatomically wrong side of the inner plexiform layer. The
lamination is as sharp as expected — 1126 terminals in the ON-dominant band
are 100% ON, and 3743 in the OFF-dominant band are 99.8% OFF — but violations
never exceeded 2 in 2617 terminals and did not increase as the threshold was
relaxed from 0.7 to nothing.

**Stimulus locking against reliability.** The amplitude-modulation segment of
the chirp is a fixed-frequency sinusoid, so power at that frequency measures
stimulus-driven response independently of reproducibility — a reproducible
artefact such as bleaching scores high on `Qi` while following no stimulus.
Recovering the modulation frequency from the responses gives 2.11 Hz, and the
locking index correlates with `Qi` at 0.703, rising monotonically across `Qi`
bins. The population that would make the argument — high `Qi`, no locking —
barely exists: of 4714 terminals with `Qi > 0.5`, 59 (1.25%) have a locking
index below 0.3.

The reason for both is the same. The lowest `Qi` anywhere in the deposited
file is 0.175; the units that a lax threshold would have admitted were removed
before the data were published. The effect is real and the dataset cannot show
it, which is a reasonable description of why the habit persists.

## Reference

Franke, K., Berens, P., Schubert, T., Bethge, M., Euler, T. & Baden, T.
Inhibition decorrelates visual feature representations in the inner retina.
*Nature* **542**, 439–444 (2017). https://doi.org/10.1038/nature21394

The quality index follows Baden, T., Berens, P., Franke, K., Román Rosón, M.,
Bethge, M. & Euler, T. The functional diversity of retinal ganglion cells in
the mouse. *Nature* **529**, 345–350 (2016).
