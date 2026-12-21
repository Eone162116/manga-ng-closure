# manga-ng-closure

**How a promising galaxy-kinematics signal was tested against an ordinary-disc forward model, failed, and was closed instead of rescued.**

This repository holds the frozen evidence behind case study I of [multiia-method](https://github.com/Eone162116/multiia-method): the statistic, the preregistered closure rule, the run that triggered it, and the confirmatory controls, each tied to a SHA-256 hash recorded at freeze time. No analysis was rerun or added for this repository.

## The question

In 195 disc galaxies from SDSS-IV MaNGA DR17, the radial slope n_g of the residual stellar velocity variance (after removing a first-order azimuthal model and correcting for noise) is positive: median n_g = +0.766, 95 % bootstrap interval [+0.617, +0.985], 154 of 195 galaxies positive. Read naively, the velocity field gets more disordered outward faster than an ordinary disc should. The paper built on this reading was rejected by MNRAS, partly because the slope tracks spatial resolution.

The question here is whether an ordinary disc, with no intrinsic gradient at all, seen through the same instrument, already produces that value.

## Method

The forward model injects ordinary non-circular structure (coherent m = 2, 3, 4 modes plus an incoherent component) with a controlled intrinsic variance slope s_in into each of the 195 real galaxies, convolves it with that galaxy's real PSF, rebins it on its real Voronoi tessellation, adds matched noise, and measures n_g with the identical estimator. The decision rule was fixed before the run:

| Branch | Condition on ordinary baselines (s_in ≤ 0) | Reading |
|---|---|---|
| B1 | max n_g < +0.30 | the observed slope is not reproduced by an ordinary disc |
| **B2** | some baseline reaches ≥ +0.50 | n_g is not separable from an ordinary disc; record as such, no replacement statistic |
| B3 | in between | grey zone, partial bound |

## Result

With a radially flat injected variance (s_in = 0), the forward model returns n_g = **+0.752** [+0.586, +0.923] (f_coh = 0.3), against +0.766 observed. Even a declining profile (s_in = −0.5) gives +0.75; only s_in = −1.0 falls to +0.42–0.54, still above B1. It also reproduces the resolution trend the referees pointed to (poorly resolved +1.18, well resolved +0.70). **Verdict: B2.** The claim of an intrinsic gradient was closed on 27 August 2026 and not reopened.

Three confirmatory controls, preregistered separately, then characterised the closed result without the power to reopen it: an amplitude sweep (C1), paired observed-minus-mock offsets (C2: median +0.094, no offset detected, strict ±0.10 equivalence not demonstrated) and a resolution hierarchy (C3: D_obs +0.576 vs D_mock +0.539). Details are in `archive/README_REPRODUCIBILITY.md`.

## Check it

```bash
python verify.py                                     # archive + B2 output, no data needed
python verify.py --maps PATH/TO/MAPS --drpall PATH/TO/drpall-v3_1_1.fits
```

`maps_list.csv` gives, for each of the 195 MaNGA MAPS files, its SDSS DR17 download URL and the SHA-256 it had when the archive was frozen. The MAPS are public SDSS data and are not redistributed here.

## Contents

- `archive/`: byte-for-byte copy of the frozen reproducibility archive of 31 August 2026 (code, frozen sample, outputs, logs, preregistration of the controls, manifests).
- `b2_run/stage_baseline_L0.csv`: raw output of the B2 run.
- `docs/protocole_7ter_plancher_L0_ng.md`: the closure note written on the day, after the run (French).
- `maps_list.csv`, `verify.py`.
- `PROVENANCE.md`: **read this first.** What is verified, what is missing, and what is wrong in earlier public records.

## Limits

The preregistration of the B2 rule itself is missing; its hash is known, its content is not (see `PROVENANCE.md`). The frozen sample file has four duplicated rows. Everything was designed by one author and executed with AI systems; nothing has been reproduced independently.

## Author and licence

Enguerrand Michon, independent researcher, Lyon. Code: MIT (`LICENSE`). Text: CC BY 4.0 (`LICENSE-docs`). SDSS data remain under SDSS terms.
