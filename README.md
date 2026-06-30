# From Focusing to Con-Focusing: Optimal Power Transfer in Line-of-Sight Near-Field MIMO

[![arXiv](https://img.shields.io/badge/arXiv-2606.28454-b31b1b.svg)](https://arxiv.org/abs/2606.28454)

Reproducibility suite for the paper

> M. Mizmizi and S. Yergaliyev, *"From Focusing to Con-Focusing: Optimal Power
> Transfer in Line-of-Sight Near-Field MIMO,"* 2026.
> https://arxiv.org/abs/2606.28454

This repository contains the LaTeX sources of the manuscript and its
supplementary material, the figure-generation suite, and the numerical and
computer-assisted scripts that validate every analytical claim. Everything is
self-contained: no data files are required, and all results are regenerated
from source.

## What the paper shows

For a line-of-sight link between two extended apertures, the near-field
*beamfocusing* prescription inverts. The whole focusing-versus-steering
trade-off collapses onto two dimensionless numbers, the **link Fresnel number**
and the **aperture ratio**,

```
N_F = rho * d_F / (2 D) = Lt * Lr / (lambda * D),     rho = Lr / Lt <= 1,
```

with `d_F = 2 Lt^2 / lambda` the Fraunhofer distance of the larger aperture.
For equal apertures focusing and steering cross exactly once, at the universal
value `N_F* = 1.947`; beyond it focusing loses 10 dB per decade of `N_F`. The
order-optimal unit-modulus strategy at every `N_F` is a geometry-only
**con-focusing law**: aim both apertures at the common point from which they
subtend equal angles, `rt* = D/(1+rho)`, `rr* = rho D/(1+rho)`.

## Repository layout

```
con-focusing/
├── README.md
├── LICENSE                         CC BY 4.0
├── paper/
│   ├── main.tex                    manuscript (IEEEtran, journal)
│   ├── supplementary.tex           all proofs; cross-refs main.tex via xr
│   ├── bibliography.bib
│   ├── Figures/                    figure assets used by main.tex
│   ├── main.pdf                    pre-built
│   └── supplementary.pdf           pre-built
├── proof/                          verified crossover certificate (1 Python file)
│   └── certify_crossover.py        Arb-ball certificate backing Thm. 2(d)
└── code/                           MATLAB-only reproducibility suite
    ├── run_campaigns.m             LAUNCHER: all parameters + flags + dispatch
    ├── +cf/                        reusable library (package, called as cf.*)
    │   ├── channel_full.m          exact spherical LoS channel  (reused everywhere)
    │   ├── array_gain.m            normalized power gain |wr'Hwt|^2/(NM)
    │   ├── beam_focus.m  scheme_pair.m   beamformer atoms / named schemes
    │   ├── link.m  ula.m           geometry builders
    │   ├── gain_focus.m  gain_steer.m  eig_gain.m  crossover.m   closed forms
    │   ├── si.m  fresnel.m  phifun.m     special functions
    │   ├── field_grid.m  ridge_gain.m  gauss_half.m   field integrals
    │   └── style.m  figure_new.m  figure_finish.m  divmap.m      plotting
    └── campaigns/                  one function per result, all take cfg
        ├── campaign_gains.m            (Fig. 7)
        ├── campaign_crossover_map.m    (Fig. 8)
        ├── campaign_landscape.m        (Fig. 9)
        ├── campaign_eigenbound.m       (Fig. 10)
        ├── campaign_focal_sweep.m      (Fig. 5)
        ├── campaign_acquisition.m      (Fig. 11-12)
        ├── campaign_offboresight.m     (Cor. 2, console)
        ├── campaign_depth_of_focus.m   (Lemma 2, console)
        └── campaign_blind_protocol.m   (Sec. V, console)
```

The code is **MATLAB only**. The launcher `run_campaigns.m` holds every
parameter and a block of flags selecting which results to generate; it calls
the modular campaign functions, which in turn reuse the `+cf` library. Reuse is
strong: e.g. the single exact-channel generator `cf.channel_full` is called by
every campaign that needs the full channel, and the named schemes
(focus / steer / con-focusing) are all built through `cf.beam_focus` via
`cf.scheme_pair`. By design the campaigns **leave their figures open** and do
**not** save them unless `cfg.save_figures = true`.

## Requirements

**Paper.** A TeX distribution with `IEEEtran.cls`, `xr`, and `algorithm`/
`algpseudocode` (e.g. TeX Live / MacTeX). Build with `pdflatex` + `bibtex`.

**Code.** MATLAB R2022a+ (`exportgraphics`, `clim`); no toolboxes. Figure
typography is rendered with LaTeX, so a LaTeX installation must be on the path
when `cfg.save_figures = true` (on-screen display works without it).

## Building the paper

```bash
cd paper
pdflatex main && bibtex main && pdflatex main && pdflatex main
# the supplement reads main.aux for cross-references, so build it after main:
pdflatex supplementary && bibtex supplementary && pdflatex supplementary && pdflatex supplementary
```

The main paper and the supplement compile independently; the supplement uses
`xr` to resolve references to theorems and equations of the main paper, so
`main.aux` must exist first.

## Running the suite

Open MATLAB in `code/`, set the flags at the top of `run_campaigns.m`, and run
it:

```matlab
run_campaigns        % runs every flagged campaign
```

The launcher adds the paths, builds the parameter struct `cfg`, and dispatches
to the flagged campaigns. To generate a subset, set the others to `false`:

```matlab
flags.gains       = true;    % Fig. 7 only
flags.crossover_map = false;
...
```

Figures open on screen and are **not** saved by default. To export them to
`paper/Figures/`, set `cfg.save_figures = true` in the config block. The
acquisition Monte-Carlo runs in `mode = 'testing'` (fast) by default; switch
`cfg.acquisition.mode = 'paper'` for the final 2000-trial curves.

| Result | Campaign (`code/campaigns/`) | Output |
|---|---|---|
| Fig. 5 — gain along the con-focusing family | `campaign_focal_sweep`   | `fig12_focal_sweep` |
| Fig. 7 — normalized gain vs `N_F`           | `campaign_gains`         | `fig01a_gains_vs_NF` |
| Fig. 8 — steering/focusing ratio map        | `campaign_crossover_map` | `fig02_boundary_map` |
| Fig. 9 — gain over the curvature plane      | `campaign_landscape`     | `fig03_landscape_{a,b,c}` |
| Fig. 10 — approach to the eigenbound        | `campaign_eigenbound`    | `fig05_eigenbound_constants` |
| Fig. 11–12 — blind range acquisition        | `campaign_acquisition`   | `fig06_acq_rmse`, `fig07_acq_gain` |
| Cor. 2 — off-boresight covariance           | `campaign_offboresight`  | console table |
| Lemma 2 — depth-of-focus tolerance          | `campaign_depth_of_focus`| console table |
| Sec. V — blind range inversion              | `campaign_blind_protocol`| console table |

Figures 1–4 and 6 are schematic (geometry/concept) and are shipped as static
assets in `paper/Figures/`. Every campaign validates the closed-form theory
against the **exact spherical channel** (no Fresnel approximation) built by
`cf.channel_full`.

## Conventions

- All plotted gains are **power** gains `G = |g|^2`; every dB value is
  `10*log10` of a power ratio.
- Fresnel-integral convention: `C(z) = ∫₀ᶻ cos(πt²/2) dt`,
  `S(z) = ∫₀ᶻ sin(πt²/2) dt`.
- The closed-form theory is paraxial: `(Lt+Lr)/D ≪ 1`, with discrete-array
  sampling `min(N,M) > 2 N_F`. The exact-channel validators flag points that
  violate these limits.

## Citation

```bibtex
@article{MizmiziYergaliyev2026,
  author        = {Mizmizi, Marouan and Yergaliyev, Sanzhar},
  title         = {From Focusing to Con-Focusing: Optimal Power Transfer
                   in Line-of-Sight Near-Field {MIMO}},
  year          = {2026},
  eprint        = {2606.28454},
  archivePrefix = {arXiv},
  primaryClass  = {eess.SP}
}
```

## License

This release is licensed under the Creative Commons Attribution 4.0
International License (CC BY 4.0); see `LICENSE`.
