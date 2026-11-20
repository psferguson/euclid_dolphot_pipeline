# Validation on GOODS-S (HST truth)

Status: **plan and placeholders**. Another working session is producing the classifiers and results; sections marked TODO
are to be filled from its output.

## Purpose

In the Eri VI field nothing says which faint sources are really stars. Above I_E of about 24 the MER point-like
probability works as a label; fainter it does not. Most faint "stars" passing `star_paper` are probably compact
galaxies. The same pipeline is therefore run at the same depth on GOODS-S / CDFS, where HST imaging gives star/galaxy
truth to I of about 27, and two classifiers that use **only DOLPHOT columns** are designed and validated there:

* **pure**: as few galaxies as possible (contamination <= 10 %, or the lowest achievable, in each 0.5-mag bin down to the
  faintest bin where that is possible; state where);
* **complete**: as many real stars as possible (>= 90 % of truth stars detected at S/N >= 5) with as little contamination as
  allowed.

They must run unchanged on the Eri VI catalogue (`classifiers.classify(df, kind)`).

## Setup

* Field: `configs/goodss.yaml`, centre (53.12, -27.80), region RA 52.995-53.255, Dec -27.965 to -27.635; 6 patches in 2 MER
  tiles (102044185, 102044825; GOODS-S straddles the tile boundary at Dec -27.75).
* Observations downloaded: 2955, 2956 and 6125 (each 4 x VIS 560 s + 2 x VIS 89.5 s + 4 J + 4 H; 42 frames). 2955 and 2956 are
  from 2025-04-23, 6125 from 2025-04-25. GOODS-S has 36 DR1 observations in total.
* **Depth matching to Eri VI** (wide survey: VIS frames per 7.5' patch, 10th/50th/90th percentile 6 / 10 / 16; J frames
  4 / 7 / 10):

  | depth | observations | matches |
  |---|---|---|
  | A | 2955 | the Eri VI patch itself (6 VIS + 4 J) |
  | B | 2955 + 6125 | median Eri VI patch |
  | C | 2955 + 2956 + 6125 | 90th percentile |

  Results must be reported per depth; classifier performance depends strongly on S/N. Depth B and C need `MAXNIMG=256`.
* **MER products are deep stacks.** Add noise to the mosaic cutout for the ring-excess veto (`merge.noise_match_sigma`);
  do not use MER features in classifiers (see `docs/gotchas.md`).

## Truth labels

Use labels with resolution better than VIS (PSF FWHM about 0.16"). WFC3/IR F160W (FWHM 0.18") does not resolve compact
faint galaxies any better than VIS, so F160W CLASS_STAR alone is a poor truth at the faint end. In order of preference:

1. **ACS optical morphology** (FWHM 0.09"): GOODS ACS v2.0 z-band (F850LP) SExtractor catalogue and the Hubble Legacy Fields
   GOODS-S v2.0 (Whitaker et al. 2019): stellar locus in size (half-light radius) vs magnitude, labels star / galaxy / unknown.
   Main truth for I_E = 24-27.
2. **3D-HST v4.1** (Skelton et al. 2014) `star_flag` (F160W < 25): cross-check and bright end.
3. **CANDELS GOODS-S** (Guo et al. 2013) `CLASS_STAR`: secondary.
4. **Gaia DR3** (parallax, proper motion): bright end. Spectroscopic stars (MUSE, VANDELS) as a small clean sample.

Production implementation (outside this repo for now: `goodss_truth.py`, `goodss_match_truth.py` in the project's `scripts/`):

* truth table on the Gaia frame; size locus mu_r(z) with width sigma_r(z); classes `star` (compact and z < 25, or Gaia
  astrometric star), `galaxy` (extended, or star_flag 0 and not compact), `unknown` (mid size, compact at z >= 25, or catalogues
  disagree); `truth_source` names the deciding rule;
* matching: measure and remove the DOLPHOT - truth median offset (bright matches), then nearest match within 0.25";
  truth sources matched by more than one DOLPHOT row keep the label for the nearest only (others `unknown`, source
  `duplicate`, e.g. shredded galaxies); rows outside the ACS area are `outside`.

Expect small numbers: GOODS-S is at b = -54 deg and has a few hundred true stars to I = 27 in about 0.05 deg^2. Report
binomial 68 % intervals, use cross-validation, prefer cut-based classifiers; an ML model is fine as a benchmark only.

## Classifier design notes (from Eri VI, MER point-like > 0.9 as labels, I < 24)

* Stars sit at **sharp_I of about +0.06 +- 0.02**, not 0. MER-extended sources sit at -0.17 (I = 23-24) to -0.38 (I = 19-20).
  `star_strict` is centred on 0 and still keeps only about 80 % of bright MER stars. The largest single improvement is to centre
  the window on the measured stellar locus and widen it with magnitude / S/N.
* The ring-excess veto (`on_galaxy`) removes "stars" on extended light.
* At I = 24-25, 35 % of strict "stars" are MER-extended, and at 25-26, 64 % (labels unreliable there): the faint end is where the
  contamination is. This is what the validation must prove or disprove.
* Candidate features (all DOLPHOT): `sharp_I, round_I, crowd_I, chi_I, snr_I, flag_I, type, ring_excess`, `sharp_J/H` (weak), the
  colours I-J and J-H (stellar locus; optional add-on because H is shallow), `err_*`; a sharp/round Mahalanobis distance
  normalised by the expected scatter at that S/N.

## Results (TODO)

Everything below is to be filled in.

### Classifier definitions (TODO)

| classifier | definition | depth dependence |
|---|---|---|
| `pure` | TODO | TODO |
| `complete` | TODO | TODO |

### Completeness and contamination (TODO)

One CSV per depth and classifier, in 0.5-mag I bins from 18 to 27.5: `N_truth_star, N_truth_gal, N_selected`, completeness and
contamination with 68 % binomial intervals; the same for the baselines `star_paper`, `star_strict`, and each with `~on_galaxy`.

| depth | classifier | I bin | N_truth_star | N_truth_gal | N_selected | completeness | contamination |
|---|---|---|---|---|---|---|---|
| TODO | | | | | | | |

### Figures (TODO, to be added to `figures/`)

* sharp_I vs I coloured by truth;
* completeness and contamination vs I for all classifiers;
* selected CMDs (I-J vs J);
* I-J vs J-H plane by truth.

### Eri VI sanity check (TODO)

Number of selected stars in the ON region (3 a_h ellipse at RA 65.1006, Dec -32.8323, a_h = 0.78', ellipticity 0.55,
PA 82 deg) vs the area-scaled OFF annulus (20-50'), for each classifier.

### What does not transfer to Eri VI (TODO)

Crowding, background, stellar population, mosaic noise.

## Depth and fracdet maps (TODO)

See `euclid_dolphot/depth.py`. Implemented: tangent-grid fracdet from the chip footprints and a 5-sigma magnitude from DOLPHOT
error vs magnitude per cell. To do: HEALPix versions, calibration of the formal-error depth with artificial stars
(`fakelist` + `FakeStars`), and a comparison with the MER-catalogue depth maps.
