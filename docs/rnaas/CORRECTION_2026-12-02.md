# Correction to AAS82771, prepared 2026-12-02, reconciled with independent checks 2026-12-03 (not yet sent)

## What was wrong
SPOC full-frame-image cutouts are not background-subtracted. Our light curves summed the aperture pixels and regressed
out background *variations*, which leaves the sky *level* in the flux. At TESS magnitude 14.5-14.8 the sky is 65-77% of a
1-3 pixel aperture, so every fractional depth was divided by about 3. Significances, periods, epochs, the on-target tests
and ratios of depths are not affected. Absolute depths, radii and limits quoted in ppm are.

How it was found: the depth changed with aperture size, and MIT QLP's independent light curves gave 37,500 ppm for
TIC 389723320 against our 12,850.

## What changed in the manuscript
| Quantity | Submitted | Corrected | Source |
|---|---|---|---|
| TIC 389723320 depth | 12,850 +/- 690 ppm | 37,950 +/- 2,000 ppm | `data/mcmc_389723320_skysub.log` |
| TIC 389723320 radius | 4.62 +/- 0.13 Re | 8.2 +/- 0.5 Re (0.73 Rjup) | fit Rp/R* 0.1948 x sqrt(1.066) for neighbour light; see Reconciliation |
| TIC 389723320 impact parameter | 0.74 | 0.44 (+0.13, -0.22) | same |
| TIC 389723320 duration, Teq | 1.50 +/- 0.06 h, 565 K | 1.52 +/- 0.05 h, 495 K | same |
| TIC 389723320 stellar density from transit | 4.1 (+1.5, -1.0) vs 7.0 catalogue | 9.1 (+2.5, -1.9) vs 7.0 | same |
| TIC 389723320 T0 (BJD) | 2460899.3895 | 2460899.3894 | same |
| TIC 389723320 odd minus even | 1,100 +/- 520 ppm (2.1 sigma) | 3,520 +/- 1,510 ppm (2.3 sigma) | `data/oddeven_389723320_skysub.log` |
| TIC 389723320 secondary limit, 3 sigma | < 620 ppm | < 2,800 ppm at phase 0.5; < 4,000 ppm at any phase 0.15-0.85 | ic-1 `mass-limit/secondary_teff.md` |
| TIC 114949540 depth | 8,930 +/- 710 ppm | 33,900 +/- 1,600 ppm | `data/mcmc_114949540_skysub.log` |
| TIC 114949540 radius | 4.35 +/- 0.17 Re | 8.8 +/- 0.6 Re (0.78 Rjup) | fit Rp/R* 0.1841 x sqrt(1.068); see Reconciliation |
| TIC 114949540 impact parameter | 0.53 | 0.27 +/- 0.19 | same |
| TIC 114949540 duration, Teq | 1.55 +/- 0.07 h, 670 K | 1.63 +/- 0.05 h, 610 K | same |
| TIC 114949540 stellar density from transit | not quoted | 5.8 (+0.9, -1.1) vs 5.6 catalogue | same |
| TIC 114949540 T0 (BJD) | 2461212.9505 | 2461212.9507 | same |
| TIC 114949540 odd minus even | -240 +/- 450 ppm | -840 +/- 1,630 ppm (0.5 sigma) | `data/oddeven_114949540_skysub.log` |
| TIC 114949540 secondary limit, 3 sigma | < 700 ppm | < 3,500 ppm at phase 0.5; < 5,700 ppm at any phase | ic-1 `mass-limit/secondary_teff.md` |
| Transit counts | 36 and 25 | 37 and 26 | epochs with at least one in-transit point, counted 2026-12-03 |
| TIC 259719966 primary depth | 3.8% | 7.4% | `data/mcmc_259719966_skysub.log` (sectors 1, 27, 67, 94, 95) |
| TIC 259719966 secondary depth | 0.92% | 1.8% | box depths, same five sectors, this session |
| TIC 259719966 companion radius | 0.92 Rjup | 1.31 Rjup | same fit |
| TIC 259719966 circular-fit density | 5.9 vs 4.1 | 9.5 vs 4.1 | same fit; e sin w = 0.26 predicts 9.1 |
| Residual-search limit | ~1,000 ppm | ~1,000 ppm uncorrected, ~3,000-4,000 after the correction | scaled by the dilution, not rerun |

Unchanged: periods, sectors, transit counts, difference-image significances, the secondary-to-primary ratio for
TIC 259719966 (0.207 before, 0.208 after), its eccentricity and companion temperature, and every statement in the
Vetting section.

Text added: one sentence on the sky subtraction in Data and Search; that objects of this size may be giant planets,
or brown dwarfs (abstract and Caveats); a like-for-like QLP box depth; a paragraph giving the radius error budget and
what the missing secondary eclipse excludes (Baraffe et al. 2015 added). Figure 1 is regenerated from the corrected
light curves, with no radius in its panel titles. The abstract is cut to under 150 words.

## Reconciliation with the independent checks (ic-1, 2026-12-03)
Sources: `docs/ic-1/radius-check/RADIUS_CHECK.md` and `docs/ic-1/mass-limit/secondary_teff.md` in worktree `ic-1-124501`.

| Item | First correction | Independent check | Adopted | Why they differed, and the choice |
|---|---|---|---|---|
| Radius, TIC 389723320 | 7.94 +/- 0.21 Re | 8.3 +/- 0.6 Re | 8.2 +/- 0.5 Re | The first fit used the 2-3 pixel threshold aperture and made no correction for neighbours; the catalogue model puts 6.6% of the target's flux from neighbours in that aperture, so Rp/R* rises by 3.3%. ic-1 used a 3x3 aperture (17% neighbour light), deblended it (7.9 Re), then divided by 0.954, an offset seen on 4 confirmed planets whose cause is not known. The neighbour correction is physical and is applied; the offset is not applied and is carried as a 5% systematic. |
| Radius, TIC 114949540 | 8.48 +/- 0.20 Re | 9.2 +/- 0.6 Re | 8.8 +/- 0.6 Re | Same. Threshold aperture holds 6.8% neighbour light; deblended it gives 8.76, equal to ic-1's deblended 3x3 value (8.8). |
| Radius errors | fit only | fit 3% + systematic 5% + stellar radius 3.2% | same budget | The first errors left out the stellar radius and any systematic. |
| "G = 18.3 source could raise the radius by 6%" | stated | not supported | removed | It used the Gaia G-band flux ratio (12%); in the TESS band and in the aperture the catalogue model gives 7%, a 3% effect, now applied to both stars. |
| Secondary limit, TIC 389723320 | < 2,000 ppm "at any phase" | < 2,810 at phase 0.5; < 4,000 any phase | ic-1's | The first figure was 3 x the error at one phase (668 ppm), ignoring the measured depth and the search over phases. Errors were not the issue: the scatter of off-phase boxes in the threshold-aperture scan is 630 ppm. With ic-1's definition the threshold aperture gives 2,250 and 3,850 ppm; ic-1's 3x3 values are the more conservative and are quoted. |
| Secondary limit, TIC 114949540 | < 2,700 ppm | < 3,480; < 5,650 | ic-1's | Same (threshold aperture with ic-1's definition: 2,770 and 4,920 ppm). |
| QLP depth, TIC 389723320 | 37,500 +/- 1,600 ppm | 32,090 +/- 7,350 ppm | ic-1's, beside our own box depth (30,800) | Different measurements: the first is the weighted mean of mid-transit depths in sectors 68 and 95 (38,074 and 35,698 ppm) with white-noise errors, set beside a model depth; ic-1's is a mean over the whole transit with errors from off-phase boxes, about 0.74 of a model depth. Like for like the two pipelines agree to 4%, inside a 23% error, so "consistent with QLP" is fair and "confirmed by QLP" is not. |
| Transits, TIC 114949540 | 25 | 29 (odd/even script) | 26 | 29 counts windows with any data near transit, 3 of them with no in-transit point; 25 counts epochs with at least 60% of the transit covered; 26 have at least one in-transit point. TIC 389723320: 37 by the same rule (34 well covered), not 36. |

Limits are in the light curves as measured; neighbour light makes the true limits 7-20% weaker. The temperature range
quoted (2,100-2,300 K, circular orbit) has about that much slack in it.

## What the correction means
The two candidates are no longer Neptune-sized. At 0.73 and 0.78 Jupiter radii around mid-M dwarfs they are in the size
range where a planet, a brown dwarf and a very-low-mass star look the same in a transit. The agreement between the
transit-derived and catalogue stellar densities is now better for both, which supports the dips being on the targets.

## Not checked or not redone
- The neighbour "eclipse depth needed" figures in the vetting reports were computed from the diluted depths.
- The TIC 259719966 eccentric joint fit (`scripts/deep_vet4.py`) was not rerun; only its primary fit and box depths were.
- RNAAS length, from the Research Note Preparation Guidelines read directly on 2026-12-03: 1,500 words including title,
  headers, captions and references, with 150 reserved for the abstract; single-author Notes use "I", not "we". AAS's
  recommended counter (`texcount -merge -incbib -dir -sub=none -utf8 -sum rnaas.tex`) gives 1,479 (1,336 for the version
  as submitted; 1,518 before trimming). It counts the author block and each inline formula, so it runs high; AAS's own
  count is final. The text was changed from "we" to "I" throughout.

## Files to send
`docs/rnaas/rnaas.tex`, `docs/rnaas/figure1.pdf`, `docs/rnaas/rnaas.pdf`.
