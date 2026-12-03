# Message to AAS for AAS82771 (send through manuscript correspondence, with the three files attached)

Attach: `rnaas.tex`, `figure1.pdf`, `rnaas.pdf` (this folder).

---

Subject: AAS82771: corrected manuscript (photometric error found by the authors)

Dear Editor,

I have found an error in the photometry of AAS82771 and attach a corrected manuscript. Please consider it in place of
the version under review.

The error: full-frame-image cutouts are not background-subtracted, and my light curves removed variations in the sky
background but not its level. For these faint stars (TESS magnitude 14.5 to 14.8) the sky is 65 to 77% of the aperture
flux, so every fractional transit depth was diluted by about a factor of three.

What changes:
- TIC 389723320: depth 12,850 -> 37,950 +/- 2,000 ppm; radius 4.62 -> 8.2 +/- 0.5 Earth radii.
- TIC 114949540: depth 8,930 -> 33,900 +/- 1,600 ppm; radius 4.35 -> 8.8 +/- 0.6 Earth radii.
- The radii now include a 3% correction for catalogued neighbours in the aperture, and their errors include the stellar
  radius and a 5% systematic.
- Impact parameters, durations, equilibrium temperatures, odd/even differences and secondary-eclipse limits are
  re-measured from the corrected light curves. Secondary-eclipse limits are now given at phase 0.5 and over phases
  0.15 to 0.85. Figure 1 is regenerated.
- The text now states that objects of this size around M dwarfs may be giant planets or brown dwarfs, says what the
  secondary-eclipse limits exclude (one reference added), and adds one sentence describing the sky subtraction.
- The abstract is shortened to the 150-word limit, and the text now uses the first person singular, as the Research
  Note guidelines ask of single-author papers. The corrected manuscript is within the 1,500-word limit by texcount.

What does not change: the detections, periods, sectors, the on-target (difference-image) tests and the vetting
conclusions. The corrected depth for TIC 389723320 is consistent with the independent MIT QLP light curves measured the
same way (box depth 32,100 +/- 7,400 ppm against 30,800 ppm in mine).

I apologise for the extra work and am glad to provide the fit logs on request.

Sincerely,
Kishore Hariharan
