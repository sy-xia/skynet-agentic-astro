# Pipeline test — Skynet obs 14599819 ((375) Ursula, Prompt6, Lum 3×40 s, 2026-10-31)

Purpose: verify that frames downloaded from Skynet can be analysed end-to-end before the NGC 2477 data arrive.

| Check | Result |
|---|---|
| Calibration | Bias/dark/flat applied by Skynet (BIASCORR/DARKCORR/FLATCORR headers) |
| Format | 2048×2048 float32, gain 1.349 e⁻/ADU, read noise 14.4 e⁻, 0.398″/pix |
| Seeing | 2.7–2.9″ FWHM (2-D Gaussian fits, ~40 stars/frame) at airmass 2.07 |
| Artefacts | ~1/3 of bright raw detections are single-pixel hot pixels / cosmic rays → reject by PSF width, median-combine |
| Astrometry vs Gaia DR3 | median offset ≈0.4″, rms 0.46–0.51″ (31–33 matches/frame) |
| Photometry vs Gaia G | zero point 21.6–21.7, scatter 0.03–0.05 mag |
| Asteroid | Unmatched source at 01:29:44.2 +30:59:25.9, G≈11.66; moves 33–35″/hr westward (RA −32, Dec −9.5 ″/hr), solar elongation 159° → consistent with (375) Ursula near opposition |
| Note | Skynet's ephemeris position (OBJRA/OBJDEC) is ~37″ from the detected asteroid |

Data access route: Chrome downloads FITS and Gaia TAP CSV results directly into D:\Skynet; analysis runs in Claude's cloud workspace (Python/astropy/sep); outputs are copied back here.
Scripts: `scripts/` (inspect_frames.py, psf_fit.py, wcs_vs_gaia.py, asteroid_motion.py, ursula_figure.py).
