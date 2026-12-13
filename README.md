# An autonomous astrophysics run on the Skynet Robotic Telescope Network

**Can an AI agent carry out a complete observational astrophysics workflow — choose targets, plan and submit telescope time, monitor the queue, retrieve and reduce data, fit physical models and report — with a human acting only as account holder?**

This repository documents one such run (10–13 December 2026). An AI agent (Claude, Anthropic) operated the [Skynet Robotic Telescope Network](https://skynet.unc.edu) through a web browser on the PI's computer, did all analysis in a cloud Python environment, and wrote this report. The human PI set the goal and the rules (do not touch account/group settings, never use Target-of-Opportunity priority, report if credits run out), granted access to one working folder, and fixed two local environment issues on request (browser download folder, browser choice). No human selected targets, designed exposures, measured data or interpreted results.

Two science programmes were run on the 0.41 m **PROMPT-MO-1** telescope (Meckering Observatory, Western Australia):

| Programme | Purpose | Skynet obs ID | Result |
|---|---|---|---|
| **NGC 2477** B/V colour–magnitude diagram | *Validation* against a well-studied open cluster | 14733488 | age 1.06 Gyr, E(B−V)=0.255, (m−M)₀=10.68±0.06; photometric distance agrees with Gaia DR3 parallax distance to **0.4σ** |
| **SN 2026ahvu** BVRI follow-up | *Live transient* in NGC 1433 | 14733489 | 4-epoch post-maximum light curve; I band still **brightening** (4.9σ) while B, V fade — I-band second maximum not yet reached at MJD 61387.5 |

Credits used: 612 + 888 = 1500 of 2085 (585 remain). A pipeline test on archival frames of asteroid (375) Ursula preceded the run (`data/pipeline_test/`).

---

## 1. Workflow

```
 target selection ──► feasibility (telescope status, weather, visibility, credits)
        │                         │
        ▼                         ▼
 Skynet web form (browser) ──► submission (no TOO) ──► scheduled check-ins (6 × one-shot wake-ups)
                                                              │
        ┌─────────────────────────────────────────────────────┘
        ▼
 download reduced FITS (browser → D:\Skynet) ──► cloud analysis (astropy, sep, numpy/scipy)
        │                                              │
        ▼                                              ▼
 catalogues: Gaia DR3 TAP (astrometry, synthetic    PARSEC v1.2S isochrones (CMD 3.9 web form)
 Johnson–Cousins photometry), parallax zero point
        │
        ▼
 photometry ► calibration ► membership ► model fitting ► independent cross-check ► report
```

* **Target selection.** The agent searched recent literature/news for scientifically valuable, observable targets. SN 2026ahvu was chosen as one of the nearest SNe Ia in years, in a host (NGC 1433) whose distance is disputed: published values are a TRGB distance of 9.1±1.0 Mpc and a PNLF distance of 18.9 Mpc, with an early SALT2 fit to ATLAS photometry favouring the larger value (arXiv:2611.21342). NGC 2477 was chosen as a rich, well-characterised cluster near the zenith at Meckering, to validate the end-to-end pipeline against literature and Gaia.
* **Feasibility.** Only PROMPT-MO-1 was simultaneously in the account's allowed telescopes, online, and reporting good weather (Skynet Live). The agent checked the site forecast before submission and at every check-in.
* **Exposure design.** NGC 2477: B 3×150 s + 2×20 s, V 3×90 s + 2×10 s (short frames recover giants that saturate in long frames). SN: B 2×60, V 2×30, R 2×20, I 2×30 s per epoch, 4 epochs ≥20 h apart.
* **Monitoring.** Six one-shot scheduled wake-ups re-entered the agent session after each Meckering night to check status/weather, download frames and update the analysis.

## 2. NGC 2477 — validation

**Data.** 10 frames (15:07–15:21 UTC, 10 Dec 2026), airmass 1.35–1.41, FWHM ≈ 4″, 0.596″/pix. Skynet supplied bias/dark/flat-corrected, plate-solved frames.

**Photometry & calibration** (`scripts/ngc2477_photometry.py`). Aperture photometry (r = 4.8″, local annulus); stars with peak > 30 000 ADU treated as non-linear (long B frames clip at 40 404 ADU). Each frame's zero point and a common colour term per filter were fitted against **Gaia DR3 synthetic Johnson B, V (GSPC)** for ~1100 stars per filter: residual scatter 0.051 (B) / 0.045 (V) mag; colour terms +0.045±0.005 (B), −0.039±0.004 (V). Astrometric residuals vs Gaia: 0.11–0.20″.

**Membership.** Gaia DR3 proper motion within max(0.35, 3σ) mas/yr of the cluster centroid (−2.417, +0.920) mas/yr, parallax consistent within 3σ, RUWE < 1.4 → **314 members** with B and V.

**Isochrone fit** (`scripts/ngc2477_isofit.py`). PARSEC v1.2S grid (log t = 8.8–9.25 in 0.025 dex; [M/H] = −0.1…+0.3 in 0.05 dex), A_V = 3.1 E(B−V). Statistic: sum over 298 members of the capped (≤9) error-scaled squared CMD distance to the densified isochrone (robust to binaries/contaminants). Uncertainties: 40 bootstrap resamples of the stars. **The Gaia parallax is not used in the fit.**

| Parameter | This work | Literature |
|---|---|---|
| log age | **9.025 ± 0.023** (1.06 Gyr) | 1.0 ± 0.1 Gyr (asteroseismology; isochrone ages 0.6–1.1 Gyr)¹ |
| [M/H] | **+0.05 ± 0.09** | +0.07 ± 0.03 (high-res spectroscopy)² |
| E(B−V) | **0.255 ± 0.027** | 0.2–0.4 (strong differential reddening)¹; 0.29³ |
| (m−M)₀ | **10.68 ± 0.06** (1368 pc) | ~1260–1300 pc (pre-Gaia)¹·³ |

**Independent check.** The members' Gaia DR3 parallax, corrected with the Lindegren et al. (2021) zero-point recipe (median ZP −0.036 mas) and given a 0.010 mas systematic floor, is ϖ = 0.7225 mas → **(m−M)₀ = 10.71 ± 0.03 (1384 pc)**. Photometric and astrometric distance moduli differ by **0.03 mag (0.4σ)**.

![NGC 2477](figures/ngc2477_cmd_fit.png)

¹ Palakkatharappil et al. 2023, A&A 674, A146 (and literature compiled therein). ² Bragaglia et al. 2008. ³ Friel et al. 2002.

## 3. SN 2026ahvu — post-maximum BVRI light curve

**Data.** Four epochs, 10–13 Dec 2026 (MJD 61384.57–61387.55; 38–41 d after ATLAS discovery on MJD 61346.18), airmass 1.05–1.09, FWHM ≈ 4″. SN position RA 03:41:55.511, Dec −47:13:39.39 (arXiv:2611.09875).

**Astrometry.** Only some frames carried a Skynet WCS. Frames without one inherited the WCS of a plate-solved PROMPT-MO-1 frame of the same field, shifted by the offset found from pairwise source-offset histograms and refined against Gaia (rms 0.3–0.95″). The SN centroid lies within 0.05–0.3″ of the catalogued position in every frame.

**Photometry** (`scripts/sn_photometry.py`, `scripts/sn_ensemble.py`). Aperture r = 1.0×FWHM with a local annulus (2.5–4 FWHM). Calibration against Gaia DR3 synthetic Johnson–Cousins BVRI uses a **fixed ensemble** of 7–13 comparison stars per filter (stars measured in ≥75% of good frames). Each frame's zero point is a weighted, clipped mean of star-by-star differential offsets; frames whose ensemble residual rms exceeds 0.05 mag are flagged non-photometric. (A first-pass per-frame calibration with whatever comparison stars matched produced a spurious 0.06 mag R-band jump at epoch 3, removed by the fixed ensemble.) Rejected: B_008 (FWHM 9.4″), both epoch-3 B frames and V_019 (ensemble rms 0.06–0.09 mag; thin cloud).

| MJD | B | V | R | I |
|---|---|---|---|---|
| 61384.572 | 13.771 ± 0.010 | 12.937 ± 0.009 | 12.785 ± 0.007 | 12.762 ± 0.005 |
| 61385.546 | 13.893 ± 0.013 | 13.005 ± 0.007 | 12.813 ± 0.007 | 12.753 ± 0.007 |
| 61386.571 | — | 13.061 ± 0.009 | 12.807 ± 0.009 | 12.737 ± 0.007 |
| 61387.545 | 14.087 ± 0.007 | 13.109 ± 0.005 | 12.835 ± 0.006 | 12.726 ± 0.006 |

(Uncertainties: photon + ensemble zero point. Not included: host-galaxy contamination, see §5.)

**Results** (`scripts/sn_final.py`, `data/sn2026ahvu/sn2026ahvu_final.json`):

* Decline rates over MJD 61384.6–61387.5: **B +0.105 ± 0.005**, **V +0.056 ± 0.003**, **R +0.015 ± 0.004**, **I −0.012 ± 0.003 mag/day**.
* **The I band is still brightening (4.9σ)** while B and V fade — the SN is on the rise to its I-band secondary maximum, which therefore occurs *after* MJD 61387.5 (≥ 41 d after discovery).
* B−V reddens at +0.048 ± 0.005 mag/day (0.835 → 0.978): the SN has **not yet entered the Lira-law phase**, so a Lira-relation host-reddening estimate is not possible from these epochs.

![SN 2026ahvu](figures/sn2026ahvu_final_lightcurve.png)

## 4. Assessment

* **Validation succeeded.** From target choice to isochrone fit, the autonomous pipeline recovered NGC 2477's age, metallicity and reddening consistent with decades of literature, and a photometric distance that agrees with an *independent* Gaia parallax distance to 0.4σ.
* **The SN data are an independent, modest contribution.** SN 2026ahvu is being followed intensively by large facilities; a 0.41 m telescope with four epochs cannot compete on the headline questions (peak luminosity → distance). The measured post-peak decline rates and the timing constraint on the I-band secondary maximum are real but incremental; they would be best contributed as public photometry rather than as a paper.
* **What is new here is the workflow**: a full observe-reduce-analyse-report cycle with no human scientific input, including recovery from several failures (below).

## 5. Limitations and systematics

* **No host-galaxy template subtraction** for the SN (no pre-explosion PROMPT-MO-1 template). The SN lies within the disk of NGC 1433 (arXiv:2611.09875); the local annulus removes a smooth background but structure under the PSF adds an unquantified (likely ≲ few %) flux bias that is constant in time — it can dilute, but not reverse, the measured trends.
* **No colour terms** for the SN photometry (SN Ia spectra are non-stellar); the NGC 2477 colour terms (|c| ≈ 0.04) suggest ≲0.04 mag systematics in colours.
* **Epoch of maximum unknown** from these data; phases relative to B-max are therefore not quoted.
* **NGC 2477**: a single E(B−V) is fitted although the cluster has known differential reddening; this broadens the main sequence and is the main reason for the 0.03 mag-level E(B−V) uncertainty.
* Only 4 SN epochs over 3 nights; one night (epoch 3) was partially non-photometric.

## 6. Failure log (what went wrong and how it was handled)

| Problem | Handling |
|---|---|
| Local Linux VM on the PI's PC would not start (hypervisor disabled) | All analysis moved to the cloud environment; files moved via the browser download folder + file staging |
| Cloud sandbox cannot reach Skynet or astronomy archives | All web access (Skynet, Gaia TAP, PARSEC) through the PI's browser; results saved as files |
| Browser saved downloads outside the working folder | PI changed the download folder (one human intervention) |
| Gaia archive returned HTTP 401 "Credentials expiration" after a browser restart | Diagnosed as a stale cookie; queries re-issued in-page with credentials omitted |
| Many SN frames lacked a Skynet plate solution | WCS transfer from a solved frame + Gaia refinement |
| CSV boolean column read back as strings → every star treated as a cluster member | Caught when the fit used 477 instead of 314 stars; fixed before the final fit |
| Donor frame for WCS transfer was silently skipped when it was also a science frame | Caught by a frame-count check; fixed |
| Per-frame comparison-star selection produced a spurious R-band jump | Replaced by fixed-ensemble differential calibration |
| Isochrone best fit at the edge of the metallicity grid | Grid extended to [M/H] = +0.3; fit repeated |

## 7. Reproducing

Requirements: `python ≥ 3.10`, `numpy scipy astropy sep matplotlib gaiadr3-zeropoint`.

1. Raw frames: Skynet observations **14733488** (NGC 2477) and **14733489** (SN 2026ahvu), PROMPT-MO-1; download "reduced" FITS.
2. Gaia catalogues used are in `data/catalogs/` (queries in the scripts' docstrings / observing log).
3. PARSEC v1.2S isochrones: CMD 3.9 web form (stev.oapd.inaf.it/cmd), UBVRIJHK (YBC, Vega), log t 8.8–9.25 step 0.025, [M/H] −0.1…+0.3 step 0.05.
4. Run, e.g.:
   ```
   python scripts/ngc2477_photometry.py <ngc_fits_dir> data/catalogs/gaia_dr3_ngc2477_r0.14deg_G20.5.csv out/
   python scripts/ngc2477_isofit.py out/ngc2477_BV_photometry.csv parsec.dat out/
   python scripts/sn_photometry.py data/catalogs/gaia_dr3_sn2026ahvu_r0.14deg_G20.5_synthBVRI.csv out/sn_epoch1_frames.csv <epoch1 fits...> --donor=<solved frame>
   python scripts/sn_ensemble.py out/sn2026ahvu out/sn_epoch*_frames.csv
   python scripts/sn_final.py out/sn2026ahvu_ensemble_lightcurve.csv out/sn2026ahvu
   ```

Full chronology, including every decision, is in [`docs/observing_log.md`](docs/observing_log.md).

## References

* arXiv:2611.09875 — SN 2026ahvu in NGC 1433 may be a prompt Type Ia supernova (position, classification).
* arXiv:2611.21342 — No supersoft X-rays before SN 2026ahvu (NGC 1433 distance discussion, SALT2 fit to ATLAS).
* Palakkatharappil, D. B. et al. 2023, A&A 674, A146 — asteroseismic age of NGC 2477 and literature compilation.
* Gaia Collaboration 2023 (DR3); Gaia Collaboration, Montegriffo et al. 2023 (synthetic photometry, GSPC).
* Lindegren, L. et al. 2021, A&A 649, A4 — Gaia EDR3 parallax zero point.
* Bressan, A. et al. 2012 — PARSEC stellar tracks/isochrones.
* Barbary, K. 2016 — SEP (Source Extractor as a library).

---
*Telescope time: Skynet Robotic Telescope Network (UNC Chapel Hill), PROMPT-MO-1. This report and all analysis were produced by an AI agent (Claude, Anthropic) for the account holder, who reviewed the goal and rules but not the analysis. Numbers have been checked against the analysis outputs in `data/`; external literature values are quoted from the cited sources.*
