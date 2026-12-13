# Skynet agentic astrophysics run — observing log

## Science goal
B/V color–magnitude diagram of the rich southern open cluster **NGC 2477**; fit isochrones to derive
age, distance modulus and reddening E(B−V); compare with Gaia-based literature values
(e.g. Cantat-Gaudin et al. 2020: d ≈ 1.4 kpc, log age ≈ 8.9; E(B−V) ≈ 0.25–0.3 in older CCD studies).

## Facility status at submission (2026-12-10 ~13:20 UTC)
- Account balance: 2,085 credits (time account 104661, group introastro_unl_f26)
- Online & in account: PROMPT-MO-1 (Meckering Obs., WA; lat −31.638, lon 116.989), weather GOOD, dome OPEN
- PROMPT-MO-1: 0.41 m, FOV 10.2′×10.2′, 0.60″/pix, efficiency 0.78
- Moon: ~1 day after new moon (dark)

## Observation 14733488 — NGC2477_BV_CMD
- Submitted: 2026-12-10 13:23:30 UTC
- Target: RA 07:52:11.0, Dec −38:32:13 (J2000)
- Constraints: Sun < −18°, target el > 40°, moon sep > 30°
- Telescope: PROMPT-MO-1 only; sequential filters; default binning
- Exposures: B 3×150 s, V 3×90 s, B 2×20 s, V 2×10 s (13.0 min total)
- Cost: 612 credits → ending balance 1,473
- Target-of-opportunity: **NOT used** (per PI instruction)
- Cancel-after: 2027-01-09 13:22 UTC

## Observation 14733489 — SN2026ahvu_BVRI (science target)
- Why: SN 2026ahvu (ATLAS26ncp), Type Ia in NGC 1433, discovered 2026-11-02 (MJD 61346.18); one of the nearest SNe Ia since SN 2011fe.
  NGC 1433 distance is disputed (TRGB 9.1±1.0 Mpc vs PNLF 18.9 Mpc; SALT2 fit to ATLAS rise 17.7 Mpc, arXiv:2611.21342).
  Published work covers the rise only; peak epoch, decline rate and host extinction are not reported.
- Goals: post-maximum BVRI light curve (~+20 to +25 d past peak); timing/strength of the I-band secondary maximum;
  B−V Lira-law host reddening; decline rates.
- Target: RA 03:41:55.511, Dec −47:13:39.39 (J2000, from arXiv:2611.09875)
- Telescope: PROMPT-MO-1 only (CTIO PROMPTs/R-COP not online). Constraints: Sun < −18°, el > 35°.
- Exposures per epoch: B 2×60 s, V 2×30 s, R 2×20 s, I 2×30 s (4.7 min, 222 credits)
- Repeat: 4 epochs, ≥20 h apart; cancel-after 2026-12-16 00:00 UTC. Total 888 credits.
- Submitted 2026-12-10 13:39 UTC. TOO not used. Balance after: 585 credits.
- Weather check (Meckering, forecast at submission): clear tonight and Dec 11–14 nights (precip ≤10%); Skynet site weather GOOD, dome OPEN.

## Infrastructure notes
- Data path: Chrome (Skynet session) downloads FITS + Gaia TAP CSV directly into D:\Skynet; analysis in Claude cloud workspace; outputs copied back.
- Local Linux VM unavailable (hypervisor off); cloud workspace cannot reach skynet/gaia directly.
- GitHub: account sy-xia linked (push access via session); new repo to be created via browser at publish time.

## 2026-12-10 ~14:15 UTC status (after Claude app restart)
- All 6 scheduled check-ins still registered (15:30, 18:00, 20:30 UTC today; 20:30 UTC Dec 11/12/13).
- 14733489 SN2026ahvu epoch 1 DONE 13:42–13:47 UTC (8/32 frames: B 2×60, V 2×30, R 2×20, I 2×30), airmass 1.05, FWHM ≈ 4″.
  Downloaded to D:\Skynet\SN2026ahvu_BVRI_14733489_*.fits. SN detected in I frames within 0.2–0.8″ of published position.
  Note: Skynet WCS present only on I frames; B/V/R frames lack a plate solution → solve by matching to I frame / Gaia.
- 14733488 NGC 2477: still queued (target rises above 40° at Meckering ~14:45 UTC).
- Catalog access: Gaia archive (gea.esac.esa.int) now returns HTTP 401 "Credentials expiration" in the browser after restart;
  CDS TAPVizieR request returned a browser error page. NGC 2477 Gaia catalog already saved; SN-field catalog still needed.

## 2026-12-10 15:30 UTC check-in
- 14733488 NGC2477_BV_CMD COMPLETED 15:07–15:21 UTC (10/10, airmass 1.35–1.41, FWHM ≈ 4″). All frames plate-solved by Skynet.
- PROMPT-MO-1: weather GOOD, dome OPEN. Balance 585 credits (all planned work prepaid).
- NGC 2477 results (analysis/ngc2477/):
  * Calibration vs Gaia DR3 synthetic B,V: ~1100 stars/filter, scatter 0.045–0.051 mag; colour terms B +0.045, V −0.039.
  * Gaia DR3 membership: 314 members, pm = (−2.417, +0.920) mas/yr.
  * Parallax (Lindegren+21 ZP-corrected, 0.010 mas sys floor): 0.7225 mas → 1384 pc, (m−M)0 = 10.71 ± 0.03.
  * PARSEC v1.2S isochrone fit (298 members, Gaia parallax NOT used): log t = 9.025 ± 0.023 (1.06 Gyr), [M/H] = +0.05 ± 0.09,
    E(B−V) = 0.255 ± 0.027, (m−M)0 = 10.68 ± 0.06 (1368 pc). Photometric vs parallax distance modulus differ by 0.03 mag (0.4σ).
  * Bug caught during fit: CSV boolean column read back as strings (all stars counted as members); fixed before final fit.
- SN 2026ahvu epoch 1 (MJD 61384.573): B = 13.78, V = 12.94, R = 12.79, I = 12.76 (±0.01–0.02; per-frame values in analysis/sn2026ahvu/).
  B/V/R frames had no Skynet WCS → WCS transferred from I frame and refined against Gaia (rms 0.38–0.50″).
- Catalog access note: Gaia archive 401 "Credentials expiration" was caused by a stale browser cookie; in-page POST with credentials omitted works.

## 2026-12-10 18:00 UTC check-in
- 14733488 NGC 2477: completed (10/10), already analysed. 14733489 SN 2026ahvu: 8/32 (epoch 1 done); epoch 2 not eligible before ~09:42 UTC Dec 11 (≥20 h spacing).
- PROMPT-MO-1 site sensor: weather BAD, dome CLOSED (sun −28.8°), despite a "clear" forecast — local cloud/humidity/wind trigger.
- Updated Meckering night forecast: Dec 11 cloudy, Dec 12 partly cloudy, Dec 13 clear, Dec 14 clear, Dec 15 cloudy.
  Five candidate nights (Dec 11–15 UTC) remain before the 2026-12-16 00:00 UTC cancel-after for 3 more epochs; forecast favours ≥2–3.
  Untaken exposures are refunded on cancellation. Reassess on Dec 12; the Dec 13 check-in schedules an extra check if epoch 4 is still pending.

## 2026-12-11 20:30 UTC check-in — SN 2026ahvu epoch 2
- Epoch 2 taken 13:03–13:08 UTC Dec 11 (16/32 total) despite "cloudy" forecast; PROMPT-MO-1 now GOOD/OPEN (taking flats).
- None of the epoch-2 frames carried a Skynet WCS → WCS transferred from epoch-1 I frame (shift ≈ (−29, +34) px) and refined vs Gaia (rms 0.73–0.95″).
- Frame B_008 rejected: FWHM 9.4″ (trailing/wind shake), comparison-star ZP scatter 0.08 mag.
- Light curve so far (analysis/sn2026ahvu/sn2026ahvu_lightcurve.csv):
    MJD 61384.57: B 13.779±0.008  V 12.949±0.014  R 12.794±0.008  I 12.763±0.006   B−V 0.831
    MJD 61385.55: B 13.912±0.012  V 13.011±0.011  R 12.816±0.006  I 12.752±0.006   B−V 0.901
  ΔB=+0.13, ΔV=+0.06, ΔR=+0.02, ΔI=−0.01 mag/day → I flat while B,V fade: consistent with the I-band secondary-maximum phase.
  (Errors statistical + ZP only; host-galaxy light under the SN is an un-subtracted systematic.)
- Science-plan note: B−V is still rising (reddening phase). Taking discovery (Nov 2) + typical ~18 d rise, B-max ≈ Nov 20 → our epochs are ≈+20–24 d,
  i.e. BEFORE the Lira-law window (+30 to +90 d). Host-reddening via the Lira relation will need 1–2 later epochs (≈Dec 20–27).
  Decision deferred to the Dec 13 check-in, once the number of completed epochs (and refunds) is known; 585 credits available, ~222/epoch.

## 2026-12-12 20:30 UTC check-in — SN 2026ahvu epoch 3
- Epoch 3 taken Dec 12 ≈13:39–13:44 UTC (24/32). No Skynet WCS again → WCS transfer + Gaia refinement (rms 0.28–0.46″).
- Night quality lower (likely thin cloud): fewer comparison stars detected (7–15), ZP scatter 0.02–0.10 mag. Rejected by cuts: V_019 (ZP scatter 0.095), R_021 (0.054).
- Light curve (analysis/sn2026ahvu/sn2026ahvu_lightcurve.csv):
    MJD 61384.57: B 13.779  V 12.949  R 12.794  I 12.763   B−V 0.831  V−I 0.186
    MJD 61385.55: B 13.912  V 13.011  R 12.816  I 12.752   B−V 0.901  V−I 0.259
    MJD 61386.57: B 13.980  V 13.062  R 12.753* I 12.733   B−V 0.918  V−I 0.329    (*R from one frame at the ZP-scatter limit — treat with caution)
  B decline slowing (0.13 → 0.07 mag/d); V ≈ 0.055 mag/d; I still slowly BRIGHTENING (−0.01, −0.02 mag/d) → I-band secondary maximum not yet reached at ≈ +22 d.
- Planned improvement for final analysis: differential photometry against a FIXED ensemble of comparison stars common to all frames (removes epoch-to-epoch comp-star selection effects).
- Forecast (Meckering nights): Dec 13 cloudy, Dec 14 clear, Dec 15–16 partly cloudy, Dec 17–18 cloudy, Dec 19 clear.
- Science implication: to catch the I-band 2nd maximum (typically +25–30 d) and reach the Lira window (≥ +30 d), extra epochs ≈ Dec 15–22 are needed.
  Decision at Dec 13 check-in (585 credits; a B,V,I-only epoch ≈ 4 min ≈ 190 credits).

## 2026-12-13 20:30 UTC check-in — SN 2026ahvu epoch 4 (final) + final analysis
- Epoch 4 taken Dec 13 13:02–13:07 UTC; observation 14733489 COMPLETED (32/32). I frames carried Skynet WCS this time.
- PROMPT-MO-1 at check time: weather BAD, dome CLOSED, MOUNT ERROR.
- Final calibration: fixed ensemble of Gaia-GSPC comparison stars (B 7, V 7, R 10, I 13), star-by-star differential ZPs.
  This removed the spurious epoch-3 R value (12.753 → 12.807). Non-photometric (ensemble rms > 0.05): B_016, B_017, B_008 (also FWHM 9.4″), V_019.
- Final light curve (MJD; B, V, R, I):
    61384.572: 13.771 12.937 12.785 12.762 | 61385.546: 13.893 13.005 12.813 12.753
    61386.571: —      13.061 12.807 12.737 | 61387.545: 14.087 13.109 12.835 12.726
- Decline rates: B +0.105±0.005, V +0.056±0.003, R +0.015±0.004, I −0.012±0.003 mag/d (I brightening at 4.9σ).
  B−V +0.048±0.005 mag/d (0.835→0.978): still pre-Lira; I-band 2nd maximum occurs after MJD 61387.5.
- Decision on extra epochs: NOT submitted. Telescope reported MOUNT ERROR/closed at decision time, forecast mixed (Dec 17–18 cloudy),
  and the remaining 585 credits buy ≤3 epochs. Recommendation recorded in the report: B,V,I epochs at ≥ +30 d (≈ Dec 20–Jan 10)
  would capture the I-band maximum and the Lira window if the PI wants to continue.
- Report + code + derived data prepared for GitHub (repo: sy-xia/skynet-agentic-astro).
