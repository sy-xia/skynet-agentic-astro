"""Robust seeing (half-light radius) + locate the asteroid at its ephemeris
position (OBJRA/OBJDEC) in each frame + make an annotated preview."""
import sys, json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
import sep
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.visualization import ZScaleInterval

files, outpng = sys.argv[1:-1], sys.argv[-1]
fig, axes = plt.subplots(1, len(files), figsize=(5.2 * len(files), 5.4))
rows = []
for ax, f in zip(np.atleast_1d(axes), files):
    H = fits.getheader(f); d = np.ascontiguousarray(fits.getdata(f).astype(np.float32))
    w = WCS(H)
    bkg = sep.Background(d, bw=128, bh=128); sub = d - bkg.back()
    o = sep.extract(sub, 5.0, err=bkg.globalrms, minarea=5)
    rh, fl = sep.flux_radius(sub, o['x'], o['y'], 6.0 * o['a'], 0.5, normflux=None, subpix=5)
    peak_tot = o['peak'] + bkg.globalback
    good = (o['flag'] == 0) & (fl == 0) & (peak_tot < 45000) & (o['peak'] > 30 * bkg.globalrms)
    fwhm_pix = 2.0 * rh[good]          # Gaussian: FWHM = 2 * r_half
    scale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    tgt = SkyCoord(H['OBJRA'], H['OBJDEC'], unit=(u.hourangle, u.deg))
    tx, ty = w.all_world2pix(tgt.ra.deg, tgt.dec.deg, 0)
    dist = np.hypot(o['x'] - tx, o['y'] - ty)
    j = int(np.argmin(dist))
    src = SkyCoord(*w.all_pix2world(o['x'][j], o['y'][j], 0), unit='deg')
    flux, ferr, _ = sep.sum_circle(sub, [o['x'][j]], [o['y'][j]], 3 * np.median(fwhm_pix),
                                   err=bkg.globalrms, gain=H['GAIN'])
    rows.append(dict(file=f.split('/')[-1], date_obs=H['DATE-OBS'],
                     fwhm_arcsec_median=round(float(np.median(fwhm_pix) * scale), 2),
                     fwhm_arcsec_iqr=[round(float(np.percentile(fwhm_pix, q) * scale), 2) for q in (25, 75)],
                     n_psf_stars=int(good.sum()),
                     ephem_pix=[round(float(tx), 1), round(float(ty), 1)],
                     nearest_src_pix=[round(float(o['x'][j]), 1), round(float(o['y'][j]), 1)],
                     offset_from_ephemeris_arcsec=round(float(tgt.separation(src).arcsec), 2),
                     asteroid_snr=round(float(flux[0] / ferr[0]), 1),
                     asteroid_inst_mag=round(float(-2.5 * np.log10(flux[0] / H['EXPTIME'])), 3)))
    z = ZScaleInterval().get_limits(sub)
    ax.imshow(sub, origin='lower', cmap='gray_r', vmin=z[0], vmax=z[1] * 3)
    ax.add_patch(plt.Circle((o['x'][j], o['y'][j]), 30, fill=False, color='tab:red', lw=1.5))
    ax.set_title(f"{H['DATE-OBS'][11:]} UT  FWHM {rows[-1]['fwhm_arcsec_median']}\"", fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle('Skynet obs 14599819 — (375) Ursula, Prompt6, Lum 40 s; red circle = source at ephemeris position')
fig.tight_layout(); fig.savefig(outpng, dpi=110)
print(json.dumps(rows, indent=1))
