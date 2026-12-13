"""Quick-look analysis of Skynet frames: header, WCS, background, source
detection, seeing, and a moving-object search across frames."""
import sys, json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
import sep

files = sys.argv[1:-1]
outdir = sys.argv[-1]
res = []
cats = []
for f in files:
    h = fits.open(f)[0]
    H, d = h.header, h.data.astype(np.float32)
    d = np.ascontiguousarray(d)
    w = WCS(H)
    scale = np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    bkg = sep.Background(d, bw=128, bh=128)
    sub = d - bkg.back()
    objs = sep.extract(sub, 5.0, err=bkg.globalrms, minarea=8)
    # keep isolated, unsaturated, round point sources for seeing
    good = (objs['flag'] == 0) & (objs['peak'] + bkg.globalback < 45000) & (objs['peak'] > 20 * bkg.globalrms)
    fwhm_pix = 2.0 * np.sqrt(np.log(2) * (objs['a'] ** 2 + objs['b'] ** 2))
    ell = 1 - objs['b'] / objs['a']
    flux, ferr, _ = sep.sum_circle(sub, objs['x'], objs['y'], 8.0, err=bkg.globalrms)
    ra, dec = w.all_pix2world(objs['x'], objs['y'], 0)
    obj = SkyCoord(H['OBJRA'], H['OBJDEC'], unit=(u.hourangle, u.deg)) if isinstance(H.get('OBJRA'), str) \
        else SkyCoord(H['OBJRA'] * u.deg, H['OBJDEC'] * u.deg)
    ox, oy = w.all_world2pix(obj.ra.deg, obj.dec.deg, 0)
    r = dict(file=f.split('/')[-1], telescope=H['TELESCOP'], filter=H['FILTER'], exptime=H['EXPTIME'],
             date_obs=H['DATE-OBS'], airmass=round(H['AIRMASS'], 3), sun_elev=H.get('SUNELEV'),
             gain=H['GAIN'], rdnoise=H['RDNOISE'], secpix_header=H.get('SECPIX'),
             wcs_pixscale_arcsec=round(scale, 4), sky_adu=round(float(bkg.globalback), 1),
             sky_rms_adu=round(float(bkg.globalrms), 2), n_sources=int(len(objs)),
             n_good_psf=int(good.sum()),
             fwhm_pix_median=round(float(np.median(fwhm_pix[good])), 2),
             fwhm_arcsec_median=round(float(np.median(fwhm_pix[good]) * scale), 2),
             ellipticity_median=round(float(np.median(ell[good])), 3),
             n_saturated_like=int(((objs['peak'] + bkg.globalback) > 45000).sum()),
             target_radec=obj.to_string('hmsdms'), target_pix=(round(float(ox), 1), round(float(oy), 1)),
             corr_flags=dict(bias=H.get('BIASCORR'), dark=H.get('DARKCORR'), flat=H.get('FLATCORR')))
    res.append(r)
    cats.append(dict(x=objs['x'], y=objs['y'], ra=ra, dec=dec, flux=flux, ferr=ferr, jd=H['JD']))
    np.save(f"{outdir}/{r['file'].replace('.fits','')}_sub.npy", sub[::2, ::2])

# moving-object search: sources in frame 0 with no counterpart (within 1.5") in the
# last frame, and vice versa; pair them by similar flux
c0 = SkyCoord(cats[0]['ra'] * u.deg, cats[0]['dec'] * u.deg)
c1 = SkyCoord(cats[-1]['ra'] * u.deg, cats[-1]['dec'] * u.deg)
i01, s01, _ = c0.match_to_catalog_sky(c1)
i10, s10, _ = c1.match_to_catalog_sky(c0)
static = s01 < 1.5 * u.arcsec
lone0 = np.where(~static & (cats[0]['flux'] > 50 * cats[0]['ferr']))[0]
lone1 = np.where((s10 > 1.5 * u.arcsec) & (cats[-1]['flux'] > 50 * cats[-1]['ferr']))[0]
dt_h = (cats[-1]['jd'] - cats[0]['jd']) * 24
movers = []
for a in lone0:
    for b in lone1:
        sep_ = c0[a].separation(c1[b]).arcsec
        fr = cats[-1]['flux'][b] / cats[0]['flux'][a]
        if 1.5 < sep_ < 200 and 0.7 < fr < 1.4:
            movers.append(dict(x0=float(cats[0]['x'][a]), y0=float(cats[0]['y'][a]),
                               x1=float(cats[-1]['x'][b]), y1=float(cats[-1]['y'][b]),
                               sep_arcsec=round(sep_, 2), rate_arcsec_per_hr=round(sep_ / dt_h, 1),
                               flux_ratio=round(float(fr), 3),
                               ra0=float(cats[0]['ra'][a]), dec0=float(cats[0]['dec'][a])))
# astrometric repeatability of static stars frame0 vs last (WCS consistency)
astrom_rms = float(np.sqrt(np.mean(s01[static].arcsec ** 2)))
out = dict(frames=res, dt_hours_first_last=round(dt_h, 4), static_matches=int(static.sum()),
           wcs_frame_to_frame_rms_arcsec=round(astrom_rms, 3), moving_candidates=movers)
print(json.dumps(out, indent=1, default=str))
json.dump(out, open(f"{outdir}/inspect_summary.json", 'w'), indent=1, default=str)
