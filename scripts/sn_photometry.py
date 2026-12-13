"""SN 2026ahvu BVRI photometry for one or more Skynet epochs.

* Frames lacking a Skynet WCS inherit the WCS of a plate-solved frame of the
  same epoch, shifted by the pixel offset found from a histogram of pairwise
  source offsets; every frame's WCS is then refined (shift) against Gaia DR3.
* Aperture photometry (radius = 1.0*FWHM, local annulus 2.5-4 FWHM) of the SN
  and of Gaia comparison stars with synthetic Johnson-Cousins BVRI (GSPC).
* Per-frame zero point = clipped median of (m_std - m_inst) over comparison
  stars; colour terms are not applied (documented systematic, small).
Usage: python sn_photometry.py <gaia_csv> <out_csv> <frames...>
"""
import sys, json
import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u

gaia_csv, out_csv, files = sys.argv[1], sys.argv[2], sys.argv[3:]
# optional: --donor=<fits> supplies a plate-solved frame (same telescope/pointing) when no frame of the epoch has a WCS
donor_extra = [f.split('=',1)[1] for f in files if f.startswith('--donor=')]
files = [f for f in files if not f.startswith('--donor=')]
donor_extra = [d for d in donor_extra if d not in files]   # a donor that is also a science frame is measured normally
SN = SkyCoord('03h41m55.511s -47d13m39.39s')
g = Table.read(gaia_csv)
G = SkyCoord(np.array(g['ra'], float) * u.deg, np.array(g['dec'], float) * u.deg)
std = {f: np.array(np.ma.filled(g[f'{f.lower()}_jkc_mag'], np.nan), float) for f in 'BVRI'}

def detect(d):
    b = sep.Background(d, bw=64, bh=64); s = d - b.back()
    o = sep.extract(s, 5.0, err=b.globalrms, minarea=8)
    o = o[(o['a'] > 1.0) & (o['flag'] == 0)]
    return s, b, o

def has_wcs(H):
    return 'CTYPE1' in H and abs(WCS(H).pixel_scale_matrix[0, 0]) < 0.01

data = {}
for f in files + donor_extra:
    H = fits.getheader(f); d = np.ascontiguousarray(fits.getdata(f).astype(np.float32))
    s, b, o = detect(d)
    data[f] = dict(H=H, s=s, b=b, o=o, epoch=H['DATE-OBS'][:10])

# 1) donor WCS per epoch-night
for f, D in data.items():
    if has_wcs(D['H']): D['w'] = WCS(D['H']); D['wcs_src'] = 'skynet'
for f, D in data.items():
    if 'w' in D: continue
    donors = [k for k, E in data.items() if 'w' in E and E['wcs_src'] == 'skynet' and abs(
        (Time(E['H']['DATE-OBS']) - Time(D['H']['DATE-OBS'])).to(u.hour).value) < 3]
    if not donors:
        donors = [k for k, E in data.items() if 'w' in E and E['wcs_src'] == 'skynet']
    k = donors[0]; E = data[k]
    bright = lambda o: o[np.argsort(-o['flux'])][:60]
    a, bb = bright(D['o']), bright(E['o'])
    dx = (bb['x'][None, :] - a['x'][:, None]).ravel(); dy = (bb['y'][None, :] - a['y'][:, None]).ravel()
    H2, xe, ye = np.histogram2d(dx, dy, bins=[np.arange(-200, 201, 2), np.arange(-200, 201, 2)])
    i, j = np.unravel_index(H2.argmax(), H2.shape)
    sx, sy = (xe[i] + 1), (ye[j] + 1)
    near = (np.abs(dx - sx) < 3) & (np.abs(dy - sy) < 3)
    sx, sy = np.median(dx[near]), np.median(dy[near])
    w = WCS(E['H']).deepcopy(); w.wcs.crpix = w.wcs.crpix - np.array([sx, sy])
    D['w'] = w; D['wcs_src'] = f'shifted from {k.split("/")[-1]} by ({sx:.1f},{sy:.1f}) px, peak={int(H2.max())}'

# 2) refine every WCS against Gaia (pure shift), then photometry
rows = []; diag = []; comp_rows = []
for f, D in data.items():
    if f in donor_extra: continue
    H, s, b, o, w = D['H'], D['s'], D['b'], D['o'], D['w']
    for it in range(2):
        c = SkyCoord(*w.all_pix2world(o['x'], o['y'], 0), unit='deg')
        idx, d2, _ = c.match_to_catalog_sky(G); m = d2 < (6 if it == 0 else 2) * u.arcsec
        gx, gy = w.all_world2pix(G[idx[m]].ra.deg, G[idx[m]].dec.deg, 0)
        w.wcs.crpix = w.wcs.crpix + np.array([np.median(o['x'][m] - gx), np.median(o['y'][m] - gy)])
    c = SkyCoord(*w.all_pix2world(o['x'], o['y'], 0), unit='deg'); idx, d2, _ = c.match_to_catalog_sky(G)
    m = d2 < 2 * u.arcsec
    rms = float(np.sqrt(np.mean(d2[m].arcsec ** 2)))
    # seeing from bright unsaturated matched stars
    rh, _ = sep.flux_radius(s, o['x'], o['y'], 6 * o['a'], 0.5)
    good = m & (o['peak'] + b.globalback < 35000) & (o['peak'] > 30 * b.globalrms)
    fwhm = float(2 * np.median(rh[good]))
    rap = max(4.0, 1.0 * fwhm)
    filt = H['FILTER']
    gi = idx[m]; xs, ys = o['x'][m], o['y'][m]
    sel = np.isfinite(std[filt][gi]) & (o['peak'][m] + b.globalback < 35000)
    flux, ferr, _ = sep.sum_circle(s, xs[sel], ys[sel], rap, err=b.globalrms, gain=H['GAIN'], bkgann=(2.5 * fwhm, 4 * fwhm))
    okf = flux > 0
    inst = -2.5 * np.log10(flux[okf] / H['EXPTIME']); dz = std[filt][gi[sel]][okf] - inst
    keep = np.ones(len(dz), bool)
    for _ in range(5):
        med = np.median(dz[keep]); mad = 1.4826 * np.median(np.abs(dz[keep] - med)); keep = np.abs(dz - med) < 3 * max(mad, 0.02)
    for gid, mi, ei, ms in zip(np.array(g['source_id'])[gi[sel]][okf], inst, 1.0857 * ferr[okf] / flux[okf], std[filt][gi[sel]][okf]):
        comp_rows.append(dict(file=f.split('/')[-1], filter=filt, source_id=int(gid), inst=float(mi), einst=float(ei), std=float(ms)))
    zp = float(np.median(dz[keep])); ezp = float(1.2533 * 1.4826 * np.median(np.abs(dz[keep] - zp)) / np.sqrt(keep.sum()))
    # SN
    sx, sy = w.all_world2pix(SN.ra.deg, SN.dec.deg, 0)
    xw, yw, _ = sep.winpos(s, [sx], [sy], [fwhm / 2.355])
    off = float(np.hypot(xw[0] - sx, yw[0] - sy) * 0.596)
    fl, fe, _ = sep.sum_circle(s, xw, yw, rap, err=b.globalrms, gain=H['GAIN'], bkgann=(2.5 * fwhm, 4 * fwhm))
    pk = float(s[int(round(yw[0])), int(round(xw[0]))] + b.globalback)
    msn = -2.5 * np.log10(fl[0] / H['EXPTIME']) + zp; emsn = float(np.hypot(1.0857 * fe[0] / fl[0], ezp))
    t = Time(H['DATE-OBS']) + H['EXPTIME'] / 2 * u.s
    comp_rows.append(dict(file=f.split('/')[-1], filter=filt, source_id=-1, inst=float(-2.5 * np.log10(fl[0] / H['EXPTIME'])), einst=float(1.0857 * fe[0] / fl[0]), std=np.nan))
    rows.append(dict(file=f.split('/')[-1], filter=filt, mjd=round(t.mjd, 5), exptime=H['EXPTIME'], airmass=round(H['AIRMASS'], 3),
                     mag=round(float(msn), 4), emag=round(emsn, 4), zp=round(zp, 4), ezp=round(ezp, 4), n_comp=int(keep.sum()),
                     zp_scatter=round(float(1.4826 * np.median(np.abs(dz[keep] - zp))), 4), fwhm_arcsec=round(fwhm * 0.596, 2),
                     aper_px=round(rap, 2), sn_centroid_offset_arcsec=round(off, 2), sn_peak_adu=round(pk, 0),
                     wcs=D['wcs_src'], wcs_rms_arcsec=round(rms, 3), n_wcs_match=int(m.sum())))
Table(rows).write(out_csv, overwrite=True)
Table(comp_rows).write(out_csv.replace('.csv', '_comps.csv'), overwrite=True)
for r in rows: print(r)
