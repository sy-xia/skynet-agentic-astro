import sys, json, numpy as np, sep
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table
from astropy.coordinates import SkyCoord; import astropy.units as u
g=Table.read(sys.argv[1]); G=SkyCoord(g['ra'],g['dec'],unit='deg')
for f in sys.argv[2:]:
    H=fits.getheader(f); d=np.ascontiguousarray(fits.getdata(f).astype(np.float32)); w=WCS(H)
    b=sep.Background(d,bw=128,bh=128); s=d-b.back()
    o=sep.extract(s,5,err=b.globalrms,minarea=12)          # minarea 12 rejects hot pixels
    o=o[o['a']>1.2]
    flux,_,_=sep.sum_circle(s,o['x'],o['y'],8.0)
    c=SkyCoord(*w.all_pix2world(o['x'],o['y'],0),unit='deg')
    idx,sep2d,_=c.match_to_catalog_sky(G)
    m=sep2d<3*u.arcsec
    dra=((c.ra-G[idx].ra)*np.cos(G[idx].dec.rad)).to(u.arcsec).value[m]; dde=(c.dec-G[idx].dec).to(u.arcsec).value[m]
    # photometric sanity: instrumental mag vs Gaia G
    im=-2.5*np.log10(flux[m]/H['EXPTIME']); gm=np.array(g['phot_g_mean_mag'][idx[m]])
    ok=(gm>12)&(gm<17); zp=np.median(gm[ok]-im[ok]); scat=1.4826*np.median(np.abs(gm[ok]-im[ok]-zp))
    # look for a bright detection with NO Gaia counterpart near the ephemeris position = asteroid
    tgt=SkyCoord(H['OBJRA'],H['OBJDEC'],unit=(u.hourangle,u.deg))
    un=np.where(~m & (flux>0))[0]
    dsep=c[un].separation(tgt).arcsec
    cand=[dict(sep_from_ephem_arcsec=round(float(dsep[k]),1), Gmag_equiv=round(float(zp-2.5*np.log10(flux[un[k]]/H['EXPTIME'])),2),
               x=round(float(o['x'][un[k]]),1), y=round(float(o['y'][un[k]]),1)) for k in np.argsort(dsep)[:3]]
    print(json.dumps(dict(file=f.split('/')[-1], n_det=int(len(o)), n_gaia_match=int(m.sum()),
        mean_offset_arcsec=[round(float(np.median(dra)),2),round(float(np.median(dde)),2)],
        rms_arcsec=round(float(np.sqrt(np.mean((dra-np.median(dra))**2+(dde-np.median(dde))**2))),3),
        zp_G_minus_inst=round(float(zp),3), zp_scatter_mag=round(float(scat),3),
        unmatched_nearest_to_ephemeris=cand)))
