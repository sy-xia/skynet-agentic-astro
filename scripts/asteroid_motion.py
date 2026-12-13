import sys, numpy as np, sep
from astropy.io import fits; from astropy.wcs import WCS; from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body
import astropy.units as u
pts=[]
for f,(x,y) in zip(sys.argv[1:4],[(987.3,1023.4),(952.7,1087.8),(950.3,1088.8)]):
    H=fits.getheader(f); d=np.ascontiguousarray(fits.getdata(f).astype(np.float32)); w=WCS(H)
    b=sep.Background(d); s=d-b.back()
    xc,yc,fl=sep.winpos(s,[x],[y],[2.5]) if False else (None,None,None)
    o=sep.extract(s,5,err=b.globalrms,minarea=12); k=np.argmin(np.hypot(o['x']-x,o['y']-y))
    # windowed centroid for precision
    xw,yw,_=sep.winpos(s,[o['x'][k]],[o['y'][k]],[2.9])
    c=SkyCoord(*w.all_pix2world(xw[0],yw[0],0),unit='deg')
    t=Time(H['DATE-OBS'])+H['EXPTIME']/2*u.s
    pts.append((t,c)); print(H['DATE-OBS'], c.to_string('hmsdms',precision=2))
for i in range(1,3):
    t0,c0=pts[0]; t1,c1=pts[i]; dt=(t1-t0).to(u.hr).value
    dra=((c1.ra-c0.ra)*np.cos(c0.dec.rad)).to(u.arcsec).value; dde=(c1.dec-c0.dec).to(u.arcsec).value
    print(f"frame0->{i}: dt={dt*60:.2f} min  dRA*cosD={dra:+.2f}\"  dDec={dde:+.2f}\"  rate={np.hypot(dra,dde)/dt:.1f}\"/hr  (RA {dra/dt:+.1f}, Dec {dde/dt:+.1f} \"/hr)")
# Opposition geometry check
t=pts[0][0]; sun=get_body('sun',t)
anti=SkyCoord(sun.ra+180*u.deg,-sun.dec)
print('solar elongation of asteroid:', round(pts[0][1].separation(SkyCoord(sun.ra,sun.dec)).deg,1),'deg')
