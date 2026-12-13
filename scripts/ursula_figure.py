import numpy as np, sep, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table
from astropy.coordinates import SkyCoord; import astropy.units as u
from astropy.visualization import ZScaleInterval
fs=[f'raw_ursula/Ursula_14599819_Lum_00{i}.fits' for i in range(3)]
g=Table.read('catalogs/gaia_ursula_field.csv')
fig=plt.figure(figsize=(13,6.2)); gs=fig.add_gridspec(2,4,width_ratios=[2,1,1,1])
H=fits.getheader(fs[1]); d=fits.getdata(fs[1]).astype(np.float32); w=WCS(H); s=d-sep.Background(np.ascontiguousarray(d)).back()
z=ZScaleInterval().get_limits(s)
ax=fig.add_subplot(gs[:,0]); ax.imshow(s,origin='lower',cmap='gray_r',vmin=z[0],vmax=z[1]*3)
gx,gy=w.all_world2pix(g['ra'],g['dec'],0); ax.scatter(gx,gy,s=60,facecolors='none',edgecolors='tab:blue',lw=0.8,label='Gaia DR3 (G<18)')
ast=SkyCoord('01h29m44.19s +30d59m25.78s'); ax_,ay_=w.all_world2pix(ast.ra.deg,ast.dec.deg,0)
eph=SkyCoord(H['OBJRA'],H['OBJDEC'],unit=(u.hourangle,u.deg)); ex,ey=w.all_world2pix(eph.ra.deg,eph.dec.deg,0)
ax.scatter([ax_],[ay_],s=260,facecolors='none',edgecolors='tab:red',lw=1.6,label='(375) Ursula (no Gaia match)')
ax.plot([ex],[ey],'x',color='tab:orange',ms=10,mew=2,label='Skynet ephemeris pos.')
ax.set_xlim(0,2048); ax.set_ylim(0,2048); ax.set_xticks([]); ax.set_yticks([]); ax.legend(loc='lower left',fontsize=8)
ax.set_title('Frame 001: WCS vs Gaia — offset 0.4", rms 0.46"',fontsize=10)
pos=[(987.3,1023.4),(952.7,1087.8),(950.3,1088.8)]
for i,f in enumerate(fs):
    Hh=fits.getheader(f); dd=fits.getdata(f).astype(np.float32); ww=WCS(Hh)
    ss=dd-sep.Background(np.ascontiguousarray(dd)).back()
    # cutout centred on a fixed sky position so the asteroid's motion relative to stars shows
    cx,cy=ww.all_world2pix(ast.ra.deg,ast.dec.deg,0); cx,cy=int(cx),int(cy); r=25
    cut=ss[cy-r:cy+r+1,cx-r:cx+r+1]
    a=fig.add_subplot(gs[0,i+1]); a.imshow(cut,origin='lower',cmap='gray_r',vmin=0,vmax=np.percentile(cut,99.8))
    a.axvline(r,color='tab:blue',lw=0.5); a.axhline(r,color='tab:blue',lw=0.5)
    a.set_title(Hh['DATE-OBS'][11:]+' UT',fontsize=9); a.set_xticks([]); a.set_yticks([])
ax2=fig.add_subplot(gs[1,1:])
txt=("Pipeline test on Skynet obs 14599819 (Prompt6, Lum, 3x40 s)\n\n"
     "• Calibration: bias/dark/flat applied by Skynet (header-verified)\n"
     "• Seeing: 2.7–2.9\" FWHM (2D-Gaussian, ~40 stars/frame), airmass 2.07\n"
     "• ~1/3 of bright 'detections' are single-pixel artefacts → reject by PSF width\n"
     "• Astrometry vs Gaia DR3: median offset 0.4\", rms 0.46–0.51\"\n"
     "• Photometry vs Gaia G: zero-point scatter 0.03–0.05 mag\n"
     "• Ursula recovered: G≈11.66, motion 33–35\"/hr W (elongation 159°)\n"
     "• Skynet ephemeris position off by ~37\" (use own detection)")
ax2.axis('off'); ax2.text(0,1,txt,va='top',fontsize=9.5,family='monospace')
fig.text(0.62,0.52,'Cutouts: 21\" box, fixed RA/Dec; Ursula drifts 0.8\" W in 1.5 min',fontsize=8)
fig.tight_layout(); fig.savefig('/mnt/user-data/outputs/pipeline_test_ursula.png',dpi=120)
