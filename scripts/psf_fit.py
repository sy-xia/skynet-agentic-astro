import sys, numpy as np, sep
from astropy.io import fits
from astropy.modeling import models, fitting
f=sys.argv[1]; d=np.ascontiguousarray(fits.getdata(f).astype(np.float32)); H=fits.getheader(f)
b=sep.Background(d,bw=128,bh=128); s=d-b.back()
o=sep.extract(s,10,err=b.globalrms,minarea=5)
ok=(o['peak']+b.globalback<40000)&(o['x']>20)&(o['x']<2028)&(o['y']>20)&(o['y']<2028)
o=o[ok]; o=o[np.argsort(-o['flux'])][:60]
fit=fitting.LevMarLSQFitter(); fw=[]; sharp=[]
for r in o:
    x0,y0=int(round(r['x'])),int(round(r['y'])); st=s[y0-10:y0+11,x0-10:x0+11]
    yy,xx=np.mgrid[-10:11,-10:11]
    g=models.Gaussian2D(st.max(),0,0,2,2)+models.Const2D(0)
    m=fit(g,xx,yy,st)
    sx,sy=abs(m[0].x_stddev.value),abs(m[0].y_stddev.value)
    fw.append(2.3548*np.sqrt(sx*sy)); sharp.append(st.max()/st.sum())
fw=np.array(fw); sharp=np.array(sharp)
star=fw>1.3   # reject single-pixel artefacts (FWHM<1.3 px)
sc=H['SECPIX']
print(f"{f.split('/')[-1]}: {len(fw)} brightest unsaturated sources; artefacts(FWHM<1.3px)={np.sum(~star)}; "
      f"stellar FWHM median={np.median(fw[star]):.2f} px = {np.median(fw[star])*sc:.2f}\" (IQR {np.percentile(fw[star],25)*sc:.2f}-{np.percentile(fw[star],75)*sc:.2f}\"), N={star.sum()}")
