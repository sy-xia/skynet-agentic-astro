import json, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
t=Table.read('out_ngc/ngc2477_BV_photometry.csv'); fit=json.load(open('out_ngc/fit2/ngc2477_isofit.json'))['best']
plxd=json.load(open('out_ngc/ngc2477_parallax_distance.json')); summ=json.load(open('out_ngc/ngc2477_photometry_summary.json'))
mem=np.array(t['member']).astype(str)=='True'; fld=np.array(t['field']).astype(str)=='True'
hdr=[l for l in open('models/parsec2.dat') if l.startswith('# Zini')][0][1:].split()
iso=np.genfromtxt('models/parsec2.dat',comments='#',names=hdr)
def isoc(a,m):
    s=iso[(np.round(iso['logAge'],3)==round(a,3))&(np.round(iso['MH'],2)==round(m,2))&(iso['label']>=1)&(iso['label']<=7)]
    return s['Bmag']-s['Vmag'], s['Vmag']
E,DM=fit['EBV'],fit['DM0']
fig,ax=plt.subplots(1,3,figsize=(15,6.2),gridspec_kw=dict(width_ratios=[1,1.25,1.25]))
a=ax[0]; a.scatter(t['pmra'],t['pmdec'],s=3,c='0.7',label='all (B,V detected)'); a.scatter(t['pmra'][mem],t['pmdec'][mem],s=5,c='C3',label=f'members (N={mem.sum()})')
a.set_xlim(-8,4); a.set_ylim(-5,7); a.set_xlabel('pmRA [mas/yr]'); a.set_ylabel('pmDec [mas/yr]'); a.legend(fontsize=8); a.set_title('Gaia DR3 proper motions')
a=ax[1]; a.scatter(t['BV'][fld],t['V'][fld],s=4,c='0.6',label='field (Δpm>1.5)'); a.scatter(t['BV'][mem],t['V'][mem],s=6,c='k',label='members')
a.invert_yaxis(); a.set_xlim(0,2.2); a.set_ylim(19,9.5); a.set_xlabel('B − V'); a.set_ylabel('V'); a.legend(fontsize=8); a.set_title('NGC 2477 — PROMPT-MO-1, 2026-12-10')
a=ax[2]; a.scatter(t['BV'][mem],t['V'][mem],s=6,c='k',zorder=3)
for da,ls,col in ((-0.075,':','C0'),(0,'-','C3'),(0.075,'--','C2')):
    c,v=isoc(fit['logAge']+da,fit['MH']); a.plot(c+E,v+DM+3.1*E,ls,c=col,lw=1.3,label=f"log t={fit['logAge']+da:.3f}")
a.invert_yaxis(); a.set_xlim(0,2.2); a.set_ylim(19,9.5); a.set_xlabel('B − V'); a.legend(fontsize=8,loc='lower left')
a.set_title(f"PARSEC: [M/H]={fit['MH']:+.2f}, E(B−V)={E:.3f}, (m−M)₀={DM:.2f}",fontsize=10)
a.text(1.25,10.3,f"Photometric (m−M)₀ = {DM:.2f}±0.06\nGaia DR3 parallax: {plxd['DM0_parallax']:.2f}±{plxd['eDM0_parallax']:.2f}\n(ϖ={plxd['plx_wmean_corr']:.4f} mas, ZP-corrected)",fontsize=8.5,bbox=dict(fc='w',ec='0.7'))
fig.tight_layout(); fig.savefig('out_ngc/ngc2477_cmd_fit.png',dpi=120); print('ok')
