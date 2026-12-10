# Residual of E_- of fig_lg maps against the spec 17 model, by screen angle and azimuthal index (found the 1 lambda lattice
# artefact of LG (0, 0), N = 2, dev_notes 2026-12-10). Usage: .venv/bin/python lg_map_residual.py <map id> ...
import sys,os
REPO=os.path.expanduser('~/Dropbox/work/bin/c++/codes/CoherentThomson')
sys.path.insert(0,REPO+'/reports/2026_thomson_paper/figures'); a=sys.argv[1:]; sys.argv=sys.argv[:1]
import numpy as np, pandas as pd, fig_lg_content as fc
lg=fc.lg; ROOT=os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg')
for rid in a:
    N=int(rid.split('_N')[1][0]); f=fc.latest_run(ROOT,rid); run=os.path.dirname(f); sp=fc.scaled_parameters(run)
    r,phi,w,s,cfg=fc.screen(f); d=pd.read_csv(f,sep=' ',comment='#').sort_values('i_screen')
    Ex,Ey,_=lg._get_E_total(d); Ep,E=lg.helicity_components(Ex,Ey)
    k=float(d.omega.iloc[0])*lg._read_fundamental_frequency_au(run)/lg.C_LIGHT; lam=fc.convert_unit_to_number('lambda',cfg)
    sm=lg._source_model(run,cfg); lt=N*(-sm['l']-1)+1
    kL=2*np.pi/lam; path=dict(k_L=kL,mode_ratio=lambda rr,z:lg.laser_mode_ratio(rr,z,sm['p'],sm['l'],sm['w0'],kL))
    A=lambda rr:.5*sm['a0']**2*lg.laser_intensity_profile(rr,sm['p'],sm['l'],sm['w0'])
    P,_=lg.coherent_source_prediction(r,phi,s,k,N,lt,-sm['l'],sm['p'],sm['w0'],sm['R_beam'],dressing=lambda rr:lg.dressing_factor(rr,N,k*lam/2/np.pi,A(rr),sm['envelope'],D=sm['D'],path=path)[:,0])
    P=P*(np.sum(w*P.conj()*E)/np.sum(w*abs(P)**2)); R=E-P; tot=np.sum(w*abs(E)**2)
    th=np.arctan(r/s)/sp.theta_star
    print('##',rid,'resid',np.sum(w*abs(R)**2)/tot,'E+ frac',np.sum(w*abs(Ep)**2)/tot,'max|E|',abs(E).max())
    for lo,hi in [(0,.5),(.5,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,7),(7,8)]:
        m=(th>=lo)&(th<hi)
        print(f'  th {lo}-{hi}: E {np.sum((w*abs(E)**2)[m])/tot:.2e} model {np.sum((w*abs(P)**2)[m])/tot:.2e} resid {np.sum((w*abs(R)**2)[m])/tot:.2e}')
    rr,ix=np.unique(np.round(r/r.max(),9),return_inverse=True); ph,iy=np.unique(np.round(phi,9),return_inverse=True)
    W=np.bincount(ix,w)
    for nm,F in(('E',E),('resid',R)):
        out=[]
        for l in range(-16,17):
            g=w*F*np.exp(-1j*l*phi); c=(np.bincount(ix,g.real)+1j*np.bincount(ix,g.imag))/W; out.append((np.sum(W*abs(c)**2)/tot,l))
        print('  ',nm,'l:',[(l,f'{v:.1e}') for v,l in sorted(out)[::-1][:6]])
