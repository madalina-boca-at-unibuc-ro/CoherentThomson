# a0 = 1 maps (job 33476): F_1, F_2, F_3 of each run, and where the model 3 residual sits (screen angle, azimuthal index).
# Usage: .venv/bin/python lg_a0_1_models.py   (no files written)
import sys, os, glob
REPO=os.path.expanduser('~/Dropbox/work/bin/c++/codes/CoherentThomson')
sys.path.insert(0,REPO+'/reports/2026_thomson_paper/figures'); sys.argv=sys.argv[:1]
import numpy as np, pandas as pd, fig_lg_content as fc
lg=fc.lg; P=os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/')
files=sorted(glob.glob(P+'fig_lg/10um_*_a0_1p0_*/*/radiation_field.dat'))+sorted(glob.glob(P+'fig_maps/10um_a0_1p0_Nc8_N[12]/*/radiation_field.dat'))
for f in files:
    run=os.path.dirname(f); rid=run.split('/')[-2]; N=int(rid.split('_N')[-1][0]); sp=fc.scaled_parameters(run)
    r,phi,w,s,cfg=fc.screen(f); d=pd.read_csv(f,sep=' ',comment='#').sort_values('i_screen')
    Ex,Ey,_=lg._get_E_total(d); Ep,E=lg.helicity_components(Ex,Ey); om=float(d.omega.iloc[0])
    k=om*lg._read_fundamental_frequency_au(run)/lg.C_LIGHT; lam=fc.convert_unit_to_number('lambda',cfg)
    sm=lg._source_model(run,cfg); lt=N*(-sm['l']-1)+1; kL=2*np.pi/lam
    path=dict(k_L=kL,mode_ratio=lambda rr,z:lg.laser_mode_ratio(rr,z,sm['p'],sm['l'],sm['w0'],kL))
    A=lambda rr:.5*sm['a0']**2*lg.laser_intensity_profile(rr,sm['p'],sm['l'],sm['w0'])
    def model(dr): return lg.coherent_source_prediction(r,phi,s,k,N,lt,-sm['l'],sm['p'],sm['w0'],sm['R_beam'],dressing=dr)[0]
    def dr(pth): return lambda rr:lg.dressing_factor(rr,N,k*lam/2/np.pi,A(rr),sm['envelope'],D=sm['D'],**({'path':pth} if pth else {})).reshape(len(rr),-1)[:,0]
    Ms=[model(None),model(dr(None)),model(dr(path))]
    th=np.arctan(r/s)/sp.theta_star; tot=np.sum(w*abs(E)**2)
    def fid(M,m): return abs(np.sum((w*M.conj()*E)[m]))**2/np.sum((w*abs(M)**2)[m])/np.sum((w*abs(E)**2)[m])
    al=th>=0
    print(f'## {rid} a0={sm["a0"]} omega={om:.4f} edge={th.max():.1f} E+={np.sum(w*abs(Ep)**2)/tot:.1e}')
    print('   F: '+'  '.join(f'{fid(M,al):.5f}' for M in Ms),' 1-F3 =',f'{1-fid(Ms[2],al):.2e}')
    M=Ms[2]*(np.sum(w*Ms[2].conj()*E)/np.sum(w*abs(Ms[2])**2)); R=E-M
    edges=[0,2,4,6,8,10,12,14,17,20,25,30,40]
    for lo,hi in zip(edges,edges[1:]):
        m=(th>=lo)&(th<hi)
        if m.any(): print(f'     th {lo:2d}-{hi:2d}: E {np.sum((w*abs(E)**2)[m])/tot:.1e} resid3 {np.sum((w*abs(R)**2)[m])/tot:.1e}')
    ix=np.unique(np.round(r/r.max(),9),return_inverse=True)[1]; W=np.bincount(ix,w)
    out=[]
    for l in range(-20,21):
        g=w*R*np.exp(-1j*l*phi); c=(np.bincount(ix,g.real)+1j*np.bincount(ix,g.imag))/W; out.append((np.sum(W*abs(c)**2)/tot,l))
    print('   resid l:',[(l,f'{v:.1e}') for v,l in sorted(out)[::-1][:4]],'target',lt,flush=True)
