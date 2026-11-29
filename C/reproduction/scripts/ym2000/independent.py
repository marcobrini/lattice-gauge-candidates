"""Independent complex 2x2 Wilson engine; imports no earlier research engine.
Floating checks only. Right-exponential coordinates, quaternion unit sphere metric.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import numpy.linalg as la
import json, sys, hashlib
from pathlib import Path
I=np.eye(2,dtype=complex)
E=-1j*np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def adj(A): return A.conj().swapaxes(-1,-2)
def mat(q): return q[...,0,None,None]*I+np.einsum('...a,aij->...ij',q[...,1:],E)
def exp(x):
    t=la.norm(x,axis=-1)
    return np.cos(t)[...,None,None]*I+np.sinc(t/np.pi)[...,None,None]*np.einsum('...a,aij->...ij',x,E)
def geometry(L,d):
    sites=list(np.ndindex(*(L,)*d)); N=L**d
    def shift(x,mu):
        y=list(x); y[mu]=(y[mu]+1)%L; return tuple(y)
    index={x:k for k,x in enumerate(sites)}
    ps=[]
    for mu in range(d):
        for nu in range(mu+1,d):
            for x in sites:
                ps.append([mu*N+index[x],nu*N+index[shift(x,mu)],mu*N+index[shift(x,nu)],nu*N+index[x]])
    nb=np.array([[index[shift(x,mu)] for x in sites] for mu in range(d)])
    return np.array(ps),nb
class Engine:
    def __init__(self,L,d):
        self.L=L; self.d=d; self.N=L**d; self.ps,self.nb=geometry(L,d); self.M=d*self.N
    def value_grad(self,U):
        F=U[self.ps].copy(); F[:,2:]=adj(F[:,2:])
        pre=[np.broadcast_to(I,(len(F),2,2))]
        for k in range(4): pre.append(pre[-1]@F[:,k])
        suf=[None]*5; suf[4]=pre[0]
        for k in range(3,-1,-1): suf[k]=F[:,k]@suf[k+1]
        g=np.zeros((self.M,3))
        for k in range(4):
            for a in range(3):
                ins=F[:,k]@E[a] if k<2 else -E[a]@F[:,k]
                v=-np.trace(pre[k]@ins@suf[k+1],axis1=-2,axis2=-1).real/2
                np.add.at(g[:,a],self.ps[:,k],v)
        p=np.trace(pre[4],axis1=-2,axis2=-1).real/2
        return float(np.sum(1-p)),g,float(np.max(np.arccos(np.clip(p,-1,1))))
    def gauge(self,U):
        D=np.zeros((3*self.M,3*self.N))
        for l in range(self.M):
            mu,s=divmod(l,self.N)
            B=adj(U[l])@E@U[l]
            R=-np.einsum('aij,bji->ab',E,B).real/2
            D[3*l:3*l+3,3*s:3*s+3]=R
            t=self.nb[mu,s]; D[3*l:3*l+3,3*t:3*t+3]-=np.eye(3)
        return D
    def hess(self,U,h=2e-5):
        H=np.empty((3*self.M,3*self.M)); x=np.zeros((self.M,3))
        for j in range(3*self.M):
            x.ravel()[j]=h
            H[:,j]=(self.value_grad(U@exp(x))[1]-self.value_grad(U@exp(-x))[1]).ravel()/(2*h)
            x.ravel()[j]=0
        return (H+H.T)/2

def run(path):
    q=np.load(path); d=q.shape[0]; L=q.shape[1]; q=q.reshape(-1,4); q=q/la.norm(q,axis=1)[:,None]
    U=mat(q); eng=Engine(L,d); W,g,theta=eng.value_grad(U); D=eng.gauge(U)
    sv=la.svd(D,compute_uv=False); Q=la.svd(D,full_matrices=True)[0][:,D.shape[1]:]; H=eng.hess(U); A=Q.T@H@Q; lam=la.eigvalsh(A)
    step=Q@la.solve(A,-Q.T@g.ravel()); V=U@exp(step.reshape(-1,3))
    W1,g1,t1=eng.value_grad(V)
    # Controlled perturbation: Newton must recover, rather than merely reporting the seed.
    rng=np.random.default_rng(2052); y=rng.normal(size=Q.shape[1]); y*=1e-5/la.norm(y)
    V=U@exp((Q@y).reshape(-1,3)); hist=[]
    for k in range(3):
        _,gg,_=eng.value_grad(V); hist.append(float(la.norm(gg)))
        # A frozen seed Hessian suffices for the very small perturbation.
        dx=Q@la.solve(A,-Q.T@gg.ravel()); V=V@exp(dx.reshape(-1,3))
    _,gg,tt=eng.value_grad(V); hist.append(float(la.norm(gg)))
    # Actual 4D embedding, independently enumerated, with unit fourth links.
    q3=q.reshape((d,)+(L,)*d+(4,)); q4=np.zeros((4,L,L,L,L,4));q4[...,0]=1
    for mu in range(3): q4[mu]=np.repeat(q3[mu][...,None,:],L,axis=3)
    e4=Engine(L,4); W4,g4,t4=e4.value_grad(mat(q4.reshape(-1,4)))
    out=dict(file=path,sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),L=L,W=W,gradient_norm=float(la.norm(g)),maxangle=theta,abelian_radius=2*np.pi/L**2,angle_ratio=theta*L**2/(2*np.pi),gauge_sigma_min=float(sv[-1]),slice_dim=Q.shape[1],index=int(sum(lam<0)),slice_absmin=float(min(abs(lam))),hessian_gauge_residual=float(la.norm(H@D,2)),newton_step=float(la.norm(step)),newton_gradient=float(la.norm(g1)),perturbed_newton_residuals=hist,embedding4=dict(W=W4,gradient_norm=float(la.norm(g4)),maxangle=t4),unitarity_error=float(np.max(abs(adj(U)@U-I))))
    assert la.norm(g)<1e-12 and theta<2*np.pi/L**2 and sv[-1]>.5
    assert hist[0]>1e-6 and hist[-1]<1e-11
    assert abs(W4-L*W)<1e-10 and la.norm(g4)<1e-11
    return out
if __name__=='__main__':
    result=[run(p) for p in sys.argv[1:]]
    Path('verification/ym2000/independent.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
