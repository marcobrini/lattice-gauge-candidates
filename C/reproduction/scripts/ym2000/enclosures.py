"""Independent interval action/plaquette-angle enclosure (no predecessor import)."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json
from pathlib import Path
import numpy as np
from mpmath import iv
iv.prec=160
def mul(a,b):
    return [a[0]*b[0]-sum(a[i]*b[i] for i in range(1,4)),
            a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]+a[2]*b[0]+a[3]*b[1]-a[1]*b[3],
            a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1]]
def dag(a):return [a[0],-a[1],-a[2],-a[3]]
def up(x):return float(np.nextafter(float(x.b),np.inf))
def low(x):return float(np.nextafter(float(x.a),-np.inf))
def run(path):
    raw=np.load(path);d=raw.shape[0];L=raw.shape[1]; links={}
    for mu in range(d):
        for x in np.ndindex(*(L,)*d):
            q=[iv.mpf(float(v)) for v in raw[(mu,)+x]];norm=iv.sqrt(sum(v*v for v in q));links[mu,x]=[v/norm for v in q]
    def shift(x,mu):y=list(x);y[mu]=(y[mu]+1)%L;return tuple(y)
    W=iv.mpf(0); amin=1.;amax=0.
    for mu in range(d):
        for nu in range(mu+1,d):
            for x in np.ndindex(*(L,)*d):
                p=mul(mul(mul(links[mu,x],links[nu,shift(x,mu)]),dag(links[mu,shift(x,nu)])),dag(links[nu,x]))
                W+=1-p[0]; amin=min(amin,low(p[0]));amax=max(amax,up(p[0]))
    # arccos(a)=2 atan(sqrt((1-a)/(1+a))) for -1<a<=1;
    # mpmath iv lacks acos, so use atan2 on the unit-circle pair.
    a=iv.mpf(amin); theta=iv.atan2(iv.sqrt(1-a*a),a)
    angle0=up(theta); angle_star=angle0+4.00001e-10
    # ||g||<1e-14, ||H||<=17 in our radius, displacement<1.000001e-10.
    r=iv.mpf('1.000001e-10'); e=iv.mpf('1e-14')*r+iv.mpf(17)*r*r/2
    return dict(file=path,action_at_seed=[low(W),up(W)],action_at_critical=[low(W-e),up(W+e)],angle_at_seed_upper=angle0,angle_at_critical_upper=float(np.nextafter(angle_star,np.inf)),radius_X_upper='1.000001e-10')
r=[run(p) for p in sys.argv[1:]];Path('verification/ym2000/enclosures.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
