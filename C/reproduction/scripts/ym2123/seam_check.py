"""Independent numerical falsifier, not an interval certificate.

No predecessor imports or writes. Exact L=3 controls use Fraction.
"""
import json
from fractions import Fraction as F
import numpy as np

exact = {}
for name, weights in [('PA', {1:2,4:5,7:2}), ('AA', {2:4,5:4,8:1})]:
    values = [sum(F(m*s, s+t) for s,m in weights.items())/9 for t in (0,3,6)]
    assert values == ([F(1), F(37,70), F(34,91)] if name=='PA' else [F(1), F(59,110), F(29,77)])
    assert sum(m for m,v in zip((1,4,4),values) if v>F(1,2)) == 5
    exact[name] = list(map(str, values))

# Periodic midpoint quadrature of the analytically integrated q1 variable.
q = (np.arange(65536)+.5)*2*np.pi/65536
a = 2-2*np.cos(q)
def kinf(t):
    return float(np.mean(1-t/np.sqrt((a+t)*(a+t+4))))
lo,hi=0.1,4.
for _ in range(50):
    mid=(lo+hi)/2
    if kinf(mid)>.5: lo=mid
    else: hi=mid
tstar=(lo+hi)/2
# Smooth endpoint substitution q=qmax*sin(u) for the area integral.
u=(np.arange(65536)+.5)*np.pi/2/65536
qmax=2*np.arcsin(np.sqrt(tstar)/2)
q2=qmax*np.sin(u)
rem=np.maximum(0,tstar-(2-2*np.cos(q2)))
c=float(np.mean(2*np.arcsin(np.sqrt(rem)/2)/np.pi*qmax*np.cos(u))/2)
assert 3.39<tstar<3.41 and .36<c<.38

rows=[]
for L in (3,4,8,16,32,64):
    per=2-2*np.cos(2*np.pi*np.arange(L)/L)
    anti=2-2*np.cos(2*np.pi*(np.arange(L)+.5)/L)
    ts=(per[:,None]+per).ravel()
    sectors={}
    for name,b0,b1 in [('PA',per,anti),('AA',anti,anti)]:
        ss=(b0[:,None]+b1).ravel()
        def kl(t): return float(np.mean(ss/(ss+t)))
        lower,upper=0.,8.
        for _ in range(48):
            mid=(lower+upper)/2
            if kl(mid)>.5: lower=mid
            else: upper=mid
        threshold=(lower+upper)/2
        # Count directly from K, not by rounding a fitted threshold.
        vals=np.array([kl(float(t)) for t in ts])
        count=int(np.sum(vals>.5))
        assert np.all(np.abs(vals-.5)>1e-10)
        assert count==int(np.sum(ts<threshold))
        sectors[name]={'count':count,'threshold':threshold,
                       'threshold_error_times_L':abs(threshold-tstar)*L,
                       'minimum_threshold_margin':float(np.min(abs(vals-.5)))}
    index=2*sectors['PA']['count']+sectors['AA']['count']
    rows.append({'L':L,'index':index,'error_over_L':(index-3*c*L*L)/L,'sectors':sectors})
assert rows[0]['index']==15 and rows[1]['index']==15
print(json.dumps({'status':'PASS','scope':'exact L3 controls and floating falsifiers only',
                  'exact':exact,'t_star':tstar,'c':c,'three_c':3*c,'rows':rows},indent=2))
