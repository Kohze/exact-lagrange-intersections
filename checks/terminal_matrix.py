"""Exact tests of the two terminal basis construction, the arm correction and frame transport."""
from fractions import Fraction as F
import random,json
from pathlib import Path
from math import gcd
from armcuts import cv,cf,arm

def mm(x,y):
    a,b,c,d=x; e,f,g,h=y
    return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
def det(x):
    a,b,c,d=x
    return a*d-b*c
def inv(x):
    a,b,c,d=x
    return tuple(F(z,det(x)) for z in (d,-b,-c,a))
def act(x,z):
    a,b,c,d=x
    return (a*z+b)/(c*z+d)
def intmat(x):
    return all(F(t).denominator==1 for t in x)
def expansion(y):
    s=[]
    while y:
        z=1/y
        a=int(z)
        s.append(a)
        y=z-a
    return s
def wordof(m):
    a,b,c,d=m
    assert 0<c<d and 0<b<d
    u=expansion(F(b,d))
    if cv(u)!=m: u[-1]-=1; u.append(1)
    assert cv(u)==m
    return tuple(u)

def trial(rng):
    q=rng.randrange(2,500)
    while True:
        p=rng.randrange(1,q)
        if gcd(p,q)==1:break
    T=12+F(p,q)
    w=tuple(rng.randint(1,12) for _ in range(rng.randint(3,10)))
    z=F(5,12)
    W=cv(w)
    x=act(W,z)
    assert x==cf(w,z)
    for i in range(len(w)):
        s=cv(w[:i]); v=F(s[1],s[3])
        a=T-arm(w,i,z,T)
        c=T-1/(s[3]**2*abs(x-v))-(x-v)
        assert a*(T-x+v)==T*c
    lift=int(F(p,q)<x)
    B=(-q,p+lift*q,0,q)
    y0=act(B,x)
    if not 0<y0<1: return None
    y=y0+rng.choice([-1,1])*F(1,rng.randint(4,17)*W[3]**2)
    if not 0<y<1:return None
    ex=expansion(y); v=[]
    for a in ex:
        v.append(a)
        if cv(v)[3]>=W[3]:break
    V=cv(v)
    if not 0<V[2]<V[3]:return None
    zp=act(inv(V),y)
    C=mm(inv(V),mm(B,W))
    assert intmat(C) and abs(det(C))==q*q
    V2=mm(mm(B,W),inv(C))
    assert V2==V and wordof(V2)==tuple(v)
    # The condition on the primitive row suffices for both lifts.
    for ell in (0,1):
        for D in [C,(q,0,0,q),(1,0,0,q*q),(0,q*q,1,1)]:
            BV=mm(mm((-q,p+ell*q,0,q),W),inv(D))
            assert intmat(BV)==intmat(BV[:2])
            assert intmat(BV)==intmat(mm(mm((-q,p,0,q),W),inv(D)))
    tw=F(W[2],W[3]); tv=F(V[2],V[3])
    S=F(V[3],W[3]); a,b,c,d=inv(C)
    assert q*(tw*a+c)==S*tv and q*(tw*b+d)==S
    a,b,c,d=C
    f=zp*(c*z+d)-(a*z+b)
    assert abs(x+y-F(p,q)-lift)==abs(f)/(q*S*(1+tw*z)*(1+tv*zp)*W[3]**2)
    # Negative chart uses an extra first digit or merges the first pair.
    neg=mm((1,-1,0,1),cv(([1,w[0]-1]+list(w[1:])) if w[0]>1 else ([w[1]+1]+list(w[2:]))))
    assert neg==mm((-1,0,0,1),W)
    return int(lift),len(w),int(V[3]>20*W[3])

if __name__=="__main__":
    rng=random.Random(277308)
    rows=[trial(rng) for _ in range(12000)]
    valid=[r for r in rows if r]
    report={"description":"Exact terminal matrices, both lift conditions, scalar displacement identity and negative chart. Rational sample tails. No limit or spectral estimate is certified.","seed":277308,"complete_trials":len(valid),"upper_lift":sum(r[0] for r in valid),"arm_sites_in_complete_trials":sum(r[1] for r in valid),"large_overshoots":sum(r[2] for r in valid)}
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2))
    print(report)

