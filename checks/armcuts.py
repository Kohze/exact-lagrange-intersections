"""Exact finite checks of moving incoming value and end cuts. Not a limit test."""
from fractions import Fraction as F
from collections import Counter
import bisect, json
from pathlib import Path
from math import gcd
from time import perf_counter

def digit(a,x):
    return 1/(a+x)

def cf(w,z=F(0)):
    for a in reversed(w): z=digit(a,z)
    return z

def cv(w):
    a,b,c,d=1,0,0,1
    for j in w: a,b,c,d=b,a+b*j,d,c+d*j
    return a,b,c,d

def arm(w,i,t0,T):
    x=cf(w[i+1:],t0)
    return w[i]+x+cf(w[:i][::-1],1/(T-cf(w,t0)))

def mask(w,T):
    # In full tail coordinates every site is a single half-line constraint.
    # Record endpoint extrema, and verify the site orientation independently.
    allowed=True
    allright=True
    for i,a in enumerate(w):
        if a+2 <= T: continue
        p,q=arm(w,i,F(0),T),arm(w,i,F(1),T)
        sign=(-1)**(len(w)-1-i)
        assert sign*(q-p)>0
        allowed &= min(p,q)<=T
        allright &= max(p,q)<=T
        if not allowed: return False,False
    return allowed,allright

def check(T,Q):
    # group surviving prefixes by most recent safe cut
    leaves=[]; stats=Counter()
    def descend(w,q0,q,last):
        if w and w[-1]>=int(T)-1 or (w and max(w)>=int(T)-1):
            good,safe=mask(w,T)
            if not good:
                stats['rejected']+=1
                return
        else: safe=True
        if safe: last=q
        if q>=Q:
            m,p,r,d=cv(w)
            assert q==d and abs(m*d-p*r)==1 and gcd(p,d)==1
            if len(w)>1 and max(w)>=int(T)-1 and len(leaves)%97==0:
                for i in range(len(w)):
                    a,b=arm(w,i,F(0),T),arm(w,i,F(1),T)
                    z=arm(w,i,F(5,12),T)
                    assert min(a,b)<z<max(a,b)
                stats["interior_tests"]+=1
            leaves.append((F(p,q),last,q))
            stats['leaves']+=1
            stats['unsafe_last']+=int(not safe)
            return
        for a in range(1,int(T)+1): descend(w+(a,),q,q*a+q0,last)
    descend((),0,1,1)
    leaves.sort()
    points=[p for p,_,_ in leaves]
    gap=F(3,Q*Q)
    for p,last,q in leaves:
        for lift in [0,1]:
            c=T-int(T)+lift-p
            i=bisect.bisect_left(points,c-gap)
            k=bisect.bisect_right(points,c+gap)
            for _,last2,q2 in leaves[i:k]:
                stats['pairs']+=1
                for a in (1,2,4,8,16):
                    stats['both_safe_after_Q_over_'+str(a)]+=int(a*min(last,last2)>=Q)
    return dict(stats)

if __name__=="__main__":
    start=perf_counter()
    report={'note':'Exact rational finite tree checks only. The last safe cut is the latest prefix passing all arm tests for every right tail. Pairs are ordered and include the two possible lifts. No asymptotic inference.'}
    for theta in [F(470832,1136689),F(1,3)]:
        T=12+theta
        for Q in (8,16,32,64,128):
            name=str(T)+' Q='+str(Q)
            report[name]=check(T,Q)
            print(name,report[name],round(perf_counter()-start,1),flush=True)
            Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2))

