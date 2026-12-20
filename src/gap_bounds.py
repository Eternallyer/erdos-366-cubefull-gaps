"""Run from the project root with Python 3.12, without -O."""
from fractions import Fraction as Q
from math import isqrt
import json
from pathlib import Path
from atg_constants import Range,log

def root(x):
    x=Range(x)
    scale=10**24
    lo=isqrt(x.lo*scale**2//1)
    hi=isqrt(x.hi*scale**2//1)+1
    return Range(Q(lo,scale),Q(hi,scale))

def verify():
    assert __debug__
    rA=3-root(40-72*root(Q(3,11)))
    rB=5-root(Q(140,11))
    assert rA.lo>rB.hi and rB.lo>Q('1.4') and rA.hi<2
    assert (Range(22)/rA).hi<Q('15.162')
    assert (Range(22)/rB).hi<Q('15.359')
    assert (Range(46)/rB).hi<Q('32.113')
    assert (2**42)**5*5**77 < (2**79-5)**5
    assert (2**41)**5*7**77 < (2**85-4)**5
    for x,y in zip((Q(1),Q(-1),Q(23,27),Q(-5,27)),(0,Q(125,4),Q(125,27),Q(-512,27))):
        assert (1-x*x)*(460+1944*x-2916*x*x)==0
        assert 271*x-28-972*(2*x*x-1)+729*(4*x**3-3*x)==-64*y
    m2=sum(Q(a,4**j)**2 for j,a in enumerate((1,36,270,972,729)))
    assert m2>16**2 and Q('1.259922')**3>2
    h=log(m2)/2+24*log(Q('2.259922'))
    data={}
    for name,r,s,phi,b2,b3,cap in [
        ('A',rA,'1.3398756','.15498','-.246','7.808',164),
        ('B',rB,'1.3612585','.14555','-.194','8.301',155)]:
        const=(h+48*Q(phi)+Q(b2)*log(2)+Q(b3)*log(3))/((Q(s)-1)*log(2))
        assert const.hi<cap
        high={}
        for t in (15,18,36):
            cost=Q(max(12-t,0)+max(36-t,0),t)
            factor=1-Range(cost)/r
            val=Range(cap)/factor
            high[t]=-((-val.hi)//1)
        data[name]=dict(rho=r.out(),exponent=(Range(22)/r).out(),
                        radical_constant=const.out(),full_gap_cutoff_bits=high)
    print(json.dumps(dict(scale=10**12,profiles=data),indent=2))

if __name__=='__main__':
    verify()
