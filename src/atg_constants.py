"""Rational interval checks for X. An, Erdos-366.tex lines 221-287."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from math import prod
import json
import platform
import time


class Range:
    def __init__(self,x,y=None):
        self.lo,self.hi = (x.lo,x.hi) if isinstance(x,Range) else (Q(x),Q(x if y is None else y))
        assert self.lo<=self.hi
    def __add__(self,t):
        t = Range(t)
        return Range(self.lo+t.lo,self.hi+t.hi)
    __radd__=__add__
    def __neg__(self):
        return Range(-self.hi,-self.lo)
    def __sub__(self,t):
        return self+-Range(t)
    def __rsub__(self,t):
        return -self+t
    def __mul__(self,t):
        t = Range(t)
        v=[x*y for x in (self.lo,self.hi) for y in (t.lo,t.hi)]
        return Range(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,t):
        t = Range(t)
        assert t.lo>0
        return self*Range(1/t.hi,1/t.lo)
    def out(self):
        scale=10**12
        return [self.lo*scale//1,-((-self.hi*scale)//1)]


def reduced(x):
    assert 1<=x<=2
    u=(x-1)/(x+1)
    y=2*sum(u**k/k for k in range(1,42,2))
    tail=2*u**43/(43*(1-u*u))
    scale=10**20
    return Range(Q(y*scale//1,scale),Q((y+tail)*scale//1+1,scale))


@lru_cache(None)
def log(x):
    x=Q(x)
    assert x>0
    j=0
    while x<1:
        x*=2
        j-=1
    while x>2:
        x/=2
        j+=1
    return reduced(x)+j*reduced(Q(2))


def atan_inv(q):
    x=Q(1,q)
    lo=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(14))
    return Range(lo,lo+x**29/29)


def run():
    start=time.perf_counter()
    a,b,L=map(Q,['1.38','3.35','4.64'])
    l,m,n=1/L,1/b,1/a
    R=1-l+n-m
    lam=(n-m)/R
    S=[log(2)/2+(2*j-1)*log(3)/4 for j in (0,1)]

    def g(w,j):
        h=Q(2,3)
        cuts=sorted({1,a,b,L}|{x for x in [1/w,h/w,(2-h)/w] if 1<x<L})
        value=-w*S[j]
        for x,y in zip(cuts,cuts[1:]):
            t=(x+y)/2
            lines=[(w,0),(0,h),(-w,2)] if a<t<b else [(w/2,0),(-w/2,1)]
            A,B=min(lines,key=lambda v:v[0]*t+v[1])
            value+=A*log(y/x)+B*(Q(1,x)-Q(1,y))
        return value/R

    g0,g1=g(Q('.423'),0),g(Q('.278'),1)
    s=Q('1.17183')
    assert (3*(g0+g1)).lo>s and g0.hi<Q('.274') and g1.hi<Q('.118')
    pi=16*atan_inv(5)-4*atan_inv(239)
    assert pi.lo>Q('3.14159265358979') and pi.hi<Q('3.14159265358980')
    N=2000
    gamma=sum(Q(1,i) for i in range(1,N+1))-log(N)-Range(Q(1,2*N+2),Q(1,2*N))
    G=gamma+Range(log(Q('6.28318530717958')).lo,log(Q('6.28318530717960')).hi)
    def F(x):
        return x*log(x) if x else 0
    def A(x,y):
        return (F(y)-F(x)-F(y-x)-(y-x)*G)/2
    C=A(l,1)+A(m,n)+A(l,n)+A(m,1)-A(l,m)-A(n,1)
    D,V=0,0
    for x,y in ((l,Q(1)),(m,n)):
        for z,t in ((l,Q(1)),(m,n)):
            D+=(F(y+t)-F(x+t)-F(y+z)+F(x+z))/4
            for p,q in [(2,2),(3,3),(2,4)]:
                V+=log(p)*max(0,min(y,t/q)-max(x,z/q))
    phi=(C+D+V)/(2*R)
    assert phi.hi<Q('-.3289')
    B=6/R
    E=24/R*(n/2-m)
    T=24/R*(Q(1,4)-l)
    J=24/R*(Q(1,3)-l-(m-n/3)/2)
    d3=max(24*lam-J,23*lam+3*(Q('1.5')*Q('.274')+Q('.5')*Q('.118'))-Q('1.5')-3*J/4)
    w=Q('.207')
    def M(c):
        penalty=w*log(L*w/c)+c/L-w if L*w>c else 0
        return 24/R*(w*(log(a*L/b)/2-S[0])-penalty)
    P=24*w*log(L/4)/R
    Z=12*w*log(b/(2*a))/R
    d2=[24*lam-B-E-T-M(Q(3,4)),3*s+12*lam-B-E/2-T-M(1),
        6*s-B-T-M(1)+P-Z, Range(4*s-3*(B+T)/4)]
    assert all(x.hi<Q(t) for x,t in zip(d2,['.625','.434','.569','.458']))
    assert d3<Q('6.678')
    r=Q(2000,64*2**90)
    assert r<Q(1,680**9) and r+Q(12,680)<Q('.018')
    bound=(Q('6.626')*log(2)+Q('12.678')*log(3)+Q('.018')-24*Q('.3289'))/((s-1)*log(2))
    assert bound.hi<Q('89.38')
    data=dict(scale=10**12,g0=g0.out(),g1=g1.out(),phi=phi.out(),d2=[v.out() for v in d2],
              d3=Range(d3).out(),log2_bound=bound.out(),python=platform.python_version(),
              seconds=time.perf_counter()-start)
    print(data)
    Path('results/atg_constants.json').write_text(json.dumps(data,indent=2))


if __name__=='__main__':
    run()
