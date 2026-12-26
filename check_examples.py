"""Exact finite checks of the counterexample families.
Python 3.10 or later. All phases are in Q/Z. No numerical tolerance.
Run in the directory containing this file. The general proofs are in paper.pdf.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path
import json

def add(*u):
    return tuple(map(sum,zip(*u)))

def mul(c,u):
    return tuple(c*x for x in u)

def basis(n):
    return [tuple(int(i==j)for i in range(n))for j in range(n)]

def check_three(p,a,b,c,s,u):
    x,y,z,h,k,l=basis(6)
    def q(v):
        X,Y,Z,A,B,C=v
        return (Q(X*Y,p**(a+c))+Q(u*Y**2,p**(a+b+s))+
                Q(Y*Z,p**(a+b))+Q(A*X,p**c)+Q(B*Y,p**b)+Q(C*Z,p**a))%1
    def polar(v,w):return(q(add(v,w))-q(v)-q(w))%1
    U=x
    V=add(y,mul(-u*p**(c-b-s),x))
    W=add(z,mul(-p**(c-b),x))
    T=add(h,mul(-p**a,V),mul(u*p**(a-s),z))
    L=U,V,W,mul(-1,T)
    assert all(q(v)==0 for v in L)
    for i,v in enumerate(L):
        for j,w in enumerate(L):
            expected=Q(1,p**(a+c if i<2 else b)) if j==(i^1) else 0
            assert polar(v,w)==expected

def direct(g,p,a,b,c,s,u):
    """Compute the product of carry cocycles, not the closed indicator formula."""
    x,y,z=g
    if x*p**b%p**c:return None
    weight=Q(p**(b-a)*x,p**c)+Q(u*p**(b-a-s)*y,p**b)
    cy=cz=0
    for j in range(p**b):
        cy+=((j*y%p**b)+y)//p**b
        cz+=((j*z%p**a)+z)//p**a
    return (weight*cy+Q(y*cz,p**b))%1

def table(p,s,u):
    a,b,c=1,2,3
    counts=Counter()
    for g in product(range(p**c),range(p**b),range(p**a)):
        phase=direct(g,p,a,b,c,s,u)
        if phase is None:
            counts['zero']+=1
            continue
        x,y,z=g
        assert phase==(Q(y*(x//p+z),p)+Q(u*y*y,p**(1+s)))%1
        counts[str(phase)]+=1
    return dict(sorted(counts.items()))

def check_order(p,a,b,d,eps):
    # Brute force all inputs that can give a nonzero indicator in the
    # two repeated cyclic orders construction.
    t=d//2
    den=p**a
    highest=0
    for u,v,y,s in product(range(p**(a+t)),range(p**(a+t)),range(p**a),range(p**a)):
        z=(u*v*p**(d-t)+eps*u*s+y*s*p**t)%den
        highest=max(highest,den//gcd(den,z))
    return highest

def check_marked(p,r,h):
    P=p**r
    D=1-h*h
    assert gcd(D,p)==1
    x,y,hx,hy=basis(4)
    L=[y,add(x,mul(-h*P,y)),add(hy,mul(Q(h*P,2*D),x),mul(Q(-P**2,2*D),y)),
       add(hx,mul(h*P,hy),mul(Q(-P**2,2),x))]
    def q(v):
        a,b,c,d=v
        return Q(a*a,P**4)+Q(2*h*a*b,P**5)+Q(b*b,P**6)+Q(a*c,P**2)+Q(b*d,P**4)
    target=[Q(1,P**6),Q(D,P**4),Q(-1,4*P**2*D),Q(-1,4)]
    assert [q(v) for v in L]==target
    for i in range(4):
        for j in range(i):
            assert q(add(L[i],L[j]))==target[i]+target[j]

def main():
    count=0
    for p in (2,3,5,7):
        for a in range(1,6):
            for b in range(a+1,10):
                for c in range(b+1,13):
                    for s in range(min(a,b-a,c-b)+1):
                        for u in ([0] if s==0 else [1,p+1,2*p-1]):
                            check_three(p,a,b,c,s,u)
                            count+=1
    ex={p:{'s0':table(p,0,0),'s1':table(p,1,1)} for p in (2,3,5)}
    assert ex[2]['s1']=={'zero':32,'0':16,'1/4':8,'3/4':8}
    assert ex[2]['s0']=={'zero':32,'0':24,'1/2':8}
    marked=0
    for p in (2,3,5,7):
        for r in (5,6,7):
            h0,h1={2:(2,10),3:(3,12)}.get(p,(2,p+2))
            for h in (h0,h1):
                check_marked(p,r,h)
                marked+=1
    repeated={p:[check_order(p,2,4,2,eps)for eps in (0,1)]for p in (2,3)}
    assert all(pair==[p,p**2]for p,pair in repeated.items())
    out={'three_order_hyperbolic_bases':count,'small_cocycle_examples':ex,
         'two_repeated_orders_maxima':repeated,'marked_bases':marked}
    Path('examples-check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print('Verified',count,'hyperbolic bases,',marked,'orthogonal bases and all sample indicators.')
if __name__=='__main__':main()
