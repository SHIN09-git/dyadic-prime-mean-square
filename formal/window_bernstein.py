"""Emit exact positive Bernstein coefficients for the window proof (optional)."""
from fractions import Fraction as F
from math import comb
def add(p,q):
    return [(p[k] if k<len(p) else 0)+(q[k] if k<len(q) else 0) for k in range(max(len(p),len(q)))]
def scale(p,c):
    return [x*c for x in p]
def mul(p,q):
    a=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): a[i+j]+=x*y
    return a
R=F(6932,10000);l=F(6931,10000);d=F(20124,10000)
Y=[-F(19,10),3*R]
y2=mul(Y,Y);y4=mul(y2,y2);y6=mul(y4,y2)
P=add(scale(add(add([F(1)],scale(y2,-F(1,6))),add(scale(y4,F(1,120)),scale(y6,-F(1,5040)))),d),[-1,-R/l])
if __name__=='__main__':
    for k in range(7):
        b=sum(P[j]*F(comb(k,j),comb(6,j)) for j in range(k+1))
        assert b>0
        value=b*comb(6,k)
        print(f'{value.numerator}/{value.denominator}')
