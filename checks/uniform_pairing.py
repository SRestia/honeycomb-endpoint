"""Section 4 cross-check using homogeneous physical T, a confluent Pfaffian and a
separate label sum. Field Q(zeta_16). No integer or complex rounding.
"""
import sympy as sp
from flint import fmpq_mat, fmpq
from itertools import product
from math import factorial,comb
from functools import cache
import sys
if not __debug__:raise RuntimeError("Assertions required")
K=sp.QQ.cyclotomic_field(16)
z=K.unit
one,zero=K.one,K.zero
s=z**2
kappa=one/(z+z**15)
ii=s**2
C=2*one-s-s**7
sinb2=one-C/4
assert C==4*((z**3+z**13)/2)**2

def physical(n,angles=None):
    # single row diagonalization in the spin-zero sector.
    B=[p for p in product((-1,0,1),repeat=n) if sum(p)==0]
    e=B.index((0,)*n)
    a=kappa;d=a*a
    if angles is None:angles=[1]*n
    assert len(angles)==n and set(angles)<={1,2}
    @cache
    def local(g,p,h,q,angle):
        # outgoing auxiliary, outgoing site, incoming auxiliary, incoming site
        if g+p!=h+q:return zero
        aa,hh,cc,dd=(a,d,d,zero) if angle==1 else (d,a,zero,d)
        if abs(g+p)==2:return cc
        if g+p:
            return d if g==h else aa
        if g==h==0:return one
        if g==0:return hh*s**(h%8)
        if h==0:return hh*s**((-g)%8)
        return cc+dd*s**((-2*g)%8) if g==-h else dd
    def transfer(p,q):
        val=zero
        for seam in (-1,0,1):
            out=seam
            coeff=ii**(seam%4)
            for x,y,angle in zip(p,q,angles):
                h=out+x-y
                if abs(h)>1:break
                coeff*=local(out,x,h,y,angle)
                if not coeff:break
                out=h
            else:val+=coeff
        return val
    T=[[transfer(p,q) for q in B] for p in B]
    # regular representation of Q(zeta16) on the eight powers 1,...,z^7.
    @cache
    def block(x):
        u=list(reversed(x.to_list()))
        u=[fmpq(str(r)) for r in u]+[fmpq(0)]*(8-len(u))
        return [[u[(i-j)%8]*(1 if i>=j else -1) for j in range(8)] for i in range(8)]
    A=fmpq_mat(len(B)*8,len(B)*8)
    for i in range(len(B)):
        for j in range(len(B)):
            c=(one if i==j else zero)-(T[i][j] if i!=e else zero)
            if not c:continue
            for r,row in enumerate(block(c)):
                for l,v in enumerate(row):
                    if v:A[8*i+r,8*j+l]=v
    b=fmpq_mat(len(B)*8,1);b[8*e,0]=1
    sol=A.solve(b)
    w=[sum((K.convert(sp.Rational(str(sol[8*j+l,0])))*z**l for l in range(8)),zero) for j in range(len(B))]
    assert w[e]==one
    for i,row in enumerate(T):
        assert sum((v*x for v,x in zip(row,w) if v),zero)==w[i]
    print('T eigenvector',n,len(B),flush=True)
    return B,w

def pf(A):
    if not A:return one
    out=zero
    for j in range(1,len(A)):
        if not A[0][j]:continue
        idx=[i for i in range(1,len(A)) if i!=j]
        out+=(-1)**(j+1)*A[0][j]*pf([[A[x][y] for y in idx] for x in idx])
    return out
def denominator(n):
    # h(x) = -sin(2x)/(cos(2x)+sqrt(2)/2)
    h=[]
    for j in range(2*n):
        val=-(2*ii)**j/factorial(j)/ii if j%2 else zero
        val-=sum(((2*ii)**k/factorial(k)*h[j-k] for k in range(2,j+1,2)),zero)
        h.append(val/(2*sinb2))
    A=[[(-1)**i*comb(i+j,i)*h[i+j] for j in range(n)] for i in range(n)]
    if n%2:
        for i in range(n):A[i].append(one if i==0 else zero)
        A.append([-one]+[zero]*n)
    c=(-2)**(n//2)*one if n%2 else one*2**(n//2)/(s+s**7)
    f=c*(-sinb2)**(n*(n-1)//2)*pf(A)
    assert f
    return 2*f*f

def labels(n,m):
    # Symmetric, distinct slopes within each group.
    def slope(h):return [a for a in range(-(h//2),h//2+1) if h%2 or a]
    u=slope(m)+slope(n-m)
    D=(n-1)*sum(map(abs,u))
    wanted=min(m,n)
    words=[p for p in product((-1,0,1),repeat=n) if sum(p[:m])==sum(p[m:]) and sum(p[:m])>=0]
    def evaluate(X):
        @cache
        def sin2(d,k):
            x=X**d*s**(k%8)
            return (2*one-x-one/x)/4
        @cache
        def H(same,d,k):
            return one/(C/4-sin2(d,k)) if same else one-sin2(d,k)
        @cache
        def pair(same,d,a,b):
            if a<b:return pair(same,-d,b,a)
            t=one
            if same:t=(sin2(d,0)-one/2)*(sin2(d,0)-sinb2)
            if a==b:return t*H(same,d,0) if not a else t
            return t*H(same,d,-1)*(H(same,d,-2) if a-b==2 else one)
        ans=[zero]*(1+wanted)
        for p in words:
            val=2**p.count(0)*C**((n-p.count(0))//2)
            for i in range(n):
                for j in range(i):
                    val*=pair((j<m)==(i<m),u[i]-u[j],p[j],p[i])
            ans[sum(p[:m])]+=val
        return ans
    # Opposite slopes permute each color, so each coefficient has degree <=D in X+X^-1.
    # Evaluate at the homogeneous point X=1 using integer samples of X off the poles.
    nodes=range(2,D+3)
    arg=lambda x:x*one+one/x
    ans=[zero]*(1+wanted)
    for x in nodes:
        scale=one
        for a in nodes:
            if a!=x:scale*= (2*one-arg(a))/(arg(x)-arg(a))
        ans=[v+scale*y for v,y in zip(ans,evaluate(x*one))]
    return ans
if __name__=='__main__':
    for n in range(1,1+(int(sys.argv[1]) if len(sys.argv)>1 else 4)):
        B,w=physical(n)
        d=denominator(n)
        for m in range(n//2+1):
            G=labels(n,m)
            for h in range(-m,m+1):
                val=sum((x*x for p,x in zip(B,w) if sum(p[:m])==h),zero)*ii**(h%4)*d
                assert val==G[abs(h)],(n,m,h,val,G[abs(h)])
            print('homogeneous contraction',n,m,'OK',flush=True)

