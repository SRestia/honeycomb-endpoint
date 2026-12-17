"""Exact small-width cross-check of Uniform Thm. 2.1 against honeycomb frontier transfer.
Field arithmetic in Q(exp(pi i/16)). Arb is used only to prove positivity in the physical embedding.
"""
import sympy as sp
from flint import arb, ctx
from frontier import automaton
from functools import cache
ctx.prec=180
K=sp.QQ.cyclotomic_field(32)
one=K.one
zero=K.zero
w=K.unit
I=w**8
assert I**2 == -one
rho=one/(w**2+w**30)

def real(x):
    ans=arb(0)
    for j,c in enumerate(reversed(x.to_list())):
        ans+=arb(str(c))*(arb.pi()*j/16).cos()
    return ans

def solve(A,cols):
    n=len(A)
    assert all(len(row)==n for row in A)
    M=[row+[col[i] for col in cols] for i,row in enumerate(A)]
    for i in range(n):
        j=next(j for j in range(i,n) if M[j][i])
        M[j],M[i]=M[i],M[j]
        v=one/M[i][i]
        M[i]=[v*x for x in M[i]]
        for j in range(n):
            if j==i or not M[j][i]:continue
            v=M[j][i]
            for k in range(i,len(M[j])):
                if M[i][k]:M[j][k]-=v*M[i][k]
    return [[M[i][j] for i in range(n)] for j in range(n,n+len(cols))]

def strip(h):
    pairs=automaton(h)
    n=len(pairs)
    A=[[one if i==j else zero for j in range(n)] for i in range(n)]
    b=[zero]*n
    index={s:i for i,s in enumerate(pairs)}
    for s,d in pairs.items():
        for (s1,k),cnt in d.items():
            i=index[s]
            if s1=='success': b[i]+=cnt*rho**k
            else: A[i][index[s1]]-=cnt*rho**k
    mass,v=solve(A,[b,[one]*n])
    assert all(real(x)>0 for x in v) # P v < v holds strictly
    return mass[0],n

# B(a,j) represents d^j/da^j cosh(a z) with a in units of pi/16.
def B(a,j=0,c=one):return [(a,j,c)]
def prod(A,Bs):
    out=[]
    for a,j,c in A:
        for b,k,d in Bs:
            out.extend(B(a+b,j+k,c*d/2))
            out.extend(B(a-b,j+k,(-1)**k*c*d/2))
    return out
@cache
def T(a,j):
    # d^j/da^j tan(a) at a*pi/16. Integrate sinh(a z)/sinh(pi z/2).
    if j==0:
        x=w**((2*a)%32)
        return -I*(x-one)/(x+one)
    return sum((int(sp.binomial(j-1,i))*T(a,i)*T(a,j-1-i) for i in range(j)), one if j==1 else zero)
def pair(A,F):
    if F is None:
        return sum((c*(T(a+2,j)-T(a-2,j))/2 for a,j,c in A),zero)
    return sum((c*T(a,j+1) for a,j,c in prod(A,F)),zero)
def eval2(A):
    return sum((c*(2*I)**j*(w**((2*a)%32)+(-1)**j*w**((-2*a)%32))/2 for a,j,c in A),zero)
def functional(h):
    D=B(2,0,2*one)+B(0,0,-one)
    assert eval2(D)==w**4+w**28-one
    M=[B(0,2*j) for j in range(h)]+[B(2,j) for j in range(h)]
    cols=M+[None]
    rows=[prod(D,A) for A in M+[B(1)]]+[prod(D,B(3))+B(1,0,-one)]
    def coeff(A):
        return [sum((c for a,j,c in A if j==0),zero)] + [pair(A,F) for F in cols]
    # A=D H. At 0, D(0)=1, and at -4 the factor D(-4) cancels.
    v,=solve([coeff(A) for A in rows],[[-4*eval2(A) for A in rows]])
    value=sum((x*y for x,y in zip(coeff(B(0)),v)),4*one)/2
    return value
if __name__=='__main__':
    for h in range(1,7):
        direct,n=strip(h)
        f=functional(h)
        assert direct==f
        print(h,n,real(f),'identical in Q(zeta_32)',flush=True)


