"""Exact certificate for Uniform (5.9), stdlib only.
Run with a standard Python 3 interpreter (assertions must be enabled).
All polynomials have ascending lists of integer coefficients. No data files.
"""
if not __debug__:
    raise RuntimeError("Run without the -O optimization switch")
from math import comb
from fractions import Fraction as F
from itertools import combinations

W=(1,1,-1,1,2)
H=(4,5,0,4,9)
U=(6,1,5,-3,-1)
def trim(a):
    while a and not a[-1]:a.pop()
    return a
def mul(a,b):
    if not a or not b:return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:out[i+j]+=x*y
    return trim(out)
def sub(a,b,scale=-1):
    a=a+[0]*max(0,len(b)-len(a))
    for j,x in enumerate(b): a[j]+=scale*x
    return trim(a)
def shift(a,n):
    if n>=0:return [0]*n+a
    assert all(x==0 for x in a[:-n])
    return a[-n:]
def divide(a,b):
    q=[0]*max(0,len(a)-len(b)+1)
    for j in range(len(q)-1,-1,-1):
        q[j]=a[-1]//b[-1] if len(a)==j+len(b) else 0
        a=sub(a,[0]*j+b,-q[j])
    assert not a
    return q
def newton(values):
    out=[]
    basis=[1]
    from math import factorial
    for j in range(len(values)):
        term=values[0]/factorial(j)
        assert term.denominator==1
        out=sub(out,basis,term.numerator)
        values=[b-a for a,b in zip(values,values[1:])]
        basis=mul(basis,[-(2+j),1])
    return out
def raw(z,c):
    h=[2,-1,1,-2*c,2*c,-2*c,1,-1]
    def H_(a,e,x=z):
        return sum(h[j]*x**((a+j)%8) for j in range(8))/(x**8-1)+F(1-e,2)*h[-a%8]
    hs=H_(0,0)
    A=[H_(2,1),H_(2,-1)+H_(3,-1),1,-1]
    b=[[2],[2,3]]
    d=((z-1)*(z*z-z+1)*(z*z+z+1)**2 if c==1 else (z+1)*(z*z-z+1)**3)
    def base(i,j):
        s=(j>i)-(j<i)
        P=sum(H_(a-y,s) for a in b[i] for y in b[j]) if max(i,j)<2 else (s if min(i,j)>=2 else 0)
        return P
    B=[H_(2,1,1/z),H_(2,-1,1/z)+H_(3,-1,1/z),1,-1]
    X=[[base(i,j)+A[i]*B[j]/hs+((j>i)-(j<i))*(1-2*c)*({i,j}=={1,3}) for j in range(4)] for i in range(4)]
    for i in range(4):
        X[i].append(X[i][1]+X[i][3]+(i==3)-(i==1))
    X.append([X[1][i]+X[3][i]-(i==3)+(i==1) for i in range(4)]+[X[1][1]+X[1][3]+X[3][1]+X[3][3]])
    return [[d*y for y in row] for row in X]
def v(a,z):
    t=0
    for x in reversed(a):t=t*z+x
    return t
def lift(a):return trim([x if j%12==0 else 0 for x in a for j in range(12)])
def plusone(a):
    return trim([sum(x*comb(i,k) for i,x in enumerate(a) if i>=k) for k in range(len(a))])
def determinant(A):
    dp={():[1]}
    for k in range(1,len(A)+1):
        for s in combinations(range(len(A)),k):
            expr=[]
            for t,j in enumerate(s):
                expr=sub(expr,mul(A[k-1][j],dp[s[:t]+s[t+1:]]),(-1)**(t+k-1))
            dp[s]=expr
        yield dp[tuple(range(k))]
for c in (1,-1):
    # After common denominator (z^8-1) ((z^8-1)+sum h_j z^j)
    # every entry of d F has numerator degree <=23.
    vals=[raw(F(j),c) for j in range(2,26)]
    D=[[newton([X[i][j] for X in vals[:8]]) for j in range(5)] for i in range(5)]
    assert all(v(D[i][j],z)==X[i][j] for z,X in enumerate(vals,2) for i in range(5) for j in range(5))
    d=mul([-1,1],mul([1,-1,1],mul([1,1,1],[1,1,1]))) if c==1 else mul([1,1],mul([1,-1,1],mul([1,-1,1],[1,-1,1])))
    E=[1]+[0]*5+[1]
    G=E if c==-1 else [1]
    N=mul(lift(d),G)
    p1=shift(mul(divide(N,lift([1,-1,1])),lift([-1,1])),6)
    p2=mul(divide(N,E),[-1]+E[1:])
    p3=mul(divide(N,[-1]+E[1:]),E) if c==1 else []
    P=[]
    for i in range(5):
        row=[]
        for j in range(5):
            sym=sub(shift(lift(D[i][j]),U[i]-U[j]),shift(lift(D[j][i]),U[j]-U[i]),1)
            poly=sub([],mul(G,sym),300)
            poly=sub(poly,p1,-22*c*H[i]*H[j])
            poly=sub(poly,p2,-900*c*(i==4)*(j==4))
            poly=sub(poly,p3,-75*W[i]*W[j])
            row.append(plusone(poly))
        P.append(row)
    degree=84 if c==1 else 90
    assert len(N)==degree+1 and N[-1]==1
    for i in range(5):
        for j in range(5):
            assert P[i][j]==P[j][i] and len(P[i][j])<=degree+1
            coeff=P[i][j]+[0]*(degree+1-len(P[i][j]))
            if c==1:
                assert coeff[0]==300*7*W[i]*W[j]  # N Y(1) before centering cancellation
                assert coeff[1]==42*coeff[0]
                assert v(D[i][j],1)==8*W[i]*W[j]
            else:
                assert coeff[0]==0
            # D coefficients before symmetrization encode the raw high-frequency limits.
            rawentry=shift(lift(D[i][j]),U[i]-U[j])
            assert len(rawentry)<=85
            lim=rawentry[84] if len(rawentry)==85 else 0
            assert lim==(i==j)+2*c*(i==4 and j==4)
    for k,minor in enumerate(determinant(P),1):
        lo=2*(k-1) if c==1 else k
        assert len(minor)==degree*k+1
        assert not any(minor[:lo])
        assert all(x>0 for x in minor[lo:])
        print(f"color {c:+d}, leading minor {k}, strictly positive powers {lo} through {degree*k}")
print("Passed")

