"""Exact independent check of the current coercivity certificate, Uniform section 5.
Python 3, SymPy. A hash of marked.pdf is recorded in uniform456.md. The text
input is used only to compare the rounded tables, not to prove the signs.
"""
import sympy as s
from pathlib import Path
import re
z,t=s.symbols('z t')
q=s.Rational
eye=s.eye(5)
R=range(5)
delta=[6,1,5,-3,-1]
w=s.Matrix([1,1,-1,1,2])
h=s.Matrix([4,5,0,4,9])/5
f=s.eye(5)[:,4]
textfile=Path(__file__).with_name('marked.txt')
table=[list(map(int,re.findall(r'-?\d+',line[4:]))) for line in textfile.read_text(encoding="utf-8").splitlines() if re.match(r'^k=\d:',line)] if textfile.exists() else []
if textfile.exists():assert len(table)==12
def pivots(H,req):
    a=1
    pp=[]
    for j in range(1,6):
        b=H[:j,:j].det(method='bareiss')
        pp.append(b/a)
        assert b/a>req,(j,pp)
        a=b
    return min(pp)
def g(c,k,r):
    e=(1-c)//2
    return (2 if c==1 else r)*s.prod(r*r-j*j for j in range(e,k+e))/s.factorial(2*k+e)
for c in [1,-1]:
    # Direct shift-array formula
    hh=[2,-1,1,-2*c,2*c,-2*c,1,-1]
    vv=[0,-1,0,0,2,0,0,-1]
    def H(a,b,arr=hh):
        return sum(arr[i]*z**((i+a)%8) for i in range(8))/(z**8-1)+q(1-b,2)*arr[-a%8]
    hs=H(0,0)
    b0,b1=[2],[2,3]
    bb=[b0,b1]
    A=[H(2,1),H(2,-1)+H(3,-1),s.Integer(1),s.Integer(-1)]
    if c==1:
        assert s.cancel(H(2,1,vv)+A[0]/(z+1/z-1))==0
        assert s.cancel(H(2,-1,vv)+H(3,-1,vv)-(1-A[1])/(z+1/z-1))==0
        assert [s.limit(a,z,1) for a in A]==list(-w[:4,:])
    def P(i,j):
        if max(i,j)<2:return sum(H(a-b,s.sign(j-i)) for a in bb[i] for b in bb[j])
        return s.sign(j-i) if min(i,j)>=2 else 0
    d=((z-1)*(z*z-z+1)*(z*z+z+1)**2 if c==1 else (z+1)*(z*z-z+1)**3)
    D=s.zeros(5)
    for i in range(4):
        for j in range(4):
            F=P(i,j)+A[i]*A[j].subs(z,1/z)/hs
            if {i,j}=={1,3}: F+=(-1+2*c)*s.sign(i-j)
            D[i,j]=s.cancel(F*d)
    for i in range(4):
        D[i,4]=s.expand(D[i,1]+D[i,3]+((i==3)-(i==1))*d)
        D[4,i]=s.cancel(c*z**7*D[i,4].subs(z,1/z))
    D[4,4]=D[1,1]+D[1,3]+D[3,1]+D[3,3]
    assert all(s.cancel(D[i,j]-c*z**7*D[j,i].subs(z,1/z))==0 for i in R for j in R)
    assert all(s.Poly(x,z).degree()<=7 for x in D)
    if c==1:
        assert D.subs(z,1)==8*w*w.T and d.diff(z).subs(z,1)==9
    N=(1+t**6)**((1-c)//2)*d.subs(z,t**12)
    M=42 if c==1 else 45
    p1=q(11,12)*t**6*(t**12-1)/(t**24-t**12+1)
    p2=q(3,2)*(t**6-1)/(t**6+1)
    p3=(t**6+1)/(8*(t**6-1))
    L=s.Matrix(5,5,lambda i,j:t**(delta[i]-delta[j])*D[i,j].subs(z,t**12))
    YY=((1+t**6)**((1-c)//2)*(L+L.T)/2-N*(c*(p1*h*h.T+p2*f*f.T)+(c==1)*1*p3*w*w.T))
    PP=[s.Poly(s.cancel(x),t,domain=s.QQ) for x in YY]
    assert all(x.degree()<=2*M for x in PP)
    assert all(v.nth(M-j)==c*v.nth(M+j) for v in PP for j in range(M+1))
    U=[]
    K=6 if c==1 else 5
    for k in range(K+1):
        u=s.zeros(5)
        for j in range(M+1):
            r=q(6*j,M)
            a=g(c,k,r)*s.Matrix(5,5,[p.nth(M+j) for p in PP])
            if j==0 and c==1: a/=2
            if k==K and r%1:
                a=(a-s.diag(*[sum(abs(v) for v in a[i,:]) for i in R]))/2
            u+=a
        U.append(u)
    if c==1:assert U[0]==q(7,2)*w*w.T
    HH=[]
    for i,u in enumerate(U):
        if c==1 and i==0:HH.append(u);continue
        nums=iter(table.pop(0)) if table else None
        J=s.zeros(5)
        for r in R:
            for j in range(r,5):J[r,j]=J[j,r]=next(nums) if nums is not None else s.floor(100*u[r,j]+q(1,2))
        assert max(abs(v) for v in J-100*u)<1
        HH.append((J-5*eye)/100)
    def test(A,quoted):
        # Also check exact coefficient inequalities directly, without rounded tables.
        for X in ((U,HH) if textfile.exists() else (U,)):
            low=min(pivots(Y,quoted) for Y in A(X))
            print('color',c,'direct' if X is U else 'rounded',float(low),'>',quoted)
    if c==1:
        test(lambda X:X[2:],q(2,100))
        test(lambda X:[sum((s.binomial(i,k)/s.binomial(4,k)/4**k*X[k] for k in range(i+1)),s.zeros(5)) for i in range(1,5)],q(5,100))
        test(lambda X:[sum((q(k,4**(k-1))*X[k] for k in range(1,5)),s.zeros(5))],1)
    else:test(lambda X:X,q(6,100))
assert not table
print('passed')

