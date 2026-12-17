"""Independent small-size diagnostic of F(9.1) against direct transfer matrices.
A numerical check only. The exact rational tests for the analytic estimate are separate.
"""
import numpy as np
import mpmath as mp
mp.mp.dps=80
from functools import lru_cache
from itertools import product
from math import cos,sin,pi,sqrt,prod
L=pi/8
b=3*L
s=np.exp(2j*L)
C=2-sqrt(2)
spin=(1,0,-1)
def R(u):
    S=sin(2*L)
    Q=sin(2*L+u)*sin(b+u)
    a,h,v,c,d=np.array([S*sin(b-u),S*sin(u),sin(b-u)*sin(u),sin(b-u)*sin(2*L-u),sin(u)*sin(u-L)])/Q
    mat=np.zeros((9,9),complex)
    mat[0,0]=mat[-1,-1]=c
    for ix in [[1,3],[7,5]]:
        mat[np.ix_(ix,ix)]=[[v,a],[a,v]]
    mat[np.ix_([2,4,6],[2,4,6])]=[[d,h/s,c+d/s**2],[h*s,1,h/s],[c+d*s**2,h*s,d]]
    return mat.reshape((3,3,3,3))
def pf(M):
    if len(M)==0:
        return 1
    return sum((-1)**(j+1)*M[0,j]*pf(np.delete(np.delete(M,[0,j],axis=0),[0,j],axis=1)) for j in range(1,len(M)))
def B(u):
    return sin(u+b)*sin(u-b)/sin(u)
def f(V):
    n=len(V)
    b=3*mp.pi/8
    B=lambda u:mp.sin(u+b)*mp.sin(u-b)/mp.sin(u)
    V=[mp.mpf(float(v)) for v in V]
    a=(-2)**(n//2) if n%2 else 2**(n//2)/sqrt(2)
    mat=np.zeros((n+n%2,)*2,dtype=object)
    if n%2: mat[:n,-1]=1
    for i in range(n):
        for j in range(i+1,n):
            u=V[j]-V[i]
            a*=B(u)
            mat[i,j]=mp.cos(u)/B(u)
    return float(a*pf(mat-mat.T))
@lru_cache(None)
def psi(V):
    if not V:return {():1/sqrt(2)}
    basis=[p for p in product(spin,repeat=len(V)) if sum(p)==0]
    mats=[R(.18+v) for v in V]
    dim=len(basis)
    T=np.zeros((dim,dim),complex)
    for i,p in enumerate(basis):
        for j,q in enumerate(basis):
            r=np.diag([1j,1,-1j])
            for M,x,y in zip(mats,p,q):
                r=r@M[:,1-x,:,1-y]
            T[i,j]=r.trace()
    j=basis.index((0,)*len(V))
    rhs=np.zeros(dim)
    rhs[j]=f(V)
    A=T-np.eye(dim)
    x=np.linalg.solve(A+np.eye(dim)[:,[j]]@np.eye(dim)[[j],:],rhs)
    assert np.linalg.norm(A@x)<1e-8
    return dict(zip(basis,x))
def J(x):
    return cos(x+L)*cos(x+2*L)
def M(a,u,t):
    if t==1:return {1:1,0:cos(u+L),-1:J(u)}[a]
    return M(-a,-u,1)
def P(x,y,u,same):
    if x<y:return P(y,x,-u,same)
    def H(v):
        return -1/(sin(v+L)*sin(v-L)) if same else cos(v)**2
    return (H(u) if x==y==0 else 1 if x==y else H(u-L) if x-y==1 else H(u-L)*H(u-2*L))*(J(u)*J(-u) if same else 1)
def run(k,l,h,m,n,delta):
    A,B,E,H,G,F=[tuple(g.uniform(-.13,.13,j)) for j in [m,n,l,h,k-l,k-h]]
    V=A+B
    low=psi(E+A+H+B)
    high=psi(tuple(-x for x in G+A+F+B))
    y=0j
    target=0j
    for p in product(spin,repeat=m+n):
        I=p[:m];T=p[m:]
        y+=delta**sum(I)*low.get((-1,)*l+I+(1,)*h+T,0)*high.get((1,)*(k-l)+I+(-1,)*(k-h)+T,0)
        if sum(I)-sum(T)!=h-l: continue
        w=(1j/delta)**sum(I)
        for i in range(m+n):
            w*=sqrt(C) if p[i] else 2
            for j in range(i+1,m+n):
                w*=P(p[i],p[j],V[j]-V[i],(i<m)==(j<m))
            for x in H+G:
                w*=M(p[i],x-V[i],1 if i<m else 2)
            for x in E+F:
                w*=M(p[i],x-V[i],2 if i<m else 1)
        target+=w
    target*=C**(k/2)*s**(-k)*(-1/s)**l*s**(-h)/2
    for W,sign in [(E,1),(H,1),(G,-1),(F,-1)]:
        target*=prod(J(sign*(v-u)) for i,u in enumerate(W) for v in W[i+1:])
    err=abs(y-target)/max(1,abs(y),abs(target))
    return y,target,err
if __name__=='__main__':
    g=np.random.default_rng(20261213)
    worst=0.
    count=0
    for k in [1,2,3]:
        for l,h,m,n in product(range(k+1),range(k+1),range(4),range(4)):
            if m+n+max(l+h,2*k-l-h)>5:continue
            y,v,e=run(k,l,h,m,n,.7+.4j)
            if e>1e-7:print((k,l,h,m,n),y,v,e)
            worst=max(worst,e)
            count+=1
    print(count,'test instances, worst normalized discrepancy',worst)
    assert worst<1e-7


