"""Finite exact Fock check of the Weyl rotation used in Uniform eq. (5.5).
Independent oscillator polynomial representation, fixed energy shells through 8+1/4.
"""
from sympy import SparseMatrix as Mat, Rational, binomial, factorial
from itertools import product
from math import isqrt
if not __debug__:raise RuntimeError("Assertions required")
def partitions(n,j=1):
    if j>n:
        if n==0:yield (0,)*(8-j+1)
    else:
        for count in range(n//j+1):
            for p in partitions(n-j*count,j+1):
                yield (count,)+p
def basis(level):
    for h in range(-isqrt(level),isqrt(level)+1):
        if (level-h*h)%4:continue
        for p in partitions((level-h*h)//4):
            yield h,p
def generator(B,q):
    E=Mat.zeros(len(B))
    # On each oscillator monomial, exp(-q H_j z^-j/j) substitutes H_-j - 2q z^-j.
    # Same total energy enforces the constant-mode condition.
    for row,(a,u) in enumerate(B):
        for col,(h,v) in enumerate(B):
            if a!=h+2*q:continue
            f=1
            for j,(new,old) in enumerate(zip(u,v),1):
                if new==old==0:continue
                f*=sum(binomial(old,c)*(-2*q)**(old-c)*Rational(q,j)**(new-c)/factorial(new-c)
                       for c in range(min(old,new)+1))
            E[row,col]=f
    return E
def expnil(E):
    S=term=Mat.eye(E.rows)
    for j in range(1,20):
        term=term*E/j
        if term.is_zero_matrix:return S
        S=S+term
    raise ValueError()
def verify(level):
    B=list(basis(level))
    A=generator(B,1);C=generator(B,-1)
    assert A*C-C*A==Mat.diag(*(h for h,u in B))
    for q,P,Q in [(1,A,C),(-1,C,A)]:
        X=expnil(P)
        W=X*expnil(-Q)*X
        target=Mat.zeros(len(B))
        for col,(h,u) in enumerate(B):
            row=B.index((-h,u))
            target[row,col]=(-1)**(((1+q*h)//2+sum(u))%2)
        assert W==target
        Z=expnil(Q)
        assert X==Z*W*Z
    return len(B)
if __name__=='__main__':
    total=0
    for n in range(9):
        for parity in (0,1):
            N=4*n+parity
            count=verify(N)
            print('energy',Rational(N,4),'dimension',count,'OK')
            total+=count
    print('basis states',total)

