"""Uniform pp. 31 to 37. Pole splitting, branch indices and the full zero harmonic.
Lengths in units L=pi/8 after the trigonometric portion. No floating point.
"""
from uniform_periodic import Rs,Rc,ker,t,L,spins,Sin,O,C,Rat,product
import sympy as sp
if not __debug__:raise RuntimeError("Assertions required")
def telescoping():
    A=1/Sin(2*L)
    tau=Sin(2*L)/Sin(L)
    assert (tau*A)**2*C==4
    assert tau**2*A*Rs(-2*L)*A/(Rs(O)*Rs(-2*L))==1
    for H in [Rs,Rc]:
        for a,b in product(spins,repeat=2):
            result=Rat(1)
            for j in range(1,2-a):result=result*H(t+j*L)
            for k in range(1,2-b):result=result*H(t-k*L)
            for j in range(1,2-a):
                for k in range(1,2-b):
                    r=t+(j-k)*L
                    result=result*H(r)/(H(r+L)*H(r-L))
            assert result==ker(H,a,b,t)
    print('18 site-label telescoping identities and two residue factors OK')

R=sp.Rational
same={0:2,1:-1,-1:-1,2:1,-2:1}
cross={4:1,-4:1,3:-1,-3:-1,5:-1,-5:-1}
pot={4:1,-4:1,1:-1,-1:-1}
def winding(h,a):
    return sum(c*(2*(a+j)-2*((a+j)%8)+8*int((a+j)%8!=0)) for j,c in h.items())*R(1,16)
def finite(h,a):
    return sum(c*(((a+j)%8)**2-8*((a+j)%8)+R(64,6)) for j,c in h.items())
def zero():
    K,l,m=sp.symbols('K l m')
    s,u,d,v,k,r=sp.symbols('s u d v k r')
    # Order R+,R-, S+,D+,S-,D-, I++ I+- I-+ I--.
    colors=[1,-1,1,1,-1,-1,1,1,-1,-1]
    signs=[0]*6+[1,-1,1,-1]
    offsets=[[0],[0],[R(5,2)],[R(31,20),R(51,20)]]+[[R(5,2)],[R(31,20),R(51,20)]]+[[R(5,12)],[-R(1,4)]]*2
    W=sp.zeros(10)
    f=sp.zeros(10)
    WV=sp.zeros(10,1)
    V0=sp.zeros(10,1)
    for i,j in product(range(10),repeat=2):
        if i<6 and j<6:
            h=same if colors[i]==colors[j] else cross
            for a,b in product(offsets[i],offsets[j]):
                W[i,j]+=winding(h,a-b)
                f[i,j]+=finite(h,a-b)
        elif i<2 and j>=6 and colors[i]==colors[j]:
            W[i,j]=signs[j]
            W[j,i]=-signs[j]
            f[i,j]=f[j,i]=16*signs[j]*offsets[j][0]
        elif i>=6 and j>=6 and colors[i]==colors[j]:
            gap=offsets[i][0]-offsets[j][0]
            W[i,j]=sp.sign(gap)*signs[i]*signs[j]
            f[i,j]=-16*abs(gap)*signs[i]*signs[j]
    for i in range(6):
        WV[i]=sum(winding(pot,a) for a in offsets[i])
        V0[i]=-sum(finite(pot,a) for a in offsets[i])
    assert W.is_anti_symmetric() and f.is_symmetric()
    assert W[:2,2:6]==sp.Matrix([[-1,-1,0,0],[0,0,-1,-1]])
    assert W[2:6,2:6]==sp.zeros(4)
    assert WV[:6,0]==sp.Matrix([0,0,-1,-2,-1,-2])
    assert f[0,0]+f[0,1]==V0[0]==18
    print('branch indices OK, finite RR constants',f[0,0],f[0,1],'h*=18 L^2')
    n=sp.Matrix([K-s-2*d,K-u-2*v,s,d,u,v,k+l+s+d,k,r-l+u+v,r])
    q=sp.Matrix([1,-1,1,2,-1,-2]+[0]*4)
    qa=sp.Matrix([sum(offsets[i])*colors[i] if i<6 else 0 for i in range(10)])
    pos=sp.Matrix([0,0]+list(sp.symbols('p2:10'))) # i sum(s/L) by species, excluding R
    AL=qa.dot(n)
    beta=AL+4*l
    p1=pos.copy()
    p1[0]=beta-q.dot(pos)
    p2=sp.Matrix(sp.symbols('z0:10')) # arbitrary second moments
    assert sp.expand(q.dot(n))==0
    assert (W*n)[:2,0].applyfunc(sp.expand)==sp.Matrix([l,-l])
    # Leading, simple pole and constant matrices.
    a=4*q*q.T
    b=4*(qa*q.T-q*qa.T)-16*W
    assert (a*n)[:2,0].applyfunc(sp.expand)==sp.zeros(2,1)
    assert (a*p1+b*n)[:2,0].applyfunc(sp.expand)==sp.zeros(2,1)
    fp=-(n.dot(f*n)+n.dot(b*p1)-p1.dot(b*n)-p1.dot(a*p1)+2*n.dot(a*p2))/2
    fp+=m*(n.dot(V0)-16*p1.dot(WV))
    # Original potential, center theta Gaussian, left phases and inverse monomials.
    direct=-n[:6,0].dot(f[:6,:6]*n[:6,0])/2+m*n.dot(V0)
    direct-=(2*AL+8*l)**2/2
    direct+=16*l*q.dot(pos)-16*sum(pos[i]*(W*n)[i] for i in range(2,6))-16*m*pos.dot(WV)
    for i in range(6,10):
        g=(i-6)//2
        direct+=16*signs[i]*(n[g]+n[i^1])*(pos[i]-offsets[i][0]*n[i])
    assert sp.expand(fp-direct)==0
    print('full raw finite part with both colors, all counts and first moments symbolic OK')
    # Change the Gaussian source center from k to k-m*1 with the fixed constant source.
    B0=sp.Matrix([m,m]+[0]*8)
    expected=-((n-B0).dot(f*(n-B0))+(n-B0).dot(b*p1)-p1.dot(b*(n-B0))-p1.dot(a*p1))/2
    expected+=B0.dot(f*B0)/2+m*(V0[2:10,0]-f[2:10,:2]*sp.ones(2,1)).dot(n[2:10,0])
    expected+=p1.dot(b*B0)-16*m*p1.dot(WV)
    assert sp.expand(fp-expected)==0
    print('finite-part source completion OK')
    # Increment of kg changes each sign exponent by P + n mod 2, independent of kg.
    for kg,ng in product(range(-2,2),range(4)):
        F=lambda x:(1-x-ng)//2+x*(x-1)//2
        assert (F(kg+1)-F(kg)-ng)%2==0
    print('two-period sign cancellation OK')
if __name__=='__main__':
    telescoping()
    zero()

