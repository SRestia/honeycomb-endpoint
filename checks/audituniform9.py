"""Exact algebraic checks for Uniform, section 9.
Each Laurent identity is in Q(z), except the final finite matrix test over Q.
Run with python and sympy. No floating point values are used.
"""
import sympy as s
from functools import lru_cache
z=s.Symbol('z')
t=s.Symbol('t')
def sign(x):
    return (x>0)-(x<0)
def check(expr):
    val=s.cancel(expr)
    assert val==0,val
delta=[6,1,5,-3,-1]
w=s.Matrix([1,1,-1,1,2])
b=[(2,),(2,3)]
@lru_cache(None)
def H(a,sigma,c):
    h=[2,-1,1,-2*c,2*c,-2*c,1,-1]
    return sum(q*z**((a+j)%8) for j,q in enumerate(h))/(z**8-1)+s.Rational(1-sigma,2)*h[-a%8]
def mode(c):
    A=[sum(H(a,1-2*i,c) for a in b[i]) for i in range(2)]+[s.Integer(1),s.Integer(-1)]
    A.append(A[1]+A[3])
    def P(i,j):
        if i<2 and j<2:
            return sum(H(a-k,sign(j-i),c) for a in b[i] for k in b[j])
        if i>=2 and j>=2:
            return sign(j-i)
        return 0
    F=s.zeros(5,5)
    for i in range(4):
        for j in range(4):
            F[i,j]=s.cancel(P(i,j)+A[i]*A[j].subs(z,1/z)/H(0,0,c)+
                            ((2*c-1)*sign(i-j) if {i,j}=={1,3} else 0))
    for i in range(4):
        F[i,4]=s.cancel(F[i,1]+F[i,3]+int(i==3)-int(i==1))
        F[4,i]=s.cancel(-F[i,4].subs(z,1/z))
    F[4,4]=s.cancel(F[1,1]+F[1,3]+F[3,1]+F[3,3])
    for i in range(5):
        for j in range(5):
            check(F[i,j]+F[j,i].subs(z,1/z))
    if c==1:
        for i in range(5):
            assert s.cancel(A[i]).subs(z,1)==-w[i]
        assert s.limit(A[0],z,s.oo)==0
    return F
def one_line():
    F=mode(0)
    D=(z**2-z+1)*(z**4-z**2+1)
    bins={i:s.zeros(5,5) for i in range(-36,37)}
    for i in range(5):
        for j in range(5):
            for (e,),v in s.Poly(s.cancel(D*F[i,j]),z).terms():
                idx=12*e-36+delta[i]-delta[j]
                bins[idx][i,j]+=v/2
                bins[idx][j,i]+=v/2
    assert bins[0].is_zero_matrix
    U=[s.zeros(5,5) for _ in range(3)]
    for j in range(1,37):
        B=bins[j]
        assert B==-bins[-j]
        a=s.Rational(j,12)
        vals=[a,a*(a**2-1)/6,a*(a**2-1)*(a**2-4)/120]
        for i in range(3):
            U[i]+=vals[i]*B
        if j%12:
            U[2]-=(vals[2]*B+abs(vals[2])*s.diag(*[sum(abs(x) for x in B.row(i)) for i in range(5)]))/2
    rounded=[
        [1000,708,-958,625,1500,2000,167,-667,1333,2000,-1667,-1750,2000,1333,3000],
        [2000,827,-1385,684,1818,4000,1327,-1920,1673,4000,-2809,-2031,4000,1673,4000],
        [565,54,-210,26,146,511,105,-146,166,359,-175,-130,468,166,388]]
    for i in range(3):
        vals=[U[i][r,c]*1000 for r in range(5) for c in range(r,5)]
        assert max(abs(a-b) for a,b in zip(vals,rounded[i]))<=s.Rational(1,2)
        minors=[U[i][:j,:j].det() for j in range(1,6)]
        assert min(minors)>0,minors
        print("U",i,"leading principal minors",minors)
    # Exact two surviving symmetric entries in the one-line estimate
    sh=lambda j:(t**j-t**(-j))/2
    ch=lambda j:(t**j+t**(-j))/2
    for i in [0,4]:
        check(F[i,i].subs(z,t**12)-(sh(36)+sh(12)+(-1 if i==0 else 1)*sh(24))/ch(36))
    check((F[0,4].subs(z,t**12)*t**7+F[4,0].subs(z,t**12)*t**-7)/2-
          (sh(30)+sh(6))*ch(1)/ch(36))
    for i in [0,4]:
        print("F - (1 - exp(-x))",i,s.factor(F[i,i]-1+1/z))
def scalar():
    for same in [0,1]:
        val=z**2*((1+z**6) if same else -2*z**3)/((1-z+z**2)*(1-z**8))
        c=lambda j:-2*int(j%8 in [3,5])+2*int(j%8==0)+2*int(j%6==3)-2*int(j%6==0)+same*int(j%8 in [2,3,5,6])
        check(val-sum(c(i)*z**i for i in range(1,25))/(1-z**24))
    check((z-z**7)/(z+1/z-1)-(z**2+z**3-z**5-z**6))
    print("bulk scalar multipliers verified")
if __name__=="__main__":
    one_line()
    for c in [-1,1]:
        mode(c)
    scalar()


def phase():
    Fp=mode(1)
    Fm=mode(-1)
    ds=[s.Rational(j,12) for j in delta]
    ell=s.Matrix([1,2,0,0,2])
    A=[sum(H(a,1-2*i,1) for a in b[i]) for i in range(2)]+[s.Integer(1),s.Integer(-1)]
    A.append(A[1]+A[3])
    cc=ell/2+s.Matrix([s.Rational(4,9)*(-s.diff(s.cancel(A[i]),z).subs(z,1)+ds[i]*w[i]) for i in range(5)])
    print("c_i",cc.T)
    for color in (1,-1):
        F=(Fp+color*Fm)/2
        W=s.zeros(5,5)
        for i in range(5):
            for j in range(5):
                P=s.cancel(F[i,j]*(z-1))
                pole=P.subs(z,1)
                const=s.diff(P,z).subs(z,1)-pole/2+pole*(ds[i]-ds[j])
                W[i,j]=-const-w[i]*cc[j]+cc[i]*w[j]
        print('same' if color==1 else 'cross',W)
        assert W==-W.T and all(v.is_integer for v in W)
if __name__=='__main__':
    phase()


def bare_winding():
    arrays=[[2,-1,1,0,0,0,1,-1],[0,0,0,-2,2,-2,0,0]]
    sites=[[s.Rational(5,2)],[s.Rational(31,20),s.Rational(51,20)],[],[]]
    def W(ps,qs,diff):
        val=0
        for a in ps:
            for b_ in qs:
                for j,h_ in enumerate(arrays[diff]):
                    u=a-b_+((j+4)%8-4)
                    if j==4 and h_!=0:
                        # two opposite lifts of the same shift
                        val+=sum(2*((u+k)//8)+int((u+k)%8!=0) for k in (0,8))
                    else:
                        val+=h_*(2*(u//8)+int(u%8!=0))
        return s.Rational(val,2)
    for d in (0,1):
        ww=s.Matrix([[W(x,y,d) for y in sites] for x in sites])
        wr=s.Matrix([[W([0],y,d) for y in sites]])
        if d==0:
            wr[0,2],wr[0,3]=1,-1
            ww[2,3],ww[3,2]=-1,1
        E=s.Matrix([1,2,0,0])
        print("WR",d,wr,"Wll",ww)
        wc=ww-E*wr+wr.T*E.T
        wc[1,3]+=-1 if d==0 else 2
        wc[3,1]=-wc[1,3]
        print("rotated",wc)
        assert wc==(s.Matrix([[0,-1,-1,1],[1,0,-2,1],[1,2,0,-1],[-1,-1,1,0]]) if d==0 else s.Matrix([[0,0,0,0],[0,0,0,2],[0,0,0,0],[0,-2,0,0]]))
if __name__=='__main__':
    bare_winding()


