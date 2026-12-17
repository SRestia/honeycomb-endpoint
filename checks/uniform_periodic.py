"""Arbitrary-parameter local checks for Uniform section 4. Run without -O."""
from uniform_local import *
if not __debug__:raise RuntimeError("Assertions required")

def twist(slot,k):
    return Map(slot,slot,one,{((p,),(p,)):s(k*p) for p in spins})
def trace_aux(A):
    Adata=A.canonical()
    assert sorted(A.inp)==sorted(A.out) and sorted(A.out)[0]=='A'
    slots=''.join(sorted(A.out)[1:])
    data=defaultdict(P)
    for (r,c),v in Adata.items():
        if r[0]==c[0] and sum(r[1:])==sum(c[1:])==0:data[r[1:],c[1:]]+=v
    return Map(slots,slots,A.d,data)
def row(u,v,k):
    return trace_aux(twist('A',k)@R('AB',u)@R('AC',v))
def row0(u,k):return row(O,u,k)
def vacuum_vector(u,k):
    d=sin(2*L+u)*sin(b+u)-s(2-k)*sin(b-u)*sin(2*L-u)
    return Map('BC','',d,{((j,-j),()):s(-j)*S*sin(u) if j else d for j in spins})

def periodic():
    check('ordered site W fusion',R('AB',t)@R('AC',t+2*L)@W('BC','F'),W('BC','F')@R('AF',t+L))
    check('ordered site omega fusion',R('AB',t)@R('AC',t+b)@Omega('BC'),Omega('BC')@ident('A'))
    check('site exchange',R('AB',t)@R('AC',y)@R('BC',y-t),R('BC',y-t)@R('AC',y)@R('AB',t))
    check('aux rank-one collapse',R('BI',O)@R('AI',b),Omega('AB')@Omega('AB').transp()@R('BI',O)@R('AI',b))
    for k in [2,-2]:
        check('twist conservation',twist('A',k)@twist('B',k)@R('AB',t),R('AB',t)@twist('A',k)@twist('B',k))
        check('twisted W',twist('A',k)@twist('B',k)@W('AB','F'),W('AB','F')@twist('F',k))
        check('twisted omega',twist('A',k)@twist('B',k)@Omega('AB'),Omega('AB'))
        check('site transpose',row(t,y,k).transp(),row(b-t,b-y,-k))
        check('cyclic',row(t,y,k).rename('CB','CB')@twist('B',k),twist('B',k)@row(y,t,k))
        check('two-site common vector',row(y,t+y,k)@vacuum_vector(t,k),vacuum_vector(t,k))
        check('two-site exchange',R('BC',t)@vacuum_vector(-t,k).rename('CB',''),vacuum_vector(t,k))
        check('pair fusion',vacuum_vector(2*L,k),W('BC','F')@Map('F','',one,{((0,),()):one}))
        check('pair deletion',vacuum_vector(b,k),Omega('BC'))
        T=row0(t,k)
        assert sum((v for (r,c),v in T.terms.items() if r==c),P())==T.d
        trace2=sum((v for (r,c),v in (T@T).terms.items() if r==c),P())
        c=sin(2*L)*sin(b)*sin(b-t)*sin(2*L-t)
        assert trace2==T.d*T.d+2*c*c
        E=vacuum_vector(t,k)
        d=E.d
        expected=cos(L)*Sin(2*t) if k==2 else cos(L)+Sin(L)*cos(2*t)
        assert Rat(d)==-4*expected
        T=row(L,L,k)
        for i in [1,-1]:
            for j in [1,-1]:
                v=T.terms[(i,-i),(j,-j)]
                assert any(v*ik*ik*ik*ik==s(a)*T.d for a in range(8))
                if i==j:assert v*ik*ik*ik*ik==T.d
        print('trace, square trace, denominator, coincident cofactor',k,'OK')

class Rat:
    def __init__(self,num,den=one):
        if isinstance(num,Rat):
            self.num=num.num
            self.den=num.den
            return
        assert den
        self.num=num*one
        self.den=den*one
    def __mul__(self,p):
        p=Rat(p)
        return Rat(self.num*p.num,self.den*p.den)
    __rmul__=__mul__
    def __add__(self,p):
        p=Rat(p)
        return Rat(self.num*p.den+p.num*self.den,self.den*p.den)
    __radd__=__add__
    def __neg__(self):return Rat(-self.num,self.den)
    def __sub__(self,p):return self+-p
    def __rsub__(self,p):return -self+p
    def __truediv__(self,p):
        p=Rat(p)
        return Rat(self.num*p.den,self.den*p.num)
    def __rtruediv__(self,p):return Rat(p)/self
    def __pow__(self,n):
        q=Rat(1)
        for _ in range(n):q=q*self
        return q
    def __eq__(self,p):
        p=Rat(p)
        return self.num*p.den==p.num*self.den

def Sin(u):return Rat(sin(u),2*s(2))
def cos(u):return Rat(exp(u)+exp(-u),2*one)
def cot(u):return cos(u)/Sin(u)
def r(u):return cot(u+3*L)-cot(u+4*L)+cot(u+5*L)
def pair(u,v):return Sin(u+v)*Sin(u-v)
def p(u):return pair(u,2*L)*cos(u)*pair(u,b)**2/(Sin(u)**2*pair(u,L))
C=4*cos(b)**2
def D(u):return pair(u,2*L)*pair(u,b)
def B(u):return pair(u,b)/Sin(u)
def Rs(u):return -1/pair(u,L)
def Rc(u):return cos(u)**2
def ker(H,a,z,u):
    if a==z:return H(u) if a==0 else Rat(1)
    if a<z:return ker(H,z,a,-u)
    return H(u-L) if a-z==1 else H(u-L)*H(u-2*L)
def scalar():
    T=r(L)
    S0=Sin(2*L)
    x=cos(2*t)
    assert T==-1/(1+S0)
    assert r(t)==-r(-t)
    assert p(t)/cos(t)==x*(x+S0)**2/(2*(1-x)*(x-S0))
    assert p(t)*(T**2-r(t)**2+r(t+L)*r(t-L))==cos(t)*(S0*T-T**2*x/2)
    assert r(t-L)+r(t+L)-2*r(t)==Sin(2*t)*(-2/x+6/(x+S0)-4/(x+1))
    assert r(t)+r(t-L)==cot(t+2*L)+cot(t+5*L)
    assert cot(2*L)+cot(5*L)==C
    print('Pfaffian and cofactor tests OK')
    assert B(t)*B(t-b)==-cos(t-L)*cos(t-2*L)
    assert cos(t-L)*cos(t-2*L)*cos(t+b-L)*cos(t+b-2*L)==D(t)
    assert 2*cos(b)*cos(t-L)*cos(t-2*L)==S0+(cos(2*b)+cos(2*t)+cos(2*t-2*b))/2
    assert 2*S0*cos(t-L)**2==S0+(cos(4*L)+cos(2*t)+cos(2*t-4*L))/2
    print('scalar fusion checks OK')
    assert C*Rs(O)==4
    assert Rs(t)**2*Rc(t+b)*Rc(t-b)==1
    assert D(t)*D(t-2*L)*Rs(t-L)==Rc(t-L)*D(t-L)
    assert D(t)*D(t-b)*Rs(t-L)*Rs(t-2*L)==Rc(t-L)*Rc(t-2*L)
    # removable values of D*Rs
    assert -2*Sin(4*L)*pair(2*L,b)/Sin(2*L)==1
    assert -pair(b,2*L)*Sin(2*b)*Rs(2*L)/Sin(2*L)==1
    for H in [Rs,Rc]:
        for c in spins:
            P0=lambda a,u:ker(H,a,c,u)
            assert P0(0,t)==H(t+c*L)
            assert P0(1,t)*P0(-1,t-L)==P0(0,t)*P0(0,t-L)
            assert P0(1,t)*P0(-1,t-b)==H(t-L)*H(t-2*L)
            for a,aa in [(1,0),(0,-1),(1,-1)]:
                assert P0(a,t)*P0(aa,t-2*L)==H(t-L)*P0(a+aa,t-L)
    for a,c in product(spins,repeat=2):
        assert ker(Rs,a,c,t)**2*ker(Rc,a,c,t+b)*ker(Rc,a,c,t-b)==1
    print('two-point kernel checks OK')

if __name__=='__main__':
    periodic()
    scalar()



