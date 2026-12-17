"""Exact Laurent checks for Uniform sections 2.1 and 2.2.
Ring Z[X^+-,Y^+-,z,e]/(z^16+1,e^2). z=exp(i*pi/16).
An angle (a,b,c) means a*t+b*y+c*pi/16. No numerical sampling.
Each sparse map carries a scalar denominator. Slot names are capital letters.
"""
from collections import defaultdict
from itertools import product
from functools import cache

class P(dict):
    def __add__(self,p):
        if not isinstance(p,P):p=one*p
        d=P(self)
        for k,v in p.items():
            d[k]=d.get(k,0)+v
            if not d[k]:del d[k]
        return d
    __radd__=__add__
    def __neg__(self):return P({k:-v for k,v in self.items()})
    def __sub__(self,p):return self+-p
    def __rsub__(self,p):return -self+p
    def __mul__(self,p):
        if isinstance(p,int):return P({k:p*v for k,v in self.items()}) if p else P()
        if not isinstance(p,P):return NotImplemented
        out=defaultdict(int)
        for (a,b,c,d),v in self.items():
            for (x,y,z,w),u in p.items():
                if d+w>1:continue
                h=c+z
                out[a+x,b+y,h%16,d+w]+=v*u if h<16 else -v*u
        return P({k:v for k,v in out.items() if v})
    __rmul__=__mul__

class Angle(tuple):
    def __new__(cls,a,b,c):return tuple.__new__(cls,(a,b,c))
    def __add__(self,t):return Angle(*(v+w for v,w in zip(self,t)))
    def __neg__(self):return Angle(*(-v for v in self))
    def __sub__(self,t):return self+-t
    def __rmul__(self,n):return Angle(*(v*n for v in self))

t=Angle(1,0,0)
y=Angle(0,1,0)
L=Angle(0,0,2)
gamma=Angle(0,0,3)
b=3*L
O=0*L
def exp(u):
    a,b,c=u
    return P({(a,b,c%16,0):(-1)**((c//16)%2)})
one=exp(O)
nil=P({(0,0,0,1):1})
def s(n):return exp(2*n*L)
def sin(u):return exp(u)-exp(-u) # scaled by 2i
S=sin(2*L)
ik=exp(L)+exp(-L) # inverse kappa
spins=(1,0,-1)
class Map:
    def __init__(self,out,inp,d,terms):
        self.out=out
        self.inp=inp
        self.d=d
        assert d
        self.terms={k:v for k,v in terms.items() if v}
    def __matmul__(self,A):
        # Named open wires. Inputs of the left map connect to matching outputs of the right map.
        out=self.out+''.join(x for x in A.out if x not in self.inp)
        inp=A.inp+''.join(x for x in self.inp if x not in A.out)
        assert len(set(inp))==len(inp) and len(set(out))==len(out)
        ans=defaultdict(P)
        for (r,h),v in self.terms.items():
            mid=dict(zip(self.inp,h))
            for (g,c),w in A.terms.items():
                if any(mid[x]!=u for x,u in zip(A.out,g) if x in mid):continue
                row=r+tuple(u for x,u in zip(A.out,g) if x not in mid)
                col=c+tuple(u for x,u in zip(self.inp,h) if x not in A.out)
                ans[row,col]+=v*w
        return Map(out,inp,self.d*A.d,ans)
    def transp(self):return Map(self.inp,self.out,self.d,{(j,i):v for (i,j),v in self.terms.items()})
    def rename(self,out,inp):return Map(out,inp,self.d,self.terms)
    def canonical(self):
        def order(w,j):return tuple(v for _,v in sorted(zip(w,j)))
        return {(order(self.out,r),order(self.inp,c)):v for (r,c),v in self.terms.items()}
def check(name,A,B):
    assert sorted(A.out)==sorted(B.out) and sorted(A.inp)==sorted(B.inp),(name,A.out,B.out,A.inp,B.inp)
    a=A.canonical()
    h=B.canonical()
    for k in set(a)|set(h):
        u=a.get(k,P());v=h.get(k,P())
        assert (u==v if A.d==B.d else u*B.d==v*A.d),(name,k,u*B.d-v*A.d)
    print(name,'OK',flush=True)
def ident(slots):
    return Map(slots,slots,one,{(i,i):one for i in product(spins,repeat=len(slots))})
def swap(slots):
    return Map(slots,slots,one,{((j,i),(i,j)):one for i,j in product(spins,repeat=2)})
def J(slot):
    return Map(slot,slot,one,{((i,),(i,)):one if i==0 else -one for i in spins})
@cache
def R(slots,u):
    den=sin(2*L+u)*sin(b+u)
    a=S*sin(b-u)
    h=S*sin(u)
    v=sin(b-u)*sin(u)
    c=sin(b-u)*sin(2*L-u)
    d=sin(u)*sin(u-L)
    m={(i,i):c for i in [(1,1),(-1,-1)]}
    for p in (1,-1):
        for i in [(p,0),(0,p)]:m[i,i]=v;m[i,i[::-1]]=a
    rows=[(d,h*s(-1),c+d*s(-2)),(h*s(1),den,h*s(-1)),(c+d*s(2),h*s(1),d)]
    for i,row in zip(spins,rows):
        for j,f in zip(spins,row):
            m[(i,-i),(j,-j)]=f
    return Map(slots,slots,den,m)
def D(slot,u):
    d=sin(gamma+u)
    l=nil*sin(2*u)
    return Map(slot,slot,d,{((1,),(1,)):sin(gamma-u),((0,),(0,)):d,((-1,),(-1,)):sin(gamma-u),
                       ((1,),(0,)):l,((0,),(-1,)):s(1)*l})
def K(slots,u):
    m=D('x',u)
    return Map(slots,'',m.d,{((i,-j),()):v*s(j) for ((i,),(j,)),v in m.terms.items()})
def Omega(slots,k=1):return Map(slots,'',one,{((i,-i),()):s(-i*k) for i in spins})
def W(slots,f,k=1):
    m={((0,0),(0,)):ik}
    for i in (1,-1):
        m[(i,0),(i,)]=m[(0,i),(i,)]=one
        m[(i,-i),(0,)]=s(-i*k)
    return Map(slots,f,ik,m)
def Z(slots,f):return W(slots,f,-1).transp()

def checks():
    check('transpose',R('AB',t).transp(),R('BA',t))
    check('unitary',R('AB',t)@R('BA',-t),ident('AB'))
    check('pi shift',R('AB',t+8*L),J('A')@R('AB',t)@J('A'))
    r=R('AB',t)
    crossed=Map('AB','AB',r.d,{((-i,l),(-k,j)):s(i-k)*v for ((i,j),(k,l)),v in r.terms.items()})
    check('crossing',R('AB',b-t),crossed)
    check('swap',R('AB',O),swap('AB'))
    check('rank one',R('AB',b),Omega('AB')@Omega('AB',-1).transp())
    check('rank three',R('AB',2*L),W('AB','F')@Z('AB','F'))
    check('Omega',R('BC',t-b)@R('AC',t)@Omega('AB'),Omega('AB')@ident('C'))
    check('column fusion',R('BC',t-L)@R('AC',t+L)@W('AB','F'),W('AB','F')@R('FC',t))
    check('row fusion',Z('AB','F')@R('AC',t+L)@R('BC',t-L),R('FC',t)@Z('AB','F'))
    check('Yang-Baxter',R('AB',t-y)@R('AC',t)@R('BC',y),R('BC',y)@R('AC',t)@R('AB',t-y))
    check('boundary inversion',D('A',t)@D('A',-t),ident('A'))
    check('boundary swap',R('AB',2*t-b)@K('AB',t),swap('AB')@K('AB',b-t))
    check('boundary column fusion',D('B',t-L)@R('AB',2*t)@D('A',t+L)@W('AB','F',-1),W('AB','F')@D('F',t))
    check('boundary row fusion',W('AB','F').transp()@D('B',t+L)@R('AB',2*t)@D('A',t-L),D('F',t)@Z('AB','F'))
    check('reflection',R('AB',t-y)@D('A',t)@R('BA',t+y)@D('B',y),D('B',y)@R('AB',t+y)@D('A',t)@R('BA',t-y))
    V=K('AB',t)@K('CD',y)
    check('row pair exchange',R('AD',t+y-b)@(R('BD',y-t)@(R('AC',t-y)@(R('BC',b-t-y)@V))),V)
    Gr=R('CA',b-2*t)@(K('BC',t-L)@K('AD',t+L))
    Gl=R('CA',b-2*t)@(K('BC',t+L)@K('AD',t-L))
    check('fused right',Z('CD','G')@Gr,W('AB','F')@K('FG',t))
    check('fused left',W('AB','F').transp()@Gl,Z('CD','G').transp()@K('FG',t))
    # rank tests using unnormalized projection WZ, proportional to projection only after normalizing W.
    ZW=Z('AB','F')@W('AB','F')
    assert all(i==j for i,j in ZW.terms)
    assert len(ZW.terms)==3
    # ZW=diag(2*kappa^2,1+2*kappa^2,2*kappa^2).
    Jinv=Map('F','F',2*one*(ik*ik+2),{((i,),(i,)):ik*ik*(ik*ik+2 if i else 2*one) for i in spins})
    check('left inverse',Jinv@ZW,ident('F'))
    proj=W('AB','F')@Jinv@Z('AB','F')
    local=R('BI',O)@R('AI',2*L)
    check('range',proj@local,local)
    local=R('AI',b)@R('BI',L)
    check('kernel',local@proj,local)
    check('boundary zero',K('AB',O),Omega('AB',-1))
    check('boundary shift',J('B')@K('AB',4*L),Omega('AB',-1))
    check('boundary pair 0',K('AB',b).transp()@Omega('AB',-1),ident(''))
    check('boundary pair 4L',K('AB',-L).transp()@J('B')@Omega('AB',-1),ident(''))

if __name__=='__main__':checks()
