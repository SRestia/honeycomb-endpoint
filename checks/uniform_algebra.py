"""Cyclotomic & rational checks for Uniform sections 4 to 6. SymPy, Python 3."""
from sympy.polys.domains import QQ
from itertools import product
K=QQ.cyclotomic_field(16)
F=K.frac_field('x')
x=F.gens[0]
q=F.field.ground_new(K.unit)
one=q**0
I=q**4
assert not (q**8+1)
def sn(a):return (a-1/a)/(2*I)
def cs(a):return (a+1/a)/2
def ct(a):return cs(a)/sn(a)
def r(a):return ct(a*q**3)-ct(a*q**4)+ct(a*q**5)
s=q**2
S=sn(s)
C=4*sn(q)**2
Q=lambda a:sn(a*q**2)*sn(a*q**3)
k=1/(2*cs(q))
B=lambda a:sn(a*q**3)*sn(a/q**3)/sn(a)
D=lambda a:sn(a*q**2)*sn(a/q**2)*sn(a*q**3)*sn(a/q**3)
rs=lambda a:-1/(sn(a*q)*sn(a/q))
rc=lambda a:cs(a)**2
X=cs(x*x)
t=r(q)
assert not (t+1/(1+S))
p=sn(x*q**2)*sn(x/q**2)*cs(x)*B(x)**2/(sn(x*q)*sn(x/q))
assert not(p*(t*t-r(x)**2+r(x*q)*r(x/q))-cs(x)*(S*t-t*t*X/2))
assert not(r(x/q)+r(x*q)-2*r(x)-sn(x*x)*(-2/X+6/(X+S)-4/(X+1)))
print("two-site Pfaffian and cofactor identity OK")
assert not (B(x)*B(x/q**3)+cs(x/q)*cs(x/q**2))
assert not (rs(x)**2*rc(x*q**3)*rc(x/q**3)-1)
assert not (D(x)*D(x/q**2)*rs(x/q)/D(x/q)-rc(x/q))
assert not (D(x)*D(x/q**3)*rs(x/q)*rs(x/q**2)-rc(x/q)*rc(x/q**2))
A=1/sn(q**2)
assert not (2*sn(q**4)*sn(q**5)*sn(q**-1)*(-A)-1)
assert not (C*rs(one)-4)

# Net multiplier C at b. At d=b, P(+-)=rs(d-L)rs(d-2L).
assert not (C*sn(q**5)*sn(q)*sn(q**6)*(-A)*rs(q**2)-C)
def P(a,b,u,H):
    if a<b:return P(b,a,1/u,H)
    if a==b:return H(u) if a==0 else one
    if a-b==1:return H(u/q)
    return H(u/q)*H(u/q**2)
for H in (rs,rc):
    for a in range(-1,2):
        assert not(P(1,a,x,H)*P(-1,a,x/q,H)-P(0,a,x,H)*P(0,a,x/q,H))
        assert not(P(1,a,x,H)*P(-1,a,x/q**3,H)-H(x/q)*H(x/q**2))
        for b,d in [(1,0),(0,-1),(1,-1)]:
            assert not(P(b,a,x,H)*P(d,a,x/q**2,H)-P(b+d,a,x/q,H)*H(x/q))
    for a,b in product(range(-1,2),repeat=2):
        # independent telescope of residue weights from two distinct sites
        product_weight=one
        for l in range(1,2-a):product_weight*=H(x*q**l)
        for j in range(1,2-b):product_weight*=H(x/q**j)
        for l in range(1,2-a):
            for j in range(1,2-b):
                u=x*q**(l-j)
                product_weight*=H(u)/(H(u*q)*H(u/q))
        assert not(product_weight-P(a,b,x,H))
print("fusion, residue and orientation-local identities OK")
# Residue binding t_s at -L in the z-coordinate, evaluated by removing pole.
tau=sn(s)/sn(q)
assert not (tau**2*A*rs(q**-2)*(A/rs(one)/rs(q**-2))-1)
for xi in (I,-I):
    den=Q(x)-(s*s/xi)*sn(q**3/x)*sn(q**2/x)
    fac=sn(x)*cs(x) if xi==I else cs(q)+sn(q)*cs(x*x)
    rat=den/fac
    assert rat.numer.degree()==rat.denom.degree()==0
def R(u,i,j,k,l):
    if i+j!=k+l:return one-one
    a,h,v,c,d=[y/Q(u) for y in (S*sn(q**3/u),S*sn(u),sn(q**3/u)*sn(u),sn(q**3/u)*sn(s/u),sn(u)*sn(u/q))]
    if abs(i+j)==2:return c
    if abs(i+j)==1:return v if i==k else a
    if i==k:return d if i!=0 else one
    if i==-k:return c+d*s**(-2*i)
    return h*s**(k-i)
def check_pair(eta,xi):
    # tr K R1(eta)R2(eta+diff), sector spin zero
    spin=(1,0,-1)
    u,v=eta
    def e(i,k):
        return sum(xi**a*R(u,a,i,j,k)*R(v,j,-i,a,-k) for a,j in product(spin,repeat=2))
    M={(i,k):e(i,k) for i,k in product(spin,repeat=2)}
    assert not(M[0,0]-1)
    if u==v:
        assert not(M[1,1]-k**4) and not(M[-1,-1]-k**4)
        assert not(M[1,-1]**2+k**8) and not(M[-1,1]**2+k**8)
    else:
        c=R(v,1,1,1,1)
        assert not(sum(M[i,i] for i in spin)-1)
        assert not(sum(M[i,j]*M[j,i] for i,j in product(spin,repeat=2))-1-2*c*c)
for xi in (I,-I):
    for j in [1,2,3]:check_pair((one,q**j),xi)
    check_pair((q,q),xi)
print("two-site vacuum checks OK")
A=QQ.cyclotomic_field(48)
z=A.unit
def sine(j):return (z**j-z**((48-j)%48))/(2*z**12)
cc=[0,2,2,0,-6,-6,0,8,8,2,-6,-8]
cc=cc+cc[-2::-1]
assert sum(cc)==0 and sum((j+1)*c for j,c in enumerate(cc))==0
prod=A.one
for j,c in enumerate(cc[:11],1):
    if c>=0:prod/=sine(j)**c
    else:prod*=sine(j)**(-c)
assert prod==QQ(4,3)**4*sine(9)**8/(sine(6)**2*sine(9)**2)
u=QQ.poly_ring('u').gens[0]
assert 2*u**2*(1-u**3)**2*(1-u**24)==sum(c*u**j for j,c in enumerate(cc,1))*(1-u+u**2)*(1-u**8)
print("saturation sine product and generating function OK")

