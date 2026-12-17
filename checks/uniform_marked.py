"""Exact section 9.1 confluence checks for k=2, l=h=1, both physical tile types.
Compare row projections and Pfaffian with a separate polynomial continuation in labels.
"""
from uniform_pairing import *
if not __debug__:raise RuntimeError("Assertions required")
@cache
def hjet(j,d):
    # h(v)=-sin(2v)/(cos(2v)+S), Taylor expansion at d*L
    def co(k):return ((2*ii)**k*s**(d%8)+(-2*ii)**k*s**((-d)%8))/2/factorial(k)
    def si(k):return ((2*ii)**k*s**(d%8)-(-2*ii)**k*s**((-d)%8))/2/ii/factorial(k)
    v=-si(j)-sum((co(k)*hjet(j-k,d) for k in range(1,j+1)),zero)
    return v/(co(0)+2*sinb2-one)

def mixed_f2(angles):
    n=len(angles)
    blocks=sorted(angles)
    rank=[blocks[:i].count(b) for i,b in enumerate(blocks)]
    A=[[(-1)**i*comb(i+j,i)*hjet(i+j,b-a)
        for b,j in zip(blocks,rank)] for a,i in zip(blocks,rank)]
    if n%2:
        for i in range(n):A[i].append(one if rank[i]==0 else zero)
        A.append([-one if i==0 else zero for i in rank]+[zero])
    c=(-2)**(n//2)*one if n%2 else one*2**(n//2)/(s+s**7)
    sq=(c*pf(A))**2
    for i,a in enumerate(blocks):
        for b in blocks[i+1:]:
            sq*=sinb2**2 if a==b else (one-2*sinb2)**2/(one-sinb2)
    return sq
def marked_labels(angles,d):
    n=len(angles)
    assert angles[0]==angles[d]
    m=d-1
    v=[x-angles[0] for i,x in enumerate(angles) if i not in (0,d)]
    # Slopes need only be distinct within each repeated list, here applied to the entire common lists.
    def slope(h):return [a for a in range(-(h//2),h//2+1) if h%2 or a]
    u=slope(m)+slope(n-2-m)
    D=(n-1)*sum(map(abs,u))
    words=[p for p in product((-1,0,1),repeat=n-2) if sum(p[:m])==sum(p[m:])]
    def evaluate(X):
        @cache
        def sin2(d,k):
            x=X**d*s**(k%8)
            return (2*one-x-one/x)/4
        @cache
        def H(same,d,k):
            return one/(C/4-sin2(d,k)) if same else one-sin2(d,k)
        @cache
        def M(d,k,a):
            if a==0:return H(False,d,k+1)*H(False,d,k-1)
            return H(False,d,k+a)*H(False,d,k+2*a)
        @cache
        def pair(same,d,k,a,b):
            if a<b:return pair(same,-d,-k,b,a)
            t=one
            if same:t=(sin2(d,k)-one/2)*(sin2(d,k)-sinb2)
            if a==b:return t*H(same,d,k) if not a else t
            return t*H(same,d,k-1)*(H(same,d,k-2) if a-b==2 else one)
        ans=zero
        for p in words:
            val=2**p.count(0)*C**((n-2-p.count(0))//2)
            for i in range(n-2):
                val*=M(u[i],v[i],p[i])
                for j in range(i):
                    val*=pair((j<m)==(i<m),u[i]-u[j],v[i]-v[j],p[j],p[i])
            ans+=val
        return C*ans/2
    # Multiply the label sum by X^D to get an ordinary polynomial of degree <=2D.
    nodes=range(2,2*D+3)
    ans=zero
    for x in nodes:
        scale=x**D*one
        for a in nodes:
            if a!=x:scale=scale*(1-a)/(x-a)
        ans+=scale*evaluate(x*one)
    return ans

@cache
def vacuum(angles):
    basis,vec=physical(len(angles),angles)
    return dict(zip(basis,vec))
def test(angles,d):
    lower=vacuum(angles)
    upper=vacuum(tuple(3-v for v in angles))
    phase=zero
    for p,w in lower.items():
        if p[0]!=-1 or p[d]!=1:continue
        other=(1,)+p[1:d]+(-1,)+p[d+1:]
        phase+=ii**(sum(p[1:d])%4)*w*upper[other]
    f2=mixed_f2(angles)
    assert f2 and phase
    value=marked_labels(angles,d)
    assert phase*f2==value,(angles,d,phase*f2,value)
    print('eq 9.1',angles,d,'OK',flush=True)
if __name__=='__main__':
    for n in range(2,7):
        for angles in [(1,)*n,(2,)*n,(1,2)*(n//2)+(1,)*(n%2),(2,1)*(n//2)+(2,)*(n%2)]:
            for d in range(1,n//2+1):
                if angles[0]==angles[d]:test(angles,d)
    for angles in [(1,1,2)*2,(2,2,1)*2]:
        test(angles,3)
