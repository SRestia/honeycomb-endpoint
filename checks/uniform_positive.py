"""Independent positive transfer on an infinite cylinder. No spin phases or Pfaffians.
Each row consists of 2N centers in a cyclic chain, one external vertical link per center.
A state is the pairing of occupied upper ports. A closed component is forbidden until gluing.
"""
from uniform_marked import *
from collections import defaultdict, deque
from flint import arb, ctx
ctx.prec=160
def solve(M,B):
    A=[row[:] + [y] for row,y in zip(M,B)]
    for i in range(len(A)):
        j=next(j for j in range(i,len(A)) if A[j][i])
        A[i],A[j]=A[j],A[i]
        A[i]=[q/A[i][i] for q in A[i]]
        for j in range(len(A)):
            if i==j or not A[j][i]: continue
            r=A[j][i]
            for k in range(i,len(A)+1):
                if A[i][k]:A[j][k]-=r*A[i][k]
    return [a[-1] for a in A]
def real(v):
    return sum((arb(str(c))*(arb.pi()*j/8).cos() for j,c in enumerate(reversed(v.to_list()))),arb(0))
def support(s):return {j for a in s for j in a}
def transitions(angles,state):
    n=len(angles)
    incoming=support(state)
    # For L, western triangle connects to the bottom. For 2L it connects to the top.
    h=[int(a==2) for a in angles]
    for mask in range(1,1<<n):
        if mask.bit_count()%2:continue
        outgoing={j for j in range(n) if mask>>j&1}
        ext=[0]*(2*n)
        for i in incoming:ext[2*i+h[i]]=1
        for i in outgoing:ext[2*i+1-h[i]]=1
        for start in (0,1):
            # Join the lower pairs to the new centers using disjoint-set union.
            parent=list(range(2*n))
            def root(v):
                while parent[v]!=v:v=parent[v]
                return v
            def join(i,j):
                a,b=root(i),root(j)
                if a==b:return False
                parent[a]=b
                return True
            for i,j in state:assert join(2*i+h[i],2*j+h[j])
            left=start
            count=0
            for j,x in enumerate(ext):
                if left or x:count+=1
                right=left^x
                if right and not join(j,(j+1)%(2*n)):break
                left=right
            else:
                assert left==start
                groups=defaultdict(list)
                for i in outgoing:groups[root(2*i+1-h[i])].append(i)
                assert all(len(a)==2 for a in groups.values())
                yield tuple(sorted(tuple(sorted(a)) for a in groups.values())),count
@cache
def half(angles):
    index={():0}; q=deque([()]); edges=[]
    while q:
        a=q.popleft()
        for b,n in transitions(angles,a):
            if b not in index:
                index[b]=len(index); q.append(b)
            edges.append((index[a],index[b],n))
    A=[[one if i==j else zero for j in range(len(index))] for i in range(len(index))]
    for i,j,n in edges:A[j][i]-=kappa**n
    x=solve(A,[one]+[zero]*(len(A)-1))
    assert all(real(v)>0 for v in x)
    # x=P x+e0>0. Each state is reachable from e0. Summing finitely many iterates
    # gives P^m x < x componentwise for m large enough, proving convergence.
    return {s:x[i] for s,i in index.items() if s}
def single(a,b):
    if support(a)!=support(b):return False
    m={}
    for pairs in (a,b):
        for i,j in pairs:
            m.setdefault(i,set()).add(j);m.setdefault(j,set()).add(i)
    stack=[0];seen=set()
    while stack:
        x=stack.pop()
        if x in seen:continue
        seen.add(x);stack.extend(m[x])
    return len(seen)==len(m)
def positive(angles,d):
    lo=half(angles)
    hi=half(tuple(3-u for u in angles))
    ans=zero
    for a,w in lo.items():
        if not {0,d}<=support(a):continue
        for b,v in hi.items():
            if single(a,b):ans+=w*v
    return ans
if __name__=='__main__':
    for n in range(2,7):
        tilings={(1,)*n,(2,)*n,tuple(1+j%2 for j in range(n)),tuple(2-j%2 for j in range(n))}
        if n==6:tilings|={(1,1,2)*2,(2,2,1)*2}
        for angles in sorted(tilings):
            for d in range(1,n//2+1):
                if angles[0]!=angles[d]:continue
                val=positive(angles,d)
                assert val*mixed_f2(angles)==marked_labels(angles,d)
                print(angles,d,len(half(angles)),real(val),'OK',flush=True)
