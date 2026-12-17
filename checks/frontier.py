"""Independent frontier enumeration for strict honeycomb strips, one free transverse translate."""
from itertools import product
from collections import Counter
from collections import deque
import sympy as sym
def edges(h,state):
    # Each state is a pairing of cut rows and previously chosen external endpoints (-1,-2).
    incoming={j for pair in state for j in pair}
    for low,high,*right in product([0,1],repeat=h+2):
        if (low and -1 in incoming) or (high and -2 in incoming):continue
        ins={i:('old',i) for i in range(h)}
        cells=range(2*h)
        graph={}
        def join(a,b):
            graph.setdefault(a,set()).add(b)
            graph.setdefault(b,set()).add(a)
        for a,b in state:join(ins.get(a,a),ins.get(b,b))
        for i in range(h):
            if i in incoming:join(ins[i],('c',2*i))
            if right[i]:join(i,('c',2*i+1))
        if low:join(-1,('c',0))
        if high:join(-2,('c',2*h-1))
        for i in cells:
            v=('c',i)
            if len(graph.get(v,()))==1 and i+1<2*h:join(v,('c',i+1))
        if len(graph.get(('c',2*h-1),())) not in (0,2):continue
        weight=sum(('c',i) in graph for i in cells)
        if not weight:continue
        seen=set()
        new=[]
        valid=True
        for v in graph:
            if v in seen:continue
            stack=[v]; tips=[]
            while stack:
                w=stack.pop()
                if w in seen:continue
                seen.add(w)
                if type(w)==int:tips.append(w)
                stack.extend(graph[w]-seen)
            if len(tips)!=2:valid=False;break
            new.append(tuple(sorted(tips)))
        if not valid:continue
        if (-2,-1) in new:
            if len(new)==1:yield 'success',weight
        elif new:yield tuple(sorted(new)),weight
def automaton(h):
    q=deque([()]);seen={()};pairs={}
    while q:
        st=q.popleft()
        pairs[st]=Counter(edges(h,st))
        for st1,k in pairs[st]:
            if st1 not in seen and st1!='success':seen.add(st1);q.append(st1)
    return pairs
def strip(h):
    pairs=automaton(h)
    x=sym.symbols('x')
    n=len(pairs)
    indx={s:i for i,s in enumerate(pairs)}
    A=sym.eye(n);b=sym.zeros(n,1)
    for s,d in pairs.items():
        for (s1,k),num in d.items():
            i=indx[s]
            if s1=='success':b[i]+=num*x**k
            else:A[i,indx[s1]]-=num*x**k
    f=sym.factor(A.inv(method='DM')[0,:].dot(b))
    rho=1/sym.sqrt(2+sym.sqrt(2))
    print(h,n,f,sym.N(f.subs(x,rho),40))
if __name__ == '__main__':
    for h in [1,2,3]:strip(h)
