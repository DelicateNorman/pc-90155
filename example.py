"""Independent binary support audit. No numerical libraries required."""
from itertools import combinations
from functools import reduce
from operator import xor, or_

def reduce_mod(x,b):
    while x:
        p=x.bit_length()-1
        if p not in b: break
        x^=b[p]
    return x

def basis(rows):
    b={}
    for x in rows:
        r=reduce_mod(x,b)
        if r:b[r.bit_length()-1]=r
    return b

def rank(rows):
    return len(basis(rows))

def transpose(rows,n):
    cols=[0]*n
    for i,r in enumerate(rows):
        while r:
            bit=r&-r
            cols[bit.bit_length()-1]|=1<<i
            r^=bit
    return cols

def parity(x,y):
    return (x&y).bit_count()%2

def fano(cols,contract,keep):
    # Rank tests in a quotient, without naming the quotient coordinates.
    piv=[cols[e] for e in contract]
    rank0=rank(piv)
    vec=[cols[e] for e in keep]
    return (len(vec)==7 and rank(piv+vec)==rank0+3
            and all(rank(piv+[v,w])==rank0+2 for v,w in combinations(vec,2)))

def build(L):
    assert L>=4 and L%2==0
    vertices={}
    edges={}
    X=[]
    Z=[]
    def link(a,b):
        key=frozenset([a,b])
        if key not in edges:
            edges[key]=len(X)
            X.append(sum(1<<vertices.setdefault(u,len(vertices)) for u in (a,b)))
        return edges[key]
    def face(*cycle):
        Z.append(sum(1<<link(cycle[i-1],v) for i,v in enumerate(cycle)))
    def square(i,h):
        j=(i+1)%L
        face((i,h),(j,h),(j,h+1),(i,h+1))
    for i in range(L):
        for h in range(L if i%2 else 2*L):
            square(i,h)
    gadgets=[]
    def extra(*triple):
        idx=len(X)
        X.append(reduce(xor,(X[t] for t in triple)))
        Z.append((1<<idx)+sum(1<<t for t in triple))
        return idx
    for i in range(0,L,2):
        for h in range(L+1,2*L,2):
            e=link((i,h),(i,h+1))
            R,b,S,c,T,a,O=[(i,h,name) for name in 'RbScTaO']
            face(O,R,b,S)
            face(O,S,c,T)
            face(O,T,a,R)
            OR,OS,OT=[link(O,v) for v in (R,S,T)]
            Rb,bS,Sc,cT,Ta,aR=[link(u,v) for u,v in
                                  [(R,b),(b,S),(S,c),(c,T),(T,a),(a,R)]]
            t=extra(OR,bS,cT)
            s=extra(bS,Sc,e)
            gadgets.append(((bS,Sc,aR),(OR,OS,OT,Rb,cT,Ta,t),
                            (s,OT),(t,OR,bS,cT,OS,Rb,Ta),s,t))
    n=len(X)
    rings=[sum(1<<link((i,h),((i+1)%L,h)) for i in range(L)) for h in range(L+1)]
    seams=[]
    for i in range(L):
        seam=sum(1<<link((i,h),((i+1)%L,h)) for h in range((L if i%2 else 2*L)+1))
        seams.append(seam)
    assert n==len(X)
    return transpose(X,len(vertices)),Z,gadgets,rings,seams,n

def check(L):
    X,Z,gadgets,rings,seams,n=build(L)
    assert n==25*L*L//4+L and len(gadgets)==L*L//4
    assert max(x.bit_count() for x in X+Z)==4
    assert all(not parity(x,z) for x in X for z in Z)
    assert n-rank(X)-rank(Z)==1
    # Disjoint logical witnesses in each direction.
    for group,rows in [(rings,X),(seams,Z)]:
        assert sum(group)==reduce(or_,group)
        assert all(not parity(v,r) for v in group for r in rows)
    assert all(parity(x,z) for x in seams for z in rings)
    assert min(z.bit_count() for z in rings)==L
    XC,ZC=transpose(X,n),transpose(Z,n)
    seenX=set()
    seenZ=set()
    for conX,keepX,conZ,keepZ,s,t in gadgets:
        assert XC[s].bit_count()==4 and XC[t].bit_count()==6
        assert ZC[s].bit_count()==ZC[t].bit_count()==1 and ZC[s]!=ZC[t]
        for seen,cols,con,keep in [(seenX,XC,conX,keepX),(seenZ,ZC,conZ,keepZ)]:
            assert not seen.intersection(con+keep)
            assert fano(cols,con,keep)
            assert not fano(cols,con,keep[:-1]+(keep[0],))
            seen.update(con+keep)
    marked={p for g in gadgets for p in g[-2:]}
    assert {p for p,x in enumerate(XC) if x.bit_count()>2}==marked
    assert len({ZC[p] for p in marked})==len(marked)
    # Check the check-qubit incidence graph directly.
    all_rows=X+Z
    reached=1
    while True:
        new=reduce(or_,(r for r in all_rows if r&reached),reached)
        if new==reached:break
        reached=new
    assert reached==(1<<n)-1
    print(f"L={L}: [[{n},1,{L}]], {len(gadgets)} disjoint Fano witnesses per side")

if __name__=="__main__":
    for size in [4,6,8,12,16]:
        check(size)
