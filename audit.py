"""Check all small column-incidence graphs, including terminal and parallel edges.
The small-ball condition is tested by dimensions of actual kernel subspaces."""
from itertools import combinations_with_replacement, combinations
from example import rank

def trials():
    cnt=balls=0
    # Rows 0..2. Seven possible columns of weight at most two.
    for col in combinations_with_replacement(range(7),6):
        cnt+=1
        for e in range(6):
            edges={e}
            for j in range(3):
                h=len(edges)
                minimum=h-rank(col[u] for u in edges)
                short=[]
                for size in range(1,min(h,2*j+1)+1):
                    for part in combinations(edges,size):
                        synd=0
                        for k in part:synd^=col[k]
                        if not synd:short.append(sum(1<<k for k in part))
                assert rank(short)==minimum
                balls+=1
                edges.update({i for i,m in enumerate(col) if any(col[x]&m for x in edges)})
    print(cnt,"column multisets;",balls,"ball kernels spanned at the stated length")
    # At radius one, all three edges of a triangle are present.
    # Shortening the cutoff to two misses its one-dimensional cycle space.
    assert rank([3,5,6])==2 and all(x^y for x,y in combinations([3,5,6],2))
    print("shorter cutoff at radius one rejected by triangle")

def flip(x,n):
    return (x>>n)|((x&((1<<n)-1))<<n)

def pauli():
    ct=noncss=0
    # Canonical independent triples of isotropic rows in 4 qubits.
    n=4
    mask=(1<<n)-1
    W=range(1<<(2*n))
    flips=[flip(i,n) for i in W]
    def ortho(u,v):
        return not ((flips[u]&v).bit_count()&1)
    def physical(z):
        return ((z|(z>>n))&mask).bit_count()
    for h in combinations(W[1:],3):
        u,v,w=h
        if u.bit_length()==v.bit_length() or v.bit_length()==w.bit_length():continue
        if (v|w)&(1<<(u.bit_length()-1)) or w&(1<<(v.bit_length()-1)):continue
        if not (ortho(u,v) and ortho(u,w) and ortho(v,w)):continue
        ct+=1
        span={0,u,v,w,u^v,u^w,v^w,u^v^w}
        pure={a for a in span if not (a&mask) or not (a>>n)}
        noncss+=rank(pure)<3
        logical={a for a in W if a not in span and all(ortho(a,b) for b in h)}
        D=min(map(physical,logical))
        X={a for a in W if a not in span and all((a&flips[b]).bit_count()%2==0 for b in h)}
        Z={a for a in W if flips[a] not in span and all((a&b).bit_count()%2==0 for b in h)}
        assert X==logical and {flips[a] for a in Z}==logical
        assert D<=min(map(int.bit_count,X|Z))<=2*D
    assert ct==255*126*60//168
    print(ct,"isotropic triples;",noncss,"non-CSS row spaces; double logical sets checked")

def labels():
    total=0
    for a in range(50):
        for b in range(a+1):
            for c in range(b+1):
                if b+c>1 and a+c>2:continue
                labels=[(1,0)]*a+[(0,1)]*b+[(1,1)]*c
                if labels:
                    i,j=map(sum,zip(*labels))
                    if i>2 or j>2:assert min(i,j)<=1
                total+=1
    print(total,"sorted local patterns with maximum multiplicity through 49")

if __name__=='__main__':
    trials()
    labels()
    pauli()
