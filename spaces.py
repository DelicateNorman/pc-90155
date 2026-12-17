"""Direct exhaustive tests of the logical-space maps, using sets of binary words."""

def spaces(words):
    zero=frozenset([0])
    layer={zero}
    while layer:
        yield from layer
        layer={U.union(x^v for v in U) for U in layer for x in words if x not in U}

def project(S,mask):
    return frozenset(x&mask for x in S)

def supported(S,mask):
    return frozenset(x for x in S if x&mask==x)

def perpendicular(S,words):
    return frozenset(x for x in words if not any((x&v).bit_count()%2 for v in S))

def weight(x):
    return x.bit_count()

def exhaust(n):
    whole=(1<<n)-1
    W=frozenset(range(1<<n))
    sub=list(spaces(W))
    perp={s:perpendicular(s,W) for s in sub}
    codes=shortenings=lifts=duals=0
    strict=0
    for Z in sub:
        for X in sub:
            if not X<perp[Z]:continue
            codes+=1
            LX=perp[Z]-X
            LZ=perp[X]-Z
            dx,dz=min(map(weight,LX)),min(map(weight,LZ))
            for B in W:
                U=whole^B
                # Directly test whether an X logical is entirely inside B.
                lost=bool(supported(LX,B))
                rank=len(project(Z,B)).bit_length()-1
                if lost:
                    assert dx<=rank+1
                    continue
                shortenings+=1
                Xp,Zp=project(X,U),supported(Z,U)
                assert (1<<n)*len(Xp)*len(Zp)==(1<<weight(U))*len(X)*len(Z)
                xp=supported(perp[Zp],U)-Xp
                zp=supported(perp[Xp],U)-Zp
                assert zp==supported(LZ,U)
                assert min(map(weight,zp))>=dz
                assert min(map(weight,xp))>=dx-rank
                strict+=min(map(weight,xp))<dx
                # Use a column information set chosen by exhaustive restriction.
                info=next(m for m in W if m&B==m and weight(m)==rank
                          and len(project(Z,m))==1<<rank)
                lifted=supported(LX,U|info)
                assert project(lifted,U)==xp and len(lifted)==len(xp)
                pivots=[next(x for x in Z if x&info==p) for p in W
                        if weight(p)==1 and p&info]
                cost=lambda x:weight(x)+sum(weight(x&p) for p in pivots)
                assert min(map(cost,xp))>=dx
                assert all(cost(y&U)>=weight(y) for y in lifted)
                lifts+=len(lifted)
                P=0
                for x in pivots:P|=x&U
                if weight(P)>=dz:continue
                # No assumption on a graph in these linear-algebra tests.
                V=U^P
                Xpp=supported(Xp,V)
                Zpp=project(Zp,V)
                assert Zpp==project(Z,V)
                assert (1<<n)*len(Xpp)*len(Zpp)==(1<<weight(V))*len(X)*len(Z)
                xpp=supported(perp[Zpp],V)-Xpp
                zpp=supported(perp[Xpp],V)-Zpp
                assert min(map(weight,xpp))>=dx-rank
                assert min(map(weight,zpp))>=dz-weight(P)
                duals+=1
    print(f"n={n}: {codes} codes, {shortenings} shortenings, {lifts} lifts, {duals} dual steps, {strict} strict X drops")

if __name__=="__main__":
    for n in range(1,6):
        exhaust(n)
    # Non-systematic test: basis on the first two sites is (11,10).
    # A right side (0,1) costs two bits, not its weight one.
    assert [v for v in range(4) if tuple(weight(v&r)%2 for r in (3,1))==(0,1)]==[3]
    print("non-systematic one-bit lift obstruction passed")
