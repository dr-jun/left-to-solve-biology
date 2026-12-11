"""Enumerate hydrophobic cores and all backward 18-site tails of optimal S85 walks."""
from collections import Counter

S = 'HHHHPPPPHHHHHHHHHHHHPPPPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHPPHHPPHHPPHPH'
D = (1, -1, 1j, -1j)


def normalize(h):
    dx = min(z.real for z in h)
    dy = min(z.imag for z in h)
    return tuple(sorted((int(z.real-dx),int(z.imag-dy)) for z in h))


def canonical(h):
    return min(
        normalize([u*(z.conjugate() if flip else z) for z in h])
        for u in D for flip in (False,True))


def generate(w,h):
    def rows(y,left,pts):
        if y == h:
            if left == 0:
                yield pts
            return
        for gap in range(min(w-1,left)+1):
            for a in range(gap+1):
                yield from rows(y+1,left-gap,pts+[x+y*1j for x in range(a,a+w-gap)])
    for pts in rows(0,w*h-59,[]):
        z = set(pts)
        if {int(t.real) for t in z} != set(range(w)):
            continue
        if sum((t+1j) in z for t in z) != 59-w:
            continue
        if abs(sum((-1)**int(t.real+t.imag) for t in z))!=1:
            continue
        yield canonical(z)


def shapes():
    return sorted({s for w in range(6,9) for s in generate(w,16-w)})


def tails(h):
    major = int(sum(int(z.real+z.imag)%2 for z in h)==30)
    def extend(p, k):
        if k==66:
            yield tuple(p)
            return
        for d in D:
            a = p[-1]+d
            if (a in h) != (S[k]=='H') or a in p:
                continue
            p.append(a)
            yield from extend(p,k-1)
            p.pop()
    for z in h:
        if int(z.real+z.imag)%2==major:
            yield from extend([z],83)


from functools import lru_cache
import json


def count_core(shape):
    # Each P block lies between two H sites, so every P is within 3 lattice
    # steps of H. Four guard columns/rows avoid bit shifts wrapping into play.
    W = 18
    def cell(x,y):
        return 1 << ((y+4)*W+x+4)
    core = sum(cell(x,y) for x,y in shape)
    even = sum(cell(x,y) for x,y in shape if (x+y)%2==0)
    first = even if even.bit_count()==30 else core^even
    def near(a):
        return (a<<1)|(a>>1)|(a<<W)|(a>>W)
    # P reachability to the next H as we read the chain in reverse.
    nearH = [core]
    for r in range(3):
        nearH.append(near(nearH[-1]) & ~core)
    allow = []
    d = 0
    for j,t in enumerate(S):
        d = d+1 if t=='P' else 0
        allow.append(nearH[min(d,S.index('H',j)-j)])
    # Requirements for H sites in prefix 0..i-1 needing a P neighbour.
    required=[]
    for i in range(85):
        required.append(tuple(sum(S[j]=='H' and ((j>0 and S[j-1]=='P') or
                               (j<84 and S[j+1]=='P')) for j in range(p,i,2)) for p in [0,1]))
    # At completed H runs, all remaining H runs have lengths 4 or 12.
    # Each remaining component has balanced parity and size 0 or 4 mod 12.
    @lru_cache(maxsize=30000)
    def partition(u):
        while u:
            a = u & -u
            while True:
                b = a | (near(a) & u)
                if b==a:
                    break
                a=b
            if a.bit_count()%12 not in (0,4) or (a&first).bit_count()*2!=a.bit_count():
                return False
            u ^= a
        return True

    @lru_cache(maxsize=150000)
    def dfs(i,v,u,p):
        # v is occupied by site i, u lists all unoccupied H cells,
        # p all occupied P sites including v if it is polar.
        if not i:
            return 1
        isH = S[i-1]=='H'
        options = near(v) & (u if isH else allow[i-1]&~p)
        if not options:
            return 0
        if i<=67:
            if not isH and S[i]=='H' and not partition(u):
                return 0
            # Every unplaced H needs an H neighbour. All except the first
            # need two neighbours still available, with v usable once.
            freeH = u | (v & core)
            if u & ~near(freeH):
                return 0
            freeP = ~(core|p) | (v & ~core)
            a = near(freeP) & u
            a0,a1 = required[i]
            if (a&first).bit_count()<a0 or (a&~first).bit_count()<a1:
                return 0
            # At sites lacking a P exit, test for at least two H neighbors.
            l,r,t,b = freeH<<1,freeH>>1,freeH<<W,freeH>>W
            forced = u & ~a & ~((l&r)|(t&b)|((l|r)&(t|b)))
            if forced and (not forced&first or forced&(forced-1)):
                return 0
        ways=0
        while options:
            w=options & -options
            options ^= w
            ways+=dfs(i-1,w,u^w,p) if isH else dfs(i-1,w,u,p|w)
        return ways

    # The 18-site suffix pins the chain to the H perimeter.
    h=set(complex(*p) for p in shape)
    ways=0
    suffixes=0
    for path in tails(h):
        suffixes+=1
        occupied=sum(cell(int(z.real),int(z.imag)) for z in path)
        v=cell(int(path[-1].real),int(path[-1].imag))
        ways+=dfs(67,v,core & ~occupied,occupied & ~core)
    dfs.cache_clear()
    partition.cache_clear()
    sym=sum(normalize([u*(z.conjugate() if flip else z) for z in h])==shape
            for u in D for flip in (False,True))
    assert sym and ways%sym==0
    return suffixes, ways, sym, ways//sym

# Independent reverse-search results. The count is recomputed from scratch.
EXPECTED = {2: 237, 5: 142, 10: 209, 12: 76, 13: 198, 15: 1415, 17: 350, 21: 570, 23: 186, 30: 35, 31: 373, 32: 142, 36: 172, 41: 136, 43: 96, 47: 970, 51: 383, 55: 347, 59: 1192, 62: 481}
WITNESSES = {
    2: "ULLLLDRRRDRDRURULURURRRDLLDDDLDLLLULULDDRDRDRURRRURURDDLDLDLULDLLLULDDRDRURDRURDRURU",
    5: "RULLUUURDDRURDRDLDRDLDRRUUUUULULLUULDLUURURDRDDRUUULURRDDDRDLDRDDDDDRUURULURULURULUL",
    10: "URRURRDLDLLDRDRURURURRRDLLDLDLDLLLULULDDRDRDRURRRURURDDLDLDLULDLLLULDDRDRURDRURDRURU",
    12: "RURUURDDRRDLDLULDLLLLLDRRRRRRRRDLLLLLLDDRURRRDLLDLDRDRRULURRUURDDDLDRRURULURULURULUL",
    13: "DDDLLDRRRDRUULUUUURURRRRDLLLDLDDRURURRRDLLDLDLDRRURURDDLDLDLULDLLLULDDRDRURDRURDRURU",
    15: "LDDLUUURRRDRDLLDRRRDRRRULLULUULULLULDLUURRURDDRRDRDDRRULUULULLURRRDRUULULDLULDLULDLD",
    17: "RURUURDDDLDLLDRRDLLLLLDRRRRDRURUUURUUURDDRDLDLDDRURURDDLDLDLULDLLLULDDRDRURDRURDRURU",
    21: "RDLDDLUUULLLDRRDLLLLLLURRRUURRRULLULDLUURRURDDRRDDRRRUULDLUULLURRRDRUULULDLULDLULDLD",
    23: "RULLLLDRRDRDRURURULURRDRDLDLDLDLLLULULDDRDRDRURRRURURDDLDLDLULDLLLULDDRDRURDRURDRURU",
    30: "RULLLURRRURDDDRDLLLLLLDRRRRRRRURDRURDRUULLLLULURRDRRRULLULULDLULLLDLUURURDRURDRURDRD",
    31: "LLLDDLUULLURRRRRRRURRRULLLLDLLLURRURRRULLLULDDLLDDLLLUURDRUURRULLLDLUURURDRURDRURDRD",
    32: "RRRDRRRULLULLLLURULLLLURRRRURDDDRRRDRRRULLULLLURRRRDRUULLLULDLULLLDLUURURDRURDRURDRD",
    36: "UUULLURRRURDRDLLDDDDDRRULUUURRRDLLDRRDRUURULULLURRRDRUULLLULDLULLLDLUURURDRURDRURDRD",
    41: "RRRDDRUURURULLDLLLLLLLURRRRURDRUULLLDLUURRRRULLLURRRURDDDDDRRULURULURRDRDLDRDLDRDLDL",
    43: "RULULLDRDDRDRURURULURRDRDLDLDLDLLLULULDDRDRDRURRRURURDDLDLDLULDLLLULDDRDRURDRURDRURU",
    47: "RULLLURRRRRRDLLDRRRDRRRULLULUULLLLULDLUURRURDDRRRRDDRRULUULLLLURRRRRULLULDLULDLULDLD",
    51: "LULLLDDRURDRRDDLULLLLLDRRRRDRRRUUUUULURRDRDLDDDRUURURDDLDDLLDLLLLLULDDRDRURDRURDRURU",
    55: "DDRDRRRULLULURRDRRRDRRRULLULLLULLLULDLUURRURDDRRRDRRRUULDLULLLURRRRRULLULDLULDLULDLD",
    59: "RDLLUUURDRRRRDLLDRRDRRRULLUURULLLLLULLUURDRURDDRUUULURRDDDDRRULURULURRDRDLDRDLDRDLDL",
    62: "LDDDRRULURUULLLURRRRRRULLLLUULDDLULURULLDDLDRRDDDRDDDLLURULUUULDDDDDLUULURULURULURUR",
}

def check_witness(shape,moves):
    pos = [0j]
    for d in moves:
        pos.append(pos[-1]+dict(U=1j,D=-1j,R=1,L=-1)[d])
    assert len(pos)==len(set(pos))==len(S)
    hs=[v for v,s in zip(pos,S) if s=='H']
    assert canonical(hs)==shape
    contacts=sum((pos[j]-pos[i]) in D for j in range(len(S)) if S[j]=='H'
                 for i in range(j-1) if S[i]=='H')
    assert contacts==53


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    bonds=sum(a==b=='H' for a,b in zip(S,S[1:]))
    assert (len(S), S.count('H'), bonds)==(85,59,49)
    assert S[::2].count('H')==30 and S[1::2].count('H')==29
    assert S[:68]=='H'*4+'P'*4+'H'*12+'P'*6+'H'*12+'P'*3+'H'*12+'P'*3+'H'*12
    heights=[w for w in range(1,9) if w*(16-w)>=59]
    assert heights==[6,7,8] and 15**2<4*59
    assert all((w-1)*(16-w)<59 and w*(15-w)<59 for w in heights)
    upper=2*59-16-bonds
    all_shapes=shapes()
    assert len(all_shapes)==63
    totals=Counter()
    for i,s in enumerate(all_shapes):
        width=1+max(x for x,y in s)
        tail,n,aut,c=count_core(s)
        assert c==EXPECTED.get(i,0),(i,c,EXPECTED.get(i,0))
        totals[width,'shapes']+=1
        totals[width,'tails']+=int(tail>0)
        totals[width,'cores']+=int(c>0)
        totals[width,'walks']+=c
        if c:
            check_witness(s,WITNESSES[i])
            print(i,width,aut,c,WITNESSES[i],flush=True)
    summary=[[w]+[totals[w,k] for k in ('shapes','tails','cores','walks')] for w in heights]
    assert summary==[[6,1,0,0,0],[7,29,11,10,3479],[8,33,21,10,4231]]
    assert sum(a[4] for a in summary)==7710
    print("S85 width, shapes, with tail, realized, walks",summary,flush=True)
    assert len(WITNESSES)==20 and upper==53
    print(json.dumps(dict(interval=["53",str(upper)])))


if __name__=="__main__":
    main()
