"""Exact finite checks for Round 1B.  Run with python3 -I -B verify.py."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import gcd

def mul(a,b):
    return tuple(a[i] for i in b)

def inv(a):
    return tuple(a.index(i) for i in range(len(a)))

def generated(one, gens, op=mul):
    gens=set(gens)
    out={one}
    todo=[one]
    while todo:
        x=todo.pop()
        for g in gens:
            y=op(x,g)
            if y not in out:
                todo.append(y)
                out.add(y)
    return out

def faces():
    checks=0
    for k in range(2,8):
        n=1<<k
        for A in range(n):
            outside=n-1-A
            for w in range(n):
                if w&A==A:
                    assert sum((-1)**((B^A).bit_count()) for B in range(n)
                               if B&A==A and B&w==B)==(w==A)
                for h in range(n):
                    assert ((w|outside)&h).bit_count()==(h&outside).bit_count()+(h&w&A).bit_count()
                    checks+=1
    # All binary strings, including ones with a nontrivial initial transient.
    count=0
    for word in product(range(2), repeat=13):
        for k in (2,3):
            rule={}
            for i in range(len(word)-k):
                block=word[i:i+k]
                if rule.setdefault(block,word[i+k])!=word[i+k]:
                    break
            else:
                L=2**k
                seen={}
                for i in range(L+1):
                    key=word[i:i+k]
                    if key in seen:
                        j=seen[key]
                        assert word[j:len(word)-(i-j)]==word[i:]
                        count+=1
                        break
                    seen[key]=i
                else: raise AssertionError
    # For every primitive pattern (length <= 10), blocks start at q^a multiples.
    widths=0
    for p in range(1,11):
        for w in product(range(2),repeat=p):
            if any(w==w[i:]+w[:i] for i in range(1,p)): continue
            for q in range(2,8):
                b=q
                while b<p or gcd(p,b)!=gcd(p,b*q): b*=q
                rotations={tuple(w[(j*b+i)%p] for i in range(p)) for j in range(p)}
                assert len(rotations)==p//gcd(p,b)
                widths+=1
    print("cube faces",checks,"recurrences",count,"width checks",widths)

def cube_group():
    # Build the whole 2-cube difference group and its point kernels.
    e=(0,1,2)
    t=(1,0,2)
    r=(1,2,0)
    E=[e,t,r,mul(t,r),mul(r,r),mul(t,mul(r,r))]*2
    def op(x,y): return tuple(mul(a,b) for a,b in zip(x,y))
    generators=set()
    for i,j in product((0,1),repeat=2):
        for x in range(len(E)-i-j):
            generators.add((E[x],E[x+i],E[x+j],E[x+i+j]))
    # E[0] is the identity so raw tuples already generate the differences.
    Gamma=generated((e,)*4,generators,op)
    subgroups=[{g[j] for g in Gamma if all(i==j or g[i]==e for i in range(4))}
               for j in range(4)]
    assert all(H==subgroups[-1] for H in subgroups)
    assert len(subgroups[-1])==3
    def cls(g): return frozenset(mul(g,h) for h in subgroups[-1])
    rule={}
    for a,b,c in zip(E,E[1:],E[2:]):
        assert rule.setdefault((cls(a),cls(b)),cls(c))==cls(c)
    print("2-cube S3 group",len(Gamma),"pure kernel",len(subgroups[-1]))

def boxes():
    # Comparator against digit sum. True top borrow and terminal data
    # are fixed on each double-reset cylinder, for both bottom borrows.
    def comp(s,d):
        return (1-s if d==1 else 0,(d-2*(d==2)*(1+s))%4)
    add=lambda x,y:(x+y)%4
    hit=0
    for m in range(1,9):
        C=(3**m-1)//2
        buckets=defaultdict(list)
        for x in range(3**m):
            w=digits(x,3,m)
            nz=[i for i,d in enumerate(w) if d==0]
            if len(nz)<2: key=(tuple(w),())
            else: key=(tuple(w[:nz[0]+1]),tuple(w[nz[-1]:]))
            buckets[key].append(x)
        total=0
        for (u,w),xs in buckets.items():
            free=m-len(u)-len(w)
            assert len(xs)==3**free
            total+=len(xs)
            if not free: continue
            for s,beta in product((0,1),repeat=2):
                data=set()
                for x in xs:
                    a,g=read(comp,s,digits(x,3,m),0,add)
                    y=(C-beta-x)%3**m
                    data.add((x+beta>C,a,(g+sum(digits(y,3,m)))%4))
                    hit+=1
                assert len(data)==1
        assert total==3**m
    print("two-ended ternary run checks",hit)

def digits(x,q,m):
    return [(x//q**i)%q for i in reversed(range(m))]

def read(T,s,digs,one,op):
    g=one
    for d in digs:
        s,t=T(s,d)
        g=op(g,t)
    return s,g

def reflect(T,U,state,d,r,q,op,iv):
    a,b,c,D=state
    A,g=T(a,d)
    if d==r:
        B,l=U(b,0)
        C,h=U(c,q-1)
        return (A,B,C,op(op(iv(l),D),h)),(g,l)
    t=c if d>r else b
    B,l=U(t,(r-d)%q)
    C,h=U(t,(r-d-1)%q)
    return (A,B,C,op(iv(l),h)),(g,op(D,l) if d>r else l)

def reflected_tests(T,U,S,V,q,group,one,op,iv,lengths):
    checks=0
    for m in lengths:
        Q=q**m
        words=[digits(n,q,m) for n in range(Q)]
        rr={(s,x):read(U,s,w,one,op) for s in V for x,w in enumerate(words)}
        for r in range(q):
            C=r*((Q-1)//(q-1))
            for state in product(S,V,V,group):
                a,b,c,D=state
                for x,w in enumerate(words):
                    st=state
                    g=h=one
                    for d in w:
                        st,(l,t)=reflect(T,U,st,d,r,q,op,iv)
                        g,h=op(g,l),op(h,t)
                    assert (st[0],g)==read(T,a,w,one,op)
                    for beta in (0,1):
                        top=int(x+beta>C)
                        sy,ly=rr[((b,c)[top],(C-beta-x)%Q)]
                        assert st[1+beta]==sy
                        assert (op(h,st[3]) if beta else h)==(op(D,ly) if top else ly)
                        checks+=1
    return checks

def cocycles():
    add=lambda a,b:(a+b)%4
    neg=lambda a:(-a)%4
    def comp(s,d): return (1-s if d==1 else 0,(d-2*(d==2)*(1+s))%4)
    def scalar(s,d): return (0,d)
    a=reflected_tests(comp,scalar,range(2),range(1),3,range(4),0,add,neg,[1,2,3,4])
    for m in range(1,9):
        Q=3**m
        C=(Q-1)//2
        for x in range(Q):
            u=read(comp,0,digits(x,3,m),0,add)[1]
            assert (u+sum(digits((C-x)%Q,3,m)))%4==(m+(x>C))%4
    # Variable target, multiple runs, both borrows.  First/last reset tiles.
    e=(0,1,2)
    t=(1,0,2)
    h=(1,2,0)
    def T(s,d): return (1-s if d==1 else 0,(e,t,e if s else h)[d])
    G=sorted(permutations(range(3)))
    b=reflected_tests(T,T,range(2),range(2),3,G,e,mul,inv,[1,2,3,4])
    for s in (0,1):
        assert len({read(T,s,w,e,mul) for w in product(range(3),repeat=6)})==12
    # Equality of an increment is unchanged by adding common left/right words.
    counts=Counter()
    for x in range(3**6-2):
        for s in (0,1):
            u,v=[read(T,s,digits(y,3,6)+[0],e,mul)[1] for y in (x,x+2)]
            counts[u==v]+=1
            assert all((mul(mul(i,u),j)==mul(mul(i,v),j))==(u==v) for i in G for j in G)
    assert len(counts)==2
    # Tiled synchronizer z=0,xi,d*, including state Delta, in the reflection.
    reset=0
    for r in range(3):
        d=int(r==0)
        z=[0,(r-(d>r))%3,d]
        ends=set()
        for st in product(range(2),range(2),range(2),G):
            for i in z: st,_=reflect(T,T,st,i,r,3,mul,inv)
            ends.add(st)
        assert len(ends)==1
        reset+=1
    # Mixed runs, compare direct subtraction and a product with true carries.
    mixed=0
    for z in ([0,0,2,1,1],[1,2,2,0,0],[1,1,1,1,1],[2,2,0,0,2]):
        m=len(z)
        C=sum(d*3**i for i,d in enumerate(z))
        for x,beta in product(range(3**m),(0,1)):
            parts=[]
            i=0
            b0=beta
            while i<m:
                j=i+1
                while j<m and z[j]==z[i]: j+=1
                Q=3**(j-i)
                n=x//3**i%Q
                parts.append((n,j-i,z[i],b0))
                b0=int(n+b0>z[i]*((Q-1)//2))
                i=j
            assert b0==(x+beta>C)
            A=B=0
            g=h1=e
            for n,k,r,b0 in reversed(parts):
                st=(A,B,B,e)
                for d in digits(n,3,k):
                    st,(l,o)=reflect(T,T,st,d,r,3,mul,inv)
                    g=mul(g,l)
                    h1=mul(h1,o)
                if b0: h1=mul(h1,st[-1])
                A,B=st[0],st[1+b0]
            assert (A,g)==read(T,0,digits(x,3,m),e,mul)
            assert (B,h1)==read(T,0,digits((C-x-beta)%3**m,3,m),e,mul)
            mixed+=1
    print("reflection C4",a,"S3",b,"synchronizers",reset,"mixed paths",mixed,
          "increment equal/unequal",counts[True],counts[False])
    # H_s by simultaneous path closure, using a small test modulus.
    for D in (1,2,5):
        H=[set() for _ in range(2)]
        todo=deque((s,s,e,e,0) for s in (0,1))
        seen=set(todo)
        while todo:
            s,r,g,f,d=todo.popleft()
            if s==r and d==0: H[s].add(mul(inv(g),f))
            for i,j in product(range(3),repeat=2):
                a,l=T(s,i)
                b,t1=T(r,j)
                node=(a,b,mul(g,l),mul(f,t1),(3*d+i-j)%D)
                if node not in seen:
                    seen.add(node)
                    todo.append(node)
        H=[generated(e,S) for S in H]
        for s,i in product(range(2),range(3)):
            r,l=T(s,i)
            assert {mul(mul(inv(l),g),l) for g in H[s]}==H[r]
        assert H[0]==(set(G) if D!=2 else {e,(1,2,0),(2,0,1)})
        print("S3 paired closure",D,len(seen),"exit kernel",len(H[0]))

def mm(A,B):
    cols=list(zip(*B))
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in cols) for r in A)

def kron(A,B):
    return tuple(tuple(x*y for x in r for y in s) for r in A for s in B)

def eye(n):
    return tuple(tuple(int(i==j) for i in range(n)) for j in range(n))

def mat_sum(L):
    return tuple(tuple(map(sum,zip(*r))) for r in zip(*L))

def mpow(A,n):
    B=eye(len(A))
    for _ in range(n): B=mm(B,A)
    return B

def rd_test(lam,nu,t,expected):
    q=len(lam)
    dim=len(lam[0])*len(nu[0])
    one=eye(dim)
    def pair(x,y): return kron(lam[x],nu[y])
    def mu(x): return pair(x,q-1-x)
    Q=q**t
    def label(x):
        a=one
        for d in digits(x,q,t): a=mm(a,mu(d))
        return a
    B=[label(i) for i in range(Q)]
    assert B[0]==one
    L=generated(one,B,mm)
    gram=generated(one,[pair(i,j) for i in range(q) for j in range(q)],mm) if dim==4 else None
    @lru_cache(None)
    def inverse(A):
        if gram is not None:
            return next(b for b in gram if mm(A,b)==one)
        return mpow(A,11)  # S4 has exponent 12
    A=B[1]
    gen=[mm(g,mpow(inverse(A),s)) for s,g in enumerate(B)]+[mpow(A,Q-1)]
    H=generated(one,{mm(mm(inverse(b),a),b) for a in gen for b in L},mm)
    P=mat_sum(H)
    assert mm(P,P)==mat_sum([P]*len(H))
    rank=sum(P[i][i] for i in range(dim))//len(H)
    pulls=defaultdict(set)
    edges=set()
    for r,b,x in product((0,q-1),(0,1),range(q)):
        y=(r-x-b)%q
        c=int(x+b>r)
        u,v=(r-b)%q,(r-c)%q
        assert (x+y)%q==u and x+y+b==r+q*c
        G=pair(x,y)
        edges.add((u,v,G))
        if v==q-1: pulls[u].add(mm(mm(inverse(G),P),G))
    assert pulls[q-1]=={P}
    reset=[len(pulls[r]) for r in sorted({0,q-2})]
    if max(reset)==1:
        S={u:next(iter(v)) for u,v in pulls.items()}
        assert all(mm(S[v],G)==mm(G,S[u]) for u,v,G in edges)
    # Test the loop-value gcd using the actual image representation.
    first={}
    diff=0
    for i in range(Q**3):
        g=one
        for digit in digits(i,Q,3): g=mm(g,B[digit])
        diff=gcd(diff,i-first.setdefault(g,i))
    assert diff==len(L)//len(H)
    assert (len(L),len(H),rank,reset)==expected
    print("RD q",q,"|L| |H| rank preimages",len(L),len(H),rank,*reset,"loop gcd",diff)

def groups():
    I=eye(2)
    R=((0,-1),(1,0))
    S=((1,0),(0,-1))
    rd_test([I,R,S],[I,R,S],2,(8,2,2,[1,1]))
    e=(0,1,2,3)
    t=(1,0,2,3)
    r=(1,2,3,0)
    digit=[e,e,t,r,e,e,e]
    G=sorted(generated(e,digit))
    def std(p):
        return tuple(tuple(int(p[j]==i)-int(p[3]==i) for j in range(3)) for i in range(3))
    for a,b in product(G,repeat=2): assert mm(std(a),std(b))==std(mul(a,b))
    L=list(map(std,digit))
    rd_test(L,L[::-1],1,(24,24,1,[4,4]))
    # Ordered product in the group; direct and low-first matrix computation.
    def colour(x,k):
        a=e
        for d in digits(x,7,k): a=mul(a,digit[d])
        return a
    def second(y,k): return colour(7**k-1-y,k)
    paths=0
    for k,N in [(3,i) for i in range(343)]+[(5,7**5-1-2*7-2*7**3)]:
        w=Counter({(0,e,e):1})
        for d in reversed(digits(N,7,k)):
            v=Counter()
            for (b,a,c),m in w.items():
                for x in range(7):
                    y=(d-x-b)%7
                    v[x+b>d,mul(digit[x],a),mul(digit[6-y],c)]+=m
            w=v
        assert Counter({(a,c):m for (b,a,c),m in w.items() if not b})==Counter(
            (colour(i,k),second(N-i,k)) for i in range(N+1))
        paths+=N+1
    assert mul(t,r)!=mul(r,t)
    successors={(a,a) for a in G}
    for i in range(1,4):
        successors={(mul(a,z),mul(mul(b,t),z)) for a,b in successors for z in G}
        assert len(successors)==(144 if i==1 else 288)
    print("S4 integer carry counts",paths,"ordered insertions 144 288 288")
    smooth(G,t,r)

def smooth(G,t,r):
    # In the regular representation of S4 x S4, preserve the physical order.
    def push(v,a,b):
        return {(mul(a,g),mul(b,h)):c for (g,h),c in v.items()}
    def avg(v):
        u=defaultdict(F)
        for z in G:
            for gh,c in push(v,z,z).items(): u[gh]+=c/24
        return u
    def add(v,w,coef=1):
        u=defaultdict(F,v)
        for gh,c in w.items(): u[gh]+=c*coef
        return {k:c for k,c in u.items() if c}
    e=G[0]
    v={(e,e):F(1)}
    assert avg(push(avg(v),e,t))!=push(avg(v),e,t)
    tests=0
    for seq in product((e,t,r),repeat=3):
        poly={0:v}
        direct=v
        for a,m in zip(seq,(1,2,1)):
            new={}
            direct=push(direct,e,a)
            for i,w in poly.items():
                w=push(w,e,a)
                P=avg(w)
                new[i]=add(new.get(i,{}),P)
                new[i+m]=add(new.get(i+m,{}),add(w,P,-1))
            poly=new
        for n in range(1,6):
            u={}
            for i,w in poly.items():
                a=max(F(0),1-F(i,2*n))*2-max(F(0),1-F(i,n))
                assert a==max(0,min(1,2-F(i,n)))
                u=add(u,w,a)
            assert sum(c*c for c in u.values())<=9
            if n>=4: assert u==direct
            tests+=1
    print("S4 rational smooth projections",tests)

def arithmetic():
    checks=0
    for p in (2,3,5,7,11,13,17,19,23,29):
        for n in range(0,2*p,2):
            nu=1+int(n%p!=0)
            local=F(p*(p-nu),(p-1)**2)
            factor=F(p-1,p-nu)
            assert local*factor==F(p,p-1)
            checks+=1
    for q in (2,3,5,7):
        for D in (1,2,3,5):
            for T in (2,4,8,16):
                for j in (0,1,5,13):
                    pts=sorted({F((a*q**j)%r,r) for r in range(T,2*T) if gcd(r,q)==1
                                for a in range(r) if gcd(a,r)==1})
                    assert len(pts)==sum(gcd(a,r)==1 for r in range(T,2*T) if gcd(r,q)==1 for a in range(r))
                    assert all(y-x>=F(1,4*T*T) for x,y in zip(pts,pts[1:]+[pts[0]+1]))
                    for x in pts:
                        if (D*x).denominator==1: continue
                        h=2
                        while q**(h-2)<x.denominator: h+=1
                        assert any(min(y,1-y)>=F(1,2*q) for y in
                                   ((D*x*q**i)%1 for i in range(h)))
                        checks+=1
    # A thin example from tg:rmk:fmthin. Finite checks of the identity.
    cnt=[]
    for k in (3,6):
        C=5**k-1
        def value(x,side):
            A=not side
            acc=0
            for d in digits(x,5,k):
                u=4-d if side else d
                acc+=d+(-1 if side else 1)*A*((u>=3)+(u==4))
                if u>=3: A=(u==3)
            return acc%3
        count=0
        for x in range(C+1):
            w=digits(x,5,k)
            ok=(value(x,False),value(C-x,True))==(1,2)
            assert ok==(max(w)<3 and sum(w)%3==1)
            count+=ok
        assert count==3**(k-1)
        cnt.append(count)
    assert 3**5>5**3
    print("local factors and rational grids",checks,"thin counts",*cnt)

FULL=(1<<256)-1
UNIT=[1<<(2*j) for j in range(4)]
MASK=[sum(1<<i for i in range(256) if (i//v)%4!=3) for v in UNIT]
OPS=[[(UNIT[j],MASK[j]) for j in range(4) if (d>>j)&1] for d in range(16)]
def rotate(m,d):
    for v,h in OPS[d]:
        m=((m&h)<<v)|((m&~h)>>(3*v))
    return m

def step(row,d):
    out=defaultdict(int)
    for (c,a,b),m in row.items():
        for x in (0,1):
            y=(d-c-x)%2
            out[int(x+c>d),(2*a+x)%4,(2*b+y)%4]|=rotate(m,x*a+4*y*b)
    return dict(out)

def support(row):
    out=0
    for (c,a,b),m in row.items():
        if not c: out|=m
    return out

def lags():
    for i in range(256):
        for d in range(16):
            j=sum((((i//v)+((d>>k)&1))%4)*v for k,v in enumerate(UNIT))
            assert rotate(1<<i,d)==1<<j
    front={0:{(1,1,1):1}}
    bad={}
    levels=[1]
    incomplete=[]
    signatures={}
    for k in range(2,21):
        nxt={}
        nbad=0
        for u,row in front.items():
            for d in (0,1):
                v=u+(d<<(k-1))
                dest=step(row,d)
                if d:
                    m=support(dest)
                    if m!=FULL:
                        bad[v]=m
                        nbad+=1
                if FULL not in dest.values(): nxt[v]=dest
        front=nxt
        levels.append(len(front))
        incomplete.append(nbad)
        if k>=18:
            assert set(front)=={0,1<<(k-1)}
            assert max(m.bit_count() for m in front[0].values())<=128
            signatures[k]={tuple(sorted(r.items())) for r in front.values()}
    assert signatures[18]==signatures[20]
    assert max(bad)==20796 and len(bad)==3146
    assert FULL^bad[20796]==1<<(3+16*3)
    print("lag live levels",*levels)
    print("lag incomplete levels",*incomplete)
    print("lag cycle 18=20; incomplete",len(bad),"last",max(bad),"missing (3,0,3,0)")
    # Independent integer splittings. Hash all masks through the last exception.
    H=sha256()
    V=[(x&(x>>1)).bit_count()%4+4*((x&(x>>2)).bit_count()%4) for x in range(max(bad))]
    bits=[1<<j for j in range(256)]
    for N in range(2,max(bad)+1,2):
        mask=0
        for x in range(1,N,2):
            mask|=bits[V[x]+16*V[N-x]]
            if mask==FULL: break
        assert mask==bad.get(N,FULL)
        H.update(N.to_bytes(2,'little')+mask.to_bytes(32,'little'))
    assert H.hexdigest()=='fb7f1ed77d48b02af0c27328a9cc2cc913712aa7fb84d92ad0ddc289b6b58a6a'
    print("lag direct SHA256",H.hexdigest())

if __name__=='__main__':
    if not __debug__: raise RuntimeError("assertions required")
    faces()
    cube_group()
    boxes()
    cocycles()
    groups()
    arithmetic()
    lags()
    print("PASS")
