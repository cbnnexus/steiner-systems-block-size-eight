"""Expand and verify a 2-(1128,8,1) design. Python 3.10+, standard library."""
import argparse
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
from hashlib import sha256

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def times(x,y):
    a,b=x
    c,d=y
    return (a*c-b*d)%3,(a*d+b*c)%3

def add(x,y):
    return (x[0]+y[0])%3,(x[1]+y[1])%3

F=[(1,0)]
for _ in range(7):
    F.append(times(F[-1],(1,1)))
F.append((0,0))
H=range(112)
def decode(i):
    z,b = divmod(i,14)
    return b%7,b//7,z

def encode(b,e,z):
    return b%7+7*e+14*z

def group():
    def op(a,c):
        b,e,z=decode(a)
        d,f,u=decode(c)
        return encode(b+(-1)**e*d,e^f,z^u^(e*f))
    def alpha(a):
        b,e,z=decode(a)
        return encode(b,e,z^(z>>1)^(4*e))
    table=[[op(i,j) for j in H] for i in H]
    for i,r in enumerate(table):
        check(sorted(r)==list(H) and r[0]==i and table[0][i]==i,'group')
        for j in H:
            check(alpha(r[j])==table[alpha(i)][alpha(j)],'automorphism')
            check(all(table[r[j]][k]==r[table[j][k]] for k in H),'associativity')
    check(all(alpha(alpha(alpha(alpha(i))))==i for i in H),'order')
    return table,alpha

def rows(src):
    data=src.read_text(encoding='ascii').splitlines()
    check(len(data)==6,'certificate')
    table,alpha=group()
    def image(B):
        return [(alpha(a),times(y,(0,2))) for a,y in B]
    R=[]
    for line in data[:4]:
        raw=list(map(int,line.split()))
        check(len(raw)==14 and all(a in H and y in range(9) for a,y in zip(raw[::2],raw[1::2])),'input')
        B=[(a,F[y]) for a,y in zip(raw[::2],raw[1::2])]
        check([a%7 for a,y in B]==list(range(7)),'transversal')
        for _ in range(4):
            R.append(B)
            B=image(B)
    for line in data[4:]:
        B=list(zip(map(int,line.split()),F[:8],strict=True))
        check(all(a in H for a,y in B),'8-seed')
        R.extend([B,image(B)])
        C=image(image(B))
        check(any({(table[a][s],y) for a,y in B}==set(C) for s in H),'orbit length two')
    inv=[t.index(0) for t in table]
    diff=Counter((table[a][inv[c]],add(y,times(w,(2,0)))) for B in R for (a,y),(c,w) in permutations(B,2))
    check(diff==Counter(product(H,F[:8])),'relative differences')
    print('896 ordered differences OK')
    return R,table

def arc():
    def mul(a,b):
        r=0
        while b:
            if b&1:r^=a
            a=(a<<1)^(19 if a&8 else 0)
            b>>=1
        return r
    M=range(16)
    X=[(x,y) for x,y in product(M,repeat=2)
       if (mul(8,mul(x,x))^mul(x,y)^mul(y,y))<8]
    common=[p for p in X if p[1]==0]
    check(len(X)==120 and len(common)==8,'arc size')
    pos={p:i for i,p in enumerate([p for p in X if p[1]]+common)}
    lines=[]
    for m,b in product(range(17),M):
        B=[i for (x,y),i in pos.items() if (x if m==16 else y^mul(m,x))==b]
        if B:lines.append(sorted(B))
    check(lines[0]==list(range(112,120)),'common line')
    verify(120,lines)
    controls(120,lines)
    return lines

def verify(n,blocks):
    check(len(blocks)*56==n*(n-1),'count')
    degrees=Counter()
    seen=bytearray(n*(n-1)//2)
    for B in blocks:
        check(len(B)==8 and len(set(B))==8 and all(type(x) is int and 0<=x<n for x in B),'block')
        degrees.update(B)
        for i,j in combinations(sorted(B),2):
            k=j*(j-1)//2+i
            check(not seen[k],'repeated pair')
            seen[k]=1
    check(all(7*degrees[x]==n-1 for x in range(n)) and all(seen),'incidence')
    print(n,len(blocks),(n-1)//7,len(seen),'PASS')

def controls(n,blocks):
    a,b=blocks[:2]
    x,y=min(set(a)-set(b)),min(set(b)-set(a))
    changes=[[],[b],[a[:-1]],[a[:-1]+[a[0]]],[a[:-1]+[n]],[a[:-1]+[True]],
             [[y if z==x else z for z in a],[x if z==y else z for z in b]]]
    for edit in changes:
        try:
            verify(n,edit+blocks[2 if len(edit)==2 else 1:])
        except ValueError:
            continue
        raise AssertionError('damaged design accepted')
    print(n,'rejected all seven negative controls')

def build(src):
    R,table=rows(src)
    lines=arc()
    blocks=[]
    for t,B in enumerate(R):
        for s,delta in product(H,F):
            b,e,z=decode(s)
            end=[1008+7*t+((-1)**e*b)%7] if t<16 else []
            blocks.append([112*F.index(add(y,delta))+table[a][s] for a,y in B]+end)
    seen=set()
    for B in blocks:
        check(len(set(x//112 for x in B))==8,'group collision')
        seen.update(combinations(sorted(B),2))
    check(len(blocks)==20160 and len(seen)==45*112**2,'GDD')
    print('10 groups,',len(seen),'cross pairs')
    blocks.append(list(range(1120,1128)))
    for g in range(10):
        for B in lines[1:]:
            blocks.append([112*g+x if x<112 else 1008+x for x in B])
    verify(1128,blocks)
    controls(1128,blocks)
    return blocks

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seed',nargs='?',type=Path,default=Path(__file__).with_name('seed1128.txt'))
    parser.add_argument('--export',type=Path)
    args=parser.parse_args()
    data=build(args.seed)
    buf=''.join(','.join(map(str,row))+'\n' for row in data).encode('ascii')
    print(sha256(buf).hexdigest())
    if args.export:
        with args.export.open('xb') as f:
            f.write(buf)
