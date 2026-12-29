"""Exact construction and verification of S(2,8,2241). Python 3.10+."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

SHORT = [
    [0,8,52,0,64,1,108,6,136,5,174,3,215,2],
    [0,8,48,0,78,3,108,7,131,6,171,2,209,4],
    [0,8,48,3,66,0,124,5,150,4,181,6,205,2],
    [0,8,61,0,80,1,97,6,128,7,178,2,210,5],
]
LONG = [
    [0,195,12,207,8,203,4,199],
    [0,193,15,198,0,193,15,198],
    [0,24,6,21,11,19,13,30],
    [0,27,183,77,1,26,182,76],
    [0,137,151,52,2,139,149,54],
]
# First design over Z_5 x Z_5 x Z_9 on p. 2 of I. Hetman,
# There exist Steiner systems S(2,8,225) and S(2,9,289), arXiv:2509.10673v4.
FILL = [
    [0,1,12,42,103,117,403,447],
    [0,2,146,227,245,315,337,416],
    [0,3,121,137,204,304,427,431],
    [0,4,21,31,213,238,328,343],
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def op(x,y):
    b,e,z = x//32,(x>>4)&1,(x>>2)&3
    c,f,w = y//32,(y>>4)&1,(y>>2)&3
    return 32*((b+(-1)**e*c)%7)+16*(e^f)+4*((z+(-1)**e*w+2*e*f)%4)+((x^y)&3)


def quaternion_rows():
    V = [(1,0),(0,1),(1,1),(2,1),(2,0),(0,2),(2,2),(1,2),(0,0)]
    add = [[V.index(((a+c)%3,(b+d)%3)) for c,d in V] for a,b in V]
    def act(g,x,y):
        a,b = V[y]
        if g&2:
            x ^= ((x&16)>>3)^((x&1)<<3)
            a,b = a+b,a-b
        if g&1:
            x = 32*((-(x//32))%7)+((x%32)^((x>>4)&1)^((x&2)<<2))
            a,b = -b,a
        if g&4:
            a,b = -a,-b
        return x,V.index((a%3,b%3))
    rows = []
    for line in SHORT:
        seed = list(zip(line[::2],line[1::2],strict=True))
        for g in range(8):
            row = [act(g,x,y) for x,y in seed]
            require(sorted(x//32 for x,y in row)==list(range(7)), 'transversal')
            rows.append(row)
    for line,images in zip(LONG,[(0,),(0,),(0,1),(0,2),(0,1)],strict=True):
        for g in images:
            rows.append([act(g,x,y) for y,x in enumerate(line)])
    require(len(rows)==40, 'row count')
    return rows,add


def crossing():
    rows,add = quaternion_rows()
    H = range(224)
    table = [[op(x,y) for y in H] for x in H]
    for x,row in enumerate(table):
        require(row[0]==x and table[0][x]==x and sorted(row)==list(H),'group law')
        for y,xy in enumerate(row):
            require(table[xy]==[row[t] for t in table[y]],'associativity')
    inv = [r.index(0) for r in table]
    neg = [r.index(8) for r in add]
    D = Counter((table[h][inv[k]],add[y][neg[z]]) for row in rows
                for (h,y),(k,z) in permutations(row,2))
    require(D==Counter(product(H,range(8))),'right quotients')
    for r,row in enumerate(rows):
        for s,t in product(H,range(9)):
            block = [224*add[y][t]+table[h][s] for h,y in row]
            if r<32:
                block.append(2016+7*r+((-1)**(s//16)*(s//32))%7)
            yield block


def filling():
    W = list(product(range(5),range(5),range(9)))
    for line in FILL:
        seed = [(x//100,x//10%10,x%10) for x in line]
        require(all(p in W for p in seed),'filling labels')
        for a,b,c in W:
            yield [45*((a+x)%5)+9*((b+y)%5)+(c+z)%9 for x,y,z in seed]


def exact(blocks,v,g=1):
    require(type(v) is int and type(g) is int and v>=8 and g>0 and v%g==0,'parameters')
    require(len(blocks)*56==v*(v-g),'block count')
    deg = [0]*v
    pairs = bytearray(v*v)
    for row in blocks:
        require(len(row)==8 and all(type(x) is int and 0<=x<v for x in row)
                and len(set(row))==8, 'block')
        for x in row:
            deg[x]+=1
        for x,y in combinations(sorted(row),2):
            if x//g==y//g or pairs[v*x+y]:
                raise ValueError(('forbidden or repeated pair',x,y))
            pairs[v*x+y]=1
    require(all(t*7==v-g for t in deg),'degree')
    for y in range(v):
        require(pairs[y*v+(1+y//g)*g:(y+1)*v]==bytes([1])*(v-(1+y//g)*g),'missing pair')
    return len(blocks),deg[0],pairs.count(1)


def negative(blocks,v):
    a,b = blocks[:2]
    changes = [blocks[1:], [a]+blocks, [b]+blocks[1:],
               [a[1:]]+blocks[1:], [[False]+a[1:]]+blocks[1:],
               [[v]+a[1:]]+blocks[1:], [[a[1]]+a[1:]]+blocks[1:]]
    x,y = next((x,y) for x in a for y in b if x not in b and y not in a)
    changes.append([[y if t==x else t for t in a],[x if t==y else t for t in b]]+blocks[2:])
    for test in changes:
        try:
            exact(test,v)
        except ValueError:
            continue
        raise RuntimeError('damaged design accepted')
    print('Rejected',len(changes),'damaged copies at',v)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export',type=Path)
    args=parser.parse_args()
    blocks=list(crossing())
    print('PASS 1792 differences, 224^10',exact(blocks,2240,224))
    small=list(filling())
    print('PASS Hetman 225',exact(small,225))
    negative(small,225)
    for g in range(10):
        blocks.extend([[224*g+x if x<224 else 2240 for x in row] for row in small])
    print('PASS 2241',exact(blocks,2241))
    negative(blocks,2241)
    data=''.join(','.join(map(str,row))+'\n' for row in blocks).encode('ascii')
    print('SHA-256',sha256(data).hexdigest())
    if args.export:
        with args.export.open('xb') as f:
            f.write(data)


if __name__=='__main__':
    main()

