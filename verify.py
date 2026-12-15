"""Independent finite checks for ends.py. No third-party packages are needed."""
from itertools import product, combinations
from random import Random
from ends import (cograph_pairs, compact_pairs, bridge, cycle, parts, compact_ends, cograph_ends, cycle_windows,
                  multipartite_windows)

SEED = 210702
rng = Random(SEED)


def check(condition, *details):
    if not condition:
        raise AssertionError(details)


def values(w):
    return () if w is None else range(w[0],w[1]+1,2)


def brute_cycle(win,bounds,p):
    # Choose the first edge, then each interior vertex degree fixes its next edge.
    n = len(win)
    possible = set()
    for a in range(bounds[p][0],bounds[p][1]+1):
        reach = {(a,int(a==0))}
        for j in range(1,n):
            i = (p+j)%n
            l,u = bounds[i]
            reach = {(d-x,b+int(d==x)) for x,b in reach for d in values(win[i])
                     if l <= d-x <= u and b+int(d==x) <= 1}
        possible.update(a+x for x,b in reach)
    return possible


OPTIONS = [(l,u) for l in range(1,5) for u in range(l,5,2)]


def cycles():
    cases = 0
    for n in range(3,8):
        for j,other in enumerate(product(OPTIONS,repeat=n-1)):
            root = j%n
            # This input is ignored at the root. Vary it to exercise composition.
            ww = list(other)
            ww.insert(root, None if j%7==0 else OPTIONS[j%len(OPTIONS)])
            got = cycle_windows(ww)[root]
            ref = brute_cycle(ww,[(0,4)]*n,root)
            check(set(values(got))==ref,"cycle",ww,root,got,ref)
            cases += 1
    print("Exhaustive rooted cycle inputs:",cases,flush=True)
    count = 0
    for _ in range(2500):
        n = rng.randint(3,14)
        ww,bounds = [],[]
        for v in range(n):
            l = rng.randint(1,6)
            ww.append((l,l+2*rng.randint(0,4)))
            r = rng.choice([0,0,0,0,1,2,3])
            bounds.append((r,r+rng.randint(0,11)))
        out = cycle_windows(ww,bounds)
        for p,w in enumerate(out):
            ref = brute_cycle(ww,bounds,p)
            check(set(values(w))==ref,"bounded cycle",ww,bounds,p,w,ref)
            count += 1
    print("Random bounded cycle root tests:",count,flush=True)


def connected(adj,subset):
    if not subset:
        return True
    seen = {min(subset)}
    stack = list(seen)
    while stack:
        v = stack.pop()
        new = (adj[v]&subset)-seen
        stack.extend(new)
        seen |= new
    return seen==subset


def splits(n,low=1):
    if not n:
        yield ()
    for i in range(low,n+1):
        for tail in splits(n-i,i):
            yield (i,)+tail


def brute_parts(groups,root,degs):
    """Enumerate internal edge multiplicities. Root edges are then forced."""
    n = sum(map(len,groups))
    part = {v:i for i,g in enumerate(groups) for v in g}
    others = [v for v in range(n) if v!=root]
    edges = [(v,w) for v,w in combinations(others,2) if part[v]!=part[w]]
    rem = dict(zip(others,degs))
    adj = [set() for _ in range(n)]
    answer = set()
    def visit(i):
        if i==len(edges):
            if any(rem[v] for v in others if part[v]==part[root]):
                return
            used = [v for v in others if rem[v]]
            for v in used:
                adj[v].add(root)
                adj[root].add(v)
            if connected(adj,set(range(n))):
                answer.add(sum(rem.values()))
            for v in used:
                adj[v].remove(root)
                adj[root].remove(v)
            return
        a,b = edges[i]
        visit(i+1)
        adj[a].add(b)
        adj[b].add(a)
        for m in range(1,min(rem[a],rem[b])+1):
            rem[a]-=m
            rem[b]-=m
            visit(i+1)
            rem[a]+=m
            rem[b]+=m
        adj[a].remove(b)
        adj[b].remove(a)
    visit(0)
    return answer


def multipartite():
    cases = 0
    for n in range(2,6):
        for sizes in splits(n):
            if len(sizes)==1:
                continue
            groups = [tuple(range(sum(sizes[:i]),sum(sizes[:i+1]))) for i in range(len(sizes))]
            for p in range(n):
                table = {ds:brute_parts(groups,p,ds) for ds in product(range(1,5),repeat=n-1)}
                for w in product(OPTIONS,repeat=n-1):
                    win = list(w)
                    win.insert(p,None)
                    ref = set().union(*(table[d] for d in product(*map(values,w))))
                    got = multipartite_windows(groups,win)[p]
                    check(set(values(got))==ref,"multipartite",groups,win,p,got,ref)
                    cases += 1
    print("Exhaustive rooted multipartite inputs:",cases,flush=True)


def classify(adj):
    # Brute force biconnected sets, retaining only the maximal ones.
    n = len(adj)
    if not connected(adj,set(range(n))):
        return None
    blocks,found = [],[]
    for k in range(n,1,-1):
        for seq in combinations(range(n),k):
            s = set(seq)
            if any(s<=t for t in found) or not connected(adj,s):
                continue
            if any(not connected(adj,s-{v}) for v in s):
                continue
            found.append(s)
            if k==2:
                blocks.append(bridge(*seq))
            elif all(len(adj[v]&s)==2 for v in s):
                order = [min(s)]
                while len(order)<k:
                    order.append(min((adj[order[-1]]&s)-set(order)))
                blocks.append(cycle(order))
            else:
                classes = {tuple(sorted(s-adj[v])) for v in s}
                if sum(map(len,classes))!=k:
                    return None
                blocks.append(parts(*sorted(classes)))
    return blocks


def bases(n):
    edges = list(combinations(range(n),2))
    for mask in range(1<<len(edges)):
        adj = [set() for _ in range(n)]
        for i,(v,w) in enumerate(edges):
            if mask>>i & 1:
                adj[v].add(w)
                adj[w].add(v)
        blocks = classify(adj)
        if blocks:
            yield adj,blocks


def ends_dp(adj,start):
    """Subsets and masks of last vertices. No projection onto the base."""
    n = len(adj)
    full = (1<<n)-1
    table = [0]*(1<<n)
    table[1<<start] = 1<<start
    for used,last in enumerate(table):
        neighbours = 0
        while last:
            bit = last & -last
            neighbours |= adj[bit.bit_length()-1]
            last ^= bit
        new = neighbours & (full ^ used)
        while new:
            bit = new & -new
            table[used|bit] |= bit
            new ^= bit
    return {i for i in range(n) if table[full]>>i & 1}


def expanded(adj,internal):
    labels = [(j,v) for j,d in enumerate(internal) for v in d]
    graph = [sum(1<<i for i,(k,w) in enumerate(labels)
                 if k in adj[j] or (j==k and w in internal[j][v])) for j,v in labels]
    return labels,graph


def small():
    nbase,ninst,nstart,npair,nhit = 0,0,0,0,0
    for n in range(2,6):
        for adj,blocks in bases(n):
            nbase += 1
            for typ in product(range(3),repeat=n):
                sizes = [1+int(t>0) for t in typ]
                if sum(sizes)>8:
                    continue
                cl = {j for j,t in enumerate(typ) if t==2}
                bags = [{v:({1-v} if j in cl else set()) for v in range(size)}
                        for j,size in enumerate(sizes)]
                labels,graph = expanded(adj,bags)
                ninst += 1
                pair_sum = 0
                for s in range(n):
                    pos = labels.index((s,0))
                    ref = ends_dp(graph,pos)
                    got = compact_ends(sizes,blocks,s,cl)
                    actual = {v for v,(j,l) in enumerate(labels) if j in got and v!=pos}
                    check(actual==ref,"substitution",blocks,typ,s,ref,got)
                    nstart += 1
                    npair += len(graph)-1
                    nhit += len(ref)
                    pair_sum += sizes[s]*len(ref)
                check(2*compact_pairs(sizes,blocks,cl)==pair_sum,'small pair count',typ,blocks)
    print("Labelled bases, substitutions, start representatives, ordered pairs, feasible:",
          nbase,ninst,nstart,npair,nhit,flush=True)


def random_tree(size):
    forest = [(i,{i:set()}) for i in range(size)]
    while len(forest)>1:
        rng.shuffle(forest)
        a,ga = forest.pop()
        b,gb = forest.pop()
        op = rng.choice(['+','*'])
        if op=='*':
            for u in ga:
                ga[u].update(gb)
            for v in gb:
                gb[v].update(ga)
        forest.append(((op,a,b),{**ga,**gb}))
    return forest[0]


def cographs():
    chosen = [*bases(2),*bases(3),*bases(4),*bases(5)]
    queries = pairs = 0
    for _ in range(450):
        adj,blocks = rng.choice(chosen)
        sizes = [1]*len(adj)
        for j in range(rng.randint(2,11-len(adj))):
            sizes[rng.randrange(len(adj))] += 1
        trees,bags = zip(*(random_tree(m) for m in sizes))
        labels,graph = expanded(adj,bags)
        pair_sum = 0
        for s,lab in enumerate(labels):
            ref = {labels[i] for i in ends_dp(graph,s)}
            got = cograph_ends(trees,blocks,lab)
            check(got==ref,"cographs",trees,blocks,lab,got,ref)
            queries += 1
            pairs += len(graph)-1
            pair_sum += len(ref)
        check(2*cograph_pairs(trees,blocks)==pair_sum,'cotree pair count',trees,blocks)
    print("Random cotree instances, starts, ordered pairs:",450,queries,pairs,flush=True)


def mixed():
    cases = pairs = 0
    for _ in range(240):
        order = 1
        blocks = []
        edges = []
        target = rng.randint(6,10)
        while order < target:
            v = rng.randrange(order)
            r = rng.randint(1,min(target-order,6))
            ids = [v]+list(range(order,order+r))
            order += r
            if r==1:
                blocks.append(bridge(*ids))
                edges.append(tuple(ids))
            elif r>=3 and rng.randrange(3)==0:
                cut = rng.randint(2,len(ids)-2)
                groups = [ids[:cut],ids[cut:]]
                if len(groups[1])>=3 and rng.randrange(2):
                    groups.append([groups[1].pop()])
                blocks.append(parts(*groups))
                for a,b in combinations(groups,2):
                    edges.extend(product(a,b))
            else:
                blocks.append(cycle(ids))
                edges.extend(zip(ids,ids[1:]+ids[:1]))
        adj = [set() for _ in range(order)]
        for a,b in edges:
            adj[a].add(b)
            adj[b].add(a)
        sizes = [1]*order
        for j in range(rng.randint(0,12-order)):
            sizes[rng.randrange(order)] += 1
        trees,bags = zip(*(random_tree(m) for m in sizes))
        labels,graph = expanded(adj,bags)
        pair_sum = 0
        for s,lab in enumerate(labels):
            ref = {labels[i] for i in ends_dp(graph,s)}
            got = cograph_ends(trees,blocks,lab)
            check(got==ref,"mixed",trees,blocks,lab,got,ref)
            cases += 1
            pairs += len(graph)-1
            pair_sum += len(ref)
        check(2*cograph_pairs(trees,blocks)==pair_sum,'cotree pair count',trees,blocks)
    print("Random larger bases, starts, ordered pairs:",240,cases,pairs,flush=True)


def regression():
    trees = (0, ('*', ('+', 0, 1), ('+', 2, 3)), ('*', 0, 1), 0, ('+', 1, 0))
    blocks = [cycle((1,2,4)),bridge(0,2),bridge(2,3)]
    result = cograph_ends(trees,blocks,(0,0))
    check(result=={(1,2),(4,0),(4,1),(1,1),(3,0),(1,0),(1,3)},"nested join")
    k = 10**80
    check(compact_ends([k,k],[bridge(0,1)],0)=={1},"large equal sizes")
    check(compact_ends([k+1,k],[bridge(0,1)],0)=={0},"large unequal sizes")
    check(compact_ends([k+1,k],[bridge(0,1,(0,2*k-1))],0)==set(),"capacity")
    check(compact_ends([2,1,1,1,1],[cycle(range(5))],0)=={0,2,3},"pentagon")
    check(compact_pairs([k,k],[bridge(0,1)])==k*k,"large pair count")
    print("Nested cotree, large integers, bridge capacity and pentagon passed.",flush=True)


def gap():
    # Path 0 ... 9, two chords, and an independent bag replacing r.
    possible = []
    for k in range(2,6):
        edges = [(v,v+1) for v in range(9)]+[(1,5),(4,8)]
        edges += [(v,w) for v in range(10,10+k) for w in (0,3,6,9)]
        adj = [0]*(10+k)
        for i,j in edges:
            adj[i] |= 1<<j
            adj[j] |= 1<<i
        if 11 in ends_dp(adj,10):
            possible.append(k)
    check(possible==[2,4],"gap",possible)
    print("Feasible bag sizes among 2,3,4,5 in the planar example:",possible,flush=True)


if __name__=="__main__":
    cycles()
    multipartite()
    small()
    cographs()
    mixed()
    gap()
    regression()
    print("Pair counts agree on all 74983 exhaustive and 690 random substitutions.")
    print("All checks passed.")
