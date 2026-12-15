"""Prescribed ends in graph substitutions. Standard-library reference code.

Vertices of the base are integers 0,...,q-1. See README.md for the input
contract. An interval (l,u) of vertex degrees has step 2. None means empty.
The unexpanded solver needs only integer arithmetic.
"""
from collections import namedtuple
from itertools import chain


def degree(lo, hi, parity):
    """Intersect the integers [lo,hi] with one parity class."""
    lo += (parity-lo) % 2
    hi -= (hi-parity) % 2
    return (lo, hi) if lo <= hi else None


def add(x, y):
    if x is None or y is None:
        return None
    return x[0]+y[0], x[1]+y[1]


def residual(target, used):
    if target is None or used is None:
        return None
    lo = target[0]-used[1]
    return degree(max(1, lo), target[1]-used[0], lo)


def overlap(x, y):
    return (x is not None and y is not None and (x[0]-y[0]) % 2 == 0
            and max(x[0], y[0]) <= min(x[1], y[1]))


def excluding(values, op, unit):
    """All ordered products after omitting one entry, not cyclically shifted."""
    left = [unit]
    for v in values:
        left.append(op(left[-1], v))
    right = unit
    ans = [None]*len(values)
    for i in reversed(range(len(values))):
        ans[i] = op(left[i], right)
        right = op(values[i], right)
    return ans


def close(a, b, c, d, e, f):
    """Tight bounds on x, y, y-x, in this order. All intervals here have step 1."""
    if a > b or c > d or e > f or c-b > f or d-a < e:
        return None
    return max(a, c-f), min(b, d-e), max(c, a+e), min(d, b+f), max(e, c-b), min(f, d-a)


def compose(z, w):
    a,b,c,d,e,f = z
    g,h,i,j,k,l = w
    low, high = max(c,g), min(d,h)
    if low > high:
        return None
    return close(max(a,low-f), min(b,high-e), max(i,low+k), min(j,high+l), e+k,f+l)


def flip(z):
    a,b,c,d,e,f = z
    return -b,-a,-d,-c,-f,-e


def half(x, bit):
    """Range of y when x[0] <= bit + 2y <= x[1]."""
    return (x[0]-bit+1)//2, (x[1]-bit)//2


def singleton(vertex_window, lim_left, lim_right):
    # A vertex charges its incoming edge for a possible omission.
    states = set()
    if vertex_window is not None:
        l,u = vertex_window
        for p in (0,1):
            r = (l-p) % 2
            # x_L=p+2y, x_R=r-2z, hence z-y has the following bounds.
            e,f = (p+r-u)//2, (p+r-l)//2
            g,h = half(lim_right,r)
            for free in (0,1):
                a,b = half((max(lim_left[0],1-free),lim_left[1]),p)
                z = close(a,b,-h,-g,e,f)
                if z is not None:
                    states.add((p,r,free,z))
    return 1, states


def concatenate(s, t):
    if s is None:
        return t
    if t is None:
        return s
    odd, left = s
    other_odd, right = t
    answer = set()
    for p,r,b,x in left:
        for i,j,c,y in right:
            if i != r or b+c > 1:
                continue
            z = compose(x,flip(y) if odd else y)
            if z is not None:
                answer.add((p,j,b+c,z))
    return odd ^ other_odd, answer


def finish(segment, last_edge):
    odd, states = segment
    lower = upper = None
    for p,r,budget,z in states:
        # The rightmost edge is the only one not charged in a segment.
        l,h = half((max(last_edge[0],budget),last_edge[1]),r)
        if odd:
            l,h = -h,-l
        a,b,c,d,e,f = z
        out = close(a,b,max(c,l),min(d,h),e,f)
        if out is None:
            continue
        a,b,c,d,e,f = out
        lo,hi = (-f,-e) if odd else (a+c,b+d)
        lo,hi = p+r+2*lo, p+r+2*hi
        if lower is not None and (lo-lower)%2:
            raise ArithmeticError("inconsistent degree parity")
        lower = lo if lower is None else min(lower,lo)
        upper = hi if upper is None else max(upper,hi)
    return None if lower is None else (lower,upper)


def cycle_windows(windows, bounds=None):
    """All outgoing messages. Edge i joins positions i and (i+1) mod n.

    Optional bounds on edges are ordinary nonnegative integer intervals.
    Vertex degrees have step two. A missing vertex window can be excluded
    when computing the answer at that vertex.
    """
    n = len(windows)
    assert n >= 3
    if bounds is None:
        cap = max((x[1] for x in windows if x is not None),default=0)
        bounds = [(0,cap)]*n
    terms = [singleton(windows[i],bounds[i-1],bounds[i]) for i in range(n)]
    prefix = [None]
    for term in terms:
        prefix.append(concatenate(prefix[-1],term))
    suffix = None
    ans = [None]*n
    for i in reversed(range(n)):
        ans[i] = finish(concatenate(suffix,prefix[i]),bounds[i-1])
        suffix = concatenate(terms[i],suffix)
    return ans


def multipartite_windows(parts, windows):
    """Return all block-to-vertex windows as a dict. Parts contain vertex ids."""
    k = sum(map(len,parts))
    # Contributions from other vertices within each part.
    totals, inside = [], {}
    for part in parts:
        values = [windows[v] for v in part]
        inside.update(zip(part,excluding(values,add,(0,0))))
        total = (0,0)
        for val in values:
            total = add(total,val)
        totals.append(total)
    # Aggregate U outside a part, and max_j(U_j+max(L_j,k-1)).
    def combine(a,b):
        if a is None or b is None:
            return None
        return a[0]+b[0], max(a[1],b[1])
    terms = [None if t is None else (t[1],t[1]+max(t[0],k-1)) for t in totals]
    other = excluding(terms,combine,(0,0))
    out = {}
    for part, rest in zip(parts,other):
        window = None
        if rest is not None:
            u,m = rest
            window = degree(max(1,2*(k-1)-u,m-u),u,u)
        for v in part:
            out[v] = residual(window,inside[v])
    return out


class Block(namedtuple("BlockFields","kind data bounds",defaults=(None,))):
    __slots__ = ()

    @property
    def vertices(self):
        if self.kind == "cycle":
            return self.data
        return tuple(chain.from_iterable(self.data))

    def send(self, windows):
        if self.kind == "cycle":
            ans = cycle_windows([windows[v] for v in self.data],self.bounds)
            return dict(zip(self.data,ans))
        if self.kind == "bridge":
            (u,), (v,) = self.data
            def limit(w):
                if w is None or self.bounds is None:
                    return w
                a,b = self.bounds
                return degree(max(1,a,w[0]),min(b,w[1]),w[0])
            return {u: limit(windows[v]), v: limit(windows[u])}
        if self.kind == "parts":
            return multipartite_windows(self.data, windows)
        raise ValueError(self.kind)


def bridge(i,j,bounds=None):
    return Block("bridge",((i,),(j,)),bounds)


def cycle(vertices,bounds=None):
    return Block("cycle",tuple(vertices),bounds)


def parts(*groups):
    return Block("parts",tuple(tuple(g) for g in groups))


def free_degrees(windows, blocks):
    """At each vertex ignore its own window, retain every other constraint."""
    n = len(windows)
    adj = [[] for _ in range(n+len(blocks))]
    for j,block in enumerate(blocks,n):
        for v in block.vertices:
            adj[j].append(v)
            adj[v].append(j)
    order, parent = [0], {0:-1}
    for v in order:
        for u in adj[v]:
            if u == parent[v]:
                continue
            if u in parent:
                raise ValueError("the block incidence graph has a cycle")
            parent[u] = v
            order.append(u)
    if len(order)!=len(adj) or n<2:
        raise ValueError("a connected base of order at least 2 is required")
    msg = {}
    result = [None]*n
    for downward in (False,True):
        for v in (order if downward else reversed(order)):
            if v < n:
                incoming = [msg.get((u,v)) for u in adj[v]]
                rest = excluding(incoming,add,(0,0))
                sent = {u: residual(windows[v],z) for u,z in zip(adj[v],rest)}
                if downward:
                    total = (0,0)
                    for w in incoming:
                        total = add(total,w)
                    result[v] = total
            else:
                sent = blocks[v-n].send({u:msg.get((u,v)) for u in adj[v]})
            for u,val in sent.items():
                if downward or u == parent[v]:
                    msg[v,u] = val
    return result


def path_window(size, minimum, markers):
    return 2*minimum-markers,2*size-markers


def compact_ends(sizes, blocks, start, cliques=()):
    """Indices of all possible end bags, including start when applicable.

    Bags are independent except for the indices in cliques. The start vertex
    itself is always excluded from the represented answer.
    """
    cliques = set(cliques)
    def target(i,h):
        size = sizes[i]
        return path_window(size,max(1,h) if i in cliques else size,h)
    win = [target(i,int(i==start)) for i in range(len(sizes))]
    available = free_degrees(win,blocks)
    return {i for i,z in enumerate(available) if sizes[i] > int(i==start)
            and overlap(z,target(i,1+int(i==start)))}


def cotree_values(tree, fixed=None):
    """Compute the old minimum and all minima for one extra marked leaf.

    Use distinct integer leaves. Each inner node is ('+',a,b) or ('*',a,b)
    for disjoint union and join, respectively. Return (order,minimum,dict).
    """
    stack = [(tree,False)]
    done = []
    records = []
    while stack:
        node, seen = stack.pop()
        if isinstance(node,int):
            record = (1,int(node==fixed),1,node,None,None)
        elif not seen:
            op,a,b = node
            if op not in ('+','*'):
                raise ValueError(op)
            stack.extend(((node,True),(b,False),(a,False)))
            continue
        else:
            op = node[0]
            j,i = done.pop(),done.pop()
            m,r,x = records[i][:3]
            n,s,y = records[j][:3]
            value = x+y if op=='+' else max(1,r+s,x-n+s,y-m+r)
            record = (m+n,r+s,value,op,i,j)
        records.append(record)
        done.append(len(records)-1)
    # Context z -> max(floor,z+delta). Zero is safe for the root identity.
    agenda = [(done[0],0,0)]
    values = {}
    while agenda:
        u,floor,delta = agenda.pop()
        m,r,_,op,i,j = records[u]
        if i is None:
            if op != fixed:
                values[op] = max(floor,1+delta)
            continue
        for x,y in ((i,j),(j,i)):
            size,marks = records[x][:2]
            other,count,base = records[y][:3]
            if op == '+':
                agenda.append((x,floor,delta+base))
            else:
                local = max(1,r+1,base-size+marks+1)
                agenda.append((x,max(floor,local+delta),delta-other+count))
    n,_,a = records[-1][:3]
    return n,a,values


def cograph_ends(trees,blocks,start):
    """All possible endpoint labels. The start is (bag index, leaf label)."""
    i,s = start
    profiles = [cotree_values(t,s if j==i else None) for j,t in enumerate(trees)]
    win = [path_window(n,x,int(j==i)) for j,(n,x,d) in enumerate(profiles)]
    available = free_degrees(win,blocks)
    return {(j,t) for j,(n,x,vals) in enumerate(profiles) for t,y in vals.items()
            if overlap(available[j],path_window(n,y,1+int(j==i)))}


def cotree_histogram(tree):
    """For j = 0,1,2 count the j-element sets by their separated cover size."""
    stack, done = [(tree,False)], []
    while stack:
        node, seen = stack.pop()
        if isinstance(node,int):
            done.append((1,({1:1},{1:1},{})))
        elif not seen:
            op,a,b = node
            if op not in ('+','*'):
                raise ValueError(op)
            stack.extend(((node,True),(b,False),(a,False)))
        else:
            n,B = done.pop()
            m,A = done.pop()
            hist = ({},{},{})
            for i in range(3):
                for j in range(3-i):
                    for x,ca in A[i].items():
                        for y,cb in B[j].items():
                            k = x+y if node[0]=='+' else max(1,i+j,x-n+j,y-m+i)
                            target = hist[i+j]
                            target[k] = target.get(k,0)+ca*cb
            done.append((m+n,hist))
    return done[0]


def pair_count(records,blocks):
    """Count all unordered pairs admitting a Hamilton path, given histograms."""
    base = [path_window(n,next(iter(hist[0])),0) for n,hist in records]
    free = free_degrees(base,blocks)
    count = 0
    for i,(n,hist) in enumerate(records):
        for x,multiplicity in hist[2].items():
            if overlap(free[i],path_window(n,x,2)):
                count += multiplicity
        if i+1 == len(records):
            continue
        for a,num_a in hist[1].items():
            win = base.copy()
            win[i] = path_window(n,a,1)
            possible = free_degrees(win,blocks)
            for j in range(i+1,len(records)):
                m,other = records[j]
                for b,num_b in other[1].items():
                    if overlap(possible[j],path_window(m,b,1)):
                        count += num_a*num_b
    return count


def cograph_pairs(trees,blocks):
    return pair_count([cotree_histogram(t) for t in trees],blocks)


def compact_pairs(sizes,blocks,cliques=()):
    cliques = set(cliques)
    records = []
    for i,n in enumerate(sizes):
        a,b = (1,2) if i in cliques else (n,n)
        records.append((n,({a:1},{a:n},{b:n*(n-1)//2} if n>1 else {})))
    return pair_count(records,blocks)



if __name__ == "__main__":
    # Example 2.3 and Figure 1. Bag 0 contains the independent pair s, u.
    print(sorted(compact_ends([2, 1, 1, 1, 1], [cycle(range(5))], 0)))
