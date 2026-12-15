import os

BIT = [1 << i for i in range(40)]


def mis_cover(adj, comp, k):
    # Minimum vertex cover of one component, via maximum independent set:
    # take every vertex of degree <= 1 into the independent set, otherwise
    # branch on a vertex of maximum degree (take it, or drop it).
    def search(p):
        add = 0
        while p:
            best_v = -1
            best_d = -1
            low_v = -1
            m = p
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                d = (adj[v] & p).bit_count()
                if d <= 1:
                    low_v = v
                    break
                if d > best_d:
                    best_d = d
                    best_v = v
                m ^= lsb
            if low_v < 0:
                break
            add += 1
            p &= ~(adj[low_v] | BIT[low_v])
        if not p:
            return add
        v = best_v
        take = 1 + search(p & ~(adj[v] | BIT[v]))
        skip = search(p & ~BIT[v])
        return add + (take if take > skip else skip)

    return k - search(comp)


def bbmc_cover(adj, comp, k, verts, degs, relabel):
    # Minimum vertex cover = k - (maximum clique of the complement graph),
    # found by bitmask branch and bound with a greedy colouring bound
    # (Tomita-style).  Optionally relabel vertices by increasing degree
    # first: that ordering makes the colouring bound much stronger on
    # sparse random graphs.
    if relabel:
        order = [v for _, v in sorted(zip(degs, verts))]
        pos = [0] * 40
        for i, v in enumerate(order):
            pos[v] = i
        src = adj
        adj = [0] * k
        for i, v in enumerate(order):
            m = src[v]
            a = 0
            while m:
                lsb = m & -m
                a |= BIT[pos[lsb.bit_length() - 1]]
                m ^= lsb
            adj[i] = a
        comp = (1 << k) - 1
        verts = list(range(k))
    adjc = [0] * (verts[-1] + 1)
    for v in verts:
        adjc[v] = comp & ~adj[v] & ~BIT[v]
    # Greedy cliques of the complement (independent sets of the original),
    # scanning from the lowest and from the highest vertex, give a first
    # lower bound for the clique size.
    best = 0
    avail = comp
    while avail:
        lsb = avail & -avail
        best += 1
        avail &= adjc[lsb.bit_length() - 1]
    avail = comp
    size = 0
    while avail:
        v = avail.bit_length() - 1
        size += 1
        avail &= adjc[v]
    if size > best:
        best = size
    adjci = [a | BIT[i] for i, a in enumerate(adjc)]

    def expand(rsize, p, adjc=adjc, adjci=adjci):
        nonlocal best
        vl = []
        colors = []
        va = vl.append
        ca = colors.append
        rest = p
        color = 0
        while rest:
            color += 1
            q = rest
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                va(v)
                ca(color)
                rest ^= lsb
                q &= ~adjci[v]
        for i in range(len(vl) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = vl[i]
            new_p = p & adjc[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > best:
                best = rsize + 1
            p ^= BIT[v]

    expand(0, comp)
    return k - best



def matching_cover(adj, side_a):
    # Bipartite component: by Koenig's theorem the minimum vertex cover
    # equals a maximum matching, found with Kuhn's augmenting paths after
    # a greedy matching.
    verts = []
    m = side_a
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=lambda v: adj[v].bit_count())
    match_to = [-1] * 40
    matched_a = [False] * 40
    result = 0
    for u in verts:
        mm = adj[u]
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            if match_to[v] < 0:
                match_to[v] = u
                matched_a[u] = True
                result += 1
                break
            mm ^= lsb

    def augment(u, seen):
        mm = adj[u]
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if seen[v]:
                continue
            seen[v] = True
            if match_to[v] < 0 or augment(match_to[v], seen):
                match_to[v] = u
                return True
        return False

    for u in verts:
        if not matched_a[u] and augment(u, [False] * 40):
            result += 1
    return result


def solve_graph(adj, n):
    cand = 0
    for v in range(n):
        if adj[v]:
            cand |= BIT[v]
    total = 0
    rest = cand
    while rest:
        # Extract one connected component, 2-colouring it on the way.
        lsb = rest & -rest
        side_a = lsb
        side_b = 0
        seen = lsb
        frontier = lsb
        on_a = True
        bipartite = True
        while frontier:
            nb = 0
            m = frontier
            while m:
                bit = m & -m
                nb |= adj[bit.bit_length() - 1]
                m ^= bit
            nb &= rest
            if on_a:
                if nb & side_a:
                    bipartite = False
                frontier = nb & ~seen
                side_b |= frontier
            else:
                if nb & side_b:
                    bipartite = False
                frontier = nb & ~seen
                side_a |= frontier
            seen |= frontier
            on_a = not on_a
        comp = seen
        rest &= ~comp
        k = comp.bit_count()
        if k == 2:
            total += 1
            continue
        verts = []
        degs = []
        deg_sum = 0
        deg_sq = 0
        m = comp
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            d = adj[v].bit_count()
            verts.append(v)
            degs.append(d)
            deg_sum += d
            deg_sq += d * d
            m ^= bit
        avg = deg_sum / k
        if bipartite and avg >= 3.2:
            total += matching_cover(adj, side_a)
        elif avg < 2.6 or (avg <= 4.0 and deg_sq * k - deg_sum * deg_sum > 0.36 * k * k):
            total += mis_cover(adj, comp, k)
        elif 4.0 < avg <= 9.5 and deg_sq * k - deg_sum * deg_sum > 3.24 * k * k:
            total += bbmc_cover(adj, comp, k, verts, degs, True)
        else:
            total += bbmc_cover(adj, comp, k, verts, degs, False)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        for u, v in zip(nums[pos:end:2], nums[pos + 1:end:2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        pos = end
        out.append(str(solve_graph(adj, n)))
    return "\n".join(out) + "\n"


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as f:
        f.write(solve(data))


if __name__ == "__main__":
    main()
