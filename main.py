import os
import sys

BIT = tuple(1 << i for i in range(64))


def _bits(mask):
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out


def _max_matching(n, adj, color):
    # Kuhn augmenting paths from the colour-0 side; n <= 40.
    adj_list = [None] * n
    left = []
    for v in range(n):
        if color[v] == 0:
            lst = _bits(adj[v])
            adj_list[v] = lst
            left.append((len(lst), v))
    left.sort()
    match_r = [-1] * n

    def augment(u, seen):
        for w in adj_list[u]:
            if seen[w]:
                continue
            seen[w] = True
            mu = match_r[w]
            if mu < 0 or augment(mu, seen):
                match_r[w] = u
                return True
        return False

    total = 0
    for _, u in left:
        seen = [False] * n
        if augment(u, seen):
            total += 1
    return total


def _solve_subgraph(n, adj):
    # Exact minimum vertex cover of one connected, min-degree >= 2 graph
    # given by local adjacency bitmasks adj[0..n-1].
    if n == 1:
        return 0
    bit = BIT

    # Bipartite check (BFS colouring); if bipartite, Koenig: cover = matching.
    color = [-1] * n
    color[0] = 0
    stack = [0]
    bipartite = True
    while stack:
        v = stack.pop()
        cv = color[v] ^ 1
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if color[w] < 0:
                color[w] = cv
                stack.append(w)
            elif color[w] != cv:
                bipartite = False
                stack = []
                break
    if bipartite:
        return _max_matching(n, adj, color)

    # Non-bipartite: maximum independent set of G = maximum clique of the
    # complement H.  Tomita-style branch and bound over bitmasks, with a
    # greedy colouring bound on H (colour classes are independent sets in H,
    # so a clique meets each class at most once).
    full = (1 << n) - 1

    # On sparse graphs whose degrees vary a lot, numbering the vertices by
    # ascending degree in G (descending degree in H) makes the greedy
    # colouring of H tighter; on regular or dense graphs it only costs time.
    degs = [adj[i].bit_count() for i in range(n)]
    if max(degs) - min(degs) >= 4 and sum(degs) <= 7 * n:
        verts = sorted(range(n), key=degs.__getitem__)
        pos = [0] * n
        for i, v in enumerate(verts):
            pos[v] = i
        radj = [0] * n
        for i, v in enumerate(verts):
            m = 0
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                w = lsb.bit_length() - 1
                nb ^= lsb
                m |= bit[pos[w]]
            radj[i] = m
        adj = radj

    hadj = [full ^ bit[i] ^ adj[i] for i in range(n)]

    # Lower bounds for the clique size: a dynamic minimum-degree independent
    # set of G and a dynamic maximum-degree clique of H.
    mask = full
    best = 0
    while mask:
        pick = -1
        pick_deg = n + 1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d < pick_deg:
                pick_deg = d
                pick = v
                if d == 0:
                    break
        best += 1
        mask &= ~(bit[pick] | adj[pick])
    mask = full
    cnt = 0
    while mask:
        pick = -1
        pick_deg = -1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (hadj[v] & mask).bit_count()
            if d > pick_deg:
                pick_deg = d
                pick = v
        cnt += 1
        mask &= hadj[pick]
    if cnt > best:
        best = cnt

    def color_sort(cmask):
        order = []
        colors = []
        oa = order.append
        ca = colors.append
        color = 0
        p = cmask
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                oa(v)
                ca(color)
                p &= ~lsb
                avail &= ~lsb
                avail &= ~hadj[v]
        return order, colors

    def expand(cmask, order, colors, depth):
        nonlocal best
        while order:
            if depth + colors[-1] <= best:
                return
            v = order.pop()
            colors.pop()
            new_mask = cmask & hadj[v]
            if new_mask:
                if depth + 1 + new_mask.bit_count() > best:
                    no, nc = color_sort(new_mask)
                    expand(new_mask, no, nc, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cmask &= ~bit[v]

    order, colors = color_sort(full)
    if colors[-1] > best:
        expand(full, order, colors, 0)
    return n - best


def _solve_component(comp_mask, adj, graph_n):
    # One connected component of the original graph (global vertex bits).
    bit = BIT
    if comp_mask == (1 << graph_n) - 1:
        ladj = adj
        n = graph_n
    else:
        verts = _bits(comp_mask)
        n = len(verts)
        pos = {}
        for i, v in enumerate(verts):
            pos[v] = i
        ladj = [0] * n
        for i, v in enumerate(verts):
            m = 0
            nb = adj[v] & comp_mask
            while nb:
                lsb = nb & -nb
                w = lsb.bit_length() - 1
                nb ^= lsb
                m |= bit[pos[w]]
            ladj[i] = m

    # Kernelisation: a degree-0 vertex is never in a minimum cover; a
    # degree-1 vertex's neighbour can always be taken into some minimum
    # cover (the leaf itself into some maximum independent set).
    mask = (1 << n) - 1
    cover = 0
    while True:
        target = -1
        target_deg = 2
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (ladj[v] & mask).bit_count()
            if d < target_deg:
                target_deg = d
                target = v
                if d == 0:
                    break
        if target < 0:
            break
        if target_deg == 0:
            mask &= ~bit[target]
        else:
            u = (ladj[target] & mask).bit_length() - 1
            cover += 1
            mask &= ~(bit[target] | bit[u])

    # Solve each remaining connected piece exactly.
    full_local = (1 << n) - 1
    while mask:
        lsb = mask & -mask
        seed = lsb.bit_length() - 1
        sub = bit[seed]
        frontier = sub
        while frontier:
            grow = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                grow |= ladj[v]
            frontier = grow & mask & ~sub
            sub |= frontier
        mask &= ~sub
        if sub == full_local:
            cover += _solve_subgraph(n, ladj)
            continue
        sverts = _bits(sub)
        sn = len(sverts)
        if sn == 1:
            continue
        spos = {}
        for i, v in enumerate(sverts):
            spos[v] = i
        sadj = [0] * sn
        for i, v in enumerate(sverts):
            m = 0
            nb = ladj[v] & sub
            while nb:
                b = nb & -nb
                w = b.bit_length() - 1
                nb ^= b
                m |= bit[spos[w]]
            sadj[i] = m
        cover += _solve_subgraph(sn, sadj)
    return cover


def _solve_graph(n, adj):
    bit = BIT
    total = 0
    rest = 0
    for i in range(n):
        if adj[i]:
            rest |= bit[i]
    while rest:
        lsb = rest & -rest
        seed = lsb.bit_length() - 1
        comp = bit[seed]
        frontier = comp
        while frontier:
            grow = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                grow |= adj[v]
            frontier = grow & rest & ~comp
            comp |= frontier
        rest &= ~comp
        total += _solve_component(comp, adj, n)
    return total


def _solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    bit = BIT
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        out.append(str(_solve_graph(n, adj)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_name = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_name = name
            break
    if in_name is None and names:
        in_name = sorted(names)[0]
    if in_name is None:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.write(_solve_batch(data))
        return
    with open(os.path.join(in_dir, in_name), "rb") as f:
        data = f.read()
    result = _solve_batch(data)
    os.makedirs(out_dir, exist_ok=True)
    if in_name.endswith(".in"):
        out_name = in_name[:-3] + ".out"
    else:
        out_name = in_name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write(result)


if __name__ == "__main__":
    main()
