"""Exact minimum vertex cover sizes for batches of small graphs.

The cover size of a graph is |V| minus the size of a maximum independent
set (MIS), so the solver computes the MIS size exactly:

* isolated vertices and leaves are reduced away (a leaf, or its only
  neighbour's replacement, can always be taken into some maximum
  independent set);
* each remaining connected component is solved separately;
* bipartite components are finished by Koenig's theorem -- the minimum
  cover equals a maximum matching, found with augmenting paths;
* other components become a maximum-clique problem on the complement
  graph, solved by a Tomita-style branch and bound whose bound is a
  greedy colouring of the complement (equivalently a clique cover of
  the original graph).  Vertices are relabelled by increasing degree
  first, which makes that colouring bound much tighter on irregular
  graphs, and a dynamic minimum-degree greedy independent set seeds
  the lower bound.

Adjacency is kept in Python integer bitmasks throughout, so the hot
loops are a handful of big-int operations per search node.
"""

import os


def _matching_cover(adj, left, comp):
    """Maximum matching size in a bipartite component (Koenig)."""
    match_r = {}

    def augment(u, seen):
        nb = adj[u] & comp
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            if v in seen:
                continue
            seen.add(v)
            w = match_r.get(v, -1)
            if w < 0 or augment(w, seen):
                match_r[v] = u
                return True
        return False

    size = 0
    q = left
    while q:
        lsb = q & -q
        u = lsb.bit_length() - 1
        q ^= lsb
        if augment(u, set()):
            size += 1
    return size


def _mis_clique(adj, comp):
    """MIS size of one non-bipartite component, as max clique of complement."""
    verts = []
    q = comp
    while q:
        lsb = q & -q
        verts.append(lsb.bit_length() - 1)
        q ^= lsb
    degs = [(adj[v] & comp).bit_count() for v in verts]
    order = sorted(range(len(verts)), key=degs.__getitem__)
    verts = [verts[i] for i in order]
    degs = [degs[i] for i in order]
    n = len(verts)
    pos = [0] * 40
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << n) - 1
    adj2 = [0] * n
    cadj = [0] * n
    half = n // 2
    for i, v in enumerate(verts):
        if degs[i] <= half:
            m = 0
            nb = adj[v] & comp
            while nb:
                lsb = nb & -nb
                m |= 1 << pos[lsb.bit_length() - 1]
                nb ^= lsb
            adj2[i] = m
            cadj[i] = full & ~m & ~(1 << i)
        else:
            m = 0
            nb = comp & ~adj[v] & ~(1 << v)
            while nb:
                lsb = nb & -nb
                m |= 1 << pos[lsb.bit_length() - 1]
                nb ^= lsb
            cadj[i] = m
            adj2[i] = full & ~m & ~(1 << i)

    # Dynamic minimum-degree greedy independent set: the lower bound.
    best = 0
    p = full
    while p:
        bv = -1
        bd = 99
        q = p
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            q ^= lsb
            d = (adj2[v] & p).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        best += 1
        p &= ~(adj2[bv] | (1 << bv))

    adj_c = cadj

    def expand(cand, depth):
        nonlocal best
        verts_c = []
        colors = []
        va = verts_c.append
        ca = colors.append
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                va(v)
                ca(color)
                uncolored &= ~lsb
                avail &= ~lsb
                avail &= ~adj_c[v]
        for i in range(len(verts_c) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts_c[i]
            new = cand & adj_c[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(full, 0)
    return best


def cover_size(adj, n):
    """Exact minimum vertex cover size; adj[v] is a neighbour bitmask."""
    alpha = 0
    alive = 0
    min_deg = 99
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
            d = adj[v].bit_count()
            if d < min_deg:
                min_deg = d
        else:
            alpha += 1
    # Leaf / isolated reductions.
    if min_deg <= 1:
        while alive:
            q = alive
            acted = False
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                q ^= lsb
                nb = adj[v] & alive
                d = nb.bit_count()
                if d == 0:
                    alpha += 1
                    alive &= ~lsb
                    acted = True
                    break
                if d == 1:
                    alpha += 1
                    alive &= ~(lsb | nb)
                    acted = True
                    break
            if not acted:
                break
    # Connected components, with a bipartiteness test layered into the flood.
    remaining = alive
    while remaining:
        seed = remaining & -remaining
        comp = seed
        black = seed
        white = 0
        frontier = seed
        bipartite = True
        layer_black = True
        while frontier:
            nb_all = 0
            q = frontier
            while q:
                lsb = q & -q
                nb_all |= adj[lsb.bit_length() - 1]
                q ^= lsb
            if nb_all & frontier:
                bipartite = False
            new = nb_all & remaining & ~comp
            if layer_black:
                if nb_all & black:
                    bipartite = False
                white |= new
            else:
                if nb_all & white:
                    bipartite = False
                black |= new
            comp |= new
            frontier = new
            layer_black = not layer_black
        remaining &= ~comp
        size = comp.bit_count()
        if size == 1:
            alpha += 1
        elif bipartite:
            alpha += size - _matching_cover(adj, black, comp)
        else:
            alpha += _mis_clique(adj, comp)
    return n - alpha


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    idx = 1
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(adj, n)))
    if name.endswith(".in"):
        name = name[:-3] + ".out"
    else:
        name = name + ".out"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name, "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
