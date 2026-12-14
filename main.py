import os
import sys


BITS = [1 << i for i in range(64)]


def greedy_independent(adj, rem):
    """Lower bound on the independence number: repeatedly take a
    minimum-degree vertex."""
    count = 0
    while rem:
        best_v = -1
        best_d = 100
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (adj[v] & rem).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
            m ^= lsb
        count += 1
        rem &= ~(adj[best_v] | (1 << best_v))
    return count


def mis_size(adj, comp):
    """Exact maximum independent set size of one connected component
    (given as a vertex bitmask).

    An independent set of the graph is a clique of its complement, so
    this is a Tomita-style maximum-clique branch and bound on the
    complement: candidates are colour-sorted (partitioned into
    independent sets of the complement, i.e. cliques of the graph)
    and each vertex is branched on with its colour number as the
    bound.  A greedy minimum-degree independent set seeds the
    incumbent.  When degrees vary widely, vertices are first
    relabelled by increasing degree, which makes the colouring
    markedly tighter; on near-regular components that relabelling
    buys nothing and is skipped."""
    verts = []
    degs = []
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        verts.append(v)
        degs.append((adj[v] & comp).bit_count())
        m ^= lsb
    if max(degs) - min(degs) >= 3:
        order = sorted(range(len(verts)), key=degs.__getitem__)
        verts = [verts[i] for i in order]
        index = {v: i for i, v in enumerate(verts)}
        new_adj = [0] * len(verts)
        for i, v in enumerate(verts):
            mask = 0
            nbrs = adj[v] & comp
            while nbrs:
                lsb = nbrs & -nbrs
                mask |= BITS[index[lsb.bit_length() - 1]]
                nbrs ^= lsb
            new_adj[i] = mask
        adj = new_adj
        comp = (1 << len(verts)) - 1
        verts = list(range(len(verts)))
    cadj = [0] * len(adj)
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~BITS[v]
    best = greedy_independent(adj, comp)

    def expand(rem, depth):
        nonlocal best
        verts = []
        colors = []
        vappend = verts.append
        cappend = colors.append
        uncolored = rem
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                vappend(v)
                cappend(color)
                uncolored ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_rem = rem & cadj[v]
            if new_rem:
                expand(new_rem, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            rem ^= BITS[v]

    expand(comp, 0)
    return best


def matching_size(adj, side_a, side_b):
    """Maximum bipartite matching size (Kuhn's algorithm with a greedy
    pre-matching)."""
    if side_a.bit_count() > side_b.bit_count():
        side_a, side_b = side_b, side_a
    match_b = [-1] * 40
    unmatched_b = side_b
    matched = 0
    rest = []
    m = side_a
    while m:
        lsb = m & -m
        a = lsb.bit_length() - 1
        cand = adj[a] & unmatched_b
        if cand:
            b_lsb = cand & -cand
            match_b[b_lsb.bit_length() - 1] = a
            unmatched_b ^= b_lsb
            matched += 1
        else:
            rest.append(a)
        m ^= lsb
    if not rest:
        return matched
    seen = [0] * 40
    token = 0

    def augment(a):
        nbrs = adj[a] & side_b
        while nbrs:
            lsb = nbrs & -nbrs
            b = lsb.bit_length() - 1
            if seen[b] != token:
                seen[b] = token
                other = match_b[b]
                if other < 0 or augment(other):
                    match_b[b] = a
                    return True
            nbrs ^= lsb
        return False

    for a in rest:
        token += 1
        if augment(a):
            matched += 1
    return matched


def solve_graph(adj, n):
    """Exact minimum vertex cover size of one graph given by adjacency
    bitmasks."""
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= 1 << v
    total = 0
    while remaining:
        # Extract one connected component layer by layer; the layers
        # also give a bipartition when no layer holds an edge.
        frontier = remaining & -remaining
        comp = 0
        color_a = 0
        color_b = 0
        bipartite = True
        flip = False
        while frontier:
            comp |= frontier
            remaining &= ~frontier
            if bipartite:
                m = frontier
                while m:
                    lsb = m & -m
                    if adj[lsb.bit_length() - 1] & frontier:
                        bipartite = False
                        break
                    m ^= lsb
                if flip:
                    color_b |= frontier
                else:
                    color_a |= frontier
                flip = not flip
            nbrs = 0
            m = frontier
            while m:
                lsb = m & -m
                nbrs |= adj[lsb.bit_length() - 1]
                m ^= lsb
            frontier = nbrs & remaining
        if bipartite:
            total += matching_size(adj, color_a, color_b)
        else:
            total += comp.bit_count() - mis_size(adj, comp)
    return total


def solve_data(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    answers = []
    cache = {}
    bits = BITS
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        end = i + 2 * m
        while i < end:
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        key = tuple(adj)
        ans = cache.get(key)
        if ans is None:
            ans = solve_graph(adj, n)
            cache[key] = ans
        answers.append(ans)
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    names = [name for name in names if name.endswith(".in")] or names
    if names:
        name = names[0]
        with open(in_dir + "/" + name, "rb") as f:
            data = f.read()
        answers = solve_data(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        text = "\n".join(map(str, answers)) + "\n"
        try:
            with open(out_dir + "/" + out_name, "w") as f:
                f.write(text)
        except FileNotFoundError:
            os.makedirs(out_dir, exist_ok=True)
            with open(out_dir + "/" + out_name, "w") as f:
                f.write(text)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write("\n".join(map(str, solve_data(data))) + "\n")


if __name__ == "__main__":
    main()
