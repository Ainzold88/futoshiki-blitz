import os
import sys

_cache = {}

# Lookup tables for domain masks (bit v-1 set means value v is possible).
_POP = [i.bit_count() for i in range(256)]
_LOW = [(i & -i).bit_length() if i else 0 for i in range(256)]
_HIGH = [i.bit_length() for i in range(256)]
# Successor of a cell whose smallest value is lo must exceed lo;
# predecessor of a cell whose largest value is hi must stay below hi.
_SKEEP = [~((1 << lo) - 1) for lo in range(10)]
_PKEEP = [(1 << (hi - 1)) - 1 if hi else 0 for hi in range(10)]


def _tables(n):
    t = _cache.get(n)
    if t is None:
        peers = []
        cell_units = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
                cell_units.append((1 << r) | (1 << (n + c)))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        t = (tuple(peers), tuple(units), tuple(cell_units), (1 << n) - 1)
        _cache[n] = t
    return t


def solve_one(n, givens, edges):
    peers, units, cell_units, full = _tables(n)
    nn = n * n
    succ = [[] for _ in range(nn)]
    pred = [[] for _ in range(nn)]
    indeg = [0] * nn
    for a, b in edges:
        succ[a].append(b)
        pred[b].append(a)
        indeg[b] += 1
    succ = [tuple(s) for s in succ]
    pred = [tuple(s) for s in pred]

    # Static bounds from inequality chains: a cell below a chain of
    # length L cannot hold a value <= L, and symmetrically from above.
    lo = [1] * nn
    hi = [n] * nn
    order_topo = []
    stack = [i for i in range(nn) if indeg[i] == 0]
    ind = indeg[:]
    while stack:
        x = stack.pop()
        order_topo.append(x)
        for y in succ[x]:
            if lo[y] < lo[x] + 1:
                lo[y] = lo[x] + 1
            ind[y] -= 1
            if ind[y] == 0:
                stack.append(y)
    for x in reversed(order_topo):
        for y in pred[x]:
            if hi[y] > hi[x] - 1:
                hi[y] = hi[x] - 1

    dom = [0] * nn
    queue = []
    for i in range(nn):
        dom[i] = ((1 << hi[i]) - 1) & ~((1 << (lo[i] - 1)) - 1)
        if lo[i] > 1 or hi[i] < n:
            queue.append(i)
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            queue.append(i)

    # Branching scan order: most inequality-constrained cells first.
    deg = [len(succ[i]) + len(pred[i]) for i in range(nn)]
    scan = sorted(range(nn), key=deg.__getitem__, reverse=True)

    def propagate(dom, queue):
        """Queue-driven propagation; returns dirty-unit mask or -1.

        A settled cell removes its value from its row and column; an
        inequality a < b trims a below b's largest value and b above
        a's smallest, so bounds travel through still-empty cells.
        A cell is re-queued only when its smallest/largest value moves
        or it settles, since nothing else can affect its neighbours.
        """
        inq = bytearray(nn)
        dirty = 0
        for cell in queue:
            inq[cell] = 1
            dirty |= cell_units[cell]
        while queue:
            cell = queue.pop()
            inq[cell] = 0
            m = dom[cell]
            if m == 0:
                return -1
            if m & (m - 1) == 0:
                nm = ~m
                for p in peers[cell]:
                    old = dom[p]
                    new = old & nm
                    if new != old:
                        if new == 0:
                            return -1
                        dom[p] = new
                        dirty |= cell_units[p]
                        if not inq[p] and (new & (new - 1) == 0
                                           or _LOW[new] != _LOW[old]
                                           or _HIGH[new] != _HIGH[old]):
                            inq[p] = 1
                            queue.append(p)
            sc = succ[cell]
            if sc:
                keep = _SKEEP[_LOW[m]]
                for s in sc:
                    old = dom[s]
                    new = old & keep
                    if new != old:
                        if new == 0:
                            return -1
                        dom[s] = new
                        dirty |= cell_units[s]
                        if not inq[s]:
                            inq[s] = 1
                            queue.append(s)
            pr = pred[cell]
            if pr:
                keep = _PKEEP[_HIGH[m]]
                for s in pr:
                    old = dom[s]
                    new = old & keep
                    if new != old:
                        if new == 0:
                            return -1
                        dom[s] = new
                        dirty |= cell_units[s]
                        if not inq[s]:
                            inq[s] = 1
                            queue.append(s)
        return dirty

    def units_pass(dom, dirty):
        """Hidden singles, scanning only units whose cells changed."""
        while dirty:
            bit = dirty & -dirty
            dirty ^= bit
            unit = units[bit.bit_length() - 1]
            once = 0
            twice = 0
            for i in unit:
                m = dom[i]
                twice |= once & m
                once |= m
            if once != full:
                return False
            hs = once & ~twice
            if hs:
                queue = []
                for i in unit:
                    m = dom[i]
                    if m & (m - 1) and m & hs:
                        b = m & hs
                        if b & (b - 1) == 0:
                            dom[i] = b
                            queue.append(i)
                if queue:
                    d = propagate(dom, queue)
                    if d < 0:
                        return False
                    dirty |= d
        return True

    def search(dom, dirty):
        if dirty and not units_pass(dom, dirty):
            return None
        # Branch on the open cell with the fewest values left (MRV),
        # values ascending.
        best = -1
        bc = 99
        for i in scan:
            c = _POP[dom[i]]
            if 1 < c < bc:
                best = i
                bc = c
                if c == 2:
                    break
        if best < 0:
            return dom
        m = dom[best]
        while m:
            bit = m & -m
            m ^= bit
            child = dom[:]
            child[best] = bit
            d = propagate(child, [best])
            if d >= 0:
                solved = search(child, d)
                if solved is not None:
                    return solved
        return None

    if propagate(dom, queue) < 0:
        return dom
    if not units_pass(dom, (1 << (2 * n)) - 1):
        return dom
    solved = search(dom, 0)
    return solved if solved is not None else dom


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        edges = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            edges.append((r1 * n + c1, r2 * n + c2))
        dom = solve_one(n, givens, edges)
        vals = [str(m.bit_length()) for m in dom]
        for r in range(n):
            out.append(" ".join(vals[r * n:(r + 1) * n]))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
