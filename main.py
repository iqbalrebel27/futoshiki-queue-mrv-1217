"""Futoshiki batch solver: bitmask domains, queue propagation, MRV search.

Each cell's candidates are a bitmask (bit v-1 set = value v still possible).
A work stack propagates every domain shrink:

* a singleton cell removes its value from its row/column peers;
* an inequality a < b trims b to values above min(a) and a to values below
  max(b), so bounds travel through empty cells along inequality chains;
* hidden singles (a value that fits in only one cell of a row/column) are
  assigned, scanning only units whose cells changed since the last scan.

Search branches on the minimum-remaining-values cell (inequality-degree
tie-break) and tries values least-constraining first.

Grading reads /input/<id>.in and writes /output/<id>.out; with no input
file present it reads stdin and writes stdout (local sample check).
"""

import os
import sys

# Lookup tables for every 8-bit domain mask.
POP = [i.bit_count() for i in range(256)]
MINV = [0] + [(i & -i).bit_length() for i in range(1, 256)]
MAXV = [i.bit_length() for i in range(256)]

_STRUCT = {}


def _struct(n):
    """Per-size tables, built once and reused across the batch."""
    got = _STRUCT.get(n)
    if got is not None:
        return got
    peers = []
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]))
    units = tuple(
        [tuple(r * n + c for c in range(n)) for r in range(n)]
        + [tuple(r * n + c for r in range(n)) for c in range(n)])
    full = (1 << n) - 1
    # GT[v]: values > v; LT[v]: values < v.
    gt = [0] + [full & ~((1 << v) - 1) for v in range(1, n + 1)]
    lt = [0] + [(1 << (v - 1)) - 1 for v in range(1, n + 1)]
    row_of = tuple(i // n for i in range(n * n))
    col_of = tuple(n + i % n for i in range(n * n))
    got = (peers, units, gt, lt, row_of, col_of)
    _STRUCT[n] = got
    return got


def solve_one(n, givens, ineq):
    nn = n * n
    full = (1 << n) - 1
    peers, units, gt, lt, row_of, col_of = _struct(n)
    greater = [[] for _ in range(nn)]  # greater[x]: cells that must exceed x
    smaller = [[] for _ in range(nn)]  # smaller[x]: cells that must be below x
    for a, b in ineq:
        greater[a].append(b)
        smaller[b].append(a)
    degree = [len(greater[i]) + len(smaller[i]) for i in range(nn)]

    dom = [full] * nn
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)

    def propagate(dom, stack, dirty):
        """Propagate shrinks to a fixed point; False on contradiction.

        dirty[u] marks row/column units needing a hidden-single rescan.
        """
        inq = bytearray(nn)
        for x in stack:
            inq[x] = 1
        append = stack.append
        pop = stack.pop
        while True:
            while stack:
                x = pop()
                inq[x] = 0
                mx = dom[x]
                if mx == 0:
                    return False
                if mx & (mx - 1) == 0:  # singleton: clear value from peers
                    for p in peers[x]:
                        dp = dom[p]
                        if dp & mx:
                            nd = dp ^ mx
                            if nd == 0:
                                return False
                            dom[p] = nd
                            dirty[row_of[p]] = 1
                            dirty[col_of[p]] = 1
                            if not inq[p]:
                                inq[p] = 1
                                append(p)
                keep_gt = gt[MINV[mx]]
                keep_lt = lt[MAXV[mx]]
                for y in greater[x]:  # y > x >= min(x)
                    dy = dom[y]
                    new = dy & keep_gt
                    if new != dy:
                        if new == 0:
                            return False
                        dom[y] = new
                        dirty[row_of[y]] = 1
                        dirty[col_of[y]] = 1
                        if not inq[y]:
                            inq[y] = 1
                            append(y)
                for y in smaller[x]:  # y < x <= max(x)
                    dy = dom[y]
                    new = dy & keep_lt
                    if new != dy:
                        if new == 0:
                            return False
                        dom[y] = new
                        dirty[row_of[y]] = 1
                        dirty[col_of[y]] = 1
                        if not inq[y]:
                            inq[y] = 1
                            append(y)
            # Hidden singles in units that changed since the last scan.
            scan = [u for u in range(2 * n) if dirty[u]]
            for u in scan:
                dirty[u] = 0
            changed = False
            for u in scan:
                unit = units[u]
                once = 0   # values appearing in at least one cell
                twice = 0  # values appearing in at least two cells
                placed = 0  # values already fixed by a singleton
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        placed |= d
                if once != full:  # some value fits nowhere in this unit
                    return False
                hidden = once & ~twice & ~placed
                if hidden:
                    for i in unit:
                        d = dom[i]
                        if d & hidden:
                            nd = d & hidden
                            if nd & (nd - 1):  # two values forced into one cell
                                return False
                            if nd != d:
                                dom[i] = nd
                                changed = True
                                dirty[row_of[i]] = 1
                                dirty[col_of[i]] = 1
                                if not inq[i]:
                                    inq[i] = 1
                                    append(i)
            if not changed:
                return True

    def search(dom, dirty):
        best = -1
        best_cnt = 99
        best_deg = -1
        for i, d in enumerate(dom):
            cnt = POP[d]
            if 1 < cnt < best_cnt or (cnt == best_cnt and degree[i] > best_deg):
                best_cnt = cnt
                best = i
                best_deg = degree[i]
        if best < 0:
            return dom
        bits = []
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            bits.append(bit)
        if len(bits) > 1:
            # Least-constraining value first: count candidate eliminations
            # the assignment would cause in peers and inequality neighbours.
            cost = [0] * 9
            dm = dom[best]
            for p in peers[best]:
                dp = dom[p] & dm
                while dp:
                    bit = dp & -dp
                    dp ^= bit
                    cost[bit.bit_length()] += 1
            for y in greater[best]:  # values <= v die in a cell that must exceed v
                dy = dom[y]
                for bit in bits:
                    cost[bit.bit_length()] += POP[dy & ((bit << 1) - 1)]
            for y in smaller[best]:  # values >= v die in a cell that must stay below v
                dy = dom[y]
                for bit in bits:
                    cost[bit.bit_length()] += POP[dy & ~(bit - 1)]
            bits.sort(key=lambda b: cost[b.bit_length()])
        for bit in bits:
            nd = dom[:]
            nd[best] = bit
            du = bytearray(dirty)
            du[row_of[best]] = 1
            du[col_of[best]] = 1
            if propagate(nd, [best], du):
                got = search(nd, du)
                if got is not None:
                    return got
        return None

    dirty = bytearray(b"\x01" * (2 * n))
    if propagate(dom, list(range(nn)), dirty):
        solved = search(dom, dirty)
        if solved is not None:
            return solved
    return dom


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        dom = solve_one(n, givens, ineq)
        vals = [str(MAXV[d]) for d in dom]
        for r in range(n):
            out.append(" ".join(vals[r * n:(r + 1) * n]))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open("/input/" + name, "rb") as fh:
                data = fh.read()
            with open("/output/" + name[:-3] + ".out", "wb") as fh:
                fh.write(run(data))
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
