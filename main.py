"""Futoshiki Blitz solver: fastest inequality-grid solver.

Each cell keeps a bitmask of its still-possible values (bit v set means
value v is possible).  A work stack drives propagation to a fixed point:

* a cell reduced to one value removes that value from its row and column;
* an inequality a < b trims a to values below b's largest possibility and
  b to values above a's smallest possibility, so bounds travel through
  chains of empty cells, not only past filled ones;
* a value that fits in only one cell of a row or column (a hidden single)
  is placed there.  Only units touched since the last scan are rescanned:
  a hidden single can only appear in a unit where some cell just lost a
  value, so a bitmask of dirty rows/columns keeps the scan cheap.

When propagation stalls, search branches on the cell with the fewest
remaining values (ties broken toward the cell touched by the most
inequalities), copying the small mask list for each guess.  Values are
tried from the end the inequalities point to: a cell that must exceed
more neighbours than it must stay below is tried large-first.

Input is the batch file in /input (the only file there), output the
solved grids in /output under the same stem.  With no /input file the
program reads standard input and writes standard output, which is how
the brief's sample command runs it by hand.
"""

import os
import sys

# Mask tables for every domain mask (bits 1..8, so masks stay below 512):
# population count, smallest value present, largest value present.
POP = [i.bit_count() for i in range(512)]
MINV = [(i & -i).bit_length() - 1 if i else 0 for i in range(512)]
MAXV = [i.bit_length() - 1 if i else 0 for i in range(512)]

# Per-size tables, built once and shared by every puzzle of that size:
# peers, units (rows then columns), lt/gt bound masks, the full mask and
# each cell's row/column bits for the dirty-unit mask.
_TABLES = {}


def tables(n):
    t = _TABLES.get(n)
    if t is None:
        nn = n * n
        rows = [tuple(range(r * n, r * n + n)) for r in range(n)]
        cols = [tuple(range(c, nn, n)) for c in range(n)]
        peers = []
        for r in range(n):
            for c in range(n):
                peers.append(rows[r][:c] + rows[r][c + 1:]
                             + cols[c][:r] + cols[c][r + 1:])
        full = (1 << (n + 1)) - 2  # bits 1..n
        # lt[v]: values strictly below v; gt[v]: values strictly above v.
        lt = [(1 << v) - 2 if v > 1 else 0 for v in range(n + 2)]
        gt = [full & ~((1 << (v + 1)) - 2) for v in range(n + 2)]
        unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(nn)]
        t = (peers, rows + cols, lt, gt, full, unit_mask)
        _TABLES[n] = t
    return t


def solve(n, givens, ineq):
    """givens: list of n*n ints (0 = empty).  ineq: flat list of cell
    index pairs [a, b, a, b, ...] meaning cell a < cell b.
    Returns the list of solved masks."""
    peers, units, lt, gt, full, unit_mask = tables(n)
    nn = n * n
    dom = [full] * nn
    # adj[i] holds encoded neighbours: (cell << 1) | 1 when i is the
    # smaller side of the inequality, (cell << 1) when i is the larger.
    adj = [[] for _ in range(nn)]
    score = [0] * nn  # +1 per neighbour this cell must exceed, -1 per one it must stay below
    for t in range(0, len(ineq), 2):
        a = ineq[t]
        b = ineq[t + 1]
        adj[a].append(b << 1 | 1)
        adj[b].append(a << 1)
        score[a] -= 1
        score[b] += 1
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << v
    # Branch-scan order: most inequality-touched cells first, so the
    # first cell found with the minimum domain size is also well tied in.
    degrees = [len(a) for a in adj]
    order = sorted(range(nn), key=degrees.__getitem__, reverse=True)
    all_dirty = (1 << (2 * n)) - 1

    def search(dom, stack, dirty_mask):
        inq = bytearray(nn)
        for i in stack:
            inq[i] = 1
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                d = dom[i]
                if not d:
                    return None
                if d & (d - 1) == 0:  # settled: clear row and column
                    keep = ~d
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            pd &= keep
                            if not pd:
                                return None
                            dom[p] = pd
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                                dirty_mask |= unit_mask[p]
                a = adj[i]
                if a:
                    above = gt[MINV[d]]  # values greater than i's smallest
                    below = lt[MAXV[d]]  # values smaller than i's largest
                    for code in a:
                        j = code >> 1
                        jd = dom[j]
                        nj = jd & (above if code & 1 else below)
                        if nj != jd:
                            if not nj:
                                return None
                            dom[j] = nj
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
                                dirty_mask |= unit_mask[j]
            if not dirty_mask:
                break
            # Hidden singles in the units touched since the last scan.
            changed = False
            dm = dirty_mask
            dirty_mask = 0
            while dm:
                ub = dm & -dm
                dm ^= ub
                unit = units[ub.bit_length() - 1]
                once = 0
                twice = 0
                settled = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        settled |= d
                if once != full:
                    return None  # some value has no home in this unit
                hidden = once & ~twice & ~settled
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                changed = True
                                if not inq[i]:
                                    inq[i] = 1
                                    stack.append(i)
                                    dirty_mask |= unit_mask[i]
                            break
                    else:
                        return None  # two hidden values wanted one cell
            if not changed:
                break
        # Branch on the fewest-values cell.
        best = -1
        best_count = 99
        best_dom = 0
        for i in order:
            d = dom[i]
            c = POP[d]
            if 1 < c < best_count:
                best = i
                best_count = c
                best_dom = d
                if c == 2:
                    break
        if best < 0:
            return dom
        d = best_dom
        if score[best] > 0:  # inequalities push this cell up: try large first
            while d:
                bit = 1 << MAXV[d]
                d ^= bit
                nd = dom[:]
                nd[best] = bit
                r = search(nd, [best], unit_mask[best])
                if r is not None:
                    return r
        else:
            while d:
                bit = d & -d
                d ^= bit
                nd = dom[:]
                nd[best] = bit
                r = search(nd, [best], unit_mask[best])
                if r is not None:
                    return r
        return None

    return search(dom, list(range(nn)), all_dirty)


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = bytearray()
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        ineq = []
        for _ in range(k):
            ineq.append(nums[pos] * n + nums[pos + 1])
            ineq.append(nums[pos + 2] * n + nums[pos + 3])
            pos += 4
        dom = solve(n, givens, ineq)
        for r in range(n):
            base = r * n
            for c in range(n):
                out.append(47 + dom[base + c].bit_length())  # '0' + value
                out.append(32)
            out[-1] = 10
    return bytes(out)


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = run(data)
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
