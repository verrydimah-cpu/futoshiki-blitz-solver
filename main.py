"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles and writes the solved grids.
In grading the batch comes from the single .in file in the input
directory (MAKEFUN_INPUT_DIR, else /input) and the answer goes to the
matching .out file in the output directory (MAKEFUN_OUTPUT_DIR, else
/output).  Run by hand with no input directory present, it reads
standard input and writes standard output instead, so the brief's
sample command works locally.

Method: each cell keeps its possible values as a bitmask.  A work
stack holds the cells whose domain just shrank in a way that can
matter (it became a single value, or its smallest/largest value
moved).  Processing a cell removes its value from its row and column
when it is settled, and pushes each inequality's bound across to the
other cell: the smaller cell stays below the larger cell's largest
value, the larger cell stays above the smaller cell's smallest.
Before branching, each row and column is also scanned for hidden
singles: a value that fits in only one cell of the row or column is
forced into that cell.  Search branches on the unsettled cell with
the fewest values left.
"""

import os
import sys

# LESS[m] keeps the values below m; GREATER[m] keeps the values above m.
LESS = tuple((1 << (m - 1)) - 1 if m else 0 for m in range(10))
GREATER = tuple(~((1 << m) - 1) for m in range(10))
# Text of a settled domain mask (bit v-1 set means the value v).
VALSTR = {1 << (v - 1): str(v) for v in range(1, 9)}
# Domain byte -> number of values left, with settled cells mapped to
# 9 so the minimum over a grid is the branching cell's domain size.
CANDIDATES = bytes(
    c if (c := bin(d).count("1")) > 1 else 9 for d in range(256))

_peers_cache = {}
_units_cache = {}


def peers_for(n):
    """Row/column neighbours of every cell of an n by n grid, cached."""
    peers = _peers_cache.get(n)
    if peers is None:
        peers = []
        for r in range(n):
            for c in range(n):
                cell_peers = [r * n + cc for cc in range(n) if cc != c]
                cell_peers += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(cell_peers))
        _peers_cache[n] = peers
    return peers


def units_for(n):
    """The rows and columns of an n by n grid, cached."""
    units = _units_cache.get(n)
    if units is None:
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        _units_cache[n] = units
    return units


def propagate(dom, done, stack, peers, adj, inq):
    """Run constraint propagation in place on dom.

    done is a bitmask of settled cells whose value has already been
    removed from their peers; stack holds cells still to process.
    inq is a scratch bytearray marking queued cells, all zero on
    entry and again on exit.  Returns the updated done mask, or
    None on a contradiction.
    """
    for i in stack:
        inq[i] = 1
    less = LESS
    greater = GREATER
    while stack:
        i = stack.pop()
        inq[i] = 0
        d = dom[i]
        if d & (d - 1) == 0:
            # Settled cell: its value leaves the row and column once.
            if done >> i & 1:
                continue
            done |= 1 << i
            for p in peers[i]:
                pd = dom[p]
                if pd & d:
                    nd = pd ^ d
                    if not nd:
                        for x in stack:
                            inq[x] = 0
                        return None
                    dom[p] = nd
                    if not inq[p] and (
                        nd & (nd - 1) == 0
                        or (nd & -nd) != (pd & -pd)
                        or nd.bit_length() != pd.bit_length()
                    ):
                        inq[p] = 1
                        stack.append(p)
        # Inequality bounds through this cell, settled or not.
        lo = (d & -d).bit_length()  # smallest value still possible
        hi = d.bit_length()  # largest value still possible
        for j, is_smaller in adj[i]:
            jd = dom[j]
            if is_smaller:
                nd = jd & greater[lo]
            else:
                nd = jd & less[hi]
            if nd != jd:
                if not nd:
                    for x in stack:
                        inq[x] = 0
                    return None
                dom[j] = nd
                if not inq[j]:
                    inq[j] = 1
                    stack.append(j)
    return done


def hidden_singles(dom, units):
    """Forced (cell, value-bit) pairs from rows and columns.

    In one unit, the values occurring in exactly one cell's domain
    are once & ~twice, where once/twice accumulate the domains seen
    once / at least twice.  Such a value must go in that one cell.
    """
    assign = []
    for unit in units:
        once = 0
        twice = 0
        for i in unit:
            d = dom[i]
            twice |= once & d
            once |= d
        forced = once & ~twice
        while forced:
            bit = forced & -forced
            forced ^= bit
            for i in unit:
                if dom[i] & bit:
                    if dom[i] != bit:
                        assign.append((i, bit))
                    break
    return assign


def search(dom, done, peers, adj, units, degree, inq):
    """Depth-first search over propagated domains; dom or None."""
    # Apply hidden singles to a fixed point before branching.
    while True:
        assign = hidden_singles(dom, units)
        if not assign:
            break
        stack = []
        for i, bit in assign:
            if dom[i] != bit:
                if not dom[i] & bit:
                    return None
                dom[i] = bit
                stack.append(i)
        if not stack:
            break
        done = propagate(dom, done, stack, peers, adj, inq)
        if done is None:
            return None
    # Branch on a cell with the fewest values left; among those, the
    # one constraining the most unsettled peers and inequalities.
    counts = bytes(dom).translate(CANDIDATES)
    fewest = min(counts)
    if fewest == 9:
        return dom
    best = counts.index(fewest)
    best_score = -1
    start = best
    while start >= 0:
        i = start
        score = 2 * degree[i] + sum(
            1 for p in peers[i] if dom[p] & (dom[p] - 1))
        if score > best_score:
            best = i
            best_score = score
        start = counts.find(fewest, i + 1)
    m = dom[best]
    while m:
        bit = m & -m
        m ^= bit
        nd = dom.copy()
        nd[best] = bit
        ndone = propagate(nd, done, [best], peers, adj, inq)
        if ndone is not None:
            solved = search(nd, ndone, peers, adj, units, degree, inq)
            if solved is not None:
                return solved
    return None


def solve_puzzle(n, givens, ineqs):
    """Solve one puzzle; givens/ineqs are flat lists of ints."""
    size = n * n
    full = (1 << n) - 1
    dom = [full] * size
    adj = [[] for _ in range(size)]
    stack = []
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            stack.append(i)
    for a, b in ineqs:
        # a < b: from a, b must stay above a's smallest; from b, a
        # must stay below b's largest.
        adj[a].append((b, True))
        adj[b].append((a, False))
        stack.append(a)
        stack.append(b)
    peers = peers_for(n)
    degree = [len(a) for a in adj]
    inq = bytearray(size)
    done = propagate(dom, 0, stack, peers, adj, inq)
    if done is None:
        return dom
    solved = search(dom, done, peers, adj, units_for(n), degree, inq)
    return solved if solved is not None else dom


def solve_batch(data):
    """Solve a whole input file's bytes; return the output text."""
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    valstr = VALSTR.__getitem__
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        size = n * n
        givens = nums[pos:pos + size]
        pos += size
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        dom = solve_puzzle(n, givens, ineqs)
        for r in range(n):
            out_lines.append(" ".join(map(valstr, dom[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = solve_batch(data)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
