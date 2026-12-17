"""Fastest maze shortest-path solver (Python 3.13, stdlib only).

Hybrid, chosen per maze from bitboard features (open cells, junction and
dead-end shares, horizontal/vertical run counts):

- few long runs (serpentine corridors): label-correcting search over
  horizontal runs, where the distance along a run is a lower envelope of
  cones d + |x - c|; vertical corridors are transposed first.
- open / pillar / low-wall grids: A* with the Manhattan heuristic and a
  depth-first tie-break, packed into one integer heap key.  Good A*
  cases expand few cells; a tight expansion budget detects the cases
  where walls or a missing path mislead the heuristic (measured: a
  wall line, a staircase and an enclosed exit otherwise cost 3-5x the
  bidirectional BFS) and falls back to it.
- corridor mazes (perfect/looped) and dense walls: bidirectional BFS
  expanding the smaller frontier, over a flat list grid.
- medium grids with many junctions but too many dead ends for A*:
  bit-parallel BFS (one big int per board, a few int ops per layer),
  layer-capped at the estimated bidirectional-BFS cost.

Input: the single /input/<id>.in file (MAKEFUN_INPUT_DIR overrides),
mazes separated by one empty line, no size line.  Output: one answer
line per maze in /output/<id>.out (MAKEFUN_OUTPUT_DIR overrides).
"""

import heapq
import os
import re
from collections import deque

# byte -> 1 for open cells ('.', 'S', 'E'), 0 otherwise
TAB = bytes(1 if i in b".SE" else 0 for i in range(256))
# byte -> '1' for open cells, '0' otherwise (for int(..., 2) bitboards)
BTAB = bytes(49 if i in b".SE" else 48 for i in range(256))
RUN = re.compile(rb"[^#\n]+")


def percell(chunk, W):
    """Bidirectional BFS expanding the smaller frontier."""
    g = [0] * W + list(chunk.translate(TAB)) + [0] * W
    s = chunk.find(b"S") + W
    e = chunk.find(b"E") + W
    g[s] = 2
    g[e] = 3
    dist = [0] * len(g)
    fa = [s]
    fb = [e]
    da = db = 0
    ma, mb = 2, 3
    while fa and fb:
        if len(fb) < len(fa):
            fa, fb, da, db, ma, mb = fb, fa, db, da, mb, ma
        da += 1
        nxt = []
        ap = nxt.append
        for p in fa:
            q = p - 1
            v = g[q]
            if v == 1:
                g[q] = ma
                dist[q] = da
                ap(q)
            elif v == mb:
                return da + dist[q]
            q = p + 1
            v = g[q]
            if v == 1:
                g[q] = ma
                dist[q] = da
                ap(q)
            elif v == mb:
                return da + dist[q]
            q = p - W
            v = g[q]
            if v == 1:
                g[q] = ma
                dist[q] = da
                ap(q)
            elif v == mb:
                return da + dist[q]
            q = p + W
            v = g[q]
            if v == 1:
                g[q] = ma
                dist[q] = da
                ap(q)
            elif v == mb:
                return da + dist[q]
        fa = nxt
    return -1


def astar(chunk, W, budget):
    """A* with Manhattan heuristic; None if the expansion budget runs out."""
    g = bytearray(b"\0" * W + chunk.translate(TAB) + b"\0" * W)
    if len(g) >= 524288:
        return None
    s = chunk.find(b"S") + W
    e = chunk.find(b"E") + W
    # Cheap enclosed-exit check: A* from S would otherwise expand the
    # whole grid to prove there is no path when E is shut in a small
    # pocket.  Flood from E for at most 2048 cells; exhaustion means -1.
    seen = bytearray(len(g))
    seen[e] = 1
    frontier = [e]
    reached = 1
    while frontier and reached <= 2048:
        nxt = []
        ap = nxt.append
        for p in frontier:
            for q in (p - 1, p + 1, p - W, p + W):
                if g[q] and not seen[q]:
                    if q == s:
                        frontier = None
                        break
                    seen[q] = 1
                    reached += 1
                    ap(q)
            if frontier is None:
                break
        frontier = nxt if frontier is not None else None
        if frontier is not None and not frontier:
            return -1
    er, ec = divmod(e, W)
    sr, sc = divmod(s, W)
    h0 = abs(sr - er) + abs(sc - ec)
    if h0 >= 4096:
        return None
    dist = [-1] * len(g)
    dist[s] = 0
    # heap key packs (f, h, p): f in high bits, then h (depth tie-break),
    # then the cell index (19 bits; the rules bound a maze to 400k cells).
    heap = [(h0 << 31) | (h0 << 19) | s]
    push = heapq.heappush
    pop = heapq.heappop
    expansions = 0
    while heap:
        key = pop(heap)
        p = key & 524287
        h = (key >> 19) & 4095
        d = (key >> 31) - h
        if dist[p] != d:
            continue
        if p == e:
            return d
        expansions += 1
        if expansions > budget:
            return None
        r, c = divmod(p, W)
        nd = d + 1
        q = p - 1
        if g[q]:
            nh = h + (1 if c <= ec else -1)
            if dist[q] < 0 or nd < dist[q]:
                dist[q] = nd
                push(heap, ((nd + nh) << 31) | (nh << 19) | q)
        q = p + 1
        if g[q]:
            nh = h + (1 if c >= ec else -1)
            if dist[q] < 0 or nd < dist[q]:
                dist[q] = nd
                push(heap, ((nd + nh) << 31) | (nh << 19) | q)
        q = p - W
        if g[q]:
            nh = h + (1 if r <= er else -1)
            if dist[q] < 0 or nd < dist[q]:
                dist[q] = nd
                push(heap, ((nd + nh) << 31) | (nh << 19) | q)
        q = p + W
        if g[q]:
            nh = h + (1 if r >= er else -1)
            if dist[q] < 0 or nd < dist[q]:
                dist[q] = nd
                push(heap, ((nd + nh) << 31) | (nh << 19) | q)
    return -1


def bitboard(chunk, W, open_bits, cap=None):
    """Bit-parallel BFS: one big int for the board, ~9 int ops per layer.

    Bit order is reversed (first cell is the most significant bit), so a
    step right/down is a right shift; the newline column is a wall bit,
    which stops left/right shifts wrapping between rows.  Returns None
    if the layer cap runs out (long corridor: per-cell BFS is cheaper).
    """
    n = len(chunk)
    s = 1 << (n - 1 - chunk.find(b"S"))
    e = 1 << (n - 1 - chunk.find(b"E"))
    rem = open_bits ^ s
    f = s
    d = 0
    while f:
        d += 1
        if cap is not None and d > cap:
            return None
        f = ((f << 1) | (f >> 1) | (f << W) | (f >> W)) & rem
        if f & e:
            return d
        rem ^= f
    return -1


def prune(cones):
    """Drop cones dominated by another cone everywhere."""
    best = {}
    for c, d in cones:
        if c not in best or d < best[c]:
            best[c] = d
    out = []
    for c, d in sorted(best.items()):
        if out and out[-1][1] + (c - out[-1][0]) <= d:
            continue
        while out and d + (c - out[-1][0]) <= out[-1][1]:
            out.pop()
        out.append((c, d))
    return out


def segment(chunk, W):
    """Distance over horizontal runs via cone envelopes.

    The distance along a run is f(x) = min_i d_i + |x - c_i|.  Crossing
    to an overlapping run in the row above/below clamps each cone centre
    to the overlap interval and adds 1.  Label-correcting until no run
    envelope improves; exact because every path crosses runs this way.
    """
    runs = []
    by_row = {}
    for m in RUN.finditer(chunk):
        a = m.start()
        r, c = divmod(a, W)
        by_row.setdefault(r, []).append(len(runs))
        runs.append((r, c, c + (m.end() - a)))
    adj = [[] for _ in runs]
    for r, ids in by_row.items():
        ids2 = by_row.get(r + 1)
        if not ids2:
            continue
        i = j = 0
        while i < len(ids) and j < len(ids2):
            _, a1, b1 = runs[ids[i]]
            _, a2, b2 = runs[ids2[j]]
            lo = a1 if a1 > a2 else a2
            hi = b1 if b1 < b2 else b2
            if lo < hi:
                adj[ids[i]].append((ids2[j], lo, hi - 1))
                adj[ids2[j]].append((ids[i], lo, hi - 1))
            if b1 < b2:
                i += 1
            elif b2 < b1:
                j += 1
            else:
                i += 1
                j += 1
    s = chunk.find(b"S")
    e = chunk.find(b"E")
    sr, sc = divmod(s, W)
    er, ec = divmod(e, W)

    def find_run(r, c):
        for rid in by_row[r]:
            _, a, b = runs[rid]
            if a <= c < b:
                return rid

    srid = find_run(sr, sc)
    erid = find_run(er, ec)
    cones = [None] * len(runs)
    cones[srid] = [(sc, 0)]
    q = deque([srid])
    inq = bytearray(len(runs))
    inq[srid] = 1
    while q:
        rid = q.popleft()
        inq[rid] = 0
        cs = cones[rid]
        for nid, lo, hi in adj[rid]:
            new = []
            for c, d in cs:
                cc = lo if c < lo else hi if c > hi else c
                new.append((cc, d + 1 + abs(cc - c)))
            old = cones[nid]
            if old is None:
                cones[nid] = prune(new)
            else:
                imp = [(c, d) for c, d in new
                       if d < min(dd + abs(c - cc) for cc, dd in old)]
                if not imp:
                    continue
                cones[nid] = prune(old + imp)
            if not inq[nid]:
                q.append(nid)
                inq[nid] = 1
    if cones[erid] is None:
        return -1
    return min(d + abs(ec - c) for c, d in cones[erid])


def solve(chunk):
    nl = chunk.find(b"\n")
    W = (len(chunk) if nl < 0 else nl) + 1
    n = len(chunk)
    if n < 4000:
        return percell(chunk, W)
    open_bits = int(chunk.translate(BTAB), 2)
    oc = open_bits.bit_count()
    # Directional neighbour masks, aligned to each open cell.  Bit order
    # is reversed, but the four masks are symmetric as a set.
    left = (open_bits << 1) & open_bits
    right = (open_bits >> 1) & open_bits
    down = (open_bits << W) & open_bits
    up = (open_bits >> W) & open_bits
    junction = (open_bits & ((left & right & down) | (left & right & up)
                             | (left & down & up) | (right & down & up))
                ).bit_count()
    dead = (open_bits & ((left & ~right & ~down & ~up)
                         | (right & ~left & ~down & ~up)
                         | (down & ~left & ~right & ~up)
                         | (up & ~left & ~right & ~down))).bit_count()
    runs_h = (open_bits & ~(open_bits << 1)).bit_count()
    runs_v = (open_bits & ~(open_bits << W)).bit_count()
    # Serpentine corridors: few, long runs and a substantial wall share.
    if oc * 20 <= n * 17:
        if runs_h <= 2500 and oc >= runs_h * 25 and runs_h <= runs_v:
            return segment(chunk, W)
        if runs_v <= 2500 and oc >= runs_v * 25:
            rows = chunk.split(b"\n")
            transposed = b"\n".join(bytes(col) for col in zip(*rows))
            return segment(transposed, len(rows) + 1)
    # Open grids, pillars and low-wall random grids: A* is near-exact
    # there; the budget protects against doors/walls that mislead it.
    if (junction * 2 >= oc and dead * 50 <= oc * 3) or \
            (junction * 10 >= oc * 3 and dead * 40 <= oc):
        ans = astar(chunk, W, max(4096, oc // 10))
        if ans is not None:
            return ans
        return percell(chunk, W)
    # Medium junction-rich grids where A*'s heuristic misleads (many
    # dead ends): bit-parallel layers are cheaper than per-cell visits
    # at this size, capped where that stops being true.
    if n <= 150000 and junction * 2 >= oc:
        ans = bitboard(chunk, W, open_bits, cap=oc * 1600 // n)
        if ans is not None:
            return ans
    # Perfect/looped corridor mazes and dense walls.
    return percell(chunk, W)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    answers = [str(solve(chunk))
               for chunk in data.rstrip(b"\n").split(b"\n\n")]
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
