"""32 Road Networks: fastest Python shortest paths.

Input (stdin, or each file in /input): first integer T (1..32), then T maps.
Each map: 'N M S', a line of S hub indices, then M lines 'u v w' for a
directed road u -> v of weight w (0 <= w <= 10^6).  For each map print
'<reachable> <sum of distances from the nearest hub>'.

Two engines, chosen by input size:

* Small inputs: multi-source Dijkstra with a binary heap.  Edges are packed
  into single ints ((v << 20) | w, valid since w <= 10^6 < 2^20) and heap
  entries are packed too ((dist << shift) | node), so the hot loop touches
  plain ints instead of tuples.  No third-party import cost is paid.

* Large inputs (over ~2 MB, where the import pays for itself): the integers
  are parsed with numpy and each map is solved by scipy's C Dijkstra on a
  CSR matrix.  Parallel roads are reduced to their minimum weight first
  (CSR construction would otherwise sum them) by sorting packed
  (edge-key, weight) integers.  A super-source node links to every hub so
  one Dijkstra run answers the multi-source query.  Every weight carries a
  +1e-5 epsilon so zero-weight roads stay stored in the CSR matrix (scipy
  treats a stored 0 as a missing edge); a shortest path uses at most
  N-1 <= 4999 roads, so the epsilon inflates any distance by under 0.05
  and rounding recovers the exact integer distance, while true distances
  differing by >= 1 keep their order.  If numpy/scipy are unavailable the
  pure-Python engine handles large inputs too.
"""

import os
import sys
from heapq import heappop, heappush

# Above this many input bytes the numpy/scipy import (~0.17 s CPU locally)
# is repaid by C-speed parsing and Dijkstra; below it, pure Python wins.
_SCIPY_MIN_BYTES = 2_000_000
_scipy = None  # None = untried, False = unavailable, else (np, csr, dijkstra)


def _map_layout(get, total):
    """Locate the maps in a flat integer sequence.

    `get(i)` returns the i-th integer, `total` is the count.  Returns a list
    of (n, m, s, hub_index, edge_index) or None.  Accepts both the documented
    T-first layout and a bare single map (no leading T), preferring whichever
    consumes the input exactly.
    """
    def walk(start, count):
        idx = start
        maps = []
        for _ in range(count):
            if idx + 3 > total:
                return None
            n, m, s = get(idx), get(idx + 1), get(idx + 2)
            if not (1 <= n <= 5000 and 0 <= m <= 25000 and 1 <= s <= 10):
                return None
            idx += 3
            if idx + s + 3 * m > total:
                return None
            maps.append((n, m, s, idx, idx + s))
            idx += s + 3 * m
        return maps if idx == total else None

    if total == 0:
        return []
    t = get(0)
    if 1 <= t <= 32:
        maps = walk(1, t)
        if maps is not None:
            return maps
    return walk(0, 1)


def _solve_pure(data):
    ints = list(map(int, data.split()))
    maps = _map_layout(ints.__getitem__, len(ints))
    if maps is None:
        return []
    out = []
    inf = 1 << 62
    for n, m, s, hub_at, edge_at in maps:
        adj = [[] for _ in range(n)]
        it = iter(ints[edge_at:edge_at + 3 * m])
        for u, v, w in zip(it, it, it):
            adj[u].append((v << 20) | w)
        dist = [inf] * n
        shift = max(1, (n - 1).bit_length())
        mask = (1 << shift) - 1
        heap = []
        for h in ints[hub_at:hub_at + s]:
            if dist[h]:
                dist[h] = 0
                heap.append(h)
        count = 0
        total = 0
        while heap:
            code = heappop(heap)
            u = code & mask
            d = code >> shift
            if d != dist[u]:
                continue
            count += 1
            total += d
            if count == n:
                break
            for e in adj[u]:
                v = e >> 20
                nd = d + (e & 1048575)
                if nd < dist[v]:
                    dist[v] = nd
                    heappush(heap, (nd << shift) | v)
        out.append(f"{count} {total}")
    return out


def _load_scipy():
    global _scipy
    if _scipy is None:
        try:
            import numpy as np
            from scipy.sparse import csr_matrix
            from scipy.sparse.csgraph import dijkstra

            _scipy = (np, csr_matrix, dijkstra)
        except Exception:
            _scipy = False
    return _scipy


def _solve_scipy(data, engine):
    np, csr_matrix, dijkstra = engine
    fromstring = getattr(np, "fromstring", None)
    if fromstring is not None:
        arr = fromstring(data, dtype=np.int64, sep=" ")
    else:  # numpy without fromstring: slower, still C-speed conversion
        arr = np.array(data.split(), dtype=np.int64)
    maps = _map_layout(lambda i: int(arr[i]), len(arr))
    if maps is None:
        return None
    out = []
    for n, m, s, hub_at, edge_at in maps:
        hubs = np.unique(arr[hub_at:hub_at + s])
        if m == 0:
            out.append(f"{len(hubs)} 0")
            continue
        e = arr[edge_at:edge_at + 3 * m].reshape(m, 3)
        u, v, w = e[:, 0], e[:, 1], e[:, 2]
        # Keep only the lightest of any parallel roads: sorting the packed
        # (key, weight) integers puts the minimum weight first per key.
        packed = (u * n + v) * 1000001 + w
        order = np.argsort(packed)
        keys = packed[order] // 1000001
        first = np.empty(m, dtype=bool)
        first[0] = True
        np.not_equal(keys[1:], keys[:-1], out=first[1:])
        sel = order[first]
        uu = np.concatenate([u[sel], np.full(len(hubs), n, dtype=np.int64)])
        vv = np.concatenate([v[sel], hubs])
        ww = np.concatenate(
            [w[sel].astype(np.float64) + 1e-5, np.full(len(hubs), 1e-5)]
        )
        graph = csr_matrix((ww, (uu, vv)), shape=(n + 1, n + 1))
        d = dijkstra(graph, directed=True, indices=n)[:n]
        finite = np.isfinite(d)
        total = int(np.rint(d[finite]).astype(np.int64).sum())
        out.append(f"{int(finite.sum())} {total}")
    return out


def solve(data, big=False):
    """Solve one input blob, returning one output line per map."""
    if big or len(data) > _SCIPY_MIN_BYTES:
        engine = _load_scipy()
        if engine:
            lines = _solve_scipy(data, engine)
            if lines is not None:
                return lines
    return _solve_pure(data)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(
            name
            for name in os.listdir(in_dir)
            if os.path.isfile(os.path.join(in_dir, name))
        )
        in_files = [name for name in names if name.endswith(".in")]
        if in_files:
            names = in_files
    if names:
        blobs = []
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                blobs.append((name, fh.read()))
        big = sum(len(data) for _, data in blobs) > _SCIPY_MIN_BYTES
        all_lines = []
        for name, data in blobs:
            lines = solve(data, big=big)
            all_lines.extend(lines)
            stem = name.rsplit(".", 1)[0] if "." in name else name
            try:
                os.makedirs(out_dir, exist_ok=True)
                with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
                    fh.write("\n".join(lines) + ("\n" if lines else ""))
            except OSError:
                pass
        sys.stdout.write("\n".join(all_lines) + ("\n" if all_lines else ""))
        return
    data = sys.stdin.buffer.read()
    lines = solve(data)
    sys.stdout.write("\n".join(lines) + ("\n" if lines else ""))


if __name__ == "__main__":
    main()
