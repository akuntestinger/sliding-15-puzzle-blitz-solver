#!/usr/bin/env python3
"""Exact fastest solver for the sliding 15-puzzle.

Method: max of three additive (disjoint) pattern-database partitions,
each partition splitting the 15 tiles into three groups of five.  For a
group, the precomputed table (tables.txt, zlib-deflated base64 text)
stores k = (d - m) / 2 for every placement of the group's five tiles,
where m is the group's Manhattan sum and d is the minimum, over all
blank positions, of the fewest moves of group tiles needed to bring
them home (other tiles move for free in the abstraction).  A partition
bound is Manhattan_total + 2 * (k1 + k2 + k3); it never overshoots the
true optimum because every move of a solution moves a tile of exactly
one group, and each group's table value is at most the number of moves
of that group's tiles in the solution.  The heuristic is the maximum
of the three partition bounds, raised by pathmax along each path
(which keeps it admissible and makes f non-decreasing along a path).

Search: exact bucket A* over f = g + h (Dial buckets keyed by
(f, g), largest g first inside an f bucket), with a best-g table per
board.  It stops only with a proof: a goal generated with g <= the
current bucket f, or a known goal length best once every frontier
board has f >= best.  No bound is guessed and no beam is used.

Input: one file holding 1-14 boards back to back, four lines of four
integers per board (0 is the blank), read from MAKEFUN_INPUT_DIR or
/input; the answer file (one optimal-move integer per board, same
order) is written to MAKEFUN_OUTPUT_DIR or /output.  With no input
file present, boards are read from stdin and answers written to
stdout instead.
"""

import binascii
import gc
import os
import sys
import zlib

gc.disable()

# Three partitions of the tiles into groups of five.  Inside a group,
# tiles are listed in table-index order (the order that compresses
# best); the group itself is the set of its five tiles.
PARTITIONS = (
    ((10, 1, 5, 2, 6), (12, 3, 7, 4, 8), (15, 9, 13, 11, 14)),
    ((6, 1, 3, 2, 4), (14, 5, 10, 9, 13), (15, 7, 11, 8, 12)),
    ((13, 1, 6, 5, 9), (8, 2, 4, 3, 7), (15, 10, 12, 11, 14)),
)

GOAL = sum((i + 1) << (4 * i) for i in range(15))

# NEIGH[blank] = tuple of (neighbour, board_delta_coeff, tile_shift,
# blank*16+neighbour) for each cell the blank can move to.
NEIGH = []
for _c in range(16):
    _r, _co = divmod(_c, 4)
    _ns = []
    for _nb in (_c - 4, _c + 4, _c - 1, _c + 1):
        if 0 <= _nb < 16 and abs(_nb // 4 - _r) + abs(_nb % 4 - _co) == 1:
            _ns.append((_nb, (1 << (4 * _c)) - (1 << (4 * _nb)), 4 * _nb,
                        _c * 16 + _nb))
    NEIGH.append(tuple(_ns))
NEIGH = tuple(NEIGH)

# MD[tile][cell] = Manhattan distance of tile from its home cell.
MD = [[abs((t - 1) // 4 - c // 4) + abs((t - 1) % 4 - c % 4)
       for c in range(16)] for t in range(16)]
# DM[tile][blank*16+neighbour] = change in that tile's Manhattan
# distance when it slides from neighbour into blank.
DM = [[MD[t][a] - MD[t][b] for a in range(16) for b in range(16)]
      for t in range(16)]


def _load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "tables.txt")
    with open(path, "rb") as fh:
        raw = zlib.decompress(binascii.a2b_base64(fh.read()))
    return [raw[i << 20:(i + 1) << 20] for i in range(9)]


_TABLES = _load_tables()

# TINFO[tile] = (table, group_shift, tile_shift) per partition, then
# the tile's DM row.  A partition's packed index I holds the three
# group indices at bit shifts 0, 20, 40; a group index holds the five
# tile positions at 4-bit shifts in the order listed in PARTITIONS.
TINFO = [None] * 16
for _t in range(1, 16):
    _info = []
    for _pi, _part in enumerate(PARTITIONS):
        for _gi, _group in enumerate(_part):
            if _t in _group:
                _info.append((_TABLES[_pi * 3 + _gi], 20 * _gi,
                              20 * _gi + 4 * _group.index(_t)))
    TINFO[_t] = (_info[0][0], _info[0][1], _info[0][2],
                 _info[1][0], _info[1][1], _info[1][2],
                 _info[2][0], _info[2][1], _info[2][2], DM[_t])
TINFO = tuple(TINFO)


def solve_board(cells):
    """Return the exact minimum number of moves for one board.

    cells is a sequence of the 16 tile numbers in row-major order.
    """
    pos = [0] * 16
    board = 0
    for cell, tile in enumerate(cells):
        pos[tile] = cell
        board |= tile << (4 * cell)
    if board == GOAL:
        return 0
    manh = 0
    for tile in range(1, 16):
        manh += MD[tile][pos[tile]]
    packed = []
    bounds = []
    for pi, part in enumerate(PARTITIONS):
        index_all = 0
        k_sum = 0
        for gi, group in enumerate(part):
            idx = 0
            for i, tile in enumerate(group):
                idx |= pos[tile] << (4 * i)
            index_all |= idx << (20 * gi)
            k_sum += _TABLES[pi * 3 + gi][idx]
        packed.append(index_all)
        bounds.append(manh + 2 * k_sum)
    h1, h2, h3 = bounds
    h = h1 if h1 >= h2 else h2
    if h3 > h:
        h = h3
    # Buckets keyed by (f << 8) + g, each a stack of nodes:
    # (board, blank, prev_blank, I1, I2, I3, h1, h2, h3, g, h_eff).
    buckets = {(h << 8): [(board, pos[0], -1, packed[0], packed[1],
                            packed[2], h1, h2, h3, 0, h)]}
    bucket_get = buckets.get
    seen = {board: 0}
    seen_get = seen.get
    neigh = NEIGH
    tinfo = TINFO
    goal = GOAL
    f = h
    best = 999999
    while True:
        gg_ptr = 255
        while True:
            stack = None
            base = f << 8
            gg_found = -1
            for gg in range(gg_ptr, -1, -1):
                cand = bucket_get(base + gg)
                if cand:
                    stack = cand
                    gg_found = gg
                    break
            if stack is None:
                break
            pop = stack.pop
            hi_appended = False
            while stack:
                (board, blank, prev, i1, i2, i3,
                 nh1, nh2, nh3, g, h_eff) = pop()
                if seen_get(board) != g:
                    continue
                g2 = g + 1
                pathmax = h_eff - 1
                for nb, coeff, shift, bn in neigh[blank]:
                    if nb == prev:
                        continue
                    tile = (board >> shift) & 15
                    board2 = board + tile * coeff
                    if seen_get(board2, 999999) <= g2:
                        continue
                    (ta, gsa, tsa, tb, gsb, tsb,
                     tc, gsc, tsc, dm_row) = tinfo[tile]
                    d = blank - nb
                    i1c = i1 + (d << tsa)
                    i2c = i2 + (d << tsb)
                    i3c = i3 + (d << tsc)
                    dm = dm_row[bn]
                    h1c = nh1 + dm + 2 * (ta[(i1c >> gsa) & 1048575]
                                          - ta[(i1 >> gsa) & 1048575])
                    h2c = nh2 + dm + 2 * (tb[(i2c >> gsb) & 1048575]
                                          - tb[(i2 >> gsb) & 1048575])
                    h3c = nh3 + dm + 2 * (tc[(i3c >> gsc) & 1048575]
                                          - tc[(i3 >> gsc) & 1048575])
                    hc = h1c if h1c >= h2c else h2c
                    if h3c > hc:
                        hc = h3c
                    if hc < pathmax:
                        hc = pathmax
                    seen[board2] = g2
                    if board2 == goal:
                        if g2 <= f:
                            return g2
                        if g2 < best:
                            best = g2
                        continue
                    fc = g2 + hc
                    if fc == f and g2 > gg_found:
                        hi_appended = True
                    key = (fc << 8) + g2
                    node = (board2, nb, blank, i1c, i2c, i3c,
                            h1c, h2c, h3c, g2, hc)
                    cand = bucket_get(key)
                    if cand is None:
                        buckets[key] = [node]
                    else:
                        cand.append(node)
            gg_ptr = 255 if hi_appended else gg_found - 1
        if best <= f + 1:
            return best
        f += 1


def solve_bytes(data):
    """Solve every board in data, return one answer per line."""
    nums = list(map(int, data.split()))
    answers = [str(solve_board(nums[i:i + 16]))
               for i in range(0, len(nums) - 15, 16)]
    return "\n".join(answers) + ("\n" if answers else "")


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(input_dir, name), "rb") as fh:
            result = solve_bytes(fh.read())
        os.makedirs(output_dir, exist_ok=True)
        out_path = os.path.join(output_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(result)
        os.chmod(out_path, 0o644)
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_bytes(data))


if __name__ == "__main__":
    main()
