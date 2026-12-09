"""64-Maze Blitz solver: exact shortest paths, bit-parallel bidirectional BFS.

Representation: one Python int per row (bit C-c = cell (r, c) open, with a
zero guard bit on each side so horizontal shifts never wrap between rows).
The search runs from both ends, always expanding the smaller frontier:

- Corridor walk: while a frontier is a single cell, the next cell of a
  degree-2 chain is forced, so the walk advances with a few small-int
  ops per step.  When the forced step is horizontal, the walk jumps the
  whole straight run at once (bit-parallel flood fill to the first
  junction or the run's end); the jumped-over cells are recorded as a
  span with their exact distances.  This is what makes 4,000-step
  serpentine corridors cheap.  Walked and jumped cells have exact BFS
  distances by the layer invariant: every other open neighbour of such
  a cell is already visited by the same side at a distance that cannot
  undercut the walk.
- Row-wise layer expansion over the frontier's active rows only.
- If a frontier ever grows past 64 cells or 12 active rows, the whole
  state is converted to a single whole-grid int (row width C + 2, guard
  columns zero) and the search finishes with big-int layers, which are
  faster when the frontier is wide (open grids).

First contact between a new frontier and the other side's visited set
gives the exact length: the new cells share one distance on the
expanding side, and the other side's distance for the meeting cell is
recovered from its per-depth layers (or, for jumped cells, its spans).

Grading contract (kit RULES.txt): read the only /input/<id>.in file,
write /output/<id>.out.  The listing's sample check pipes stdin/stdout
instead, so when /input holds no .in file the program falls back to
reading stdin and writing stdout.
"""

import os
import sys

# '#' -> '0' (wall), '.', 'S', 'E' -> '1' (open)
_T01 = bytes.maketrans(b"#SE.", b"0111")

_SWITCH_CELLS = 64
_SWITCH_ROWS = 12
_EMPTY = ()


def _to_big(rows, r_count, w):
    big = 0
    for r in range(r_count):
        if rows[r]:
            big |= rows[r] << ((r_count - 1 - r) * w)
    return big


def _solve_big(open_bits, w, seen, fr, layers, dep):
    """Whole-grid phase: seen/fr/layers are [side] lists of big ints."""
    while True:
        k = 0 if fr[0].bit_count() <= fr[1].bit_count() else 1
        o = 1 - k
        f = fr[k]
        new = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & open_bits & ~seen[k]
        if not new:
            return -1
        dep[k] += 1
        hit = new & seen[o]
        if hit:
            for d, layer in enumerate(layers[o]):
                if hit & layer:
                    return dep[k] + d
        seen[k] |= new
        fr[k] = new
        layers[k].append(new)


def _solve_big_probe(open_bits, w, s_bit, e_bit, budget=48):
    """Whole-grid bidirectional BFS.  Returns the answer, or None when
    the expansion budget runs out while every frontier stayed at most
    3 cells wide -- the signature of a corridor maze, which the
    row-wise walk engine handles far better.  Once any frontier is
    wider than 3 cells this runs to completion."""
    seen = [s_bit, e_bit]
    fr = [s_bit, e_bit]
    layers = [[s_bit], [e_bit]]
    dep = [0, 0]
    wide = False
    steps = 0
    while True:
        k = 0 if fr[0].bit_count() <= fr[1].bit_count() else 1
        o = 1 - k
        f = fr[k]
        if f.bit_count() > 3:
            wide = True
        new = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & open_bits & ~seen[k]
        if not new:
            return -1
        dep[k] += 1
        steps += 1
        hit = new & seen[o]
        if hit:
            for d, layer in enumerate(layers[o]):
                if hit & layer:
                    return dep[k] + d
        seen[k] |= new
        fr[k] = new
        layers[k].append(new)
        if steps >= budget and not wide:
            return None


def _solve(open_rows, r_count, c_count, s, e):
    w = c_count + 2
    open_bits = _to_big(open_rows, r_count, w)
    s_big = s[1] << ((r_count - 1 - s[0]) * w)
    e_big = e[1] << ((r_count - 1 - e[0]) * w)
    res = _solve_big_probe(open_bits, w, s_big, e_big)
    if res is not None:
        return res
    return _solve_rows(open_rows, r_count, c_count, s, e)


def _solve_rows(open_rows, r_count, c_count, s, e):
    w = c_count + 2
    seen = [[0] * r_count, [0] * r_count]
    fr = [[0] * r_count, [0] * r_count]
    layers = [[], []]
    spans = [[], []]
    sr, sbit = s
    er, ebit = e
    seen[0][sr] = fr[0][sr] = sbit
    seen[1][er] = fr[1][er] = ebit
    layers[0].append([(sr, sbit)])
    layers[1].append([(er, ebit)])
    act = [1 << sr, 1 << er]
    cnt = [1, 1]
    dep = [0, 0]
    full = (1 << r_count) - 1

    def dist_of(side, r, bit):
        """Exact distance of a visited cell on `side` (layers, then spans)."""
        for sp_r, sp_mask, sp_bl, sp_dep in spans[side]:
            if sp_r == r and sp_mask & bit:
                return sp_dep + abs(bit.bit_length() - sp_bl)
        for d, layer in enumerate(layers[side]):
            for lr, lb in layer:
                if lr == r and lb & bit:
                    return d
        raise AssertionError("visited cell has no recorded distance")

    while True:
        k = 0 if cnt[0] <= cnt[1] else 1
        o = 1 - k
        seen_k = seen[k]
        seen_o = seen[o]
        fr_k = fr[k]

        # --- corridor walk: frontier is a single cell
        if cnt[k] == 1:
            r = act[k].bit_length() - 1
            bit = fr_k[r]
            while True:
                up = open_rows[r - 1] if r > 0 else 0
                dn = open_rows[r + 1] if r + 1 < r_count else 0
                h = ((bit << 1) | (bit >> 1)) & open_rows[r] & ~seen_k[r]
                ub = bit & up & ~seen_k[r - 1] if r > 0 else 0
                db = bit & dn & ~seen_k[r + 1] if r + 1 < r_count else 0
                total = h.bit_count() + ub.bit_count() + db.bit_count()
                if total == 0:
                    return -1
                if total > 1:
                    break
                if h:
                    nr, nbit = r, h
                elif ub:
                    nr, nbit = r - 1, ub
                else:
                    nr, nbit = r + 1, db
                # horizontal forced step: try to jump the straight run
                if nr == r:
                    jumped = _try_jump(open_rows, seen_k, seen_o, fr_k, r,
                                       bit, nbit, dep[k], spans[k], layers[k],
                                       dist_of, o)
                    if jumped is None:
                        # jump committed; re-read position and depth
                        bit = fr_k[r]
                        dep[k] = len(layers[k]) - 1
                        continue
                    if jumped:
                        return jumped[1]
                    # False: run too short -- take the single step below
                if nbit & seen_o[nr]:
                    return dep[k] + 1 + dist_of(o, nr, nbit)
                seen_k[nr] |= nbit
                fr_k[r] = 0
                fr_k[nr] = nbit
                dep[k] += 1
                layers[k].append([(nr, nbit)])
                r, bit = nr, nbit
            act[k] = 1 << r
            cnt[k] = 1

        # --- row-wise layer expansion
        todo = (act[k] | (act[k] << 1) | (act[k] >> 1)) & full
        new = [0] * r_count
        new_act = 0
        new_cnt = 0
        m = todo
        while m:
            b = m & -m
            r = b.bit_length() - 1
            m ^= b
            f = fr_k[r]
            x = (f << 1) | (f >> 1)
            if r > 0:
                x |= fr_k[r - 1]
            if r + 1 < r_count:
                x |= fr_k[r + 1]
            x &= open_rows[r] & ~seen_k[r]
            if x:
                new[r] = x
                new_act |= 1 << r
                new_cnt += x.bit_count()
        if new_cnt == 0:
            return -1
        dep[k] += 1
        hit_best = None
        for r in range(r_count):
            hit = new[r] & seen_o[r]
            while hit:
                cell = hit & -hit
                hit ^= cell
                d_o = dist_of(o, r, cell)
                if hit_best is None or d_o < hit_best:
                    hit_best = d_o
        if hit_best is not None:
            return dep[k] + hit_best
        for r in range(r_count):
            if new[r]:
                seen_k[r] |= new[r]
        fr[k] = new
        act[k] = new_act
        cnt[k] = new_cnt
        layers[k].append([(r, new[r]) for r in range(r_count) if new[r]])

        # --- widen: switch to whole-grid ints
        if new_cnt > _SWITCH_CELLS or new_act.bit_count() > _SWITCH_ROWS:
            open_bits = _to_big(open_rows, r_count, w)
            seen_big = [_to_big(seen[0], r_count, w),
                        _to_big(seen[1], r_count, w)]
            fr_big = [_to_big(fr[0], r_count, w), _to_big(fr[1], r_count, w)]
            layers_big = []
            for side in (0, 1):
                conv = [0] * (dep[side] + 1)
                for d, layer in enumerate(layers[side]):
                    big = 0
                    for lr, lb in layer:
                        big |= lb << ((r_count - 1 - lr) * w)
                    conv[d] = big
                for sp_r, sp_mask, sp_bl, sp_dep in spans[side]:
                    mm = sp_mask
                    while mm:
                        cell = mm & -mm
                        mm ^= cell
                        d = sp_dep + abs(cell.bit_length() - sp_bl)
                        conv[d] |= cell << ((r_count - 1 - sp_r) * w)
                layers_big.append(conv)
            return _solve_big(open_bits, w, seen_big, fr_big, layers_big, dep)


def _try_jump(open_rows, seen_k, seen_o, fr_k, r, bit, nbit, dep_k,
              spans_k, layers_k, dist_of, o):
    """Jump the straight horizontal run starting at (r, bit) -> nbit.

    Returns None when the jump was committed (caller re-reads state),
    ("hit", answer) on contact with the other side, or False when the
    run is too short to be worth a span (caller takes a single step).
    """
    r_count = len(open_rows)
    openr = open_rows[r]
    right = nbit < bit
    # contiguous open run from nbit in the travel direction, computed
    # from the nearest wall/guard bit (a doubling-shift flood would
    # jump one-cell walls, so it is not used)
    if right:
        bl = ~openr & (nbit - 1)
        end_bit = 1 << (bl.bit_length() - 1)
        x = (nbit << 1) - (end_bit << 1)
    else:
        bl = ~openr & ~((nbit << 1) - 1)
        end_bit = bl & -bl
        x = end_bit - nbit
    # first cell with a vertical opening to a cell this side has not
    # visited is a stop cell (branch or contact happens there)
    vun = 0
    if r > 0:
        vun |= open_rows[r - 1] & ~seen_k[r - 1]
    if r + 1 < r_count:
        vun |= open_rows[r + 1] & ~seen_k[r + 1]
    junc = x & vun
    if junc:
        target = (1 << (junc.bit_length() - 1)) if right else (junc & -junc)
    else:
        target = (x & -x) if right else (1 << (x.bit_length() - 1))
    steps = abs(nbit.bit_length() - target.bit_length()) + 1
    if steps < 2:
        return False
    if right:
        mask = ((bit << 1) - target) & ~bit
    else:
        mask = ((target << 1) - bit) & ~bit
    inter = mask & seen_o[r]
    if inter:
        cell = (1 << (inter.bit_length() - 1)) if right else (inter & -inter)
        d_k = dep_k + abs(cell.bit_length() - bit.bit_length())
        return ("hit", d_k + dist_of(o, r, cell))
    seen_k[r] |= mask
    fr_k[r] = target
    spans_k.append((r, mask, bit.bit_length(), dep_k))
    layers_k.extend([_EMPTY] * (steps - 1))
    layers_k.append([(r, target)])
    return None


def solve_batch(data):
    lines = data.split(b"\n")
    t = int(lines[0])
    idx = 1
    answers = []
    for _ in range(t):
        header = lines[idx].split()
        idx += 1
        r_count = int(header[0])
        c_count = int(header[1])
        open_rows = []
        s = e = None
        for r in range(r_count):
            row = lines[idx]
            idx += 1
            open_rows.append(int(row.translate(_T01), 2) << 1)
            if s is None:
                c = row.find(b"S")
                if c >= 0:
                    s = (r, 1 << (c_count - c))
            if e is None:
                c = row.find(b"E")
                if c >= 0:
                    e = (r, 1 << (c_count - c))
        answers.append(str(_solve(open_rows, r_count, c_count, s, e)))
    return ("\n".join(answers) + "\n").encode()


def main():
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out = solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(out)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
