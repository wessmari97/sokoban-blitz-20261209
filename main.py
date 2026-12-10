"""Sokoban Blitz: exact minimum-push solver (A* version).

For every level in the batch, find the fewest box pushes that put
every box on a goal, or -1 when that cannot be done.

Method: A* search over pushes.  A state is the set of box cells plus
the player's walkable area (the player position is normalised to the
lowest cell of the area it can reach without pushing, so states that
differ only in where the player stands inside one area are the same
state).  The heuristic is a lower bound on the pushes still needed,
built from push-distance tables: for every goal, the exact number of
pushes a lone box would need to reach that goal from every cell
(reverse pull BFS, ignoring the other boxes and the player's
position).  The heuristic is the minimum-cost assignment of distinct
goals to boxes under those tables (boxes are interchangeable, goals
are not); with a single box, or very many goals, it is the sum of
each box's distance to its nearest goal.  Both forms are admissible
and consistent, the assignment bound is infinite exactly when no
box-to-goal matching exists (a strong deadlock test), and A* popping
the first goal state therefore gives the exact minimum pushes.  The
assignment is evaluated by a subset DP that runs in place (box
subsets ordered by decreasing popcount, so one goal's pass never
overwrites a value it still has to read), and for two boxes by a
direct cheapest-distinct-pair formula -- same values, less work.

Boards are bitboards: cell (r, c) is bit r * C + c of a Python int,
and the distance tables are built by bitboard-parallel layered BFS
(the predecessor formula is the reverse of one push).  The player's
walkable area is a bitboard flood fill, computed once per (boxes,
area) and cached for every cell of the area.  Heuristic values
depend only on the box cells and are cached per box layout.

Pruning, all sound (they never remove a state that could be solved):
- static dead squares: a box on a cell from which no goal can be
  reached by any sequence of pushes can never be solved;
- the assignment bound: a box layout with no feasible box-to-goal
  assignment can never be solved;
- 2x2 freeze blocks: a 2x2 block of only walls and boxes never moves
  again, so if one of its boxes is not on a goal the state is dead.
"""

import os
from heapq import heappush, heappop

BIG = 1 << 30


def solve_level(R, C, rows):
    walls = 0
    goals = 0
    boxes = 0
    player = 0
    for r in range(R):
        row = rows[r]
        base = r * C
        for c in range(C):
            ch = row[c]
            if ch == '#':
                walls |= 1 << (base + c)
            elif ch == 'G':
                goals |= 1 << (base + c)
            elif ch == 'B':
                boxes |= 1 << (base + c)
            elif ch == '*':
                goals |= 1 << (base + c)
                boxes |= 1 << (base + c)
            elif ch == 'P':
                player = base + c
            elif ch == '+':
                goals |= 1 << (base + c)
                player = base + c

    if boxes == 0:
        return 0
    nbox = boxes.bit_count()
    ngoal = goals.bit_count()
    if nbox > ngoal:
        return -1
    if boxes & ~goals == 0:
        return 0

    n = R * C
    board = (1 << n) - 1
    free = board & ~walls

    col_first = 0
    col_last = 0
    for r in range(R):
        col_first |= 1 << (r * C)
        col_last |= 1 << (r * C + C - 1)
    not_first = board & ~col_first
    not_last = board & ~col_last
    nf = not_first
    nl = not_last

    def pull_pred(live):
        # Cells from which one push moves a box into the live set:
        # the box stands one step behind a live cell and the player
        # one step further behind, on a free cell.
        return (((live & nf) >> 1) & ((free & nl) << 1)) | \
               (((live & nl) << 1) & ((free & nf) >> 1)) | \
               ((live >> C) & ((free << C) & board)) | \
               (((live << C) & board) & (free >> C))

    # Layered reverse pull BFS from all goals at once: dist_any[x] is
    # the fewest pushes a lone box needs from x to its nearest goal,
    # and the unreached free cells are the static dead squares.
    dist_any = [BIG] * n
    goal_cells = []
    m = goals
    while m:
        lsb = m & -m
        m ^= lsb
        goal_cells.append(lsb.bit_length() - 1)
    for g in goal_cells:
        dist_any[g] = 0
    seen = goals
    frontier = goals
    depth = 0
    while frontier:
        pred = pull_pred(frontier) & free & ~seen
        if not pred:
            break
        depth += 1
        mm = pred
        while mm:
            lsb = mm & -mm
            mm ^= lsb
            dist_any[lsb.bit_length() - 1] = depth
        seen |= pred
        frontier = pred
    dead = free & ~seen
    if boxes & dead:
        return -1

    # Per-cell push options for a box on x, as (stand bit, destination
    # bit, destination index); the stand cell is where the player must
    # be, on the far side of the box from the destination.
    pushes = []
    for x in range(n):
        c = x % C
        opts = []
        if 0 < c and c + 1 < C:
            opts.append((1 << (x - 1), 1 << (x + 1), x + 1))   # push east
            opts.append((1 << (x + 1), 1 << (x - 1), x - 1))   # push west
        if C <= x and x + C < n:
            opts.append((1 << (x - C), 1 << (x + C), x + C))   # push south
            opts.append((1 << (x + C), 1 << (x - C), x - C))   # push north
        pushes.append(opts)

    # Per-goal push-distance tables, only when the assignment bound
    # will be used (2+ boxes and a manageable number of goals).
    use_matching = 2 <= nbox and ngoal <= 12
    dist = None
    if use_matching:
        dist = []
        for g in goal_cells:
            dg = [BIG] * n
            dg[g] = 0
            gseen = 1 << g
            gfront = gseen
            gdepth = 0
            while gfront:
                pred = pull_pred(gfront) & free & ~gseen
                if not pred:
                    break
                gdepth += 1
                mm = pred
                while mm:
                    lsb = mm & -mm
                    mm ^= lsb
                    dg[lsb.bit_length() - 1] = gdepth
                gseen |= pred
                gfront = pred
            dist.append(dg)

    # Heuristic values, cached per box layout.
    full = (1 << nbox) - 1
    # Subset masks ordered by decreasing popcount: the assignment DP
    # below then runs in place, one goal at a time (a transition adds
    # one box bit, so within one goal's pass it writes only to masks
    # of one higher popcount, which have already been read).
    masks_desc = sorted(range(full + 1), key=lambda mm: -mm.bit_count())
    h_cache = {}

    def hval(bxs):
        v = h_cache.get(bxs)
        if v is not None:
            return v
        cells = []
        mm = bxs
        while mm:
            lsb = mm & -mm
            mm ^= lsb
            cells.append(lsb.bit_length() - 1)
        if use_matching and nbox == 2:
            # Direct formula: cheapest pair of distinct goals.
            c0, c1 = cells
            d0 = [dg[c0] for dg in dist]
            d1 = [dg[c1] for dg in dist]
            m0 = min(d0)
            m1 = min(d1)
            if m0 >= BIG or m1 >= BIG:
                v = BIG
            elif d0.index(m0) != d1.index(m1):
                v = m0 + m1
            else:
                a = d0.index(m0)
                s0 = min(x for i, x in enumerate(d0) if i != a)
                s1 = min(x for i, x in enumerate(d1) if i != a)
                v = min(m0 + s1, s0 + m1)
                if v > BIG:
                    v = BIG
        elif use_matching:
            dp = [BIG] * (full + 1)
            dp[0] = 0
            for dg in dist:
                for mask in masks_desc:
                    base = dp[mask]
                    if base == BIG:
                        continue
                    avail = full & ~mask
                    while avail:
                        lsb = avail & -avail
                        avail ^= lsb
                        d = dg[cells[lsb.bit_length() - 1]]
                        if d != BIG:
                            nv = base + d
                            nm = mask | lsb
                            if nv < dp[nm]:
                                dp[nm] = nv
            v = dp[full]
        else:
            v = 0
            for x in cells:
                d = dist_any[x]
                if d == BIG:
                    v = BIG
                    break
                v += d
        h_cache[bxs] = v
        return v

    # 2x2 blocks, and for each cell the blocks that contain it.
    blocks = []
    cell_blocks = [[] for _ in range(n)]
    for r in range(R - 1):
        for c in range(C - 1):
            i = r * C + c
            mask = (1 << i) | (1 << (i + 1)) | (1 << (i + C)) | (1 << (i + C + 1))
            blocks.append(mask)
            for j in (i, i + 1, i + C, i + C + 1):
                cell_blocks[j].append(mask)

    solid0 = walls | boxes
    for mask in blocks:
        if mask & ~solid0 == 0 and mask & boxes & ~goals:
            return -1           # a frozen 2x2 block holds a box off goal

    # Walkable-area cache: (boxes, cell) -> area bitboard, registered
    # for every cell of the area the first time it is computed.
    region_cache = {}

    def region(bxs, cell):
        key = (bxs << 8) | cell
        reg = region_cache.get(key)
        if reg is not None:
            return reg
        open_cells = board & ~(walls | bxs)
        reg = 1 << cell
        while True:
            grown = (reg | ((reg & nl) << 1) |
                     ((reg & nf) >> 1) | (reg >> C) |
                     ((reg << C) & board)) & open_cells
            if grown == reg:
                break
            reg = grown
        mm = reg
        while mm:
            lsb = mm & -mm
            mm ^= lsb
            region_cache[(bxs << 8) | (lsb.bit_length() - 1)] = reg
        return reg

    h0 = hval(boxes)
    if h0 >= BIG:
        return -1

    # A*.  Heap entries are (f, -g, boxes, player cell); among equal f
    # the deeper state (larger g) pops first, which dives toward the
    # goal along the heuristic gradient.  A state is closed the first
    # time it is popped: with a consistent heuristic that pop has the
    # smallest g for the state, and the first goal state popped is
    # optimal.
    heap = [(h0, 0, boxes, player)]
    closed = {}
    push = heappush
    pop = heappop
    while heap:
        f, negg, bxs, pcell = pop(heap)
        g = -negg
        reg = region(bxs, pcell)
        rep = (reg & -reg).bit_length() - 1
        key = (bxs << 8) | rep
        if closed.get(key, BIG) <= g:
            continue
        closed[key] = g
        if bxs & ~goals == 0:
            return g
        ng = g + 1
        solid = walls | bxs
        m = bxs
        while m:
            lsb = m & -m
            m ^= lsb
            x = lsb.bit_length() - 1
            for stand, dest, dest_i in pushes[x]:
                if not stand & reg:
                    continue            # player cannot stand there
                if dest & solid or dest & dead:
                    continue            # destination blocked or hopeless
                nb = (bxs ^ lsb) | dest
                nsolid = walls | nb
                frozen = False
                for bmask in cell_blocks[dest_i]:
                    if bmask & ~nsolid == 0 and bmask & nb & ~goals:
                        frozen = True   # this push froze a 2x2 block
                        break
                if frozen:
                    continue
                hv = hval(nb)
                if hv >= BIG:
                    continue
                push(heap, (ng + hv, -ng, nb, x))
    return -1


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = None
    for fname in sorted(os.listdir(in_dir)):
        if fname.endswith('.in'):
            name = fname
            break
    with open(os.path.join(in_dir, name)) as fh:
        lines = fh.read().splitlines()
    total = int(lines[0])
    answers = []
    idx = 1
    for _ in range(total):
        parts = lines[idx].split()
        idx += 1
        rows_n = int(parts[0])
        cols_n = int(parts[1])
        rows = lines[idx:idx + rows_n]
        idx += rows_n
        answers.append(str(solve_level(rows_n, cols_n, rows)))
    out_path = os.path.join(out_dir, name[:-3] + '.out')
    with open(out_path, 'w') as fh:
        fh.write('\n'.join(answers) + '\n')


if __name__ == '__main__':
    main()
