"""Sokoban Blitz: exact minimum-push solver.

For every level in the batch, find the fewest box pushes that put every
box on a goal, or -1 when that cannot be done.

Method: breadth-first search over pushes.  A state is the set of box
cells plus the player's walkable area (the player position is
normalised to the lowest cell of the area it can reach without pushing,
so states that differ only in where the player stands inside one area
are the same state).  Breadth-first order makes the first solved state
found optimal in pushes.

Boards are bitboards: cell (r, c) is bit r * C + c of a Python int, so
a whole set of cells fits in one integer and neighbourhood operations
are shifts and masks.  The player's walkable area is a bitboard flood
fill, cached per (boxes, start cell), and computed only when a state
is reached for expansion, not for every successor generated.

Pruning, both sound (they never remove a state that could be solved):
- static dead squares: a box on a cell from which no goal can be
  reached by any sequence of pushes (found by reverse pull
  reachability from the goals) can never be solved;
- 2x2 freeze blocks: a 2x2 block of only walls and boxes never moves
  again, so if one of its boxes is not on a goal the state is dead.
"""

import os
from collections import deque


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
    if boxes.bit_count() > goals.bit_count():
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

    # Static dead squares: reverse pull reachability from the goals.
    # A box on a live cell can be pushed, through live cells, to a goal.
    # The predecessors of the live set for one push are the cells one
    # step behind a live cell whose own far side (where the player
    # stood) is free of walls.
    live = goals
    while True:
        pred = (((live & not_first) >> 1) & ((free & not_last) << 1)) | \
               (((live & not_last) << 1) & ((free & not_first) >> 1)) | \
               ((live >> C) & ((free << C) & board)) | \
               (((live << C) & board) & (free >> C))
        pred &= free & ~live
        if not pred:
            break
        live |= pred
    dead = free & ~live
    if boxes & dead:
        return -1

    # For every cell, the pushes of a box on it as
    # (stand bit, destination bit, destination index); both cells must
    # exist on the board.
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

    reach_cache = {}

    def reach(start_bit, blocked, boxes_key):
        # The walkable area of the player from start_bit; cached.
        key = (boxes_key, start_bit)
        region = reach_cache.get(key)
        if region is not None:
            return region
        open_cells = board & ~blocked
        nf = not_first
        nl = not_last
        region = start_bit
        while True:
            grown = (region | ((region & nl) << 1) |
                     ((region & nf) >> 1) | (region >> C) |
                     ((region << C) & board)) & open_cells
            if grown == region:
                break
            region = grown
        reach_cache[key] = region
        return region

    # Breadth-first search.  The queue holds (boxes, player cell); the
    # player's walkable area is only worked out when a state is popped,
    # and states that turn out to share boxes and area are skipped then
    # (pops happen in push order, so the first pop of an area is the
    # cheapest).  This keeps the expensive flood fill at one per state
    # instead of one per generated successor.
    start_bit = 1 << player
    seen = {(boxes, start_bit)}
    expanded = set()
    queue = deque()
    queue.append((boxes, start_bit, 0))
    while queue:
        bxs, pbit, depth = queue.popleft()
        rch = reach(pbit, walls | bxs, bxs)
        rep = rch & -rch
        if (bxs, rep) in expanded:
            continue
        expanded.add((bxs, rep))
        nd = depth + 1
        solid = walls | bxs
        m = bxs
        while m:
            lsb = m & -m
            m ^= lsb
            x = lsb.bit_length() - 1
            for stand, dest, dest_i in pushes[x]:
                if not stand & rch:
                    continue            # player cannot stand there
                if dest & solid or dest & dead:
                    continue            # destination blocked or hopeless
                new_boxes = (bxs ^ lsb) | dest
                if new_boxes & ~goals == 0:
                    return nd
                nsolid = walls | new_boxes
                ok = True
                for mask in cell_blocks[dest_i]:
                    if mask & ~nsolid == 0 and mask & new_boxes & ~goals:
                        ok = False      # this push froze a 2x2 block
                        break
                if not ok:
                    continue
                key = (new_boxes, lsb)
                if key not in seen:
                    seen.add(key)
                    queue.append((new_boxes, lsb, nd))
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
