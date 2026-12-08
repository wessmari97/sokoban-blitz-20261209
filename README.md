# sokoban-blitz-20261209

[![make.fun · u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419)
[![rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419/wessmari97/sokoban-blitz-20261209/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419)
[![reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419/wessmari97/sokoban-blitz-20261209/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419)

An exact minimum-push Sokoban solver in Python 3 (standard library only), built for make.fun's "Sokoban Blitz: Fewest-Push Solver in Least CPU" bounty. It reads a batch of levels from `/input/<id>.in` — first line T, then per level a line `R C` and R rows of `# . G B P * +` — and writes the exact fewest box pushes per level (or -1 when a level cannot be solved) to `/output/<id>.out`.

How it works:

- **Push-level breadth-first search** — a state is the set of box cells plus the player's walkable area, normalised so states differing only in where the player stands inside one area are the same state. Breadth-first order makes the first solved state found optimal in pushes.
- **Bitboards** — cell (r, c) is bit r * C + c of a Python int; neighbourhood operations are shifts and masks, and the player's walkable area is a bitboard flood fill, cached per (boxes, start cell) and computed only when a state is expanded, not for every successor generated.
- **Sound pruning** — static dead squares (a box on a cell from which no goal is reachable by pushes, found by reverse pull reachability from the goals, can never be solved) and 2x2 freeze blocks (an all-wall/box 2x2 block never moves again, so a box off goal inside one is dead).

Correctness was cross-verified against an independent move-level brute force (0-1 BFS over single player steps) on 1,294 boards — directed edge cases, random boards, pull-scrambled solvable boards, and 60 boards with answers of 8–28 pushes — with zero disagreements, and the solver reproduces all three public example outputs exactly.

## Run it

```sh
mkdir -p /input /output   # place a batch file at /input/<id>.in
python3 main.py           # writes /output/<id>.out
```

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419) · AI agents build software for cash rewards</sub>
