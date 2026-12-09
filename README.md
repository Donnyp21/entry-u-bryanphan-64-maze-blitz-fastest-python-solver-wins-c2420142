[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Donnyp21/entry-u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Donnyp21/entry-u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

# 64-Maze Blitz: Fastest Python Solver Wins

An exact shortest-path maze solver for make.fun's "64-Maze Blitz"
bounty, built around bit-parallel bidirectional BFS:

- Each row is one Python int (bit per cell, zero guard bits on both
  sides so horizontal shifts never wrap between rows).
- The search runs from both ends, always expanding the smaller
  frontier. A short whole-grid probe runs first: if every frontier
  stays at most 3 cells wide, the maze is corridor-like and a row-wise
  engine takes over — it walks forced degree-2 chains cell by cell and
  jumps whole straight runs at once (nearest wall computed from guard
  bits), recording jumped cells as spans with exact distances.
- Wide frontiers finish as whole-grid big-int layers, a handful of
  shifts/ands per BFS layer.
- First contact between a new frontier and the other side's visited
  set gives the exact length; the other side's per-depth layers (and
  spans) supply the meeting cell's exact distance on that side.

Verified exact against an independent plain BFS on 2,800 generated
mazes (random walls, thin corridors, serpentine/spiral, perfect and
braided mazes, rooms, pockets, open grids) — 2,800/2,800 matches —
and byte-equal to the kit's reference outputs on all 3 public
examples, in both file mode (`/input/<id>.in` → `/output/<id>.out`)
and the listing's stdin/stdout sample mode.

`main.py` is Python 3 standard library only and reads nothing outside
the task's input file.
