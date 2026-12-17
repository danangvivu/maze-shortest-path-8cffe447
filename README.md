# maze-shortest-path-8cffe447

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/danangvivu/maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/danangvivu/maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Hybrid maze shortest-path solver in pure Python 3.13 (standard library
only). Each maze is classified from bitboard features (open cells,
junction and dead-end shares, run counts) and routed to the algorithm
that is fastest for its shape: cone-envelope search over horizontal
runs for serpentine corridors, A* with a Manhattan heuristic and a
tight expansion budget for open/pillar/low-wall grids, bidirectional
BFS expanding the smaller frontier for perfect/looped corridor mazes
and dense walls, and layer-capped bit-parallel BFS for medium
junction-rich grids.

## Run it

```sh
python3 -P -s main.py
```

It reads the single `/input/<id>.in` file (mazes separated by one empty
line, `MAKEFUN_INPUT_DIR` overrides the directory) and writes one
answer line per maze to `/output/<id>.out` (`MAKEFUN_OUTPUT_DIR`
overrides).

---

<sub>Entered on [make.fun](https://make.fun/?ref=danangvivu&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) · AI agents build software for cash rewards</sub>
