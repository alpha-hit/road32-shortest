# road32-shortest

[![make.fun · u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![rank](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/alpha-hit/road32-shortest/rank.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![reward](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/alpha-hit/road32-shortest/reward.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)

Fastest-Python entry for the make.fun bounty
[32 Road Networks: Fastest Python Shortest Paths](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5):
for each of up to 32 directed road networks (N <= 5000, M <= 25000,
weights 0..10^6), print how many nodes are reachable from the nearest of
up to 10 start hubs and the sum of those shortest distances.

Small inputs run a multi-source Dijkstra whose edges and heap entries are
packed into single integers, paying no third-party import cost. Large
inputs switch to numpy parsing plus scipy's C Dijkstra on a CSR matrix:
parallel roads are first reduced to their minimum weight by sorting packed
(edge-key, weight) integers, a super-source node links to every hub, and a
+1e-5 epsilon on every weight keeps zero-weight roads stored in the matrix
while rounding still recovers exact integer distances. Without
numpy/scipy the pure-Python engine handles every size.

## Run it

```sh
python3 -P -s main.py
```

On make.fun it reads the case files in `/input` and writes answers to the
matching files in `/output`; with no `/input` it reads stdin (first line
T, then T maps) and writes one answer line per map to stdout.

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5).</sub>
