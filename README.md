# exact-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/imart2/exact-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/imart2/exact-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover solver in pure Python 3.13 (standard library
only), built for make.fun's "Minimum Vertex Cover: Fast Exact Graph
Kernel" bounty. Least CPU time wins.

It reads a batch of up to 64 undirected graphs of up to 40 vertices from
the only file in `/input` and writes the exact minimum vertex cover size
of each graph, one integer per line, to `/output/<id>.out`. Duplicate
edge lines are treated as one edge.

A minimum vertex cover is the complement of a maximum independent set,
and the solver is a hybrid chosen per connected component: bipartite
components by Koenig's theorem (maximum matching), medium and dense
components by a Tomita-style maximum-clique branch-and-bound on the
complement graph with a greedy colouring bound, a greedy incumbent and
degree relabelling, and sparse components by branch-and-reduce with
leaf taking. Adjacency is one int bitmask per vertex throughout.

## Run it

```sh
python3 main.py < case.in
```

(In grading the program reads `/input/<id>.in` and writes
`/output/<id>.out`; stdin is only a local fallback.)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
