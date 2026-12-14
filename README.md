# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tika0301/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tika0301/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An entry for the make.fun bounty
"Minimum Vertex Cover: Fast Exact Graph Kernel"
(`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`):
for each graph in a batch of up to 64 graphs of up to 40 vertices,
print the exact size of a minimum vertex cover, one integer per line.
Least CPU time wins.

## How it works

`main.py` (Python 3.13, standard library only) reads the only file in
`/input` (or `$MAKEFUN_INPUT_DIR`) and writes the answers to the
matching file in `/output` (or `$MAKEFUN_OUTPUT_DIR`); with no input
file it falls back to stdin/stdout for local sample checks.

- The whole batch is parsed at once with `map(int, data.split())`;
  adjacency is stored as Python integer bitmasks, so duplicate edges
  in either order collapse for free.
- Isolated vertices are dropped and each graph is split into
  connected components with bitmask BFS. The BFS layers double as a
  bipartition test.
- Bipartite components are answered exactly by König's theorem: the
  cover size is a maximum matching, found with Kuhn's augmenting-path
  algorithm after a greedy pre-matching.
- Other components go through an exact maximum-independent-set
  search (cover = vertices − independent set). An independent set
  is a clique of the complement graph, so the search is a
  Tomita-style maximum-clique branch and bound on the complement:
  candidates are colour-sorted into cliques of the original graph
  and branched on with their colour numbers as bounds, seeded by a
  greedy minimum-degree incumbent. When degrees vary widely the
  component is first relabelled by increasing degree, which makes
  the colouring tighter. Identical graphs in a batch are answered
  from a cache.

## Run

```bash
python3 -P -s main.py          # reads /input/<id>.in, writes /output/<id>.out
python3 main.py < sample.txt   # local check: prints 3, 3, 2
```

## License

MIT — see [LICENSE](LICENSE).
