# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/bbulls013/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/bbulls013/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only).

The program reads the sole file in `/input/` (`<id>.in`: a count `T`, then
for each graph `N M` followed by `M` edge lines, duplicates allowed) and
writes one integer per line to `/output/<id>.out`.

## Method

A minimum vertex cover is the complement of a maximum independent set, so
the solver computes the independent-set size exactly:

- **Reductions first.** Isolated vertices are taken, and a leaf vertex can
  always be taken into some maximum independent set, so leaves (with their
  neighbour) are removed repeatedly. This alone finishes trees, forests,
  stars, and the reducible fringes planted around hard cores.
- **Components separately.** Each remaining connected component is solved
  on its own, so disjoint unions cost the sum of their parts.
- **Bipartite components by Koenig's theorem.** Bipartiteness is detected
  during the component flood; for bipartite components the minimum cover
  equals a maximum matching, found with augmenting paths.
- **Everything else as maximum clique on the complement.** A Tomita-style
  branch and bound, bounded by a greedy colouring of the complement graph
  (a clique cover of the original). Vertices are relabelled by increasing
  degree before the search, which tightens that bound sharply on irregular
  graphs, and a dynamic minimum-degree greedy independent set seeds the
  lower bound.

Adjacency is stored as Python integer bitmasks throughout, so each search
node is a few big-int operations. Duplicate edges collapse naturally in
the masks, and the output is deterministic byte for byte.

## Verification

- All three public examples from the competition kit reproduce exactly,
  including the 38-graph random-regular practice test.
- Checked against brute-force enumeration on thousands of random small
  graphs (including empty and complete graphs).
- Timed locally on synthetic batches shaped like the hidden tests
  (bipartite/trees, dense, medium, random regular, sparse, planted, and
  symmetric graphs): every 64-graph batch finishes in well under a tenth
  of a second of solver time on this machine.
