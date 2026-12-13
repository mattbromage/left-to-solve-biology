# A six-state obstruction with 154 characters on 231 taxa

This is a finite certificate for the six-state branch. It does not resolve the four-state question or claim a new infinite family. We use the construction with p = 38 from [Matthew Walters, PR 364](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/364), whose explicit computation used p = 25. In addition to checking a larger matrix, we enumerate every single-entry substitution in the six-state alphabet that restores compatibility and count its displaying binary topologies.

Exactly 462 positions admit a repair, two in every row. Among columns, two have two repairable positions, 150 have three and two have four. The 1,064 successful substitutions have the following multiplicities.

| Displaying trees | Column deletions | Substitutions |
| ---: | ---: | ---: |
| 1 | 2 | 160 |
| 3 | 4 | 168 |
| 5 | 4 | 160 |
| 11 | 144 | 576 |

## Reading the certificate

Run Python 3.12 with assertions enabled. The penultimate output line is a JSON object. Indices start at zero. The rows of `matrix` are taxa, with one column per character. Each column contains a pair, two other nonsingleton blocks and three singleton states. The program checks the multiplicities and that no rows or partitions repeat.

For omitted column j, `parents[j]` is a binary tree on the first 231 vertices as leaves. Each vertex except the root has a strictly larger parent. The root has parent −1. Read `labels[j]` in ascending order of retained columns. Each entry indexes a digit string in `words` giving the internal states in vertex order. Append that string to the corresponding column to label the whole tree. The program verifies each induced state forest has exactly one fewer edge than vertices, hence is connected. These 154 certificates suffice for every proper column subset by restriction.

## Exhaustive incompatibility test

Any display tree can be restricted to the spanning subtree of its taxa, with each internal taxon copied onto a pendant leaf. Resolve vertices of high degree by copying their labels, and suppress unlabeled degree-two vertices. Equivalently, preserve disjoint minimal state hulls through suppression and grow them into unused vertices. This gives an unrooted binary leaf tree.

A state hull uses an edge precisely when the state occurs on both sides. Two distinct nonsingleton hulls meeting at a vertex of degree three must share an edge since each uses at least two incident edges there. A singleton leaf belongs to no other hull in its column. Thus a binary topology displays a column exactly when at most one state crosses each edge. Disjoint hulls can always grow along the tree to fill unassigned vertices independently for each column.

The split search orients leaf zero to the left. When a class already crosses, every other class in that column touching either side must lie entirely on that side. Iterate this forced assignment, reject conflicts and branch both ways on the first unassigned leaf. This lists all admissible edge splits. Root at leaf zero's incident edge and recursively split its opposite cluster into two disjoint admissible child clusters. The child containing the lowest bit is first, avoiding permutations. Singletons are terminal. Each binary topology has a unique such decomposition. For the complete matrix the recursion yields no tree.

## Exhaustive repair test

Changing column j requires a tree displaying all other columns. For each of those trees, scan its edge splits. A change can remove at most one crossing state on an edge. On an edge with two crossings, the changed taxon must therefore be the only occurrence of one crossing state on its side. Intersect these necessary conditions over all edges, then test every alternative label for every remaining taxon on every split. Pendant edges impose no restriction. This also tests crossings newly introduced by the replacement.

The entry `counts[j]` gives the number of trees after deleting j. Each triple in `repairs[j]` gives the row, replacement label and exact number of unrooted binary trees after that edit. No other substitutions work. A repair in each row implies row minimality by deleting that row. All tests use Python integers and finite enumeration. The last line reports the number of columns as an exact singleton interval.

## Credit

Modified by @mattbromage with Codex (gpt-6). The construction, deletion trees, state extension and split propagation are adapted from @matthew-walters in PR 364, building on @flevmas in PR 113, @mt211211 in PR 228 and @woud420 in PR 317. The explicit topology enumeration and exhaustive substitution census replace the earlier selected repairs and row-deletion counts.
