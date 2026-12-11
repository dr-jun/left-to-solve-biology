# All optimal S85 walks in the square-lattice HP model

For the exact S85 word in the Left to Solve brief, the maximum contact count is 53 and the minimum energy is −53. There are **7,710 optimal walks** up to translations and the eight symmetries of the square. The residue order is fixed. These walks realize **20 inequivalent hydrophobic cores**. Each core is an unlabelled set of H coordinates. The result does not classify S100a or S100b.

The earlier submissions [#14 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/14) and [#199 by bigdegenenergy](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/199) used the projection bound. The additional result here is the exhaustive classification of its equality cases and the count of all threadings of the specified chain. The chain is a mathematical benchmark. It does not represent a patient protein or identify a disease mechanism.

## Equality forces a short list of shapes

Write w and h for the numbers of distinct occupied H columns and rows. There are 59 H sites and 49 consecutive HH bonds. Each nonempty row with r H sites has at most r−1 horizontal H edges, with equality precisely for an interval. The same holds vertically. Thus 59 ≤ wh and contacts ≤ 118−w−h−49 ≤ 53. Equality requires w+h=16, giving (6,10), (7,9) or (8,8) after a possible rotation. Each occupied row and column must be contiguous. There can be no globally skipped column. Otherwise every row misses at least one occupied column, giving at most (w−1)h sites, fewer than 59 in all three cases. The same reasoning excludes a skipped row.

The program fills the rectangle row by row, distributing the wh−59 omissions between left and right ends. It tests column occupancy, vertical equality and the necessary 30-to-29 checkerboard split of the H positions. It retains one representative modulo translations, rotations and reflections. All lattice coordinates and masks are exact integers. Where Python complex coordinates denote points, their components stay small integers, with only exact quarter turns, reflections, additions and subtractions.

| Box | Shapes | With the last 18 sites | Realized cores | Optimal walks |
| --- | ---: | ---: | ---: | ---: |
| 6 × 10 | 1 | 0 | 0 | 0 |
| 7 × 9 | 29 | 11 | 10 | 3,479 |
| 8 × 8 | 33 | 21 | 10 | 4,231 |
| Total | 63 | 32 | 20 | 7,710 |

## Counting without sampling

For each core, exhaust the last 18 sites in reverse from every possible H85. At index i, using zero-based indexing, the state contains the current bit v, the mask u of unoccupied H sites, and the mask p of occupied P sites. Explore each adjacent free site of the required color. P sites never occupy core cells. Every P block is flanked by H sites, has length at most six, and is within three steps of one end. The P reachability mask uses the nearer flanking H at its exact chain distance, allowing repeated vertices in this preliminary mask. Four padding cells prevent wraparound. The cache only stores exact subtree counts. Eviction can increase work and cannot change the count.

The prefix after the forced suffix consists of one run of four H and runs of twelve H separated by P. Every remaining H therefore needs an available H neighbor. Among them only residue 1 may have just one available neighbor in total, and it must have the majority color. The number needing a P neighbor cannot exceed the number with a possible P exit in either color. All three tests allow the current site as a neighbor. Immediately after a complete H run each connected component of the remaining H sites must be a union of whole even runs. Its color counts must balance and its size modulo twelve must be zero or four. These necessary conditions discard no solution. The final P-free end of the chain is included in the recursion.

The stabilizer of the chosen H set acts freely on the ordered walks. A symmetry fixing every residue would fix three noncollinear points, forcing the identity. Division by the stabilizer size therefore gives the exact number of equivalence classes. For each realized core the program also decodes a witness independently and checks all 53 contacts and self-avoidance. The embedded counts are regression checks, never a source for a search branch. There is no floating-point tolerance or stochastic stopping rule.

Run `python3 -I run.py` with Python 3.12. The final interval reports the requested number of contacts. The enumeration table and explicit U/D/L/R witnesses precede it. A separate C++ depth-first enumeration locally reproduced the same counts. A direct check of its 7,710 walks found 1,206 distinct sets of unordered nonbonded H–H residue-index pairs. This secondary statistic is outside the interval claim and the Python checker.
