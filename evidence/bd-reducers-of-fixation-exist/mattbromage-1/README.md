# Two strict Birth–death reducers tie at minimum total integer edge weight

With uniform initialization, the minimum sum of undirected edge weights among strict reducers with positive integer weights on present edges is **10**. Up to isomorphism exactly two graphs attain it.

* A diamond with the four edges of a square weighted 1 and a diagonal weighted 6, from [@mt211211, PR 164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164).
* The complete bipartite graph on parts of size two and three, all cross weights 1, with two additional edges of weight 2 forming a path on the three-vertex part.

The supplied interval [1,1] answers the desk's existence question. The program independently certifies both examples on their full labelled chains. The additional result is a finite census by integer weight, including graphs without symmetry. Count each undirected edge once. There are no loops. For rational weights the budget applies after clearing denominators and dividing by the common gcd. A common scaling does not affect replacement probabilities. This is not an unweighted order cutoff.

## Exact existence certificates

For adjacency weights w and weighted degrees d, use an arrow i to j at rate wᵢⱼ/dᵢ times r for a mutant parent or 1 for a resident. Dividing all outgoing rates in a state by its total fitness gives the discrete rule and leaves the absorption probabilities unchanged. With either type present, connectedness gives a positive probability path to absorption. The transient system is nonsingular at every r>0.

For a nonempty proper mutant set x, a type-changing arrow adds its rate to the diagonal and subtracts it at the column for the new state. A transition to full fixation instead adds its rate on the right. The empty set has value zero. Multiply by the lcm of the degrees. For n vertices, the resulting D by D system has D=2^n−2 and affine entries. Bareiss elimination yields its determinant and exact back substitution yields the uniform singleton mean. The program asserts exact divisions and positive pivots.

The denominator B is n times the determinant and the numerator A is the sum of the singleton Cramer determinants. Both have degree at most D. Thus D+1 consecutive exact evaluations uniquely determine both, including multiplicative scale before common integer normalization. The program prints coefficients in ascending order and checks two further points. Newton interpolation starts at 1 and successively multiplies the basis by (r−k)/k for k starting at 1.

The well-mixed value is r^(n−1)/S, where S=1+r+…+r^(n−1). The code forms r^(n−1)B−SA and divides twice by 1−r by prefix sums, checking both remainders. It verifies positive coefficients for B and nonnegative coefficients with at least one positive for the resulting quotient. This gives a Bernstein certificate on the positive half-line. For any polynomial of degree at most m with coefficients cᵢ, putting u=r/(1+r) and multiplying by (1−u)^m gives Bernstein coefficients cᵢ/binom(m,i). Each basis function is positive for 0<u<1. The gap is therefore strictly positive except at neutrality.

## Why the census is exhaustive

Start with one vertex and grow one unit of weight at a time. Increment an unordered pair, allowing an absent edge, or join one new vertex to an existing one. In reverse, a weight above one can be decremented. In a simple connected graph delete a cycle edge, or remove a leaf if the graph is a tree. Thus every desired graph occurs, and at weight ten there can be at most eleven vertices.

The canonical representative is chosen by first grouping vertices by increasing weighted degree, then selecting from the first remaining cell and splitting each cell by increasing adjacency to the selected vertex. Take the least resulting matrix over all choices. Swappable twins have identical entries outside their mutual pair, so only one choice is needed for them. The search is invariant under relabeling and only outputs permutations of its input. Equal matrices are merged. Counts at weights 1 through 10 are 1, 2, 5, 12, 33, 103, 333, 1183, 4442, 17576.

## Exact filter at neutrality

Equal weighted degrees give an up/down rate ratio r across every cut by symmetry, hence well-mixed fixation. For every other graph strict reduction on both sides requires equality of derivatives at 1, since uniform fixation is 1/n there. The well-mixed derivative is (n−1)/(2n).

Write Z=Σᵢ 1/dᵢ. The neutral fixation function h(x)=Σᵢ xᵢ/dᵢ divided by Z is harmonic by cancellation of opposite arrows and has the correct boundary values. Differentiate the harmonic equation Lᵣhᵣ=0 at 1. The derivative has zero boundary values and solves −L₁h′=L′₁h. Thus h′ is the expected time integral until absorption of

    L′₁h(x) = Σ_{i<j} wᵢⱼ 1{xᵢ≠xⱼ} / (Z dᵢ dⱼ).

Indeed only a mutant parent copying into a resident contributes. The integral representation follows by integrating the transient semigroup, which decays to zero on this finite absorbing chain.

At neutrality use independent Poisson arrows with the stated rates. Trace two sites backwards for time t. Each lineage at i jumps to k at rate wₖᵢ/dₖ and lineages merge when they meet. Conditional on distinct ancestors, their states disagree with probability 2/n for one uniformly placed mutant. Otherwise they agree. Hence the time integral of the disagreement probability is 2Tᵢⱼ/n for the expected meeting time T. Integrating to infinity is equivalent because disagreement vanishes after absorption. The pair system has right side 1, diagonal equal to the sum of both jump rates, and each jump subtracts its rate in the resulting pair column unless it merges the lineages. Connectivity guarantees finite meeting times.

Put M=lcm(dᵢ), vᵢ=M/dᵢ. Equating derivatives now gives precisely

    4 Σ_{i<j} wᵢⱼ vᵢ vⱼ Tᵢⱼ = (n−1) M Σᵢ vᵢ.

Across all 23,690 graphs only three irregular graphs survive. The weight-seven triangle (1,3,3) gives exactly 4/7 at r=2, equal to the well-mixed value. The remaining two are the weight-ten witnesses above. The code asserts the complete survivor list for every layer.

## Credit and replay

Run python3 -I run.py with assertions enabled. Only standard-library unbounded integers and exact fractions are used. Written by @mattbromage using Codex (gpt-6). [PR 17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) supplied an earlier existence example. PR 164 established minimum order and supplied the diamond. [PR 284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/284) classified a symmetric four-vertex family. This computation optimizes total weight across all orders.
