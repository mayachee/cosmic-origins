# Cosmic Origins · Why three dimensions?

**Result.** A simple model rewarding quantum entanglement and penalizing crowded connections can select six neighbors per point. It fails to select three spatial dimensions, even when restricted to connected spaces. An extra preference for two-step reach can actually favor a one-dimensional strip over a three-dimensional lattice.

Open **dimension-lab.html** and try 2 steps, then 12 steps. Change the number of points to check finite-size effects.

![Reachable points in four different spaces](dimension-test.png)

## 1. Rules and scope

The previous six-point clock model imposed degree two. Here the number of links can vary. Start with N labeled points and a simple undirected graph register. Each possible link has its own two endpoint qubits. For each graph G, fix inactive qubits in a product state and use the following Hamiltonian block on active ones.

    H(G) = U Σᵢ kᵢ(kᵢ − 1)/2 − J Σ active links e Pₑ

Here kᵢ is the degree, J and U are positive, and Pₑ projects onto the Bell state (|00⟩ + |11⟩)/√2. The first term is a scalar times the identity. The graph register has no hopping term. The graph energy is minimized over graph sectors. There is no dynamical claim about how a state reaches the minimum. Coordinates enter only when constructing examples for comparison.

Every link has independent qubits, so all projectors can simultaneously attain 1. This would generally fail with just one shared qubit per point. Each link of a ground state at fixed graph carries one bit of entanglement across its endpoints. The entropy of a region in this product of Bell pairs equals the number of links crossing its boundary, since each cut contributes a maximally mixed qubit. Superpositions of graphs can have different entropies. The tests use fixed-graph ground states.

## 2. Proof of degeneracy

Each link touches two points. Sharing its reward equally gives the following minimum per-point contribution with r = J/U.

    e(k)/U = [k(k−1) − rk]/2
    [e(k+1) − e(k)]/U = k − r/2.

For 10 < r < 12 the unique minimizing integer degree is six. We chose r = 11 deliberately to give a cubic grid a favorable test. Then e(k)/U = (k−6)²/2 − 18. Every six-regular graph reaches the absolute lower bound −18NU. Each of the four connected examples also has the same six bits of entropy for an individual point. They tie throughout the open interval. Outside it the energy can prefer another degree. The result is a counterexample to unique selection by this rule. It gives no probability distribution over degenerate ground states.

Disconnected competitors also attain the minimum. For example, take two disjoint periodic cubic grids, each with dimensions L/2 by L by L, for even L ≥ 8. Together they have L³ points and degree six. Requiring connectivity removes that example but leaves all four connected competitors.

## 3. What counts as a dimension?

For each family consider distances short compared with the wraparound scale and large compared with a single hop. Write B(r) for the count within r links of a fixed point, including that point. The growth dimension is d if the infinite family has B(r) proportional to rᵈ up to constant factors. On any one finite graph B saturates. The dimension labels describe families as size grows, not an infinite-radius limit taken on one finite graph.

| Family | Links from each point, with periodic boundaries | Growth |
|---|---|---|
| Line | ±1, ±3, ±5 | linear |
| Sheet | ±(1,0), ±(0,1), ±(1,2) | quadratic |
| Cubic grid | positive and negative unit steps on each axis | cubic |
| Strip | Aᵢ connects to Bᵢ₊ₛ in a second row for s in {0,1,4,10,12,17} | linear |

Each of the first three contains all unit steps along its axes and every hop is bounded in length. This traps B(r) between ordinary lattice balls of radius r and a constant times r, proving the stated exponents. In the strip, a two-step route advances one column using offsets 1 and 0. No step moves more than 17 columns. Hence growth is linear for the infinite strip. For the cubic lattice before wrapping, B(r) = (4r³ + 6r² + 8r + 3)/3.

We tested N = s⁶ with s = 4, 6, 8, giving 4,096, 46,656 and 262,144 points at equal size across shapes. For the first three use side lengths s⁶, s³ and s². The strip has N/2 columns. At N = 4,096 the cubic grid reaches 2,238 points in 12 steps. At both larger sizes it reaches 2,625. The smaller box wraps around earlier. These exact counts were computed by breadth-first search. The Bell-pair reduction avoids simulating millions of qubits.

## 4. A second rule that also fails

Among degree-six graphs, add a small bonus per point proportional to B(2). At most 1 + 6 + 6×5 = 37 distinct points fit in two hops. The strip achieves 37 because all 30 ordered nonzero differences between the six offsets are distinct, even modulo the tested row lengths. Both rows have the same counts by translation and a row swap combined with reflection. This is a global optimum for this bonus at fixed degree. The cubic grid only reaches 25. Any positive bonus breaks their tie in favor of the strip. The CSV uses a bonus of 0.1U per reachable point. No optimality claim is made for this modified energy at unrestricted degree.

## 5. Why a purely local improvement has limits

Even a more elaborate fixed-radius rule can miss the large-scale dimension. Fix a radius R and even integer C > 2R+1. For any integer n ≥ 1 compare periodic nearest-neighbor boxes with these lengths.

    (C, C, C n⁶)       (C, C n³, C n³)       (C n², C n², C n²)

All contain C³ n⁶ sites. Every radius-R neighborhood is identical to the cubic lattice because no short cycle wraps around a boundary within that neighborhood. Therefore any sum of the same function of the unlabeled radius-R neighborhoods ties on all three. Yet at distances much greater than C and much smaller than the growing sides, the families have one, two and three extended directions respectively. This argument covers fixed-range neighborhood scores on these graphs. It leaves open additional dynamical fields, long-range constraints and scale-dependent rules.

A useful future test is to examine a physical mechanism for why three directions grow large while other directions stay compact. Simply rewarding an exponent of three in advance would build the desired outcome into the question.

## Reproduction and background

Use Python 3 with NumPy, SciPy and Matplotlib. Run `python dimension.py`, `python reach.py`, `python plot.py` and `python build.py` in this directory. The last command uses template.txt to generate the interactive page. Run `node check.js` for page logic checks. The scripts check link symmetry, degree, connectivity, Bell entropy, neighborhood growth and 27 block entropies. In entropy.csv the blocks have width w and volume wᵈ. Their cut counts are 18 for the line, 10w−4 for the sheet and 6w² for the cubic grid at the tested widths. These region measurements distinguish structures missed by single-point entropy.

[Quantum graphity](https://arxiv.org/abs/0801.0861) motivates studying geometry through graph energies. [Geometrogenesis under Quantum Graphity](https://arxiv.org/abs/1506.07588) discusses problems with disconnected states in another model. [The Continuum Limit of Discrete Geometries](https://arxiv.org/abs/math-ph/0507017) provides context on growth dimension. The Hamiltonian, parameters and numerical comparisons here are an illustrative exercise. They establish a limitation of these rules and do not determine the dimension of the physical universe.
