# Cosmic Origins · Can a stationary state contain motion?

Open **relational-clock.html** in a browser. Change the internal clock reading, then change the ring or reverse direction. The orange point can change its name while its distance from A stays fixed. The second slider compares two preparations that have identical position records. The last one shows why the spatial rule fails at larger sizes.

![Clock and distance](clock-and-distance.png)

## Claim and limits

One stationary quantum state can encode a sequence of positions relative to an internal clock and a distance defined by links. The model assumes six distinguishable points, a reference point A, a six-reading cyclic clock, graph rules, a measure of distance, a reversible step rule and a particular coherent state. No embedding coordinates, physical lengths, external stopwatch or time-dependent Hamiltonian are required. The exercise does not derive physical space, the existence of clocks, a preferred direction of time, quantum laws or gravity. It gives no evidence that the universe began in this state.

## 1. Which connections qualify?

There are 15 possible undirected links on six labeled points and 2¹⁵ = 32,768 simple graphs. Use a graph register with an orthogonal state for each graph G. Define its diagonal penalty

    E(G) = Σᵢ (degreeᵢ − 2)² + number of triangles.

No point is preferred by this penalty. A zero requires two neighbors at each point and no three-point loops. A finite simple graph with every degree two is a union of cycles. With six points and each cycle requiring at least four points, there can only be one six-cycle. Among the 70 degree-two graphs, 10 are disjoint pairs of triangles. The other 60 are the 5!/2 possible labeled rings. All have the same shape. Choosing the degree-two rule already favors a one-dimensional structure.

Distance is defined as the minimum number of links between two points in a given graph. The diagram is one way to draw a configuration. A line on the page has no physical length in the model.

## 2. An exact stationary state

Work on the allowed graph subspace. A basis record specifies a graph G, a clock value t modulo six and a directed link (a,b). The walker is at b, having arrived from a. Define U by simultaneously advancing the clock and following the other link out of b.

    U |G,t,a,b⟩ = |G,t+1,b,c⟩,    with c the neighbor of b other than a.

This map is a permutation. It is unitary and U⁶ = I. For each allowed graph choose both directions r around the ring from A. Write v(G,r,t) for the vertex reached at t, with v(G,r,0) = A. Use the state

    |Ψ⟩ = (1/√720) Σ over G,r,t |G,t,v(G,r,t−1),v(G,r,t)⟩.

There are 60 × 2 × 6 mutually orthogonal terms. Applying U permutes them, so U|Ψ⟩ = |Ψ⟩. Thus the positive stationary constraint

    K = (I − U)†(I − U) = 2I − U − U†

annihilates the state. This is an example of a zero eigenstate. The constraint alone does not pick out this state uniquely. The clock reference condition and equal amplitudes are additional choices.

Conditioning on t gives the exact graph distance d(A,b) = min(t,6−t). Every reading is equally likely. For t = 1 through 5 each of B through F occurs with probability 1/5 by label symmetry. The distances remain certain even when the destination label is uncertain. If the clock is ignored, the current label is uniform over all six points. Time reversal exchanges the two directions, and no arrow of time follows.

## 3. A check for quantum coherence

An ordinary list of 720 records chosen with equal probability gives the same joint statistics for any measurement diagonal in the record basis. To distinguish the coherent state from this specific alternative, use the ideal projector

    P = (I + U + U² + U³ + U⁴ + U⁵)/6.

It is Hermitian and idempotent because U⁶ = I. The coherent state passes with probability 1. For the fully dephased mixture, every nonidentity term changes the clock, so its diagonal matrix elements vanish. The pass probability is 1/6. For the mixture p|Ψ⟩⟨Ψ| + (1−p)ρ_dephased it is (1+5p)/6. This joint operation requires coherent access to the registers. The probability difference is a theoretical discriminator between the stated preparations, not a unique witness of cosmological time or a report of an experiment.

## 4. Where the geometry fails

At eight points a single eight-cycle and two disjoint squares both have zero energy. There are 7!/2 = 2,520 of the first and (8 choose 4) × 3²/2 = 315 of the second. Under equal weights the second outcome occurs with probability 1/9. Counting graph states at larger sizes is a separate calculation from the six-reading clock.

Let A₀ = 1, A₁ = A₂ = A₃ = 0. Choose the k−1 other points in A's cycle, choose its cyclic order, and count the remaining graph. This gives

    Aₙ = Σ from k = 4 to n of binomial(n−1,k−1) (k−1)! Aₙ₋ₖ / 2.
    P(single ring) = (n−1)! / (2 Aₙ).

The normalized coefficients aₙ = Aₙ/n! obey n aₙ = Σ aₙ₋ₖ/2. Their ordinary generating function is

    Σ aₙ zⁿ = exp(Σ from k = 4 to infinity of zᵏ/(2k))
            = exp(−z/2 − z²/4 − z³/6) / √(1−z).

The analytic numerator takes value exp(−11/12) at z = 1. The coefficients of (1−z)⁻¹ᐟ² are binomial(2n,n)/4ⁿ, asymptotic to 1/√(πn). Expanding the numerator around 1 gives the leading single-ring fraction exp(11/12)√π/(2√n). It therefore approaches zero for uniform labeled graphs. This is a limitation of these rules and weights, not a prediction for our universe.

A useful next test is whether a rule that examines only a small neighborhood can guarantee connectivity. For any fixed radius r, a sufficiently long ring and two separate rings of length greater than 2r+1 have identical radius-r neighborhoods at every point. For the same total number of points, any sum of identical local penalties depending only on these unlabeled neighborhoods gives the same answer. Such a penalty cannot select a single ring without extra information. This argument does not cover dynamics, extra degrees of freedom or nonlocal constraints.

## Reproduce and read further

Use Python 3 with NumPy and Matplotlib. Run `python clock.py` to regenerate clock.csv and scaling.csv and `python diagram.py` for the figure. The sample console output is in results.txt. Run `node check.js` for the interactive logic checks. The code uses full enumeration at six points, direct construction of the eight-point cycles and exact integer counts through 200. The static-state proof is algebraic. The vector checks use floating point.

The construction combines ideas from [Boette and Rossignoli on history states](https://arxiv.org/abs/1806.00956) and [Konopka, Markopoulou and Severini on quantum graphity](https://arxiv.org/abs/0801.0861). [Moreva and colleagues](https://arxiv.org/abs/1310.4691) illustrate internal clock correlations in a different, two-photon setup. The specific six-point model, calculations and limitations here are an illustrative exercise.
