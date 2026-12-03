# Can two links at each end carry a perfect qubit as far as you like?

## What exactly is the claim?

Imagine a square of quantum repeater stations. Alice and Bob sit at opposite corners. Each has just two links into the grid. I conjecture that whenever those two links contain even slightly more entanglement than the exact single-copy conversion limit, some finite square lets Alice and Bob share a perfect Bell pair **on every run**. A Bell pair lets Alice teleport an unknown qubit to Bob once she sends him two classical bits.

Take an open `m × m` square grid of stations, with integer `m ≥ 2`. On each nearest-neighbor edge put one independent copy of the known pure state `√a |00⟩ + √(1−a) |11⟩`, where `1/2 ≤ a ≤ 1`. Larger `a` means a weaker link. Give each station ideal local gates, measurements, local ancillas initialized in product states, and classical communication. The edge states are the entire shared quantum resource. A single link can be converted into a Bell pair with optimal success probability p = 2(1−a). For example, a 60% link supplies a partially entangled pair on every run. The 60% is the chance of extracting a perfect pair from it in isolation.

**Conjecture.** For every `1/2 ≤ a < 1/√2`, there is a finite `m` and a finite-round protocol using local operations and classical communication that leaves the two designated corners with the exact Bell state `(|00⟩ + |11⟩)/√2` after known local corrections in every nonzero-probability branch. The square size may depend on `a`. The equality case is open separately.

The number `1/√2` comes from cutting Alice off from everyone else. The largest squared Schmidt coefficient across that cut is `a²`. A perfect Bell pair requires this number to be at most `1/2`, even if everyone on the other side can pool their qubits in one laboratory. Every cut separating the two corners crosses at least two edges, since the two perimeter routes share no edge. Thus all these cut tests pass when `a² ≤ 1/2`. The conjecture asks whether spatially separated stations can use all of that margin. One value strictly inside the range and an impossibility proof covering every finite square at that value would refute it. [Nielsen’s single-copy conversion theorem](https://arxiv.org/abs/quant-ph/9811053)

## Who could use the answer?

A quantum-network architect could use a working square as a repeatable segment. Place copies corner to corner along a diagonal. Consecutive squares meet at one station and use different physical links. Each square supplies a Bell pair, and a Bell measurement at each junction joins those pairs into one between the first and last stations. Adding segments increases the reach while keeping the corridor width fixed. In this ideal pure-state model the architect would have an exact link-quality specification and a route that needs one prepared pair per edge and zero retries. Hardware loss, gate errors and the time to exchange classical messages would still have to be budgeted separately.

## What could a stranger do today to test it?

Try `a = 0.70`. The two corner links pass the cut test by a small margin, since `0.70² = 0.49`. Run the following from the repository root with standard Python.

```sh
python3 quantum-wire/check_wire.py --weight 0.70 --show-plan
python3 quantum-wire/check_wire.py --weight 0.64
```

The checker tries every binary recipe made from two operations on edge-disjoint resources. A swap joins two pairs in series by measuring at their common station. Distillation combines two pairs between the same stations into one stronger pair. Both operations produce the same output entanglement in every branch. Stations are numbered from zero in row order. The best output weight is its larger squared Schmidt coefficient. A value of `0.5` is a Bell pair. The code uses 50-digit decimal arithmetic, so verify a candidate at the threshold algebraically. [Runnable checker](check_wire.py)

At `0.70`, a concrete next experiment is to keep all four qubits at the center of a `3 × 3` grid available for a joint measurement. The printed recipe gives a baseline that measures them two at a time. To establish the `0.70` case, supply a protocol at any size and verify its output on every branch. Checking a thousand successful trials, or ruling out every binary recipe on one grid, still leaves the all-sizes claim open.

## Related work

Perseguers and colleagues already showed how to distribute a perfect Bell pair deterministically over a finite-width strip of square lattice. Their “centipede” construction works above a single-link singlet conversion probability of about `0.649`. In their convention the probability is `2(1−a)`. The corner-cut limit here is `2−√2 ≈ 0.5858`, and the proposed `a = 0.70` test corresponds to `0.60`. [Entanglement Distribution in Pure-State Quantum Networks, section VI.A](https://arxiv.org/pdf/0708.1025)

De Girolamo, Magnifico and Lupo tested deterministic swapping and distillation on finite planar networks, including the ordinary square grid. They also give the one-square threshold recovered below. Their study searches for constructive routes. The proposed new statement is that the two-edge cut is sharp for opposite corners over all finite squares and all finite-round local protocols. I could not verify priority for that statement. [Percolation thresholds and connectivity in quantum networks](https://arxiv.org/abs/2502.17191)

## Evidence so far

**A square that works.** For a pure pair of weight `a`, write its concurrence as `c = 2√(a(1−a))`. A deterministic swap multiplies the input concurrences. A resulting concurrence `t` has weight `w(t) = (1 + √(1−t²))/2`. Two independent parallel pairs of weights `u, v` can yield a Bell pair with certainty when `uv ≤ 1/2`. The two paths around a single square give the test `w(c²)² ≤ 1/2`. At `a = 0.64` the product is about `0.481734`, so this square already gives an arbitrarily repeatable wire. This reproduces a known construction. [Deterministic entanglement distribution on series-parallel quantum networks](https://doi.org/10.1103/PhysRevResearch.5.013225)

**A local connection right at the limit.** Draw two columns of three stations and connect the middle two stations. Use their direct edge, the three-edge path across the top, and the three-edge path across the bottom. Their product of weights is `a · w(c³)²`. Even at `a = 1/√2`, this equals `6√2 − 8 ≈ 0.485281 < 1/2`. These seven imperfect links therefore give a perfect pair on every branch. Each endpoint spends three incident edges. Joining two copies there would require six edges at a four-edge station. The unresolved step is to obtain the same guarantee with two links at each port.

**Small-grid search.** At `a = 0.70` I ran the checker and found best output weights of `0.5948931993` on four stations and `0.6127146359` on nine. Neither search produced a perfect corner pair. For each subset of edges and pair of output stations, the checker retains the smallest weight found. Splitting the subset in every way covers every last binary operation, and both operations are monotone in their input weights. The enumeration covers that recipe class, while multipartite measurements and adaptive choices based on earlier outcomes remain available to a general protocol. These calculations are internal checks. The sharp threshold remains open.
