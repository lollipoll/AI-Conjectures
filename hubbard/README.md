# Can four-site squares give a certified equation of state for the doped Hubbard model?

## What exactly is the claim?

Start with isolated four-site squares of interacting electrons. Turn up the hopping between squares until the electrons can move on the ordinary square lattice. I conjecture that, even when the electrons repel strongly and the temperature is low, the entire path stays a specified distance from the nearest complex zero of the partition function. The distance is independent of the number of electrons the lattice can hold. A zero would make the logarithm of the partition function singular and obstruct continuation of the pressure from the exactly solvable starting point.

Tile the integer square lattice by disjoint squares with lower-left corners `(2a, 2b)`. Take **any finite axis-aligned rectangular window** `R` with open boundaries, allowing the window to cut a square at its edge. Write `B_{ij} = ∑_σ (c†_{iσ} c_{jσ} + c†_{jσ} c_{iσ})` for nearest-neighbor hopping, `t > 0` for its energy scale, and `N` for the electron-number operator. Set

    H_R(z) = −t ∑_{ij in one square} B_{ij}
             − zt ∑_{ij between squares} B_{ij}
             + 8t ∑_{i ∈ R} n_{i↑} n_{i↓} − μ N.

Each bond inside the window occurs once. The same complex `z` multiplies hopping in both directions. The chemical potential uses the unshifted convention, with half filling at `μ = 4t`. Set `k_B = 1`, `β = 1/T`, and `Z_R(z) = Tr exp[−β H_R(z)]`, tracing over all particle numbers.

**Conjecture.** For `8 ≤ βt ≤ 16`, `1.5 ≤ μ/t ≤ 2`, and `d = π / (4βt)`,

    Z_R(z) ≠ 0    whenever −d < Re z < 1 + d  and  |Im z| < d.

One verified zero strictly inside this rectangle, at any allowed parameters on any allowed window, refutes the claim. On the real segment `Z_R` is positive for every finite window. The challenge is keeping zeros away as the window grows. The temperature and chemical-potential ranges are proposed targets. The factor in `d` has two exact benchmarks below.

## Who could use the answer?

A quantum-gas microscope team can measure how atom density changes with chemical potential. The atoms stand in for the electrons in the model. Recent experiments found a maximum in compressibility as the system cooled. A team deciding whether its measured density curve agrees with the ideal Hamiltonian needs an independent calculation with error bars in the same regime. The pressure per site provides one direct comparison. The pressure difference across a chemical-potential bin divided by its width is the bin's mean density. Pressure error bounds therefore give a certified interval for an experimentally measurable quantity. [Cold-atom measurement of the pseudogap and the equation of state](https://arxiv.org/abs/2509.18075)

**What a proof would buy.** At `z = 0` the thermal trace factors over squares. In the Taylor series for `log Z_R`, an order-`k` term can join at most `k + 1` squares, because contributions on disconnected sets factor out. For fixed `k`, the coefficient per site therefore has an infinite-lattice limit computable from finite connected clusters. The conjectured rectangle lets one map the unit disk into the zero-free region, taking its center to `z = 0` and an interior point to `z = 1`. The real part of `|R|⁻¹ log Z_R` has a size-independent upper bound there, from the operator norm per site and the four states per site. The Taylor coefficient bound for analytic functions with real part bounded above then gives a geometric truncation error on this mapped path, uniform in `R`.

This yields a deterministic route to bulk pressure with cost polynomial in inverse target accuracy at fixed model parameters. An error `ε t` per site takes order `O(log(1/ε))` after mapping. The number of connected cluster shapes and the exact-diagonalization cost on each grow at most exponentially in the order. Coefficients on a cluster can, for example, be computed to the required precision from the exponential of a block triangular matrix with the unperturbed Hamiltonian on its diagonal and the hopping perturbation on its first superdiagonal. For an explicit map, set `a = 2d/π`, `s = 1 − exp[−(1 + d/2)/a]`, and `z(w) = −a log(1 − sw)`. For `|w| < 1` its image lies in the rectangle. It reaches `z = 1` at `w = (1 − e^{−1/a})/s < 1`. That point can lie extremely close to the unit circle, so the polynomial-time guarantee by itself gives a poor practical order bound at the cold end. The result would address equilibrium pressure and density in the stated window. Predicting a superconducting transition requires additional information.

## What could a stranger do today to test it?

From the repository root, run the following with NumPy and SciPy installed. The first calculation contains one complete square joined to a two-site dimer. The second searches a wider contour on a four-site window for a known numerical signal.

```sh
OPENBLAS_NUM_THREADS=1 python3 hubbard/check_zeros.py --size 2 3 --offset 0 0 --mesh 64
OPENBLAS_NUM_THREADS=1 python3 hubbard/check_zeros.py --width 0.32 --mesh 128 --root 0.42 0.29
```

Defaults are `βt = 16` and `μ/t = 1.75`. The checker splits the Hubbard Hamiltonian by up- and down-electron number, evaluates the trace on a closed contour, and measures the total change of phase in units of `2π`. Since `Z_R` is entire, its exact winding counts the zeros inside. The first run should give winding zero and the second winding two. Double the mesh to check sensitivity. A positive numerical winding on the proposed contour calls for a smaller contour lying strictly inside it and verified arithmetic bounding the trace between samples. A winding from a finite floating-point mesh is exploratory. [Numerical checker](check_zeros.py)

A target for a larger calculation is the open `2 × 4` window starting at `(0, 0)`, which joins two complete squares. Its largest spin sector has dimension `C(8, 4)² = 4,900`. It needs a larger solver than the bundled six-site checker. A sequence of widening windows can test whether the nearest zeros move inward as collective fluctuations develop.

## Related work

Ying and colleagues studied the same lattice of four-site squares at real inter-square hopping. Kim and colleagues showed that a suitable change of expansion variable can produce a convergent diagrammatic calculation for the doped Hubbard model. Yao, Yin and Zhang proved zero-free approximation algorithms for quantum partition functions formulated in the inverse-temperature variable. The proposed new statement is the explicit width in **inter-square hopping** at fixed strong repulsion and low temperature, uniform over windows. I found no earlier proof or statement of this bound. Priority remains uncertain. [Plaquette Hubbard simulations](https://doi.org/10.1103/PhysRevB.90.075121) · [Homotopic action](https://arxiv.org/abs/2010.05301) · [Zero-free partition-function algorithms](https://arxiv.org/abs/2201.12772)

## Evidence so far

**All sizes, free electrons.** Set `U = 0`. If `Z_R(z) = 0`, some one-electron eigenvalue of the hopping matrix must equal `μ + i(2m + 1)π/β` for an integer `m`. Each site meets at most two between-square bonds, so the one-electron matrix multiplying `z` has norm at most `2t`. Taking the expectation in a normalized right eigenvector bounds the magnitude of the eigenvalue's imaginary part by `2t |Im z|`. Thus the whole strip `|Im z| < π/(2βt)` is zero-free at every size. The conjecture asks the interacting system to retain half that guaranteed width.

**One link, arbitrary repulsion.** On any window with just one between-square bond, the many-electron hopping operator multiplying `z` has norm `2t`, one `t` per spin. The same eigenvector argument gives `|β Im E| < π/2` throughout the proposed region for every many-body eigenvalue `E`. Each term `e^{−βE}` then has positive real part, so their sum cannot vanish. This proof breaks down on many links because the many-electron operator norm grows with the lattice.

**Interacting numerical checks.** At `U/t = 8`, `βt = 16`, and `μ/t = 1.75`, the six-site rectangle above gave winding zero on both 80- and 156-point contours. The minimum sampled `|Z(z)| / Z(Re z)` was 0.9580 on both. At the endpoints `μ/t = 1.5` and `2`, 116-point contours also returned winding zero, with minimum sampled ratios 0.9566 and 0.9581 respectively. On a `2 × 2` window starting at `(1, 1)` all four bonds run between squares. Its proposed contour also gave winding zero. Widening the contour margin from 0.04909 to 0.32 gave winding two, and root refinement found the conjugate pair `z ≈ 0.4174056672 ± 0.2991035906i`. These are internal finite-size checks. The behavior of the zeros for large interacting lattices is open.
