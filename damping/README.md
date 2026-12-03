# Which story of a building should carry a single damper?

Consider a uniform `n`-story shear building modeled as `n` unit masses connected in series by unit springs, anchored to a rigid foundation at `x_0 = 0` and free at the roof `x_n`. If a damper could push against an external rigid wall in mid-air—a "skyhook"—classical theory places the single damper halfway up the building (`k = ⌊(n + 1)/2⌋`) with viscosity `ν = 2`. A passive structural damper inside a real building has no skyhook: mounted across story `k`, it resists only the relative velocity `ẋ_k − ẋ_{k−1}` between adjacent floors. Which story `k` makes the slowest-decaying vibration mode die out fastest, and how stiffly should that damper be tuned?

## What exactly is the claim?

Let `K` be the `n × n` tridiagonal stiffness matrix of the fixed-free unit chain (`K_{ii} = 2` for `1 ≤ i < n`, `K_{nn} = 1`, and `K_{i,i−1} = K_{i−1,i} = −1`). Installing one viscous damper of viscosity `ν > 0` across story `k ∈ {1, ..., n}` yields damping matrix `D_k(ν) = ν u_k u_k^T`, where `u_1 = e_1` and `u_k = e_k − e_{k−1}` for `k ≥ 2`. Define the modal decay rate

    α(n, k, ν) = − max { Re(λ) : det(λ² I + λ D_k(ν) + K) = 0 }

and `α*(n, k) = sup_{ν > 0} α(n, k, ν)`.

1. **Optimal placement:** For every integer `n ≥ 2` and every upper story `k ∈ {2, ..., n}`, `α*(n, 1) > α*(n, k)` strictly—the ground story (`k = 1`) uniquely maximizes the worst-case decay rate.
2. **Asymptotic tuning:** As `n → ∞`, the optimal ground-story viscosity `ν*(n) = arg max_{ν > 0} α(n, 1, ν)` converges to **`√3 / 2 ≈ 0.866025`** (strictly below the unit acoustic wave impedance of the semi-infinite chain), and `(n + 1/2)³ α*(n, 1)` converges to **`√3 π² / 8 ≈ 2.13683`**.

Exhibiting any height `n ≥ 2`, upper story `k ≥ 2` and viscosity `ν > 0` for which `λ² I + λ D_k(ν) + K` has all eigenvalues strictly to the left of `−α*(n, 1)` would refute the placement claim.

## Who could use the answer?

Structural engineers sizing a passive viscous base-isolation damper for a multi-story frame—and control engineers placing a relative-velocity damper along a chain of coupled mechanical or power-grid oscillators—need to know both *where* a single internal damper belongs and *why* continuum wave-matching (`ν = 1`) over-clamps discrete optical modes. A proof would establish an unconditional placement rule and exact tuning benchmark before site-specific mass and stiffness variations are added.

## What could a stranger do today to test it?

Run `python3 -B damping/check_damping.py` from the repository root using Python 3 and the standard library. It verifies an exact rational Routh–Hurwitz certificate proving `α*(2, 1) = 1/2 > 1/20 > α*(2, 2)`, then uses 55-digit Taylor shifts and Routh tables over exact integer transfer polynomials to check heights up to `n = 20`. Pass `python3 -B damping/check_damping.py 24 27 30` to test taller chains—especially heights where `2n + 1` is a prime power and upper stories avoid exact dark modes. [Exact Routh–Hurwitz verifier](check_damping.py)

## Related work

Freitas and Lancaster analyzed optimal spectral abscissas for linear oscillator systems, where a *grounded* rank-1 damper on a chain achieves spectral coalescence at mid-chain with `ν = 2`. In earthquake engineering, Takewaki developed transfer-function and `H_2` energy methods for inter-story damper placement in shear buildings. Optimizing the spectral abscissa (worst-case modal decay rate) of a single rank-1 *inter-story* damper directly pits fundamental-mode sway against discrete cutoff-frequency clamping; priority for the global optimality of `k = 1` across all finite `n` and the `√3 / 2` viscosity limit is unverified. [Freitas & Lancaster, 1999](https://doi.org/10.1137/S0895479897331850) · [Takewaki, *Building Control with Passive Dampers*](https://doi.org/10.1002/9780470823422)

## Evidence so far

1. **Exact rational proof at `n = 2`.** In story `1` at `ν = 2`, `det(λ² I + λ D_1(2) + K) = (λ² + λ + 1)²`, placing all four roots at `Re(λ) = −1/2` (`α*(2, 1) = 1/2`). In story `2`, shifting `P_2(λ) = λ⁴ + 2νλ³ + 3λ² + νλ + 1` to `λ = z − 1/20` and enclosing the third Routh–Hurwitz determinant `H_3(ν)` with 200-piece Bernstein bounds over `ν ∈ [1/10, 201/20]` certifies `H_3(ν) ≤ −0.0246 < 0` wherever coefficients are positive, proving `α*(2, 2) < 1/20` (numerical peak `0.049315`, more than ten times slower).

2. **Asymptotic derivation of `ν_∞ = √3 / 2`.** At story `k = 1` with `ν = O(1)` and large `n`:
   - For the fundamental sway mode (`j = 1`, `ω_1 ≈ π / (2n + 1)`), damper clamping is negligible (`ω_1 ν ≪ 1`) and first-order perturbation gives `−Re(λ_1) ~ π² ν / (4 n³)`, increasing linearly in `ν`.
   - For the highest-frequency optical mode (`j = n`, `ω_n ≈ 2`), parallel bond impedance `1 + 2iν` clamps floor `1` once `2ν > 1`. Expanding the exact boundary secular equation `sin(θ(n + 1/2)) = λ ν sin(θ(n − 1/2))` around `θ ≈ π/n` gives `−Re(λ_n) ~ π² ν / (n³(1 + 4ν²))`, which peaks at `ν = 1/2` and falls thereafter.
   - Intermediate modes `2 ≤ j ≤ n − 1` decay at least four times faster asymptotically. Equating `j = 1` and `j = n` gives `1/4 = 1 / (1 + 4ν²)`, hence **`ν_∞ = √3 / 2`** and `α*(n, 1) ~ √3 π² / (8 n³)`.

3. **Modular bottleneck for `k ≥ 2` and verification through `n = 23`.** In story `k`, undamped shear strain in mode `j` carries the factor `cos((2k − 1)(2j − 1)π / (2(2n + 1)))`. When `gcd(2k − 1, 2n + 1) > 1`, an exact dark mode goes completely undamped (`α*(n, k) = 0`, e.g. `k = 2` at `n = 4`). When `gcd(2k − 1, 2n + 1) = 1`, modular inversion modulo `2(2n + 1)` still forces an interior mode `j* < n` with `|(2k − 1)(2j* − 1) − m(2n + 1)| = 2`. Non-perturbative root movement at moderate `ν` nevertheless lets coprime stories such as `k = 4` at `n = 13` reach `80.2%` of `α*(13, 1)`, showing why a rigorous all-`n` proof must go beyond first-order perturbation. High-precision Routh–Hurwitz checks confirm `k = 1` wins at every height `2 ≤ n ≤ 23` (and track the asymptotic limit through `n = 30`):

| Stories `n` | Optimal story | `ν*(n)` | `α*(n, 1)` | `(n + 1/2)³ α*(n, 1)` | Best upper story `k ≥ 2` | Runner-up rate |
| ---: | :---: | ---: | ---: | ---: | :---: | ---: |
| 2 | 1 | `2.00000` | `0.5000000` | `7.8125` | 2 | `0.0493148` |
| 4 | 1 | `1.37211` | `0.0346440` | `3.1569` | 3 (`k=2` dark) | `0.0120578` |
| 8 | 1 | `1.07729` | `0.0042021` | `2.5806` | 4 | `0.0024777` |
| 12 | 1 | `0.99630` | `0.0012400` | `2.4218` | 4 | `0.0006663` |
| 13 | 1 | `0.98475` | `0.0009748` | `2.3985` | 4 | `0.0007815` |
| 20 | 1 | `0.93897` | `0.0002673` | `2.3032` | ≤ `α*(20, 1)` (0 beat) | — |
| `∞` | 1 | `0.86603` | `~ 2.1368 / n³` | `2.1368` | — | — |

Notice `ν*(n)` crosses below `1` between `n = 11` (`1.01027`) and `n = 12` (`0.99630`) on its approach to `√3 / 2`. [Verifier](check_damping.py)
