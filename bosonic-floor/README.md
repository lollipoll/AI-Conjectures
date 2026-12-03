# Can a single bosonic mode beat the hexagonal GKP error floor?

Superconducting microwave cavities, trapped-ion motional modes, and optical resonators encode a logical qubit inside a single quantum harmonic oscillator whose Hilbert space `L²(ℝ)` is infinite-dimensional. When Gaussian phase-space displacement noise `σ` drops below `1 / √(2e) ≈ 0.428882`, the multi-mode quantum capacity of the channel exceeds **one full logical qubit per mode**. Across many modes, arbitrarily low logical error is therefore achievable at rate 1. Yet every single-mode bosonic code known—cat codes, binomial codes, rotation-symmetric codes, and finite-energy Gottesman–Kitaev–Preskill (GKP) grids—appears trapped behind the error floor of the ideal hexagonal (`A₂`) GKP lattice. Is that floor an absolute law of quantum mechanics for a single mode regardless of photon number or non-Gaussian structure, or can an exotic single-mode encoding break through it?

## What exactly is the claim?

Work in a single bosonic mode `H = L²(ℝ)` with canonical quadratures `[q, p] = i`, annihilation operator `a = (q + i p) / √2` (`[a, a†] = 1`), and Weyl displacement operators `D(z) = exp(z a† − z* a)` for `z = (u + i v) / √2 ∈ ℂ`, which satisfy `D(z₁) D(z₂) = exp(z₁ z₂* − z₁* z₂) D(z₂) D(z₁)`. For `σ > 0`, the **isotropic Gaussian random displacement channel** is

    G_σ(ρ) = (1 / (π σ²)) ∫_ℂ exp(−|z|² / σ²) D(z) ρ D(z)† d²z,

which adds `σ²` mean photons to the vacuum (quadrature variance `σ²` per quadrature). By exact Gaussian channel factorization, `G_σ` is linked to the pure photon-loss channel `N_γ` (loss fraction `γ ∈ (0, 1)`) via quantum-limited phase-insensitive amplification `A_g`: `A_{1/(1−γ)} ∘ N_γ = G_{√(γ/(1−γ))}` and `N_γ ∘ A_{1/(1−γ)} = G_{√γ}`. Its multi-mode quantum capacity satisfies `Q(G_σ) ≥ max(0, log₂(1 / (e σ²)))`, exceeding 1 qubit per mode for all `0 < σ < 1 / √(2e) ≈ 0.428882`, while `G_σ` becomes entanglement-breaking at `σ ≥ 1`.

Let `C ⊂ L²(ℝ)` be **any** two-dimensional subspace (arbitrary non-Gaussian wavefunctions, unbounded mean photon number), with orthogonal projector `P` and traceless Hermitian logical Pauli basis `{σ_X, σ_Y, σ_Z}` supported on `C` (`Tr(σ_b σ_c) = 2 δ_{bc}`). Send half of a maximally entangled state `|Φ⁺⟩_{RA} ∈ ℂ² ⊗ C` through a Stinespring dilation of `G_σ`, yielding output-reference state `ρ_{RB}` and complementary environment-reference state `ρ_{RE}` (with marginal `ρ_E = Tr_R(ρ_{RE})`). Define two intrinsic measures of uncorrectable logical error:

1. **Rényi-2 environment decoupling ratio:**

       R(C; σ) := 2 Tr(ρ_{RE}²) / Tr(ρ_E²) − 1 ≥ 0,

   which vanishes if and only if the environment learns zero information about the logical qubit (`ρ_{RE} = (I₂ / 2) ⊗ ρ_E`, perfect Knill–Laflamme recoverability).
2. **Optimal entanglement infidelity** over all two-dimensional single-mode codes `C ⊂ L²(ℝ)` and all completely positive trace-preserving (CPTP) recovery maps `R`:

       ε₁*(σ) := inf_{C, R} (1 − F_e(R ∘ G_σ, C)),    F_e(M, C) = ⟨Φ⁺| (id_R ⊗ M)(|Φ⁺⟩⟨Φ⁺|) |Φ⁺⟩.

Define the scaled hexagonal (`A₂`) symplectic dual and stabilizer lattices in `ℂ`:

    Λ_{A₂}^⊥ = √(π / √3) (ℤ + e^{iπ/3} ℤ)    (covolume π / 2),
    Λ_{A₂}   = 2 Λ_{A₂}^⊥                     (covolume 2π).

Ideal hexagonal GKP attains the theta-function decoupling ratio and low-noise Voronoi exponent

    R_{A₂}(σ) = (∑_{μ ∈ Λ_{A₂}^⊥ ∖ Λ_{A₂}} exp(−|μ|² / (2σ²))) / (∑_{λ ∈ Λ_{A₂}} exp(−|λ|² / (2σ²)))
              ~ 6 exp(−π / (2√3 σ²))    (σ → 0⁺),

and optimal entanglement infidelity `1 − F_{A₂}(σ)` with `lim_{σ → 0⁺} σ² ln(1 / (1 − F_{A₂}(σ))) = π / (4√3) ≈ 0.453450` (compared to `π / 8 ≈ 0.392699` for the square `ℤ²` GKP lattice).

**Conjecture (Hexagonal bosonic error floor).** For the single-mode Gaussian displacement channel `G_σ`:

1. **Universal Rényi-2 decoupling optimality.** For every two-dimensional subspace `C ⊂ L²(ℝ)` and every `σ ∈ (0, 1 / √2)`,

       R(C; σ) ≥ R_{A₂}(σ).

2. **Universal single-mode infidelity floor and optimal exponent.** For every `σ > 0`, `ε₁*(σ) > 0`—even throughout the above-unit-capacity regime `0 < σ < 1 / √(2e)` where `Q(G_σ) > 1`—and

       lim_{σ → 0⁺} σ² ln(1 / ε₁*(σ)) = π / (4√3).

**What would count against the claim.**
- Exhibiting *one* finite-dimensional subspace `C ⊂ H_N` at *one* noise level `σ ∈ (0, 1 / √2)` with `R(C; σ) < R_{A₂}(σ)` immediately refutes Part 1. (By Theorem 2 below, `R(C; σ)` for any code in `H_N` is computable to exact machine precision with zero Fock truncation error.)
- Exhibiting a sequence of single-mode codes `(C_k)` and recoveries `(R_k)` achieving `1 − F_e(R_k ∘ G_σ, C_k) → 0` at some `σ > 0`, or achieving `limsup_{σ → 0⁺} σ² ln(1 / ε₁*(σ)) > π / (4√3)`, refutes Part 2.

**Important scope boundary (high-noise crossover).** Part 2 intentionally states the low-noise exponent rather than claiming `F_e*(C, G_σ) ≤ F_{A₂}(σ)` across all `σ < 1 / √2`. As verified below (Theorem 4), the elementary two-level Fock code `{|0⟩, |2⟩}` strictly *beats* ideal hexagonal GKP in optimal entanglement fidelity for `σ ≥ 0.695` (`0.644023 > 0.643471`), and an optimized code in `H₈` already beats ideal `A₂` GKP at `σ = 0.680` (`0.65994 > 0.65942`), even though `A₂` remains optimal among all 2D lattices up to `σ ≈ 0.80`. In contrast, Part 1 has **no** high-noise crossover: at `σ = 1 / √2`, `R(C; 1 / √2) = 1 = R_{A₂}(1 / √2)` identically for *every* code, and exact rational certificates already prove `R(C; σ) > 0.99956 R_{A₂}(σ)` deep inside the `Q > 1` regime.

*Multi-mode companion.* The same Fourier involution (Theorem 1) extends verbatim to `M` modes encoding `D = 2^M` logical dimensions (rate 1 qubit/mode). For `M = 4, D = 16`, the `E₈` GKP lattice (`Λ_{E₈}^⊥ = √(π/2) E₈`, `Λ_{E₈} = √(2π) E₈`) raises the Voronoi error exponent by `√3 ≈ 1.73×` to `π / 4 ≈ 0.785398`, and for `M = 12, D = 4096` the Leech lattice `Λ₂₄` raises it to `π / 2 ≈ 1.570796`. Section 1 of the bundled verifier already certifies `R(C; 1/2) ≥ 0.993067 R_{E₈}(1/2)` for every 4-mode, 4-qubit bosonic code.

## Who could use the answer?

**Bosonic quantum-hardware architects** (groups building superconducting-cavity, trapped-ion, and photonic bosonic qubits) face a concrete multi-year engineering decision: whether to spend microwave control bandwidth, Kerr/SNAP/ECD gate depth, and photon budget searching for non-lattice single-mode encodings that outperform hexagonal GKP, or to accept `π / (4√3)` as an unbreakable single-mode ceiling and invest directly in multi-mode bosonic entanglement (`M = 4` `E₈` lattices, where even at `σ = 1/2` the decoupling ratio drops by `43.6%` relative to four uncoupled `A₂` modes) or outer qLDPC concatenation. Because `G_{√(γ/(1−γ))} = A_{1/(1−γ)} ∘ N_γ`, any single-mode code breaking Part 2 under `G_σ` also yields a concrete, immediately implementable encoding for pure photon loss `N_γ` (since `A` is just a physical pre-recovery amplifier). Conversely, a proof of Parts 1 and 2 establishes the exact hardware-independent error floor of a single oscillator, analogous to the Shannon–Hartley and finite-blocklength sphere-packing walls in classical communications.

**Quantum information theorists and harmonic analysts** gain two concrete structural targets. Proving Part 1 analytically for all `σ ∈ (0, 1 / √2)` is a **two-component quantum counterpart of the famously open two-dimensional Cohn–Kumar universal optimality of `A₂`**, while its `M = 4` (`E₈`) and `M = 12` (`Λ₂₄`) siblings formulate a new two-component Fourier interpolation problem directly adjacent to Cohn–Kumar–Miller–Radchenko–Viazovska (2022). Bridging Part 1 to Part 2 requires a new decoupling-to-fidelity inequality that rules out non-covariant bimodal environment spectra (explained under *Evidence so far*), which would also unlock sharp finite-blocklength converses for infinite-dimensional quantum channels.

## What could a stranger do today to test it?

From the repository root, run the zero-dependency Python 3 verifier (~5 seconds):

```sh
python3 -B bosonic-floor/check_bosonic.py
```

Add `--trials 200` to test more Haar-random complex codes in `H₁₂`. The script uses only the Python 3 standard library (`fractions`, `math`, `cmath`, `random`) and performs three checks: [Exact verifier](check_bosonic.py)

1. **Zero-gap exact rational Sturm + interval proofs (Theorem 3).** Using exact `Fraction` and integer arithmetic (no floating-point approximations in the proof steps), it checks six degree-11 single-mode (`M = 1, D = 2`) Laguerre certificates at `a = 1 / (2σ²) ∈ {3/2, 2, 11/4, 3, 4, 5}`—covering both `a = 2` (where the elementary bound `2/a − 1` vanishes) and `a ∈ {11/4, 3, 4, 5}` (where `Q(G_σ) > 1` qubit/mode)—plus one degree-21 four-mode (`M = 4, D = 16`) `E₈` certificate at `a = 2`. For each certificate it verifies square-freeness and exact Sturm root count `0` on `[u₀, ∞)` for both `P_F(u) < 0` and `P_G(u) − c_cert · E_hi(u₀) > 0`, and certifies `P_F(u) < exp(−β u)` and `P_G(u) > c_cert · exp(−β u)` across `[0, u₀]` by exact rational linear-interpolation plus second-derivative adaptive bisection. All seven must print `PASS`.
2. **Exact self-dual identity and Fock-space code checks (Theorem 2).** Evaluates `R(C; σ) = ∑_b Tr(σ_b G_τ(σ_b)) / Tr(P G_τ(P))` (`τ = 1 / (√2 σ)`) with zero Fock truncation error on `{|0⟩, |1⟩}`, `{|0⟩, |2⟩}`, the kitten binomial code, a 3-fold rotation code, finite-energy hexagonal GKP (`Δ = 0.45` in `H₁₂` and `Δ = 0.30` in `H₂₈`), and Haar-random complex codes. Checks `|R(C; 1 / √2) − 1| < 10⁻¹³` and confirms every tested code obeys `R(C; σ) > R_{A₂}(σ)`.
3. **Ideal GKP fidelity and certified high-noise crossover (Theorem 4).** Evaluates ideal `F_{A₂}(σ)` and `F_{ℤ²}(σ)` alongside exact optimal-recovery SDP lower and certified dual upper bounds for `{|0⟩, |2⟩}`, confirming that `{|0⟩, |2⟩}` beats ideal `A₂` GKP at `σ = 0.695` (`0.644023 > 0.643471`) and `σ = 1 / √2` (`0.636567 > 0.630839`), while sitting far below `A₂` at `σ = 1 / √(2e)` (`0.823970` vs `0.932236`).

**Open attacks a stranger can launch next:**
- *Adversarial search for Part 1:* Because `R(C; σ)` is a smooth Rayleigh-like quotient on the complex Grassmannian `Gr(2, ℂ^N)` with zero output-truncation error, run Riemannian/L-BFGS optimization at `N = 20–40` for `a ∈ [1.5, 5]` to search for any non-lattice code beating `R_{A₂}(σ)`.
- *Exact magic functions:* Determine whether the `M = 4, D = 16` (`E₈`) and `M = 12, D = 4096` (`Λ₂₄`) two-component Cohn–Elkies problems admit closed-form modular-form magic functions via the Radchenko–Viazovska / CKMRV Fourier interpolation basis, and use their structure to attack `M = 1, D = 2` (`A₂`).
- *Exact fidelity crossover & non-covariant gap:* Narrow the critical noise `σ_c ∈ (0.65, 0.68]` where non-lattice codes first beat `F_{A₂}(σ)`, and investigate whether a single-mode code can exploit a bimodal environment spectrum `ρ_E` to violate Part 2 without violating Part 1.

## Related work

Gottesman, Kitaev, and Preskill introduced grid states on phase-space lattices (`ℤ²` and `A₂`) and identified the hexagonal lattice as optimal among 2D lattices for isotropic displacement errors. Albert and colleagues numerically benchmarked single-mode cat, binomial, and finite-energy GKP codes under photon loss and observed hexagonal GKP outperforming other known codes at low loss. Noh, Albert, and Jiang proved `Q(G_σ) ≥ max(0, log₂(1 / (e σ²)))` and studied achievable rates of GKP codes. Conrad, Eisert, and Arzani developed the symplectic lattice theory of multi-mode GKP codes including `A₂`, `D₄`, `E₈`, and `Λ₂₄`, restricted to stabilizer lattice codes. Barnum and Knill proved that Petz/transpose recovery achieves `F_e^{Petz} ≤ F_e* ≤ √(F_e^{Petz})`. In classical sphere packing and energy minimization, Cohn and Kumar conjectured universal optimality of `A₂`, `E₈`, and `Λ₂₄`, and Cohn, Kumar, Miller, Radchenko, and Viazovska proved it for `E₈` and `Λ₂₄` via Fourier interpolation—leaving 2D `A₂` open. I found no prior publication stating the exact two-component quantum bosonic Fourier involution `∫ F f_− = ∫ (D F̂ − F) f_+`, the universal single-mode decoupling conjecture `R(C; σ) ≥ R_{A₂}(σ)`, or a proof of `ε₁*(σ) > 0` with exponent `π / (4√3)` over all non-Gaussian codes in `L²(ℝ)`. Priority remains uncertain; related phase-space uncertainty bounds may exist in continuous-variable quantum information or symplectic harmonic analysis. [Gottesman, Kitaev & Preskill, *Phys. Rev. A* 2001](https://doi.org/10.1103/PhysRevA.64.012310) · [Albert et al., *Phys. Rev. A* 2018](https://doi.org/10.1103/PhysRevA.97.032346) · [Noh, Albert & Jiang, *IEEE Trans. Inf. Theory* 2019](https://doi.org/10.1109/TIT.2018.2873764) · [Conrad, Eisert & Arzani, *Quantum* 2022](https://doi.org/10.22331/q-2022-02-10-648) · [Barnum & Knill, *J. Math. Phys.* 2002](https://doi.org/10.1063/1.1459754) · [Cohn & Kumar, *J. Amer. Math. Soc.* 2007](https://doi.org/10.1090/S0894-0347-06-00546-7) · [Cohn et al., *Ann. of Math.* 2022](https://doi.org/10.4007/annals.2022.196.3.3)

## Evidence so far

### 1. Proved exact theorems (completed mathematical arguments)

**Theorem 1 (Quantum Bosonic Fourier Involution — all `M ≥ 1`, all `D ≥ 2`).** For any `D`-dimensional subspace `C ⊂ L²(ℝ^M)` with projector `P` and traceless Hermitian operator basis `{σ_b}_{b=1}^{D²−1}` satisfying `Tr(σ_b σ_c) = D δ_{bc}`, define the non-negative even phase-space characteristic squares

    f_+(z) := |Tr(P D(z))|² ≥ 0,    f_−(z) := ∑_{b=1}^{D²−1} |Tr(σ_b D(z))|² ≥ 0.

With the symplectic Fourier transform `ĝ(z) := π^{−M} ∫_{ℂ^M} exp(⟨ζ, z⟩ − ⟨z, ζ⟩) g(ζ) d^{2M}ζ`,

    f̂_+ = (1 / D) (f_+ + f_−),    f̂_− = ((D² − 1) / D) f_+ − (1 / D) f_−.

Consequently, for every even real Schwartz test function `F : ℂ^M → ℝ`,

    ∫_{ℂ^M} F(z) f_−(z) d^{2M}z = ∫_{ℂ^M} (D F̂(z) − F(z)) f_+(z) d^{2M}z.

*Proof.* By Weyl–Heisenberg Parseval completeness on `L²(ℝ^M)`, `Tr(A B†) = π^{−M} ∫ Tr(A D(z)†) (Tr(B D(z)†))* d^{2M}z`. Setting `A = P` and `B = D(ζ) P D(ζ)†`, the Weyl commutation relation `D(−ζ) D(−z) D(ζ) = exp(⟨ζ, z⟩ − ⟨z, ζ⟩) D(−z)` gives `Tr(P D(ζ) P D(ζ)†) = π^{−M} ∫ exp(⟨z, ζ⟩ − ⟨ζ, z⟩) |Tr(P D(z))|² d^{2M}z = f̂_+(ζ)`. Expanding the operator `P D(ζ) P` on `C` in the orthogonal basis `{P, σ_1, ..., σ_{D²−1}}` gives `Tr(P D(ζ) P D(ζ)†) = (1 / D) (|Tr(P D(ζ))|² + ∑_b |Tr(σ_b D(ζ))|²) = (1 / D)(f_+(ζ) + f_−(ζ))`. Since `g ↦ ĝ` is an involution on even functions (`f_+(-z) = f_+(z)` because `P = P†`), `f̂_− = D f_+ − f̂_+`, and integrating against `F` using Parseval yields `∫ F f_− = ∫ (D F̂ − F) f_+`. ∎

**Theorem 2 (Exact Rényi-2 Decoupling Identity, Self-Dual Crossover, and Elementary Bound).** Sending half of `|Φ⁺⟩_{RA} ∈ ℂ^D ⊗ C` through `G_σ^{⊗M}` with `a := 1 / (2σ²)` and dual noise `τ := √a = 1 / (√2 σ)` gives

    R(C; σ) := D Tr(ρ_{RE}²) / Tr(ρ_E²) − 1
             = (∫ exp(−a |z|²) f_−(z) d^{2M}z) / (∫ exp(−a |z|²) f_+(z) d^{2M}z)
             = (∑_{b=1}^{D²−1} Tr(σ_b G_τ^{⊗M}(σ_b))) / Tr(P G_τ^{⊗M}(P)).

In particular:
1. At `σ = 1 / √2` (`a = 1`, where `G_1` is heterodyne measure-and-prepare), `F(z) = exp(−|z|²)` is self-dual (`F̂ = F`), so Theorem 1 forces `R(C; 1 / √2) = D − 1` **identically** for every `D`-dimensional code `C ⊂ L²(ℝ^M)` (`R ≡ 1` for `D = 2`).
2. For `1 < a < D^{1/M}`, taking `F(z) = exp(−a |z|²)` (`F̂(z) = a^{−M} exp(−|z|² / a) ≥ a^{−M} exp(−a |z|²)`) proves analytically `R(C; σ) ≥ D a^{−M} − 1 > 0` (`R(C; σ) ≥ 4σ² − 1` for `M = 1, D = 2` on `1/2 < σ < 1/√2`).

*Proof.* With Stinespring dilation `V |ψ⟩ = ∫ √(p_σ(z)) (D(z) |ψ⟩)_B ⊗ |z⟩_E d^{2M}z`, tracing out `B` and integrating over `ζ = z − w ~ CN(0, 2σ² I_M)` gives `Tr(ρ_{RE}²) = D^{−2} ∫ p_{√2 σ}(ζ) Tr(P D(ζ) P D(ζ)†) d^{2M}ζ` and `Tr(ρ_E²) = D^{−2} ∫ p_{√2 σ}(ζ) f_+(ζ) d^{2M}ζ`. Substituting `Tr(P D(ζ) P D(ζ)†) = (f_+ + f_−) / D` yields the first equality. For the dual-channel form, Parseval with `exp(−|z|² / τ²)̂(w) = τ^{2M} exp(−τ² |w|²)` gives `Tr(A G_τ^{⊗M}(A)) = π^{−M} ∫ exp(−τ² |w|²) |Tr(A D(w))|² d^{2M}w`; setting `τ² = a` yields the second equality. ∎

**Theorem 3 (Quantum Cohn–Elkies Linear Programming Lower Bound).** Let `a = 1 / (2σ²) > 1` and `c > 0`. If an even real Schwartz function `F : ℂ^M → ℝ` satisfies

    F(z) ≤ exp(−a |z|²)    and    D F̂(z) − F(z) ≥ c exp(−a |z|²)    for all z ∈ ℂ^M,

then `R(C; σ) ≥ c` for **every** `D`-dimensional subspace `C ⊂ L²(ℝ^M)`.

*Proof.* Since `f_+(z), f_−(z) ≥ 0`, Theorem 1 immediately gives `∫ exp(−a |z|²) f_− ≥ ∫ F f_− = ∫ (D F̂ − F) f_+ ≥ c ∫ exp(−a |z|²) f_+`. ∎

The radial Laguerre eigenfunctions `ψ_k^{(M)}(r) = L_k^{(M−1)}(2r²) exp(−r²)` satisfy `ψ̂_k^{(M)} = (−1)^k ψ_k^{(M)}` (verified directly via the Laguerre generating function `(1 − t)^{−M} exp(−(1+t)/(1−t) r²)`). Taking `F(r) = ∑_{k=0}^{K−1} x_k ψ_k^{(M)}(r) = P_F(u) exp(−u/2)` (`u = 2r²`, even `K`, `x_{K−1} > 0`) turns the inequalities of Theorem 3 into `P_F(u) ≤ exp(−β u)` and `P_G(u) ≥ c exp(−β u)` on `[0, ∞)` where `β = (a − 1) / 2 > 0` and `P_G(u) = ∑_{k=0}^{K−1} s_k x_k L_k^{(M−1)}(u)` (`s_k = D − 1` for even `k`, `−(D + 1)` for odd `k`).

### 2. Zero-gap rational Sturm + interval certificates (completed computer-assisted proofs)

Every row below is proved in `bosonic-floor/check_bosonic.py` using exact `Fraction` / integer arithmetic: exact square-free Sturm root count `0` on `[u₀, ∞)` for both `P_F(u) < 0` and `P_G(u) − c_cert · E_hi(u₀) > 0`, plus exact rational linear-interpolation + second-derivative adaptive bisection on `[0, u₀]`.

| Modes & lattice | `a = 1/(2σ²)` | `σ` | `Q_lb` (qubits/mode) | Certified `c_cert` | Exact lattice `R_Λ(a)` | `c_cert / R_Λ` | Sturm `[u₀, ∞)` | Exact intervals |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M = 1, D = 2` (`A₂`) | `3/2` | `0.577350` | `0.1423` | `3.96537924 × 10⁻¹` | `3.96639282 × 10⁻¹` | `0.999744` | `u₀ = 18`: `0, 0` | `34 + 29` |
| `M = 1, D = 2` (`A₂`) | `2` | `0.500000` | `0.5573` | `1.59547420 × 10⁻¹` | `1.59591794 × 10⁻¹` | `0.999722` | `u₀ = 18`: `0, 0` | `37 + 32` |
| `M = 1, D = 2` (`A₂`) | `11/4` | `0.426401` | `1.0167` | `4.09067716 × 10⁻²` | `4.09197565 × 10⁻²` | `0.999683` | `u₀ = 18`: `0, 0` | `42 + 32` |
| `M = 1, D = 2` (`A₂`) | `3` | `0.408248` | `1.1423` | `2.59924112 × 10⁻²` | `2.60010113 × 10⁻²` | `0.999669` | `u₀ = 18`: `0, 0` | `42 + 32` |
| `M = 1, D = 2` (`A₂`) | `4` | `0.353553` | `1.5573` | `4.23732903 × 10⁻³` | `4.23895930 × 10⁻³` | `0.999615` | `u₀ = 18`: `0, 0` | `47 + 35` |
| `M = 1, D = 2` (`A₂`) | `5` | `0.316228` | `1.8792` | `6.90789324 × 10⁻⁴` | `6.91092182 × 10⁻⁴` | `0.999562` | `u₀ = 18`: `0, 0` | `47 + 35` |
| `M = 4, D = 16` (`E₈`) | `2` | `0.500000` | `0.5573` | `4.52602943 × 10⁻¹` | `4.55762888 × 10⁻¹` | `0.993067` | `u₀ = 26`: `0, 0` | `33 + 36` |

At `a = 2`, the elementary Gaussian bound `D a^{−M} − 1` equals `0` for both `A₂` and `E₈`; the certificates above prove `R(C; σ) > 0.99956 R_{A₂}(σ)` for all single-mode codes even when `Q(G_σ) > 1.87` qubits/mode (`a = 5`), and `R(C; 1/2) > 0.9930 R_{E₈}(1/2)` for all 4-mode, 4-qubit codes. Higher-degree uncertified floating-point LPs (`K = 16` for `A₂`, `K = 30` for `E₈`) converge to `0.999997 R_{A₂}` and `0.999946 R_{E₈}` while spontaneously recovering the exact `A₂` and `E₈` shell radii and kissing numbers (`6, 6, 12` for `A₂`; `240, 2160` for `E₈`). By contrast, the 2-mode `D₄` lattice (`M = 2, D = 4`) is *not* sharp under the LP (`ratio = 0.9322` at `a = 3`), mirroring classical universal optimality where `A₂`, `E₈`, and `Λ₂₄` are distinguished.

### 3. Entanglement-fidelity crossover and why Part 2 does not follow trivially from Part 1

**Theorem 4 (High-noise non-lattice crossover — verified numerically and by primal-dual SDP).** Although `A₂` uniquely maximizes ideal lattice GKP fidelity across `SL(2, ℤ)` for `σ ∈ [0.30, 0.80]` (stretched lattices beat `A₂` by `σ = 0.90`), finite-energy non-lattice codes beat ideal `A₂` GKP strictly *below* `σ = 1 / √2`:
- At `σ = 0.695`, the parity Fock code `{|0⟩, |2⟩}` achieves exact optimal-recovery fidelity `F_e* = 0.644023` (matching SDP primal lower bound and certified dual upper bound to 7 digits), strictly above ideal hexagonal GKP `F_{A₂}(0.695) = 0.643471`. At `σ = 1 / √2`, `{|0⟩, |2⟩}` achieves `0.636567` vs `F_{A₂} = 0.630839`.
- Adversarial complex Fock optimization in `H₈` crosses above `F_{A₂}` by `σ = 0.680` (`0.65994 > 0.65942`).
- Below `σ = 0.65`—and especially throughout `Q(G_σ) ≥ 1` (`σ ≤ 0.428882`)—all tested finite-energy codes remain far below `F_{A₂}(σ)`: at `σ = 0.428882`, ideal `F_{A₂} = 0.932236` vs ideal square `F_{ℤ²} = 0.924084`, `{|0⟩, |2⟩}` `0.823970`, and best complex optimization in `H₁₂` `0.875459` (gap `−0.0568`).

**The decoupling-to-fidelity obstruction.** For any *covariant* code (such as all GKP lattice codes), the environment marginal `ρ_E` has a flat spectrum on its syndrome torus, so `R(C; σ)` controls `‖ρ_{RE} − (I₂/2) ⊗ ρ_E‖₁` and hence `1 − F_e*` directly. For an *arbitrary* non-covariant single-mode code `C ⊂ L²(ℝ)`, however, a bimodal environment spectrum `ρ_E = ε |0⟩⟨0| + ((1 − ε) / L) ∑_{j=1}^L |j⟩⟨j|` where only the weight-`ε` branch leaks logical information can simultaneously have `R(C; σ) = Θ(1)` (when `L ≫ 1 / ε²`) while `1 − F_e* = O(ε) → 0`! Ruling out such bimodal phase-space leakage under the Heisenberg–Weyl geometry of `G_σ` is the exact mathematical gap separating our certified lower bounds on `R(C; σ)` (Part 1) from a proof of the universal infidelity floor and `π / (4√3)` exponent (Part 2).
