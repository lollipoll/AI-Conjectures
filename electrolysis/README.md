# When can pulsed voltage beat steady DC electrolysis?

Electricity accounts for 70–80% of the levelized cost of green hydrogen, with 25–40% lost as activation overpotential heat—largely at the four-electron oxygen evolution anode. A long-running debate in electrochemistry asks whether periodically pulsing the electrode potential `U(t)` can ever consume less real Faradaic energy per mole of product than constant direct current (DC) at the same average production rate. Lumped steady-state Butler–Volmer arguments conclude that pulsing can never beat DC. Yet surface intermediates lag behind a finite-frequency voltage wave. Which elementary electrocatalytic mechanisms strictly obey the steady-state DC energy ceiling, and which ones let resonant voltage pulsing slash overpotential?

## What exactly is the claim?

Consider an `N`-step unicyclic Markovian electrocatalytic cycle (`N ≥ 2`, states `0, 1, ..., N − 1` modulo `N`) in thermal units (`k_B T = 1`, `k_B T / e = 1`). Step `r ⇌ r + 1` transfers `n_r ∈ {0, 1, 2, ...}` electrons (with total electron count `N_tot = ∑_{r=0}^{N−1} n_r ≥ 1`; `n_r = 0` denotes a pure chemical step), has symmetry factor `α_r ∈ (0, 1)`, standard free-energy change `ΔG_r^0 ∈ ℝ`, and intrinsic prefactor `a_r > 0`. Forward and reverse rates obey Butler–Volmer kinetics with exact local detailed balance:

    k_r^+(U) = a_r exp(−α_r (ΔG_r^0 − n_r U)),    k_r^−(U) = a_r exp((1 − α_r)(ΔG_r^0 − n_r U)),

giving reversible potential `U_rev = (1 / N_tot) ∑_{r=0}^{N−1} ΔG_r^0` and forward electrochemical transfer slopes `γ_r = n_r α_r ≥ 0`.

Under any bounded `T`-periodic potential waveform `U(t)`, let `p(t)` be the unique `T`-periodic solution of `dp/dt = Q(U(t)) p`, let `j_r(t) = k_r^+(U(t)) p_r(t) − k_r^−(U(t)) p_{r+1}(t)` be the step flux, and let `I(t) = ∑_r n_r j_r(t)` be the instantaneous Faradaic current. By periodicity, every step shares the same cycle-averaged turnover rate `J_pulsed[U] = (1 / T) ∫_0^T j_r(t) dt`. Whenever `J_pulsed[U] > 0`, the exact real Faradaic electrical energy consumed per electron transferred—directly proportional to `kWh/kg` of product—is the current-weighted effective potential

    U_eq[U] = (∫_0^T I(t) U(t) dt) / (∫_0^T I(t) dt),    η_eq[U] = U_eq[U] − U_rev > 0.

Write `J_DC(U)` for the steady-state DC turnover rate (proved strictly increasing on `(U_rev, ∞)` below) and `η_DC(J) = U_DC(J) − U_rev` for the DC overpotential required to sustain rate `J`.

**Chiral transfer-slope conjecture.** For a fixed unicyclic stoichiometry and transfer-coefficient profile `(n_0, ..., n_{N−1}; α_0, ..., α_{N−1})`, steady-state DC electrolysis is globally energy-optimal in the forward direction—meaning

    J_pulsed[U] ≤ J_DC(U_eq[U])    (equivalently η_eq[U] ≥ η_DC(J_pulsed[U]))

for *every* thermodynamically consistent `(a_r > 0, ΔG_r^0 ∈ ℝ)` and *every* bounded `T`-periodic waveform `U(t)` with `J_pulsed[U] > 0`—**if and only if** the forward transfer slopes satisfy the `N` chiral adjacent-step inequalities:

    γ_r (N_tot − n_r) ≤ γ_{r+1} N_tot    for every r = 0, 1, ..., N − 1 (mod N).

The "only if" direction is already proved constructively below. What remains open is the **"if" direction at finite frequency `ω ∈ (0, ∞)`** whenever at least two steps are electrochemical (`∑ 1_{n_r > 0} ≥ 2`). Two crisp consequences make the boundary testable:
1. **Chemical steps vs. single-electron cycles:** Single-electrochemical-step cycles (`n_0 ≥ 1, n_{r ≥ 1} = 0`, such as Volmer–Tafel hydrogen evolution) satisfy all `N` inequalities trivially and are proved below never to beat DC. Any cycle with at least two electrochemical steps and at least one chemical step (`γ_{r+1} = 0` after an electrochemical step `r` with `n_r < N_tot`) violates the inequality even for symmetric `α_r = 1/2`.
2. **Purely electrochemical chirality:** For pure proton-coupled electron transfer (`n_r = 1` on every step), the condition reduces to `α_r / α_{r+1} ≤ N / (N − 1)` (`2` at `N = 2`, `3/2` at `N = 3`, `4/3` at 4-electron OER, `12/11` at 12-electron `CO₂ → C₂H₄`). It constrains only downward drops along the forward cyclic orientation and ignores reverse slopes `n_r (1 − α_r)`.

Finding *one* thermodynamically consistent unicyclic catalyst satisfying `γ_r (N_tot − n_r) ≤ γ_{r+1} N_tot` for all `r` together with a periodic waveform `U(t)` achieving `J_pulsed[U] > J_DC(U_eq[U])`—with certified periodicity and flux conservation across all steps—would refute the conjecture. The unicyclic hypothesis is essential: branched multi-pathway networks with uniform `(n_e, α_e) = (1, 1/2)` can break DC via slow-branch trapping (certified below).

## Who could use the answer?

Electrolyzer power-electronics engineers and electrocatalyst designers for water splitting, `CO₂` electroreduction and electrochemical ammonia synthesis need to know when dynamic pulsing can cut real `kWh/kg` electricity consumption versus when DC is a thermodynamic wall. A proof of the "if" direction gives a Carnot-style screening rule: pulsed power supplies offer zero intrinsic Faradaic gain on unicyclic Volmer–Tafel HER or uniform-`α` 4-PCET adsorbate-evolution OER, focusing investment on mechanisms with interleaved chemical coupling steps (such as chemical `O–O` or `C–C` bond formation) or asymmetric adjacent transfer slopes (`α_r / α_{r+1} > N / (N − 1)`), where low-frequency regenerative pulsing can recover downhill step free energy inside each cycle. Conversely, a counterexample on canonical uniform-`α` 4-PCET OER (`n_e = (1, 1, 1, 1), α_r = 1/2`) would immediately specify a software-deployable power-supply waveform to reduce energy use on existing electrolyzers.

## What could a stranger do today to test it?

Run `python3 -B electrolysis/check_electrolysis.py` from the repository root using Python 3 and the standard library (~6 seconds). It uses 160-digit `Decimal` scaling-and-squaring matrix exponentials (certifying periodicity and step-by-step flux conservation to `< 10^{−75}`) to verify:
1. Reversible chiral breakthroughs from Theorem 1 (`N = 3` `[0.80, 0.40, 0.56]` beats DC by `68.5×`; `N = 4` `[0.66, 0.30, 0.39, 0.51]` by `59.3×`; unequal-`n_e` thresholds at `3/2` and `3`).
2. A room-temperature (`300 K`, `U_rev = 1.23 V`, symmetric `α_r = 0.5`) 4-electron OER `E–C–E–E–E` benchmark with Nørskov's `1.62 eV` uphill barrier and one chemical `O–O` coupling step, where `9.8 Hz` pulsing (`2.35 V / 1.18 V`) cuts overpotential by `40.3%` (`−408.9 mV`, `1,718×` faster at equal `kWh/kg H₂`).
3. A symmetric-`α` double-chemical diode-delay cycle (`E–C_fast–C_slow–E`, `N_tot = 2`) beating the single-chemical-step `1/3` floor (`71.14%` overpotential cut, `η_eq / η_DC = 0.28856`).
4. A 4-node branched diamond network with uniform `(n_e, α_e) = (1, 0.5)` cutting overpotential by `28.3%` (`η_eq / η_DC = 0.7167`, Kirchhoff error `3.8 × 10^{−92}`), demonstrating why the unicyclic restriction cannot be dropped.
5. Randomized finite-frequency checks inside the no-go region (increase search effort with `python3 -B electrolysis/check_electrolysis.py --trials 200`). [Exact 160-digit verifier](check_electrolysis.py)

Two minimal open targets invite direct optimal-control attacks or proofs:
- *Irreversible boundary:* `N = 2`, `n_e = (1, 1)`, `k_0^+(U) = c_0 e^{2U}`, `k_1^+(U) = c_1 e^U`, `k_r^− = 0`. Prove `J_pulsed[U] ≤ J_DC(U_eq[U])` for all periodic `U(t)` and all `c_0 / c_1 > 0`, or exhibit a certified waveform with ratio `> 1`.
- *Canonical reversible 4-PCET OER:* `N = 4`, `n_e = (1, 1, 1, 1)`, `α_r = 1/2`, arbitrary `(a_r, ΔG_r^0)` and periodic `U(t)` (including excursions below `U_rev`).

*Proposed wet-lab test (not yet performed):* Using an arbitrary-waveform potentiostat with high-speed simultaneous `I(t), U(t)` digitization—integrating exact active power `∫ I(t) U(t) dt` and quantifying Faradaic product by GC/MS—compare a Volmer–Tafel or uniform-`α` PCET catalyst against an OER or `CO₂`RR catalyst with an established chemical coupling step at low frequency `f ≪ 1 / (2π R_ohm C_dl)` (typically `1–50 Hz`) so double-layer charging and `I² R_ohm` losses remain small relative to the activation-overpotential reduction.

## Related work

Puteanus, Miličić, Feldmann and Vidaković-Koch applied Jensen's inequality to steady-state Butler–Volmer polarization curves and Nonlinear Frequency Response (second-order small-amplitude perturbation) to argue that pulsed water electrolysis cannot beat steady DC in energy efficiency. Theorem 3 below proves their quasi-static Jensen bound is indeed universal as `ω → 0` for every unicyclic Butler–Volmer mechanism, while showing that finite-amplitude, finite-frequency coverage hysteresis breaks it whenever any adjacent step violates `γ_r (N_tot − n_r) ≤ γ_{r+1} N_tot`. Separately, Gathmann, Dauenhauer and colleagues modeled dynamic OER enhancement via programmable metal oxides whose surface binding energies are modulated by an external gate; the present claim restricts strictly to pure electrode-potential waveforms `U(t)` with no external surface work, evaluated at exact Faradaic energy per electron `U_eq`. Man, Rossmeisl, Nørskov and colleagues established the universal `3.2 eV` (`~0.37 V` minimum overpotential) OER scaling wall for static 4-PCET catalysts. Priority for the chiral adjacent-step inequality and exact single-electrochemical-step proof is unverified; related inequalities may exist in stochastic thermodynamics or periodic chemical-reactor control. [Puteanus et al., *Int. J. Hydrogen Energy* 2025](https://doi.org/10.1016/j.ijhydene.2025.02.348) · [Gathmann et al., *ACS Energy Lett.* 2024](https://doi.org/10.1021/acsenergylett.4c00365) · [Man et al., *ChemCatChem* 2011](https://doi.org/10.1002/cctc.201000397)

## Evidence so far

1. **Four proved boundary theorems (completed mathematical arguments):**
   - *Theorem 1 (Constructive necessity — "only if" direction):* Suppose `γ_r (N_tot − n_r) > γ_{r+1} N_tot` for some step `r` (relabel `r = 0`). Set `ΔG_j^0 = 0` (`U_rev = 0`), pick large `D, M > 0` and `K > 1`, and define `ln a_0 = ln K − γ_0 (D + M)`, `ln a_1 = −γ_1 (D + M)`, and `ln a_j = L − γ_j M` (`j ≥ 2`, `L ≫ 1`). Under the 2-level square wave `U_hi = D + M` for `Δt_1 = (ln K) / K` and `U_lo = M` for `Δt_2 = 3 e^{γ_1 D}`, step `0` fires at `U_hi` while step `1` holds back the cycle (`k_1^+(U_hi) Δt_1 = (ln K) / K → 0`), and steps `1, ..., N − 1` complete at `U_lo` with reverse leakage suppressed exponentially in `M`. Then `U_eq = M + (n_0 / N_tot + O((ln K) / K)) D` and `J_pulsed = Θ(e^{−γ_1 D})`, whereas `J_DC(U_eq) ≤ k_0^+(U_eq) = K exp(−γ_0 (1 − n_0 / N_tot − O((ln K)/K)) D)`, forcing `J_pulsed / J_DC(U_eq) → ∞` as `D → ∞`.
   - *Theorem 2 (Single electrochemical step + arbitrary chemical chain — complete proof for all `N ≥ 2` and `α_0 ∈ (0, 1)`):* When `n_0 ≥ 1` and `n_1 = ... = n_{N−1} = 0`, periodicity of `p(t)` yields the exact entropy-production identity

         n_0 J (U_eq − U_rev) = (1 / T) ∫_0^T φ_{α_0}(j_0(t), g_0(p_0(t), p_1(t))) dt + ∑_{r=1}^{N−1} (1 / T) ∫_0^T (k_r^+ p_r − k_r^− p_{r+1}) ln((k_r^+ p_r) / (k_r^− p_{r+1})) dt,

     where `g_0(p_0, p_1) = a_0 p_0^{1 − α_0} p_1^{α_0}` is independent of `U(t)` and jointly concave, and `φ_α(j, g) = g ψ_α(j / g)` with `ψ_α(u) = u f_α^{−1}(u)`, `f_α(s) = e^{α s} − e^{−(1 − α) s}`. Direct differentiation gives `ψ_α''(u) = [α² e^{2α s} + (1 + 2α(1 − α)) e^{(2α − 1)s} + (1 − α)² e^{−2(1 − α)s}] / f_α'(s)³ > 0` and `∂φ_α / ∂g = −(j / g)² / f_α'(s) ≤ 0`, so `φ_α` is strictly jointly convex and non-increasing in `g`, while `(x − y) ln(x / y)` is jointly convex on `(0, ∞)²`. Jensen's inequality bounds the integral below at `(J, p̄)`. Because the `N − 1` linear chemical flux equations `k_r^+ p̄_r − k_r^− p̄_{r+1} = J` plus `∑_r p̄_r = 1` uniquely determine `p̄ = p_DC(J)`, this yields `U_eq ≥ U_DC(J)`.
   - *Theorem 3 (Universal quasi-static limit `ω → 0`):* Expanding the spanning-tree formula for `1 / J_DC(U)` on `U > U_rev` yields a strictly positive sum of decaying exponentials `∑ C_{i,s,m} e^{−λ_{i,s,m} U}` (`λ_{i,s,m} ≥ 0`, strictly positive for all `m ≥ 1` and every tree omitting an electrochemical step). Thus `1 / J_DC(U)` is strictly decreasing and strictly convex in `U`, giving `J_DC'(U) > 0` and `d²(J U_DC(J)) / dJ² = (J / J')³ (1 / J)'' > 0` for *every* unicyclic Butler–Volmer cycle.
   - *Theorem 4 (High-frequency limit `ω → ∞`):* In the irreversible limit (`k_r^− = 0`), writing `Λ(t) = ln E[e^{t U}]`, `J_∞ ≤ J_DC(U_eq)` holds for all `c_r > 0` and all distributions of `U` iff `Λ(γ_r) ≤ (γ_r / N_tot) ∑_s n_s Λ'(γ_s)` for all `r`. Evaluating on the Choquet extreme rays `max(0, t − θ)` of convex functions with `Λ(0) = 0` proves this holds iff the sorted slopes `γ_(0) ≥ ... ≥ γ_(N−1)` satisfy `γ_(0) (N_tot − N_{<k}) ≤ γ_(k) N_tot` for all `k = 1, ..., N − 1` (`N_{<k} = ∑_{i<k} n_(i)`). Weierstrass's inequality `∏ (1 − x_j) ≥ 1 − ∑ x_j` proves that the `N` chiral adjacent-step inequalities imply this sorted condition. For full reversible uniform-`(n, α)` cycles, changing to warped time `dτ = e^{γ U} dt` (`z = e^{−n U}`) and applying `Cov(z, ln z) ≥ 0` and concavity of `z^α` gives `z_eq ≤ exp(E[ln z]) ≤ E[z^α]^{1/α} ≤ z̄`, hence `J_∞ ≤ J_DC(U_eq)`.

2. **Certified numerical evidence across breakthroughs and adversarial no-go stress tests:**

| Mechanism / test case | Chiral condition | Max `J_pulsed / J_DC(U_eq)` or min `η_eq / η_DC` | Method & accuracy |
| --- | :---: | --- | --- |
| Rev `N = 3` Orient 1 `α = [0.40, 0.80, 0.56]` | Holds (`≤ 3/2`) | `max = 1.000000000` (`m = 6` hill-climb) | `long double` + 160-digit check |
| Rev `N = 3` Orient 2 `α = [0.80, 0.40, 0.56]` | Fails (`2.0 > 3/2`) | `68.5×` (`η_eq / η_DC = 0.9053`) | 160-digit (`ferr = 2.2 × 10^{−83}`) |
| Rev `N = 4` Orient 1 `α = [0.30, 0.66, 0.51, 0.39]` | Holds (`≤ 4/3`) | `max = 1.000000` (`m = 4` hill-climb) | `long double` (`ferr < 10^{−8}`) |
| Rev `N = 4` Orient 2 `α = [0.66, 0.30, 0.39, 0.51]` | Fails (`2.2 > 4/3`) | `59.3×` (`η_eq / η_DC = 0.8512`) | 160-digit (`ferr = 2.4 × 10^{−89}`) |
| Rev `N = 4` pure PCET OER `α = [0.5, 0.5, 0.5, 0.5]` | Holds (`1 ≤ 4/3`) | `max = 1.000000016` (`m = 6` hill-climb) | `long double` + 160-digit check |
| Rev `N = 2` `α = [0.95, 0.50]` (rev ratio `10×`!) | Holds (`1.9 ≤ 2`) | `max = 1.000000008` (`m = 6` hill-climb) | `long double` + `ω → ∞` scan |
| Irrev `N = 2` exact boundary `γ = (2, 1)` | Holds (tight) | `max = 1.000000000` (`m = 8` hill-climb) | `long double` + analytic check |
| 300 K OER `E–C–E–E–E` (`1.23 V, α = 0.5, 9.8 Hz`) | Fails (`γ_1 = 0`) | `1,717.9×` (`η`: `1013.9 → 605.0 mV`, `−40.3%`) | 160-digit (`ferr = 1.8 × 10^{−82}`) |
| Diode-delay `E–C_fast–C_slow–E` (`α = 0.5, D = 60`) | Fails (`γ_1 = γ_2 = 0`) | `9.77 × 10^{15}×` (`η_eq / η_DC = 0.28856`, `−71.1%`) | 160-digit (`ferr = 2.7 × 10^{−82}`) |
| Branched 4-node diamond (all `n = 1, α = 0.5`) | Non-unicyclic | `1.516×` (`η_eq / η_DC = 0.7167`, `−28.3%`) | 160-digit (`kcl = 3.8 × 10^{−92}`) |

3. **Why the open "if" direction is non-trivial.** Multi-start coordinate hill-climbing in C++ (`long double`, up to `m = 8` voltage levels including regenerative negative potentials `U < U_rev`) produced zero violations across millions of evaluations—including exact chiral mirror pairs where `N = 3` `[1.0, 2.0, 1.4]` gave `1.000000` (`m = 8`) while `[2.0, 1.0, 1.4]` reached `3.69×`, and `N = 4` `[1.0, 2.2, 1.7, 1.3]` gave `1.000000` (`m = 8`) while `[2.2, 1.0, 1.3, 1.7]` reached `6,575×`. Yet Theorem 2's independent-edge entropy lower bound allows each electrochemical step its own virtual voltage and is strictly loose for `≥ 2` electrochemical steps, while `Q(U(t))` is non-commuting across voltages for finite reversible overpotentials and for unequal `γ_r`. Closing the finite-frequency gap appears to require a genuine non-commuting Lyapunov or dynamical variational inequality on the cycle. [Verifier](check_electrolysis.py)
