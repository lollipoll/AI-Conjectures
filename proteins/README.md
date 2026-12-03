# How few mutants determine a folding-binding protein?

A protein engineering lab wants to predict how combinations of `n` mutations affect ligand binding without synthesizing all `2^n` variants. Because a protein must fold before it can bind, mutations that act additively on folding free energy and binding free energy combine nonlinearly in the measured bound fraction. Standard pairwise deep mutational scanning measures the wild-type sequence, all `n` single mutants and all `n(n − 1)/2` double mutants. How few variants in a fixed library guarantee that noiseless binding measurements uniquely determine the entire `2^n` landscape?

## What exactly is the claim?

Represent a combination of `n` candidate mutations by `x ∈ {0, 1}^n`. In the three-state thermodynamic equilibrium across unfolded, folded-unbound and folded-bound states, additive free-energy effects on folding and binding make the unbound-to-bound equilibrium odds `g(x) = 1/f(x) − 1` a sum of two positive product functions:

    g(x) = A ∏_{i : x_i = 1} u_i + B ∏_{i : x_i = 1} v_i,

with strictly positive parameters `A, B, u_1, ..., u_n, v_1, ..., v_n > 0`, where `f(x) = 1 / (1 + g(x))` is the equilibrium bound fraction. A fixed library `L ⊆ {0, 1}^n` *globally identifies* the model if no two parameter choices that agree on `L` can disagree anywhere on `{0, 1}^n`, including degenerate cases where subsets of mutations are neutral or affect only one trait.

**Two-pole conjecture.** For every `n ≥ 4`, the library consisting of all sequences of Hamming weight at most `2` together with all sequences of weight at least `n − 1`—wild-type, all single and double mutants, the all-mutant `1^n`, and its `n` single reversions, totaling `(n² + 3n + 4)/2` variants—globally identifies all `2^n` genotypes. One explicit pair of positive parameter vectors agreeing on `{|x| ≤ 2} ∪ {|x| ≥ n − 1}` while disagreeing at an intermediate weight `3 ≤ |x| ≤ n − 2` would refute the claim.

**Subquadratic scaling question.** Write `M(n)` for the smallest size of *any* globally identifying fixed library on `{0, 1}^n`. Does `M(n)` grow subquadratically, and in particular is `M(n) = O(n log n)`?

## Who could use the answer?

A synthetic biology or protein engineering group ordering an oligonucleotide pool for deep mutational scanning must choose which mutant combinations to synthesize *before* knowing which residues destabilize folding versus weaken binding. Pairwise scans (`|x| ≤ 2`) are standard, whereas synthesizing all `C(n, 3)` triple mutants scales cubically (`19,600` triples at `n = 50`). If the two-pole rule holds, adding just `n + 1` sequences around the all-mutant background (`51` sequences at `n = 50`) eliminates every noiseless stability-cliff ambiguity that pairwise scans miss.

## What could a stranger do today to test it?

Run `python3 -B proteins/check_mutants.py` from the repository root using Python 3 and the standard library. Verify that:
1. Two exact 3-site proteins match on wild-type (`50%`), every single mutant (`80%`) and every double mutant (`90.91%`), yet diverge between `95.85%` and `2.60%` on the triple mutant.
2. Adding only `1111` to the 4-site pairwise scan (`12` variants) fails on an exact rational collision pair, whereas `M(4) = 12` is achieved by a different symmetry orbit.
3. Both the 15-variant unstructured library at `n = 5` and the two-pole libraries at `n = 4, 5, 6` pass all degenerate and generic collision searches.

Pass `python3 -B proteins/check_mutants.py --sizes 4 5 6 7 --trials 500` to search for a two-pole collision at `n = 7`, or solve the polynomial elimination equations symbolically at `n = 5` to produce either a proof or an exact rational counterexample. [Exact witnesses and search](check_mutants.py)

## Related work

Otwinowski introduced global-epistasis biophysical inference separating stability from function, and Faure, Lehner and colleagues (`MoCHI`) showed experimentally that three-state folding-binding models recover additive `ΔΔG` values when single mutations are observed across multiple genetic backgrounds. Algebraic statistics characterizes generic tensor rank-2 ideals via `3 × 3` flattenings, whereas worst-case library design here must hold for *every* positive parameter vector, including neutral and single-trait degeneracies. Priority for the exact combinatorial thresholds `M(n)` and the two-pole library is unverified. [Otwinowski, 2018](https://doi.org/10.1093/molbev/msy141) · [Global epistasis](https://doi.org/10.1073/pnas.1804015115) · [Faure et al., *Nature* 2022](https://doi.org/10.1038/s41586-022-04586-4)

## Evidence so far

1. **Pairwise scans (`|x| ≤ 2`) fail for every `n ≥ 3`, and adding `1^n` alone still fails.** Physically, a large baseline folding margin absorbs two destabilizing active-site mutations before collapsing on the third. At `n = 4`, even `{|x| ≤ 2} ∪ {1111}` (`12` of `16` genotypes) admits an exact rational collision because a fourth mutation affecting both traits introduces a quadratic root branch:

| Protein | `A` | `B` | `u_1 = u_2 = u_3` | `u_4` | `v_1 = v_2 = v_3` | `v_4` | `g(1110)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `1/4` | `1/2` | `7/5` | `2` | `7/3` | `7/4` | `95011/13500` |
| 2 | `1/12` | `2/3` | `49/15` | `3/2` | `28/15` | `15/8` | `97755/13500` |

2. **Proof that `M(4) = 12`, strictly above the parameter count `2n + 2 = 10`.** Two universal necessary conditions rule out every library of size `11` or smaller:
   - *3-covering necessity:* On every triple of sites `T`, `L` restricted to `T` must realize all `8` binary patterns; otherwise setting outside sites neutral (`u_r = v_r = 1`) leaves a 3-cube missing a vertex, which is always underdetermined. Thus the omitted set `M = {0, 1}^4 \ L` contains no hypercube edge (`d_H = 1`).
   - *4-distance necessity:* Relative to every vertex `z ∈ {0, 1}^n`, `L` must hit at least `4` distinct Hamming distances; otherwise setting `(u_i, v_i) = (u, v)` where `z_i = 0` and `(1/u, 1/v)` where `z_i = 1` leaves at most `3` distance equations for the `4` unknowns `(A, B, u, v)`. In particular, `M` contains no antipodal pair (`d_H = 4`) and never omits `{z}` together with an entire distance-3 sphere.

   Splitting `{0, 1}^4` into its even and odd parity halves—each composed of four antipodal pairs—proves `|M| ≤ 4`, hence `M(4) ≥ 12`. Among the `120` size-12 libraries in `4` symmetry orbits that pass both combinatorial rules, three orbits collide algebraically and one orbit globally identifies every positive 4-site protein: measuring all `8` variants with `x_1 = 0` plus the `4` odd-parity variants with `x_1 = 1` (omitting `1001, 1010, 1100, 1111`). On `{0} × {0, 1}^3`, the `2 × 2` minors `Δ_{ij} = g(0)g(e_i + e_j) − g(e_i)g(e_j) = AB(u_i − v_i)(u_j − v_j)` expose which sites satisfy `u_i ≠ v_i`; when all three of `{2, 3, 4}` are active, `u_3 u_4 = v_3 v_4`, `u_2 u_4 = v_2 v_4` and `u_2 u_3 = v_2 v_3` cannot all hold on `(0, ∞)` with `u_2 ≠ v_2`, uniquely solving `(u_1, v_1)`.

| Sites `n` | Total `2^n` | Parameters `2n + 2` | Pairwise `|x| ≤ 2` | Up to triples `|x| ≤ 3` | Two-pole `(n²+3n+4)/2` | Smallest known `M(n)` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 6 | 4 (exact) | 4 | — | **4** |
| 3 | 8 | 8 | 7 (fails) | 8 | — | **8** |
| 4 | 16 | 10 | 11 (fails) | 15 | 16 | **12** (proved) |
| 5 | 32 | 12 | 16 (fails) | 26 | 22 (verified) | **≤ 15** (verified) |
| 6 | 64 | 14 | 22 (fails) | 42 | 29 (verified) | ≤ 29 |

3. **Five- and six-site numerical checks.** Damped Gauss–Newton searches across all `52` set partitions of `{1..5}` (and symmetric/neutral/rank-1 reductions at `n = 6`) found zero collisions for the two-pole libraries at `n = 5` (`22` vs `26` up to triples) and `n = 6` (`29` vs `42` up to triples), and zero collisions for an unstructured **15-variant** library at `n = 5`—smaller than the failing 16-variant pairwise scan, while size `14` collides. Real assays also carry measurement noise and direct structural-contact epistasis, which remain separate modeling extensions once noiseless identifiability is settled. [Verifier](check_mutants.py)
