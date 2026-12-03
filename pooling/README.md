# Can unequal splitting screen more finite specimens?

Classical weighing designs and pooled PCR protocols assume each specimen can be entered at full strength into many pools. Destructive analytical assays—trace mass spectrometry, single-biopsy proteomics, forensic toxicology—consume the material they measure. If specimen `i` is split across `m` assay wells in fractions `w_{1,i}, ..., w_{m,i} ≥ 0`, conservation of sample mass requires `∑_{r=1}^m w_{r,i} ≤ 1`. When at most one of `n` specimens contains a contaminant above mass `τ` and each well has bounded additive error `±ε`, can unequal continuous pipetting ever detect smaller amounts—or screen more specimens—than dividing each specimen into `k` equal aliquots?

## What exactly is the claim?

Suppose `x ∈ ℝ_+^n` has at most one nonzero entry, and whenever `x_i > 0` its mass satisfies `x_i ≥ τ`. A non-adaptive splitting matrix `W ∈ ℝ_+^{m × n}` with column sums at most `1` produces well readings `y = W x + η` with `‖η‖_∞ ≤ ε`. The design *resolves `n` specimens at threshold `τ`* if no two distinct valid states—either two different contaminated specimens `i ≠ j` with `x_i, x_j ≥ τ`, or one contaminated specimen `x_i ≥ τ` versus an all-clean batch `x = 0`—can produce identical readings `y`.

**Staircase conjecture.** For every `m ≥ 1` and `n ≥ 1`, the infimum `τ*(m, n)` of thresholds `τ` resolved by any continuous splitting design in `m` destructive wells is an exact integer multiple of `2ε`:

    τ*(m, n) = 2 k ε,   where k ≥ 1 is the least integer with C(m + k − 1, k) ≥ n.

Equivalently, the normalized worst-case separation `δ*(m, n) = 2ε / τ*(m, n)` satisfies **`δ*(m, n) = 1/k` for every `m` and `n`**: continuous off-grid splitting neither screens a single extra specimen beyond the `1/k`-aliquot simplex lattice of size `C(m + k − 1, k)`, nor achieves any intermediate sensitivity between `1/(k − 1)` and `1/k`. Exhibiting `n` vectors in the `(m − 1)`-simplex whose ray separations and `ℓ_∞` norms all exceed `1/k` for any `(m, n)` with `n > C(m + k − 2, k − 1)` would refute the conjecture.

## Who could use the answer?

An analytical chemistry, clinical biopsy or environmental mass-spectrometry lab screening rare contaminants in irreplaceable finite samples must choose pipetting fractions before running a destructive batch of `m` wells. If the staircase law holds, robotic protocols never need arbitrary unequal dilutions for single-defect localization: `k`-way equal splitting is globally minimax optimal, and adding even one specimen past `C(m + k − 1, k)` forces an immediate `2ε` step jump in the minimum detectable contaminant mass. If the law fails, the refuting configuration gives labs a strictly more sensitive fractional pooling recipe.

## What could a stranger do today to test it?

Run `python3 -B pooling/check_pooling.py` from the repository root. It uses exact `Fraction` arithmetic to certify the `1/k` separation of the simplex lattice designs and runs multi-start simulated annealing on `Δ^{m−1}` at the jump sizes `n = 4, 7, 11` for `m = 3` wells. To attack the smallest open case (`m = 3` wells, `n = 7` specimens, conjectured ceiling `δ*(3, 7) = 1/3`), run `python3 -B pooling/check_pooling.py --wells 3 --specimens 7 --restarts 200` or formulate the piecewise-linear packing problem as a mixed-integer linear program to either find seven points above `1/3` or produce an exact dual certificate. [Exact verifier and search](check_pooling.py)

## Related work

Hotelling introduced optimal chemical-balance and spring-balance weighing designs when items can be weighed repeatedly without consuming mass (`0 ≤ w_{r,i} ≤ 1` with unconstrained column sums), and compressed-sensing PCR protocols such as P-BEST pool liquid aliquots when specimen volume is not limiting. Imposing conservation of finite sample mass (`∑_r w_{r,i} ≤ 1`) with unknown defect magnitude converts pooling into a projective/ray `ℓ_∞` packing problem on the probability simplex. Priority for this exact staircase bound in the group-testing or convex-geometry literature is unverified. [Hotelling, 1944](https://doi.org/10.1214/aoms/1177731236) · [Shental et al., *Science Advances* 2020](https://doi.org/10.1126/sciadv.abc5961)

## Evidence so far

Scaling any column `w_i` up until `∑_r w_{r,i} = 1` maps `{λ w_i : λ ≥ τ}` into a subset of itself, so every optimal design uses 100% of every specimen (`w_i ∈ Δ^{m−1}`). Factoring out `min(λ, μ) ≥ 1` reduces pairwise ray separation on `Δ^{m−1}` to

    d_ray(u, v) = min_{λ, μ ≥ 1} ‖λ u − μ v‖_∞ = min( min_{μ ≥ 1} ‖u − μ v‖_∞,  min_{λ ≥ 1} ‖λ u − v‖_∞ ),

while distinguishing specimen `i` from `0` requires `‖w_i‖_∞ ≥ δ`. Because contaminant mass is unknown above `τ`, `d_ray(u, v)` can be strictly smaller than `‖u − v‖_∞` for `m ≥ 3`: `u = (1/5, 1/5, 3/5)` and `v = (3/10, 3/10, 2/5)` have `‖u − v‖_∞ = 1/5`, yet mass `(8/7)τ` in `v` matches mass `τ` in `u` within `(1/7)τ` across all three wells (`d_ray(u, v) = 1/7`).

1. **Exact `1/k` attainment on the simplex lattice (`m, k ≥ 1`).** The `C(m + k − 1, k)` points `w ∈ Δ^{m−1}` with entries in `{0, 1/k, ..., 1}` satisfy `‖w‖_∞ ≥ ⌈k/m⌉/k ≥ 1/k`. For any `u ≠ v` on this lattice, `∑ u_r = ∑ v_r = 1` forces `u_r − v_r ≥ 1/k` in some coordinate `r` and `v_s − u_s ≥ 1/k` in some coordinate `s`. Hence `λ u_r − v_r ≥ 1/k` for all `λ ≥ 1` and `μ v_s − u_s ≥ 1/k` for all `μ ≥ 1`, giving `d_ray(u, v) ≥ 1/k` with no ray shrinkage.

2. **Proof of the `k = 1` and `k = 2` plateaus for every `m ≥ 2`.**
   - *Why `n = m + 1` drops straight from `1` to `1/2`:* Achieving `δ > 1/2` requires `‖w_i‖_∞ > 1/2`, assigning each specimen a unique well `r(i)` with `w_{r(i),i} > 1/2`. By the pigeonhole principle, two of the `m + 1` specimens share a dominant well, say well `1`. Both have `∑_{s ≥ 2} w_s < 1/2`, forcing `|u_1 − v_1| < 1/2` and `|u_s − v_s| < 1/2` for all `s ≥ 2`, so `d_ray(u, v) ≤ ‖u − v‖_∞ < 1/2`.
   - *Why `n = C(m + 1, 2) + 1` drops strictly below `1/2`:* At `δ ≥ 1/2`, every point lies in `⋃_{r=1}^m T_r` where `T_r = {w ∈ Δ^{m−1} : w_r ≥ 1/2}`. Inside `T_r`, two points satisfy `‖u − v‖_∞ ≥ 1/2` only if at least one belongs to `V_r = {e_r} ∪ {(e_r + e_s)/2 : s ≠ r}`. Thus `T_r \ V_r` contains at most one point `x^{(r)}`, which either has `x_r > 1/2` (excluding `e_r` plus at least one midpoint) or `x_r = 1/2` (excluding at least two midpoints incident to `r`). Counting conflict edges across the `m` corners shows off-lattice points displace at least as many lattice vertices as they add, proving `n ≤ C(m + 1, 2)`.

3. **Numerical cliff checks for `k ≥ 3`.** Simulated annealing on `Δ^2` and `Δ^3` shows best continuous separation plunging straight to the next unit fraction as soon as `n` passes `C(m + k − 1, k)`:

| Wells `m` | Specimens `n` | Lattice step `k` | Conjectured `δ*(m, n)` | Best continuous `δ` found |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 3 | 1 | `1` (`1.000000`) | `1.000000` |
| 3 | 4 | 2 | `1/2` (`0.500000`) | `0.499993` |
| 3 | 6 | 2 | `1/2` (`0.500000`) | `0.499744` |
| 3 | 7 | 3 | `1/3` (`0.333333`) | `0.333332` |
| 3 | 10 | 3 | `1/3` (`0.333333`) | `0.333333` (lattice) |
| 3 | 11 | 4 | `1/4` (`0.250000`) | `0.249818` |
| 4 | 11 | 3 | `1/3` (`0.333333`) | `0.333264` |

Settling `δ*(3, 7) = 1/3` is the natural next proof target, because seven points can exceed `1/3` under `‖u − v‖_∞` on `Δ^2` if `‖w_i‖_∞` and `d_ray` are not enforced together. [Verifier](check_pooling.py)
