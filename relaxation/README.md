# When should an instrument take its last reading?

An instrument can afford two early readings of a decaying signal. A scientist wants to know how much signal will remain at twice the observation deadline. Which two times make the worst possible prediction error smallest? A rule for choosing them would help specify a measurement protocol before the underlying mixture of decay rates is known.

## What exactly is the claim?

The signal is a normalized mixture of decays. Write its value at positive integer time `k` as `m(k) = ∫ x^k dμ(x)`, where μ is any probability distribution on [0, 1]. For an individual component, x is the fraction of signal retained after one time step. The endpoints allow instantaneous decay and a constant background. The normalization gives m(0) = 1 for free.

Choose two distinct integer times from 1 through T, with T ≥ 2. Each reading has unknown additive error of magnitude at most ε. Predict m(2T). Define the *ambiguity* of a schedule as the largest difference in m(2T) between two mixtures that can give the same pair of recorded readings. For either reading this requires their true values to differ by at most 2ε. Half the ambiguity is the optimal worst-case absolute prediction error, since the midpoint of the feasible range attains it.

**For every integer T ≥ 2 and every ε from 0 through 0.01, at least one pair of reading times that minimizes ambiguity includes T.** In plain terms, even when the observations are noisy, one of the two best readings can always be saved for the deadline. The other reading time is free to depend on T and ε.

## Who could use the answer?

A scientist designing a relaxation experiment with only two sampling times could use the result to reserve one reading for the deadline when the goal is to predict the signal at twice that time. The guarantee would apply to signals and instrument errors satisfying the model above.

## What could a stranger do today to test it?

Run `python3 relaxation/verify.py` from the repository root to check the bounds for the three-step deadline. Then try the six schedules at T = 4. At one allowed error level, a schedule ending early whose certified worst-case error beats every schedule ending at 4 would refute the conjecture. [Exact verifier](verify.py)

## Related work

Brown and Grabovsky study worst-case extrapolation of completely monotone functions from noisy observations over an interval. The question here concerns choosing two discrete reading times under bounded absolute error. The conjecture is a project proposal with related prior work. [Brown & Grabovsky, 2024](https://doi.org/10.1137/24M1652325)

## First result

The claim holds for T = 2, when there is only one choice, and for T = 3 across the entire proposed error range. The T = 3 case compares physically different signals that would fool the same instrument. Here are two allowed mixtures, specified by the weight placed at each retention factor.

| Mixture | x = 0 | x = 1/4 | x = 3/4 | x = 1 |
| --- | ---: | ---: | ---: | ---: |
| A | 0 | 2/3 | 0 | 1/3 |
| B | 1/3 | 0 | 2/3 | 0 |

Both have m(1) = 1/2 and m(2) = 3/8. Nevertheless, their values at time 6 differ by **55/256**, about 21.48 percentage points of the initial signal. Thus readings at times 1 and 2 have at least this much ambiguity, even with a perfect instrument.

For readings at times 2 and 3, approximate x⁶ by `p(x) = −(3/2)x² + (12/5)x³`. On [0, 1] the residual x⁶ − p(x) lies between −9/400 and 1/10. The script below certifies this by bounding the polynomial separately on four equal subintervals. Integrating the residual against any probability distribution preserves those bounds. Two mixtures compatible with the same readings can consequently differ at time 6 by at most

    (1/10 + 9/400) + 2ε (3/2 + 12/5) ≤ 401/2000.

That is **20.05 percentage points**, strictly below 55/256. The only pair that skips the deadline is therefore suboptimal. The proof allows every mixture on the continuous interval and adversarial measurement errors within the stated tolerance.

Run `python3 relaxation/verify.py` from the project root. It checks the witnesses and the polynomial bounds with exact rational arithmetic using only the Python standard library.

## Next experiment

At T = 4 there are six pairs. Search for lower bounds using pairs of mixtures with rational weights and support, and upper bounds using polynomials in the two measured powers. A strict separation between every deadline pair and a better early pair would refute the conjecture at that T and ε. Settling many finite T would leave the general theorem open. This model concerns a relaxation signal. Connecting it to long-term capacity loss in a real cell would require independent evidence.
