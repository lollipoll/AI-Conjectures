# Which two extra comparisons protect a calibration ring?

A lab compares each instrument with the next one around a ring. Each comparison measures the difference between two fixed offsets, with independent, zero-mean noise of variance one. The lab can add two comparisons of its choice. If any single result is lost, which design gives the tightest guarantee on the relative calibration of **every** pair of instruments?

## What exactly is the claim?

Number the n ≥ 4 instruments from 0 through n − 1. Add one comparison between 0 and ⌊n/2⌋ and another between ⌊n/4⌋ and ⌊3n/4⌋. **This design minimizes the largest variance of a fitted offset difference after any one comparison is lost.** The competitors are all choices of two distinct unordered pairs of non-neighbors, including choices that share an instrument. A lost result can be an original comparison or an added one. The remaining graph is always connected.

## Who could use the answer?

A calibration lab with instruments already compared in a ring could use the rule to choose its two extra cross-checks before knowing which result might go missing. The design assumes equal comparison precision and cost, including for distant pairs.

## What could a stranger do today to test it?

Run `python3 calibration/check_ring.py 8` from the repository root. Across 190 ways to add two comparisons, the predicted layout should tie or beat every competitor with a worst variance of 17/7. Supply another ring size to search for a layout with a strictly smaller worst variance. One such layout would refute the rule. [Exact search](check_ring.py)

## How the designs are scored

Fit the offsets by ordinary least squares, fixing one offset to zero to choose a reference. The variance of a fitted difference between instruments u and v equals the effective electrical resistance between u and v when each surviving comparison is a one-ohm resistor. Thus the score is the maximum of that resistance over every omitted edge and every pair u, v. [Barooah and Hespanha, estimation from relative measurements](https://arxiv.org/abs/0904.2863)

Earlier work gives formulas for adding one comparison to a weighted cycle under objectives including the sum of pairwise resistances. Here the design decisions are coupled through the two added comparisons, the worst measured pair, and the missing result. [Single-chord augmentation of weighted cycles](https://arxiv.org/abs/2605.24479)

## Exact finite results

The rule attains the optimum at every size **4 through 32**, covering 707,078 labeled designs before identifying rotations and reflections. At size 32 the original ring alone has worst variance 31 after a loss. Adding the two prescribed comparisons brings it down to 97/9, about 10.78. Some sizes admit ties. The conjecture asserts that the stated design is among the minimizers.

| Instruments | Choices of two chords | Optimal worst variance |
| ---: | ---: | ---: |
| 5 | 10 | 2 |
| 8 | 190 | 17/7 |
| 12 | 1,431 | 153/40 |
| 24 | 31,626 | 1065/133 |
| 32 | 107,416 | 97/9 |

The arithmetic uses a path as a reference. A break in the rim leaves a path plus the two chords. Losing a chord leaves a path plus the closing rim edge and the surviving chord. On a path, estimating a contrast amounts to summing independent edge measurements along an interval I. With all intervals oriented from left to right, the covariance of two such sums is the number of edges they share.

Let J and K be the two extra intervals. Form a 2-by-2 matrix V with diagonal entries 1 + |J| and 1 + |K| and off-diagonal entry |J ∩ K|. These are the variances and covariance of the discrepancies between the direct comparisons and their path estimates. With z = (|I ∩ J|, |I ∩ K|), least squares reduces the variance of contrast I from |I| to |I| − z V⁻¹ zᵀ. Integer arithmetic on a common denominator makes ties exact. The search skips remaining losses for a design as soon as its worst variance already equals or exceeds the best complete score.

Run `python3 calibration/check_ring.py` from the project root for the full table. A larger size can be supplied directly, for example `python3 calibration/check_ring.py 33`. One layout with a strictly lower score at any size refutes the rule. For a proof, split the rim into arcs between chord endpoints and bound the score from below by losing an edge at the end of a longest arc. A general argument must also handle chords with a shared endpoint and the rounding of quarter positions. [Exact search](check_ring.py)
