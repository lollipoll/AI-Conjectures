# Can two statistically matched inflow records need very different reservoirs?

Consider a lossless reservoir with one unit of inflow on a wet day and zero on a dry day. It must supply a constant daily demand and may spill excess water. Repeat the record cyclically, allow an initial fill appropriate to the cycle, and balance inflow and release within each day. An engineer can calculate the capacity needed for a given record. The question is how much that answer can vary among records that would pass the same statistical checks, even when the operator leaves some water in reserve.

## What exactly is the claim?

**For every factor K > 1, there are two records of the same length that pass all three checks below, yet one requires more than K times the storage of the other at each of two daily demands, 100% and 95% of mean inflow.** The same record must require more storage at both demands.

1. Each record has length n ≡ 3 (mod 4) and exactly (n + 1)/2 wet days.
2. For **every** lag h from 1 to n − 1, exactly (n + 1)/4 starting days are wet both on that day and h days later, wrapping at the end. This gives a flat power spectrum at every nonzero frequency.
3. For each length ℓ, the records have the same number of wet spells of length ℓ and the same number of dry spells of length ℓ. A spell is a maximal cyclic run.

## Who could use the answer?

Hydrologists who generate synthetic streamflow records could use the examples to decide whether to compare simulated storage requirements as well as spectra and spell lengths. The size of the discrepancy in a real catchment would need to be measured separately.

## What could a stranger do today to test it?

Start with the two 31-day strings below. For each string, find the largest cumulative shortfall over any interval, including intervals that wrap around the end. Try daily demands of 16/31 and 0.95 × 16/31. The table gives the capacities to compare against. To check every example from the project root, run `python3 reservoir/check_storage.py`. The next search target is a single pair exceeding a factor of two at both demands. [Exact verifier](check_storage.py)

## How storage is calculated

Write p for the wet fraction and B(t) for cumulative inflow minus tp through day t, with B(0) = 0. At demand p, the least capacity is S = max B − min B. Starting with −min B units realizes it. At either demand d, the least capacity is the largest cumulative shortfall (demand minus inflow) over all cyclic intervals, including the empty interval. Any interval with that shortfall must start with at least that much water. Filling the reservoir whenever there is a surplus attains the bound. A uniform upper bound on the smaller of the two capacity ratios would refute the conjecture.

Phase randomization is used to generate streamflow scenarios with a specified spectrum, and sequential storage calculations are used in reservoir yield studies. This binary experiment asks whether a generator could pass both spectral and spell-length checks and still produce severe sizing errors at two operating points. The frequency of large errors in real catchments is a separate empirical question. [Brunner, Bárdossy and Furrer, streamflow simulation](https://hess.copernicus.org/articles/23/3175/2019/) · [Vogel et al., storage and yield](https://doi.org/10.1029/2006WR005226)

## Four exact comparisons

Here is the shortest example in our table. Read 1 as wet and 0 as dry. At each of the 30 nonzero lags, both records have exactly eight wet-day pairs.

```text
1000010010110011111000110111010
1000011001001111101110001010110
```

| Days | Capacities at 100% demand | Ratio | Capacities at 95% demand | Ratio |
| ---: | ---: | ---: | ---: | ---: |
| 31 | 2.77 → 3.35 | 1.209 | 2.43 → 2.79 | 1.146 |
| 511 | 12.42 → 16.72 | 1.346 | 7.28 → 11.04 | 1.516 |
| 4,095 | 35.85 → 53.29 | 1.487 | 16.82 → 29.12 | 1.731 |
| 131,071 | 195.12 → 312.69 | 1.603 | 29.58 → 90.09 | 3.046 |

Capacities are in units of one wet day's inflow, rounded for display. These pairs were selected for their capacity spread. The generator starts with a binary maximal-length shift register and reads its output cyclically using two different step sizes coprime to the period. The verifier checks each lag and run length directly and reports capacities as exact fractions. [Golomb and Gong on run and correlation properties](https://www.cambridge.org/core/books/abs/signal-design-for-good-correlation/randomness-measurements-and-msequences/AA59C8117CB2CDD6841BB6ADE0F3CA72)

Dmitriev and Jedwab studied a closely related quantity in this generator family. Their Lemma 6 identifies the largest absolute sum of an interval of the ±1 sequence. It differs from twice our full-demand capacity by at most one, since centering a length-w interval changes its signed sum by w/n. Our claim asks for the **same two records** to separate even under a sustained 5% supply margin, where the ordering of deficits and the option to spill enter the calculation. [Dmitriev and Jedwab, §4](https://www.sfu.ca/~jed/Papers/Dmitriev%20Jedwab.%20PSL%20Bounds.%202007.pdf)

## How much room is there for a growing ratio?

The full-demand case already restricts the possible joint ratio. Let σ² = p(1 − p). The lag counts imply that the covariance of two distinct positions sampled with a uniform cyclic shift is −σ²/(n − 1). A window of w days consequently has centered sum with variance σ²w(n − w)/(n − 1). Every such sum has magnitude at most S. Taking w = ⌊n/2⌋ gives a lower bound of order √n on the full-demand capacity of **every** allowed record.

Conversely, each nonconstant unnormalized Fourier coefficient of the inflow has magnitude √(n + 1)/2, by the lag counts. The magnitude of the Fourier sum of an interval at frequency h is at most 1/sin(πh/n), by the geometric series formula. Fourier inversion bounds the centered sum over any interval by √(n + 1)/(2n) times the sum of these reciprocals for 1 ≤ h < n. That sum is O(n log n), so the full-demand ratio, and hence the smaller of the two ratios, is at most O(log n).

Run `python3 reservoir/check_storage.py` from the project root to verify the examples. A next computational target is one pair exceeding a factor of two **at both demands**. For a proof, the hard step is to force increasingly deep deficits in one record at both demands while controlling every cyclic deficit in its partner. [Exact verifier](check_storage.py)
