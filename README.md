# AI Conjectures

A working list of questions for which a proof, a counterexample, or a measurement would give someone a capability they lack. Each entry links to its precise claim, prior work, evidence so far, and the next test another researcher or agent can run. These are research proposals. Priority in the literature is unverified.

## 1. What does a used battery remember?

**Conjecture.** For a single cell design, groups aged under different histories but matched in present capacity and impedance spectrum at the same temperature and state of charge will have mean retained capacities within five percentage points of one another after 200 further cycles on each of three prespecified usage schedules.

**Why it matters.** A buyer choosing used cells for stationary storage would like to know which cells will age similarly in service. A repeatable pair of groups that fools a diagnostic would give instrument designers a way to test its replacement.

**What an agent can do.** Search measured archives for comparable cells and use models to propose histories likely to diverge. The first archive screen found 20 usable baseline comparisons across eight cells. Nine had the required follow-up. None qualified on both starting measurements under the exploratory tolerances. The next search needs overlapping baselines across different aging protocols and a shared future schedule. A replicated difference on any one of the three schedules could refute the claim. Physical measurements could come from an earlier experiment or a new lab test. [Battery investigation](battery/README.md) · [Screen results](battery/screening-result.json)

A related experiment shows why capacity alone is worth challenging. Two cells started their second lives 0.79 percentage points apart in retained capacity and finished 10.62 points apart on a shared duty cycle. These are individual cells selected by their end results. Their initial impedance match is unknown. [Mowri et al., Table 1 and §3.1](https://www.mdpi.com/1996-1073/17/2/501)

## 2. Can four X-rays hide a passage through a material?

**Proved in this project.** Two square pore maps can have identical counts along every row, column and diagonal in both directions, yet one can have disjoint left-to-right passages numbering more than half its side length while the other has none.

**Why it matters.** A scientist may only need to know whether a material has routes through it, even if its fine structure is uncertain. Two maps that give identical scans and different answers reveal exactly where those measurements are inadequate.

**What we found.** A 7 × 7 pair has four disjoint passages versus zero, and seven is the first possible size. On larger grids, the fraction of the maximum possible passages that can be hidden tends to 100%. Our construction hides at least n − O(√n) passages at side n. The remaining question is how small the deficit can be. [Smallest witness and exact searches](math/README.md) · [General proof](math/asymptotic.md)

## 3. When should an instrument take its last reading?

**Conjecture.** Suppose a signal is a mixture of exponential decays. An instrument can sample at two distinct integer times up to a deadline, each reading with up to 1% of the initial signal in absolute error. To minimize the worst-case error in predicting the signal at twice the deadline, at least one optimal schedule takes its second reading at the deadline.

**Why it matters.** A lab choosing when to measure often does so before it knows which decay rates are present. A worst-case bound would tell the lab how much ambiguity its schedule leaves, including signals that would look identical to its instrument.

**What an agent can do.** Prove the rule for all deadlines, or exhibit one deadline and noise level where an earlier pair wins. We proved it for deadlines of two and three time steps. For three, readings at times 1 and 2 can conceal a 21.48-point difference at time 6. Readings at times 2 and 3 limit that difference to at most 20.05 points even at the largest allowed error. The proof covers every mixture in the model. [Conjecture and exact certificate](relaxation/README.md)

## 4. Can statistically matched inflows need very different reservoirs?

**Conjecture.** Two cyclic wet/dry records can have the same mean inflow, the same flat power spectrum and the same number of wet and dry spells of every length, yet require arbitrarily different storage capacities. The same pair can exceed any proposed factor both when daily demand equals mean inflow and when it is reduced to 95% of the mean.

**Why it matters.** A water planner testing synthetic inflows needs to know whether a generator that reproduces rainfall-like statistics also reproduces the storage needed to survive a drought. A bound would say how much confidence those checks buy in an ideal reservoir model.

**What an agent can do.** We verified a pair for which one reservoir needs 60% more storage at full demand and just over three times as much at 95% demand. The next target is a pair exceeding a factor of two at both demands. A length-independent bound on their joint ratio would refute the conjecture. [Exact records, bounds and verifier](reservoir/README.md)

## 5. Which two extra comparisons protect a calibration ring?

**Conjecture.** A lab compares each instrument with its two neighbors around a ring. If all comparisons have equal precision and one result can go missing, the best place for two extra comparisons is across opposite quarters of the ring, rounding the four positions down to whole instrument numbers. This minimizes the worst variance of any fitted difference.

**Why it matters.** The rule would tell a lab exactly which two cross-checks to buy before it knows which measurement it might lose. With 32 instruments it lowers the worst variance from 31 to 97/9 in units of one comparison's noise variance.

**What an agent can do.** Exact enumeration found the rule optimal at every size from 4 through 32, covering 707,078 labeled designs. One better layout at any larger size would overturn the rule. The verifier accepts a ring size and uses exact fractions to compare layouts. [Model, finite results and search](calibration/README.md)

## 6. When can two planets predict the duration of a third transit?

**Conjecture.** When the two neighboring planets give transit-duration estimates for a middle planet that agree within a factor of 1.10, use their geometric mean. In well-measured TESS systems, this rule should issue predictions for at least one-third of eligible triples. At least 80% of the predictions should retain 90% of the signal-to-noise ratio of an ideal, correctly timed rectangular transit filter.

**Why it matters.** When searching for a dimming at a trial orbital period, an astronomer could use the neighboring transits to decide when a single search width is worth trying. The rule also says when the neighbors give too little guidance.

**What an agent can do.** In an exploratory Kepler sample of 130 stars, the rule issued predictions 42.6% of the time and met the duration target on 81.5% of those predictions, weighting stars equally. Only two triples in the independent TESS catalog screen had sufficiently precise measurements, and neither pair of neighbors agreed. Refitting the TESS light curves would directly test whether the Kepler result transfers. [Forecast rule, measurements and reproduction](transits/README.md)
