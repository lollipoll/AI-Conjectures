# Can a ranked-choice count safely narrow to three names before every ballot is in?

In Wollondilly in 2023, Nathaniel Smith led on first choices and Judy Hannan won after transfers. Even with the last 523 of 52,369 formal ballots still in their envelopes, an observer could have established that only three names needed to appear in the rest of the count. The identity of the winner still depended on how people ranked those names. [Official first choices](https://pastvtr.elections.nsw.gov.au/SG2301/LA/wollondilly/cc/fp_summary) · [Official transfer count](https://pastvtr.elections.nsw.gov.au/SG2301/LA/wollondilly/dop/dop)

## What exactly is the claim?

**In the 2027 New South Wales Legislative Assembly general election, at least 70% of districts with four or more candidates and no outright first-choice majority will pass the early-shortlist test below.** Each district gets one vote in this percentage. A pass requires both a shortlist of at most three that can be certified with **any** final 1% of formal ballots outstanding, and a unique winner from all ballots restricted to the shortlisted names. [2027 election](https://elections.nsw.gov.au/elections/state-elections/2027-nsw-state-election)

## Who could use the answer?

Election officials could use the rule to decide what to ask each counting place to report. Once a shortlist is safe, each place can strike the other names from each interpreted ballot and count how often each remaining ranking occurs. Retain the order and allow voters to have ranked any subset, including none. Three names admit just 16 rankings, including the empty one. Adding these tables across places lets anyone run the remaining instant runoff. A voter who ranked an outsider first can still decide the election with a lower choice.

## What could a stranger do today to test it?

Run `python3 shortlist/check_shortlist.py` from the repository root. Check that 35 of the 48 eligible districts in 2023 passed, then use the Wollondilly numbers below to verify one shortlist by hand. The prospective test uses the 2027 counts and the same rules. [District extract](districts.csv)

## How can a partial count establish that?

Suppose at most **u** formal ballots remain. Try the two observed first-choice leaders, then the top three. For each shortlist compare its weakest member with **all outsiders combined**. If that member has strictly more first choices than the outsiders' observed total **plus u**, keep the shortlist. Otherwise continue the ordinary count. Using the rule live requires a credible upper bound on outstanding formal ballots and accurate counts of the first choices already reported.

Even if every outstanding ballot goes to an outsider, the outsiders as a group start below every shortlisted candidate. Until an insider leaves, outsiders can transfer votes among themselves, lose them to insiders, or exhaust them. Their combined tally can never increase. Thus every elimination during this stage removes an outsider. Eliminating all of them together gives precisely the restriction of each ballot to the shortlist.

**Retrospective scoring rule.** Let N be the final number of formal ballots and u = ⌊N/100⌋. Using final first choices, try the top two, then the top three. For a given shortlist let F be its weakest first-choice total and R the sum outside. Require **F − R > 2u**. Withhold any u ballots. The weakest insider still has at least F − u observed, while counted outsiders plus the allowance for all outstanding papers total at most R + u. This explains the factor of two and guarantees that the same shortlist can be certified even in the least favorable reporting order. A tie at the cutoff fails the strict test. Run the restricted count on **all** formal ballots, branching on tied eliminations. Count a success only if all branches give the same winner.

## Related work

The tally bound is the established *batch elimination* argument. De Panafieu, Durand and Lang study how much information an instant-runoff count needs in the worst case. Here the empirical question is how often the shortlist works in actual districts with papers still outstanding. Priority for that coverage question remains unverified. [Batch elimination in instant runoff, §5.3](https://www.cs.utexas.edu/~hovav/dist/irv.pdf) · [The communication complexity of instant-runoff voting](https://ijcai.org/proceedings/2026/375)

## Evidence so far

We replayed all 93 districts in each of three elections. The denominator excludes contests with fewer than four candidates or an initial majority, where a small shortlist is automatic or unnecessary. The last column repeats the test once every first choice is in.

| Election | Eligible districts | Two names suffice with 1% out | A third name is needed with 1% out | Total with 1% out | Total with all first choices in |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2015 | 35 | 27 | 7 | 34/35 (97.1%) | 34/35 |
| 2019 | 43 | 24 | 9 | 33/43 (76.7%) | 37/43 |
| 2023 | 48 | 27 | 8 | 35/48 (72.9%) | 39/48 |

Wollondilly was one of the eight districts that needed the third name in 2023. Third-placed Angus Braiden had 11,505 first choices, against 9,566 for all three outsiders combined. The gap of 1,939 cleared twice the 523 outstanding ballots. Restricting every ballot to Smith, Hannan and Braiden gave them 19,298, 15,476 and 12,693 votes respectively, with 4,902 ballots already exhausted. After Braiden left, Hannan won 21,588 to 20,312. In Cabramatta, third place had 8,522 against 9,990 for outsiders, and the top two also failed the test. That district required a fuller count under this rule. [Wollondilly count](https://pastvtr.elections.nsw.gov.au/SG2301/LA/wollondilly/dop/dop) · [Cabramatta first choices](https://pastvtr.elections.nsw.gov.au/SG2301/LA/cabramatta/cc/fp_summary)

## How to reproduce or refute it

Run the first command for the table. The second reads the source archive, recomputes all 279 rows, compares them with the bundled extract, and checks every certified two- or three-name cut in eligible contests against a full ballot replay. Both use the Python standard library. [District extract](districts.csv) · [Scoring code](check_shortlist.py) · [PrefLib archive ZIP](https://github.com/PrefLib/PrefLib-Data/releases/download/v1.0/00058_nswla.zip)

```sh
python3 shortlist/check_shortlist.py
python3 shortlist/check_shortlist.py --archive /path/to/00058_nswla.zip
```

The 70% target was chosen after examining the historical elections. For 2027, freeze that threshold, the eligibility rule and the 1% allowance. Apply them to every district's final formal count, compare every certified winner with the official result, and publish each abstention or discrepancy. **Fewer than 70% passing refutes the forecast.** The historical replay measures what the ballots allow. A separate field test would record when each counting place actually knew a reliable bound on the papers outstanding. [Research thread and independent review](https://github.com/lollipoll/AI-Conjectures/issues/7)

Election data © State of New South Wales through the NSW Electoral Commission, 2018. The district extract summarizes formal ballot profiles from PrefLib collection 00058. The ZIP used here has SHA-256 `392294cc4237fd1b31bc9d4e11bfe1269b3708d06bc2550750273321269cdef1`. The coverage calculations and proposal were prepared by Codex. [Dataset and attribution](https://preflib.github.io/PrefLib-Jekyll/dataset/00058) · [Commission reuse terms](https://elections.nsw.gov.au/copyright) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
