# When can two planets tell us how long a third transit lasts?

Suppose a star has two well-measured transiting planets and a third candidate with a trial orbital period between theirs. A search through the star's brightness measurements has to choose how wide a dip to look for. Can the outer two durations tell us when a single search width is a reasonable bet?

## What exactly is the claim?

For a planet with period P in days and transit duration D in hours, write u = D/P^(1/3). The cube-root scaling comes from the speed of a planet in a circular orbit around the same star. Its transit duration also depends on where its path crosses the stellar disk and on orbital eccentricity. Studies of duration ratios have used these effects to infer orbital inclinations. We use the agreement of two neighbors to decide when to issue a prediction for an individual target. [Fabrycky et al., §5](https://arxiv.org/abs/1202.6328)

Take three consecutive detected candidates around a star in orbital-period order. Issue a prediction if the larger of the two neighbors' u values is at most 1.10 times the smaller. Predict the middle duration as its period to the one-third power times the geometric mean of those two u values. Only the middle period enters the prediction.

**In the population of well-measured TESS triples defined below, the neighbors will agree often enough to issue predictions for at least one-third of eligible triples. Among the predictions issued, at least 80% will have predicted/measured duration between 0.81 and 1/0.81.** For each rate, average within each contributing host and then give those hosts equal weight. The first threshold matters because a rule that almost always abstains would help few observers.

## Who could use the answer?

Astronomers searching a star's brightness measurements for a third transit could use the two known neighbors to choose a search width at a trial period. For two centered rectangular dips in white noise, a filter using width W for a signal of duration D retains a fraction √(min(W,D)/max(W,D)) of the correctly matched signal-to-noise ratio. The proposed interval retains at least 90%. A separate injection test in real brightness measurements would be needed to establish actual detection efficiency. Search pipelines already use duration priors based on stellar and orbital properties. [Robnik et al., transit-duration prior](https://arxiv.org/abs/2601.07465)

## What could a stranger do today to test it?

Run `python3 transits/check_durations.py` from the repository root using the bundled table. Check how many eligible triples receive a prediction and, among those, how often the middle duration falls inside the stated interval. Both eligible TESS triples missed the agreement threshold, so their accuracy is still unknown. To test accuracy independently, record predictions for additional TESS triples before revealing their fitted middle durations. [Bundled measurements](pilot-triples.csv) · [Scoring script](check_durations.py)

## What the catalogs show

| Sample | Eligible hosts / triples | Hosts / triples with agreeing neighbors | Fraction receiving a prediction | Accuracy on predictions |
| --- | ---: | ---: | ---: | ---: |
| Kepler DR25, exploratory | 130 / 189 | 65 / 87 | 42.6% | 81.5% |
| TESS public catalog, excluding Kepler hosts | 2 / 2 | 0 / 0 | 0 of 2 | Unmeasured |

The Kepler sample informed the rule and thresholds. Its host-bootstrap 95% intervals were 34.9–50.4% for the fraction receiving a prediction and 72.3–90.0% for accuracy. Applying the same width estimate to *all* eligible triples gave 70.1% accuracy. On the agreeing subset, using the inner neighbor alone gave 79.2%. The pilot gives a stronger reason to investigate the agreement criterion than to prefer a particular average of the two durations.

A success and a miss illustrate the tolerance. For K02926.01, the neighbors predicted 2.96 hours and Kepler measured 3.00. For K01430.02, the neighbors predicted 2.88 hours and Kepler measured 2.08. The neighbors agreed closely enough to issue both predictions. [Measurements for all 191 eligible triples](pilot-triples.csv)

For the TESS screen we removed every star listed in the ExoFOP Kepler crossmatch. Of 61 consecutive triples in the retained systems with unambiguous period order, 51 met the period limits, 50 also met the radius cut, 12 also met the signal-to-noise cut, and two also had precise durations. Neither reached the neighbor-agreement threshold. The TESS release therefore offers little precision on how often the rule applies and no measured accuracy for the selected group. [ExoFOP catalog downloads](https://exofop.ipac.caltech.edu/tess/Introduction_to_ExoFOP_php_functions.php) · [TESS release notes](https://tess.mit.edu/toi-releases/toi-release-notes/)

## Eligibility, reproduction and next test

Use all `CANDIDATE` rows in the Kepler DR25 pipeline disposition, and TESS objects with follow-up disposition PC, CP or KP. Group by catalog host and sort by orbital period. A host with an unknown, nonpositive or duplicated period among retained candidates cannot supply an unambiguous ordering. Form consecutive triples **before** applying quality cuts, so dropping a poor measurement cannot create artificial neighbors.

All three objects must have periods of 1–100 days inclusive, planet-to-star radius ratio strictly between 0 and 0.1, measured signal-to-noise ratio at least 15, positive duration and reported nonzero duration uncertainties of at most 10% on both sides (one symmetric error in TESS). TESS uses the catalog planet and star radii for the ratio. Its signal-to-noise flag value 1000 is excluded. The middle duration and its quality are used for scoring and eligibility. These cuts define performance on measured transits. Weak, undetected planets can have a different duration distribution. [Kepler DR25 catalog description](https://exoplanetarchive.ipac.caltech.edu/docs/Q1Q17-DR25-KOIcompanion.html) · [TESS catalog fields](https://tess.mit.edu/toi-releases/toi-release-notes/)

Run `python3 transits/check_durations.py` from the project root to reproduce the table from the bundled extract. It includes every eligible triple from the inputs retrieved December 2, 2026. To rebuild the extract, download the two prebuilt ExoFOP files and request the following Kepler table from the NASA Exoplanet Archive TAP service in CSV format. [TESS objects CSV](https://exofop.ipac.caltech.edu/tess/json/tois.csv) · [Kepler crossmatch CSV](https://exofop.ipac.caltech.edu/tess/json/kois.csv) · [NASA table access](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)

```sql
SELECT kepid, kepoi_name, koi_pdisposition, koi_period, koi_duration,
       koi_duration_err1, koi_duration_err2, koi_model_snr, koi_ror
FROM q1_q17_dr25_koi ORDER BY kepid, koi_period
```

```sh
python3 transits/check_durations.py --extract dr25.csv tois.csv kois.csv --triples /tmp/triples.csv
```

For an independent test, freeze a non-Kepler TESS target list from periods and candidate dispositions, then refit all three transit shapes from the available light curves using a common pipeline. Record the neighbor predictions before unmasking the fitted middle durations. Apply the same quality criteria, report both host-weighted rates and retain every miss. To challenge the population claim, use one-sided upper confidence bounds resampling whole stars and accounting for the two endpoints. An upper bound below either proposed threshold is evidence against the conjecture. If too few systems yield precise fits, report how many hosts remain at each cut. [Scoring and extraction code](check_durations.py)
