"""Score the archived triples, or rebuild them from the three survey CSVs."""

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass
from math import isfinite, sqrt
from pathlib import Path
from random import Random
from statistics import mean


SNAPSHOT = Path(__file__).with_name("pilot-triples.csv")
POSITIONS = ("inner", "middle", "outer")
FIELDS = ["survey", "host"] + [
    f"{position}_{field}" for position in POSITIONS for field in ("id", "days", "hours")
]


def number(value):
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return float("nan")
    return parsed if isfinite(parsed) else float("nan")


@dataclass
class Candidate:
    name: str
    period: float
    duration: float
    radius_ratio: float
    snr: float
    errors: tuple

    def eligible(self):
        return (1 <= self.period <= 100 and self.duration > 0 and self.snr >= 15
                and 0 < self.radius_ratio < 0.1
                and all(0 < abs(e) <= 0.1 * self.duration for e in self.errors))


def extract(kepler, tess, crossmatch):
    hosts = defaultdict(list)
    for row in csv.DictReader(kepler):
        if row["koi_pdisposition"] == "CANDIDATE":
            hosts["Kepler", row["kepid"]].append(Candidate(
                row["kepoi_name"], number(row["koi_period"]), number(row["koi_duration"]),
                number(row["koi_ror"]), number(row["koi_model_snr"]),
                (number(row["koi_duration_err1"]), number(row["koi_duration_err2"]))))
    kepler_ids = {row["ticid"] for row in csv.DictReader(crossmatch)}
    for row in csv.DictReader(tess):
        host = row["TIC ID"]
        if host in kepler_ids or row["TFOPWG Disposition"] not in {"PC", "CP", "KP"}:
            continue
        # Express the nominal Earth and Sun radii in km.
        star_radius = number(row["Stellar Radius (R_Sun)"]) * 695700
        planet_radius = number(row["Planet Radius (R_Earth)"]) * 6378.1
        ratio = planet_radius / star_radius if star_radius > 0 else float("nan")
        snr = number(row["Planet SNR"])
        hosts["TESS", host].append(Candidate(
            row["TOI"], number(row["Period (days)"]), number(row["Duration (hours)"]),
            ratio, float("nan") if snr == 1000 else snr, (number(row["Duration (hours) err"]),)))
    for (survey, host), candidates in sorted(hosts.items()):
        if any(not c.period > 0 for c in candidates):
            continue
        candidates.sort(key=lambda c: c.period)
        if len({c.period for c in candidates}) != len(candidates):
            continue
        for triple in zip(candidates, candidates[1:], candidates[2:]):
            if all(c.eligible() for c in triple):
                yield [survey, host, *(v for c in triple for v in (c.name, c.period, c.duration))]


def compare(row):
    inner, middle, outer = [
        float(row[f"{pos}_hours"]) / float(row[f"{pos}_days"]) ** (1/3)
        for pos in POSITIONS
    ]
    agree = max(inner, outer) <= 1.10 * min(inner, outer)
    estimate = sqrt(inner * outer)
    return agree, 0.81 <= estimate / middle <= 1/0.81, 0.81 <= inner / middle <= 1/0.81


def summary(values):
    if not values:
        return "unavailable"
    estimate = f"{100 * mean(values):.1f}%"
    if min(values) == max(values):
        return estimate
    # Percentile interval from resampling the host-level rates.
    rng = Random(20261202)
    samples = sorted(sum(rng.choices(values, k=len(values))) / len(values) for _ in range(10000))
    return f"{estimate} [{100 * samples[249]:.1f}, {100 * samples[9749]:.1f}]"


def report(survey, hosts):
    gate, coverage, inner_only, all_triples = [], [], [], []
    accepted = 0
    for triples in hosts.values():
        selected = [r for r in triples if r[0]]
        gate.append(len(selected) / len(triples))
        all_triples.append(mean(r[1] for r in triples))
        if selected:
            accepted += len(selected)
            coverage.append(mean(r[1] for r in selected))
            inner_only.append(mean(r[2] for r in selected))
    print(f"{survey}: {len(hosts)} hosts, {sum(map(len, hosts.values()))} eligible triples; "
          f"{len(coverage)} hosts, {accepted} agreeing triples")
    print(f"  agreement {summary(gate)}; accuracy on agreeing triples {summary(coverage)}")
    print(f"  inner alone on agreeing triples {summary(inner_only)}; "
          f"two neighbors on all triples {summary(all_triples)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", nargs=3, type=Path, metavar=("DR25", "TOIS", "KOIS"))
    parser.add_argument("--triples", type=Path, default=SNAPSHOT)
    args = parser.parse_args()
    if args.extract:
        kepler, tess, crossmatch = args.extract
        with kepler.open() as k, tess.open(encoding="utf-8-sig") as t, crossmatch.open() as ids:
            rows = list(extract(k, t, ids))
        with args.triples.open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(rows)
    surveys = defaultdict(lambda: defaultdict(list))
    with args.triples.open() as data:
        for row in csv.DictReader(data):
            surveys[row["survey"]][row["host"]].append(compare(row))
    for survey, hosts in surveys.items():
        report(survey, hosts)
