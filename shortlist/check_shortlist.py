"""Score the NSW early-shortlist conjecture and optionally repeat the full counts."""

import argparse
import csv
from collections import Counter
from dataclasses import astuple, dataclass, fields
from functools import cache
from pathlib import Path
from zipfile import ZipFile


EXTRACT = Path(__file__).with_name("districts.csv")


@dataclass(frozen=True, order=True)
class District:
    year: int
    name: str
    candidates: int
    formal: int
    first: int
    second: int
    third: int
    winners_with_two: int
    winners_with_three: int

    def eligible(self):
        return self.candidates >= 4 and 2 * self.first <= self.formal

    def shortlist(self, outstanding):
        outside_two = self.formal - self.first - self.second
        if self.second > outside_two + 2 * outstanding:
            return 2
        if self.third > outside_two - self.third + 2 * outstanding:
            return 3
        return 0

    def unique_result(self, size):
        return ((size == 2 and self.winners_with_two == 1)
                or (size == 3 and self.winners_with_three == 1))


def possible_winners(ballots, candidates):
    """Explore every tied elimination. Ballots with no continuing name exhaust."""
    @cache
    def count(remaining):
        tally = dict.fromkeys(remaining, 0)
        for ranking, weight in ballots.items():
            for name in ranking:
                if name in tally:
                    tally[name] += weight
                    break
        leader = max(tally, key=tally.get)
        if len(remaining) == 1 or 2 * tally[leader] > sum(tally.values()):
            return {leader}
        lowest = min(tally.values())
        if lowest == max(tally.values()) == 0:
            return set(remaining)
        result = set()
        for name in remaining:
            if tally[name] == lowest:
                result.update(count(remaining - {name}))
        return result

    return count(frozenset(candidates))


def read_profile(source):
    header = {}
    ballots = Counter()
    for line in source.decode("utf-8-sig").splitlines():
        if line.startswith("# "):
            key, value = line[2:].split(":", 1)
            header[key] = value.strip()
        elif line.strip():
            weight, order = line.split(":")
            ranking = tuple(map(int, order.split(",")))
            if len(ranking) != len(set(ranking)) or int(weight) <= 0:
                raise ValueError(f"Invalid ballot record: {line}")
            ballots[ranking] += int(weight)
    candidates = {int(k.split()[-1]) for k in header if k.startswith("ALTERNATIVE NAME ")}
    if (len(candidates) != int(header["NUMBER ALTERNATIVES"])
            or sum(ballots.values()) != int(header["NUMBER VOTERS"])
            or len(ballots) != int(header["NUMBER UNIQUE ORDERS"])
            or any(not candidates.issuperset(ranking) for ranking in ballots)):
        raise ValueError(f"Inconsistent profile: {header['TITLE']}")
    return header["TITLE"], candidates, ballots


def summarize_profile(source):
    title, candidates, ballots = read_profile(source)
    district, year = title.rsplit(" ", 1)
    firsts = Counter()
    for ranking, weight in ballots.items():
        firsts[ranking[0]] += weight
    leaders = sorted(candidates, key=lambda c: (-firsts[c], c))
    top_counts = [firsts[c] for c in leaders[:3]]
    top_counts += [0] * (3 - len(top_counts))
    restricted_results = []
    for size in (2, 3):
        shortlist = set(leaders[:size])
        restricted = Counter()
        for ranking, weight in ballots.items():
            restricted[tuple(c for c in ranking if c in shortlist)] += weight
        restricted_results.append(possible_winners(restricted, shortlist))
    row = District(int(year), district, len(candidates), sum(firsts.values()),
                   *top_counts, *(len(winners) for winners in restricted_results))
    if row.eligible():
        # Test both safe cuts against the original ballots, even if two names suffice.
        outsiders = row.formal
        full = None
        for size, votes in enumerate(top_counts, 1):
            outsiders -= votes
            if size >= 2 and votes > outsiders:
                if full is None:
                    full = possible_winners(ballots, candidates)
                if restricted_results[size - 2] != full:
                    raise ValueError(f"Shortlist changes the possible winners in {title}")
    return row


def read_extract(path):
    with path.open(newline="") as source:
        return sorted(District(**{k: v if k == "name" else int(v) for k, v in row.items()})
                      for row in csv.DictReader(source))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="recompute from the PrefLib NSW ZIP")
    parser.add_argument("--write-extract", type=Path, help="save the archive-derived district rows")
    args = parser.parse_args()
    if args.write_extract and not args.archive:
        parser.error("--write-extract requires --archive")
    if args.archive:
        with ZipFile(args.archive) as archive:
            rows = sorted(summarize_profile(archive.read(name))
                          for name in archive.namelist() if name.endswith(".soi"))
        if args.write_extract:
            with args.write_extract.open("w", newline="") as dest:
                writer = csv.writer(dest, lineterminator="\n")
                writer.writerow(f.name for f in fields(District))
                writer.writerows(map(astuple, rows))
        elif rows != read_extract(EXTRACT):
            raise ValueError("The archive and bundled district rows differ")
    else:
        rows = read_extract(EXTRACT)
    if len({(row.year, row.name) for row in rows}) != len(rows):
        raise ValueError("Multiple profiles for the same district and election")
    print("Year  Districts  Eligible  Two only  Three needed  Certified  All ballots in")
    for year in sorted({r.year for r in rows}):
        contests = [r for r in rows if r.year == year]
        eligible = [r for r in contests if r.eligible()]
        certified = Counter()
        for row in eligible:
            size = row.shortlist(row.formal // 100)
            if row.unique_result(size):
                certified[size] += 1
        complete = sum(r.unique_result(r.shortlist(0)) for r in eligible)
        print(f"{year} {len(contests):10} {len(eligible):9} {certified[2]:9}"
              f" {certified[3]:13} {sum(certified.values()):10} {complete:15}")


if __name__ == "__main__":
    main()
