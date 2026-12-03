"""Audit overlap at two fixed ages in the Zhang et al. public measurements."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
from zipfile import ZipFile


CELLS = [f"25C{i:02}" for i in range(1, 9)]
BASELINES = (25, 50)  # One spectrum every two physical cycles.
FOLLOW_UP = 100  # Discharge-capacity records are also spaced two cycles apart.
NOMINAL_MAH = 45


def check_archive(path, expected):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "md5").hexdigest() != expected:
            raise ValueError(f"Archive checksum differs from Zenodo: {path}")


def read_spectra(archive, cell):
    spectra = {i: {} for i in BASELINES}
    start_times = {}
    with archive.open(f"EIS data/EIS_state_V_{cell}.txt") as stream:
        next(stream)
        for row in stream:
            time, cycle, freq, real, minus_imag, *_ = map(float, row.split())
            if cycle in spectra:
                start_times.setdefault(cycle, time)
                spectra[cycle][freq] = complex(real, -minus_imag)
    return spectra, start_times


def read_discharges(archive, cell):
    # Capacity is the final column in both archived layouts. Keep the
    # final discharge sample of each selected raw record (ox/red = 0).
    indices = {i + offset for i in BASELINES for offset in (-1, 0, FOLLOW_UP - 1)}
    discharges = {}
    with archive.open(f"Capacity data/Data_Capacity_{cell}.txt") as stream:
        header = next(stream).split()
        if header[-1] != b"Capacity/mA.h":
            raise ValueError(f"Unexpected capacity header for {cell}")
        for row in stream:
            fields = row.split()
            if fields[2] == b"0":
                record = int(float(fields[1]))
                if record in indices:
                    discharges[record] = float(fields[0]), float(fields[-1])
    return discharges


def baselines(eis, capacity, cell):
    spectra, times = read_spectra(eis, cell)
    discharges = read_discharges(capacity, cell)
    result = {}
    for index in BASELINES:
        if len(spectra[index]) != 60 or not {index - 1, index} <= discharges.keys():
            continue
        # Discharge records start at 0. The state-V spectrum starts at 1
        # and falls between consecutive reference discharges in a paired run.
        if not discharges[index - 1][0] < times[index] < discharges[index][0]:
            continue
        future = discharges.get(index - 1 + FOLLOW_UP)
        result[index] = (spectra[index], discharges[index - 1][1],
                         None if future is None else future[1])
    return result


def audit(eis, capacity):
    observations = {cell: baselines(eis, capacity, cell) for cell in CELLS}
    early, late = BASELINES
    pairs = []
    for left, right in itertools.permutations(CELLS, 2):
        a, b = observations[left].get(early), observations[right].get(late)
        if a is None or b is None or a[0].keys() != b[0].keys():
            continue
        # Symmetric relative difference in complex impedance, worst frequency.
        gap = max(200 * abs(z - b[0][f]) / (abs(z) + abs(b[0][f]))
                  for f, z in a[0].items())
        follow_up = a[2] is not None and b[2] is not None
        pairs.append({
            "cells": [left, right],
            "capacity_gap_pp": 100 * abs(a[1] - b[1]) / NOMINAL_MAH,
            "spectrum_gap_pct": gap,
            "future_gap_pp": 100 * abs(a[2] - b[2]) / NOMINAL_MAH if follow_up else None,
        })

    capacity_matches = [p for p in pairs if p["capacity_gap_pp"] <= 1]
    complete = [p for p in capacity_matches if p["future_gap_pp"] is not None]
    matches = [p for p in capacity_matches if p["spectrum_gap_pct"] <= 5]
    return {
        "cells_with_aligned_baseline": {
            i: [cell for cell, rows in observations.items() if i in rows] for i in BASELINES
        },
        "distinct_ordered_pairs_considered": len(CELLS) * (len(CELLS) - 1),
        "pairs_with_aligned_baselines": len(pairs),
        "pairs_with_aligned_baselines_and_200_cycle_follow_up": sum(
            p["future_gap_pp"] is not None for p in pairs),
        "pairs_with_capacity_gap_at_most_1_pp": len(capacity_matches),
        "capacity_matches_with_200_cycle_follow_up": len(complete),
        "capacity_matches_with_spectrum_gap_at_most_5_pct": len(matches),
        "joint_matches_with_200_cycle_follow_up": sum(p["future_gap_pp"] is not None for p in matches),
        "capacity_matches_ordered_by_spectrum_gap": sorted(
            capacity_matches, key=lambda p: p["spectrum_gap_pct"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eis_zip", type=Path)
    parser.add_argument("capacity_zip", type=Path)
    args = parser.parse_args()
    check_archive(args.eis_zip, "9f31069d770d7d323d8e2bf21267afe2")
    check_archive(args.capacity_zip, "0dba677f0beeb15b450ef35f5b4faac8")
    with ZipFile(args.eis_zip) as eis, ZipFile(args.capacity_zip) as capacity:
        print(json.dumps(audit(eis, capacity), indent=2))
