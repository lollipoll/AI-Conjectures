"""Test exact two-dimensional crossing identifiability on a segmented CT volume."""

import argparse
import csv
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
from pathlib import Path
import sys

from ortools.sat.python import cp_model


BASE = ((1, 0), (0, 1), (1, -1), (1, 1))
EXTRA = ((1, 2), (1, -2), (2, 1), (2, -1))
DATA_SHA256 = "3c0181468fe72bee48370f6bbe97e602f3c4404ad70ad08bda6269c1708d8ee1"


@lru_cache(maxsize=None)
def lines(side, direction):
    dx, dy = direction
    buckets = defaultdict(list)
    for y in range(side):
        for x in range(side):
            buckets[dx*x + dy*y].append(y*side + x)
    return tuple(tuple(line) for _, line in sorted(buckets.items()))


def project(mask, side, direction):
    return tuple(sum((mask >> pos) & 1 for pos in line) for line in lines(side, direction))


def crosses(mask, side):
    seen = {y*side for y in range(side) if mask & (1 << (y*side))}
    stack = list(seen)
    while stack:
        pos = stack.pop()
        y, x = divmod(pos, side)
        if x == side - 1:
            return True
        for u, v in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
            q = v*side + u
            if 0 <= u < side and 0 <= v < side and q not in seen and mask & (1 << q):
                seen.add(q)
                stack.append(q)
    return False


def measurement_model(side, observations):
    model = cp_model.CpModel()
    pixels = [model.new_bool_var(f"p{i}") for i in range(side**2)]
    for direction, counts in observations.items():
        for line, count in zip(lines(side, direction), counts, strict=True):
            model.add(sum(pixels[i] for i in line) == count)
    return model, pixels


def feasibility(side, observations, want_crossing):
    model, pixels = measurement_model(side, observations)
    # A closed top-bottom 8-neighbor barrier and an open left-right 4-neighbor
    # crossing are complementary. To force either, forbid the other by a cut.
    # The reach variables may include extra sites, but must include every
    # reachable traversable site, and must exclude the opposite boundary.
    moves = [(1, 0), (0, 1)]
    traversable = pixels
    if want_crossing:
        traversable = [p.Not() for p in pixels]
        moves.extend([(1, 1), (1, -1)])
    reached = [model.new_bool_var(f"r{i}") for i in range(side**2)]
    for pos, mark in enumerate(reached):
        y, x = divmod(pos, side)
        axis = y if want_crossing else x
        model.add_implication(mark, traversable[pos])
        if axis == 0:
            model.add_implication(traversable[pos], mark)
        if axis == side - 1:
            model.add(mark == 0)
        for dx, dy in moves:
            u, v = x+dx, y+dy
            if 0 <= u < side and 0 <= v < side:
                other = v*side + u
                model.add_bool_or([mark.Not(), traversable[other].Not(), reached[other]])
                model.add_bool_or([reached[other].Not(), traversable[pos].Not(), mark])

    status, mask = solve(model, pixels, side, observations)
    if mask is not None:
        assert crosses(mask, side) == want_crossing
    return status, mask


def solve(model, pixels, side, observations):
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 0
    solver.parameters.max_deterministic_time = 1.0
    status = solver.solve(model)
    if status == cp_model.INFEASIBLE:
        return "impossible", None
    if status == cp_model.UNKNOWN:
        return "unknown", None
    if status not in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        raise RuntimeError(solver.status_name(status))
    mask = sum(1 << i for i, p in enumerate(pixels) if solver.value(p))
    assert all(project(mask, side, d) == counts for d, counts in observations.items())
    return "feasible", mask


def other_image(side, observations, reference):
    model, pixels = measurement_model(side, observations)
    model.add_bool_or([p.Not() if reference & (1 << i) else p for i, p in enumerate(pixels)])
    status, mask = solve(model, pixels, side, observations)
    if mask is not None:
        assert mask != reference
    return status


def classify(side, observations):
    open_status, open_mask = feasibility(side, observations, True)
    blocked_status, blocked_mask = feasibility(side, observations, False)
    if open_status == blocked_status == "impossible":
        raise ValueError("Inconsistent projection data")
    if open_status == blocked_status == "feasible":
        return "ambiguous", (open_mask, blocked_mask)
    if open_status == "impossible" and blocked_status == "feasible":
        return "certified blocked", None
    if blocked_status == "impossible" and open_status == "feasible":
        return "certified open", None
    return "unresolved", None


def choose_view(witnesses, side):
    def disagreement(direction):
        a, b = (project(mask, side, direction) for mask in witnesses)
        return sum(abs(i-j) for i, j in zip(a, b))
    return max(EXTRA, key=disagreement)


def evaluate(mask, side):
    observations = {d: project(mask, side, d) for d in BASE}
    base, witnesses = classify(side, observations)
    result = {"four_views": base, "adaptive_view": "", "adaptive_fifth": "", "fixed_fifth": "",
              "open_witness_hex": "", "blocked_witness_hex": ""}
    if witnesses is not None:
        result["open_witness_hex"], result["blocked_witness_hex"] = map(hex, witnesses)
        adaptive = choose_view(witnesses, side)
        result["adaptive_view"] = f"{adaptive[0]},{adaptive[1]}"
        labels = {}
        for direction in dict.fromkeys((adaptive, EXTRA[0])):
            fifth = {**observations, direction: project(mask, side, direction)}
            labels[direction], _ = classify(side, fifth)
        result["adaptive_fifth"] = labels[adaptive]
        result["fixed_fifth"] = labels[EXTRA[0]]
    horizontal = side in observations[0, 1]
    empty_column = 0 in observations[1, 0]
    result["simple_rule"] = "open" if horizontal else "blocked" if empty_column else ""
    two = {d: observations[d] for d in BASE[:2]}
    two_label, two_witnesses = classify(side, two)
    result["two_views"] = two_label
    # Certified decisions persist when consistent measurements are added.
    result["three_views"] = two_label
    if not two_label.startswith("certified"):
        three = {**two, BASE[2]: observations[BASE[2]]}
        result["three_views"], _ = classify(side, three)
    result["two_open_hex"] = result["two_blocked_hex"] = ""
    if two_witnesses is not None:
        result["two_open_hex"], result["two_blocked_hex"] = map(hex, two_witnesses)
    result["other_four_view_image"] = other_image(side, observations, mask)
    truth = "open" if crosses(mask, side) else "blocked"
    assert not result["simple_rule"] or result["simple_rule"] == truth
    for key in ("two_views", "three_views", "four_views", "adaptive_fifth", "fixed_fifth"):
        if result[key].startswith("certified"):
            assert result[key] == f"certified {truth}"
    return {"reference_hex": hex(mask), "pores": mask.bit_count(), "reference": truth, **result}


def tiles(volume):
    width = 748
    depth = 1234
    side = 16
    origins = [width//4 + ((2*i+1)*(width//2))//16 - side//2 for i in range(8)]
    for z in (depth//4, depth//2, 3*depth//4):
        volume.seek(z * width**2)
        plane = volume.read(width**2)
        if len(plane) != width**2 or set(plane) - {0, 1}:
            raise ValueError("Unexpected binary CT slice")
        for y in origins:
            for x in origins:
                mask = sum(1 << (j*side+i) for j in range(side) for i in range(side)
                           if plane[(y+j)*width+x+i] == 0)
                yield z, y, x, mask


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Author's .raw volume or the pilot CSV containing the extracted reference tiles")
    args = parser.parse_args()
    from_csv = args.input.suffix == ".csv"
    with args.input.open("r" if from_csv else "rb") as f:
        if from_csv:
            samples = ((int(row["z"]), int(row["y"]), int(row["x"]), int(row["reference_hex"], 16))
                       for row in csv.DictReader(f))
        else:
            if hashlib.file_digest(f, "sha256").hexdigest() != DATA_SHA256:
                raise ValueError("Expected Chung's Berea CT binary .raw member")
            samples = tiles(f)
        counts = Counter()
        writer = None
        for z, y, x, mask in samples:
            result = {"z": z, "y": y, "x": x, **evaluate(mask, 16)}
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=result, lineterminator="\n")
                writer.writeheader()
            writer.writerow(result)
            counts[result["four_views"]] += 1
    print(dict(counts), file=sys.stderr)


if __name__ == "__main__":
    main()
