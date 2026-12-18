#!/usr/bin/env python3
"""Convert curvature-baseline log weights to paper-resolution score bins."""

from __future__ import annotations

import argparse
import csv
import math
import pathlib
from collections import defaultdict


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--profiles", type=pathlib.Path, required=True)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--bin-size", type=int, default=250)
    parser.add_argument(
        "--gaussian-fwhm-bp",
        type=float,
        default=1600.0,
        help="Gaussian smoothing FWHM; use 0 to disable (paper default is 1600 bp)",
    )
    args = parser.parse_args()
    if args.bin_size <= 0:
        raise SystemExit("--bin-size must be positive")
    if not math.isfinite(args.gaussian_fwhm_bp) or args.gaussian_fwhm_bp < 0.0:
        raise SystemExit("--gaussian-fwhm-bp must be finite and non-negative")
    grouped = defaultdict(list)
    with args.profiles.open(newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"construct_id", "position_bp", "propensity"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"missing profile columns: {sorted(missing)}")
        for line, row in enumerate(reader, 2):
            try:
                construct = row["construct_id"]
                position = int(row["position_bp"])
                score = float(row["propensity"])
            except (KeyError, ValueError) as error:
                raise SystemExit(f"line {line}: malformed profile row: {error}") from error
            if not math.isfinite(score) or position < 0:
                raise SystemExit(f"line {line}: score must be finite and position non-negative")
            grouped[construct].append((position, score))
    binned = {}
    for construct, values in grouped.items():
        maximum = max(score for _, score in values)
        bins = defaultdict(list)
        for position, score in values:
            start = (position // args.bin_size) * args.bin_size
            bins[start].append(math.exp(score - maximum))
        centers = sorted(bins)
        raw = [sum(bins[start]) / len(bins[start]) for start in centers]
        if args.gaussian_fwhm_bp > 0.0 and len(raw) > 1:
            sigma = args.gaussian_fwhm_bp / 2.354820045 / args.bin_size
            smooth = []
            for index in range(len(raw)):
                weights = [math.exp(-0.5 * ((index - other) / sigma) ** 2) for other in range(len(raw))]
                smooth.append(sum(value * weight for value, weight in zip(raw, weights)) / sum(weights))
            raw = smooth
        mean = sum(raw) / len(raw)
        binned[construct] = [(start, start + args.bin_size, value / mean) for start, value in zip(centers, raw)]
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["construct_id", "bin_start_bp", "bin_end_bp", "score"])
        for construct in sorted(binned):
            for start, end, score in binned[construct]:
                writer.writerow([construct, start, end, f"{score:.12g}"])
    print(f"bins\t{sum(len(values) for values in binned.values())}")
    print(f"output\t{args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

