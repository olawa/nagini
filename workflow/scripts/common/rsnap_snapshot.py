#!/usr/bin/env python3
"""Snapshot of the reads over the first region of the design BED, as a PNG.

The picture is a QC aid for the workbook, not a deliverable that anything
depends on, so a missing rsnap binary or a failed render leaves an empty PNG
and a line in the log instead of failing the run. The report skips an empty
image.
"""

from __future__ import annotations

import argparse
import os
import shlex
import shutil
import subprocess
import sys


def chrom_length(fai_path, chrom):
    """Length of a contig from a FASTA index, or None when it is not there."""
    try:
        with open(fai_path) as handle:
            for line in handle:
                fields = line.split("\t")
                if fields[0] == chrom and len(fields) > 1:
                    return int(fields[1])
    except (OSError, ValueError):
        pass
    return None


def snapshot_region(chrom, start, end, flank, max_target, length=None):
    """Window of the target plus a flank on each side, as 'chrom:start-end' (1-based).

    A target longer than max_target is cut to its first max_target bases, so a
    large design region still gives a readable picture.
    """
    end = min(end, start + max_target)
    first = max(start + 1 - flank, 1)
    last = end + flank
    if length:
        last = min(last, length)
    return f"{chrom}:{first}-{last}"


def first_region(bed_path):
    """The first BED interval as (chrom, start, end), 0-based half-open, or None."""
    with open(bed_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    return parts[0], int(parts[1]), int(parts[2])
                except ValueError:
                    continue
    return None


def command(args, region):
    cmd = [
        args.binary, "-b", args.bam, "-p", region, "-r", args.ref, "-o", args.output,
        "--margin", "0", "--width", str(args.width), "--height", str(args.height),
    ]
    if args.extra:
        cmd += shlex.split(args.extra)
    return cmd


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", required=True)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--ref", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--flank", type=int, default=10000)
    parser.add_argument("--max-target", type=int, default=50000)
    parser.add_argument("--width", type=int, default=1400)
    parser.add_argument("--height", type=int, default=900)
    parser.add_argument("--extra", default="")
    args = parser.parse_args(argv)

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    open(args.output, "wb").close()

    if not (shutil.which(args.binary) or (os.path.isfile(args.binary) and os.access(args.binary, os.X_OK))):
        print(f"rsnap not found ({args.binary}); no snapshot made", file=sys.stderr)
        return 0
    target = first_region(args.bed)
    if not target:
        print(f"no region in {args.bed}; no snapshot made", file=sys.stderr)
        return 0
    chrom, start, end = target
    region = snapshot_region(
        chrom, start, end, args.flank, args.max_target, chrom_length(args.ref + ".fai", chrom)
    )
    cmd = command(args, region)
    print("+ " + " ".join(shlex.quote(c) for c in cmd), flush=True)
    if subprocess.run(cmd).returncode != 0:
        print("rsnap failed; leaving an empty snapshot", file=sys.stderr)
        open(args.output, "wb").close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
