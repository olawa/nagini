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


def first_region(bed_path):
    """The first BED interval as an rsnap region 'chrom:start-end' (1-based), or None."""
    with open(bed_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    return f"{parts[0]}:{int(parts[1]) + 1}-{int(parts[2])}"
                except ValueError:
                    continue
    return None


def command(args, region):
    cmd = [
        args.binary, "-b", args.bam, "-p", region, "-r", args.ref, "-o", args.output,
        "--margin", str(args.margin), "--width", str(args.width), "--height", str(args.height),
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
    parser.add_argument("--margin", type=int, default=200)
    parser.add_argument("--width", type=int, default=1400)
    parser.add_argument("--height", type=int, default=900)
    parser.add_argument("--extra", default="")
    args = parser.parse_args(argv)

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    open(args.output, "wb").close()

    if not (shutil.which(args.binary) or (os.path.isfile(args.binary) and os.access(args.binary, os.X_OK))):
        print(f"rsnap not found ({args.binary}); no snapshot made", file=sys.stderr)
        return 0
    region = first_region(args.bed)
    if not region:
        print(f"no region in {args.bed}; no snapshot made", file=sys.stderr)
        return 0
    cmd = command(args, region)
    print("+ " + " ".join(shlex.quote(c) for c in cmd), flush=True)
    if subprocess.run(cmd).returncode != 0:
        print("rsnap failed; leaving an empty snapshot", file=sys.stderr)
        open(args.output, "wb").close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
