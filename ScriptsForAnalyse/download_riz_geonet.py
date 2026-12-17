#!/usr/bin/env python3
"""
Download GeoNet broadband miniSEED for one station, day by day, from AWS S3.

Bucket layout:
    s3://geonet-open-data/waveforms/miniseed/<YEAR>/<YEAR>.<DOY>/<STATION>.<NETWORK>/

Default: station RIZ, network NZ, days 1-100 of 2026.

Requires the AWS CLI (no credentials needed, uses --no-sign-request).

Usage:
    python download_riz_geonet.py
    python download_riz_geonet.py --start-doy 1 --end-doy 100 --channels HH BH
    python download_riz_geonet.py --list-only
    python download_riz_geonet.py --dry-run
"""

import argparse
import os
import shutil
import subprocess
import sys

BUCKET = "s3://geonet-open-data/waveforms/miniseed"


def s3_list(prefix):
    """Return (filename, size) tuples under an S3 prefix; empty list if none."""
    result = subprocess.run(
        ["aws", "s3", "ls", "--no-sign-request", prefix],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        # aws returns 1 for an empty/nonexistent prefix; anything else is a real error
        if result.returncode != 1 or result.stderr.strip():
            print(f"    aws error: {result.stderr.strip()}")
        return []
    files = []
    for line in result.stdout.splitlines():
        parts = line.split()
        if len(parts) == 4:  # date time size name (skips "PRE dir/" lines)
            files.append((parts[3], int(parts[2])))
    return files


def s3_copy(src, dst):
    result = subprocess.run(
        ["aws", "s3", "cp", "--no-sign-request", "--only-show-errors", src, dst],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        print(f"    FAILED: {result.stderr.strip()}")
        return False
    return True


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2026)
    p.add_argument("--start-doy", type=int, default=1)
    p.add_argument("--end-doy", type=int, default=100)
    p.add_argument("--station", default="RIZ")
    p.add_argument("--network", default="NZ")
    p.add_argument("--channels", nargs="*", default=None,
                   help="Only keep files whose name contains one of these "
                        "(e.g. HH BH HHZ). Default: all files.")
    p.add_argument("-o", "--output", default="./geonet_RIZ",
                   help="Output directory (default: ./geonet_RIZ)")
    p.add_argument("--list-only", action="store_true",
                   help="List files for each day without downloading")
    p.add_argument("--dry-run", action="store_true",
                   help="Print the S3 paths that would be listed, run nothing")
    args = p.parse_args()

    if args.dry_run:
        for doy in range(args.start_doy, args.end_doy + 1):
            print(f"{BUCKET}/{args.year}/{args.year}.{doy:03d}/{args.station}.{args.network}/")
        return 0

    if shutil.which("aws") is None:
        print("AWS CLI not found. Install: pip install awscli  (or brew install awscli)")
        return 1

    n_days = n_files = n_missing = n_failed = 0
    total_bytes = 0

    for doy in range(args.start_doy, args.end_doy + 1):
        day = f"{args.year}.{doy:03d}"
        prefix = f"{BUCKET}/{args.year}/{day}/{args.station}.{args.network}/"
        files = s3_list(prefix)

        if args.channels:
            files = [f for f in files if any(c in f[0] for c in args.channels)]

        if not files:
            print(f"[{day}] no data")
            n_missing += 1
            continue

        n_days += 1
        print(f"[{day}] {len(files)} file(s)")

        outdir = os.path.join(args.output, str(args.year), day)
        os.makedirs(outdir, exist_ok=True)

        for name, size in files:
            local = os.path.join(outdir, name)
            if args.list_only:
                print(f"    {name}  {size/1e6:.1f} MB")
                continue
            if os.path.exists(local) and os.path.getsize(local) == size:
                print(f"    skip {name} (already downloaded)")
                n_files += 1
                total_bytes += size
                continue
            if s3_copy(prefix + name, local):
                print(f"    ok   {name}  {size/1e6:.1f} MB")
                n_files += 1
                total_bytes += size
            else:
                n_failed += 1

    print("\n" + "=" * 60)
    print(f"Days with data: {n_days}   Days without: {n_missing}")
    print(f"Files: {n_files}   Failed: {n_failed}   Size: {total_bytes/1e9:.2f} GB")
    print(f"Output: {os.path.abspath(args.output)}")
    return 1 if n_failed else 0


if __name__ == "__main__":
    sys.exit(main())
