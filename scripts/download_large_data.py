#!/usr/bin/env python3
"""
Fetch the one input file that is too large to store in this git repository:

    data/Synoptic/ivt_hourly_everest_bilin.nc  (~167 MB)

It holds the full multi-decade hourly integrated-vapour-transport (IVT) and
500 hPa temperature record at the Everest grid point, used by
notebooks/PlotSynoptic.ipynb to compute a climatological extreme-value
threshold. No other notebook in this repository needs it.

--- For the repository maintainer ---
Upload the file to a long-term, versioned host (Zenodo and OSF both issue a
permanent DOI/URL for free and have no practical size limit) and paste the
resulting direct-download URL into DOWNLOAD_URL below.

--- For everyone else ---
    python scripts/download_large_data.py
"""

from __future__ import annotations

import hashlib
import sys
import urllib.request
from pathlib import Path

# TODO(maintainer): replace with the permanent download URL once the file
# has been uploaded (e.g. a Zenodo record's direct file link).
DOWNLOAD_URL = ""

# Optional integrity check — fill in once DOWNLOAD_URL is set, e.g. via
# `shasum -a 256 ivt_hourly_everest_bilin.nc`. Leave blank to skip.
SHA256 = ""

DEST = Path(__file__).resolve().parent.parent / "data" / "Synoptic" / "ivt_hourly_everest_bilin.nc"


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    if not DOWNLOAD_URL:
        print(
            "DOWNLOAD_URL is not set in scripts/download_large_data.py.\n"
            "Ask the repository maintainer for the data-hosting link, or\n"
            "place ivt_hourly_everest_bilin.nc manually at:\n"
            f"  {DEST}",
            file=sys.stderr,
        )
        return 1

    if DEST.exists():
        print(f"Already present: {DEST}")
        return 0

    DEST.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {DOWNLOAD_URL} -> {DEST} ...")

    def _progress(block_num, block_size, total_size):
        if total_size <= 0:
            return
        done = min(block_num * block_size, total_size)
        pct = 100 * done / total_size
        print(f"\r  {done / 1e6:8.1f} / {total_size / 1e6:.1f} MB ({pct:5.1f}%)", end="")

    urllib.request.urlretrieve(DOWNLOAD_URL, DEST, reporthook=_progress)
    print()

    if SHA256:
        print("Verifying checksum...")
        actual = sha256_of(DEST)
        if actual != SHA256:
            DEST.unlink(missing_ok=True)
            print(f"Checksum mismatch! expected {SHA256}, got {actual}", file=sys.stderr)
            return 1
        print("Checksum OK.")

    print("Done.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
