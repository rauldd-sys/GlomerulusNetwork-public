# /// script
# requires-python = ">=3.9"
# dependencies = ["geofetch"]
# ///
"""Download a GEO accession into data/geo_downloads/<GSE>/.

Fetches SOFT metadata + PEP via geofetch, then always grabs series-level
supplementary files (which geofetch skips) directly from NCBI FTP.

Usage:
    uv run python geo_download.py GSE255489
"""
import argparse
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DEST = REPO_ROOT / "data" / "geo_downloads"


def series_suppl_urls(soft_path: Path) -> list[str]:
    urls = []
    for line in soft_path.read_text().splitlines():
        m = re.match(r"!Series_supplementary_file\s*=\s*(\S+)", line)
        if m and m.group(1).lower() != "none":
            urls.append(m.group(1).replace("ftp://", "https://"))
    return urls


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("accession")
    ap.add_argument("--dest", default=str(DEFAULT_DEST))
    args = ap.parse_args()

    dest_root = Path(args.dest)
    dest_root.mkdir(parents=True, exist_ok=True)
    acc_dir = dest_root / args.accession

    # Raw/SRA mode + --just-metadata: produces SOFT + PEP without pulling FASTQs.
    # We fetch series-level supplementary files ourselves below.
    cmd = ["geofetch", "-i", args.accession, "-n", args.accession,
           "-m", str(dest_root), "--geo-folder", str(dest_root),
           "--just-metadata"]
    rc = subprocess.call(cmd)
    if rc != 0:
        return rc

    soft = acc_dir / f"{args.accession}_GSE.soft"
    if not soft.exists():
        print(f"[warn] no SOFT file at {soft}, skipping supplementary download")
        return 0

    for url in series_suppl_urls(soft):
        target = acc_dir / Path(url).name
        if target.exists():
            print(f"[skip] {target.name} already exists")
            continue
        print(f"[get]  {url}")
        urllib.request.urlretrieve(url, target)

    return 0


if __name__ == "__main__":
    sys.exit(main())
