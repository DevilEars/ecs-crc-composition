#!/usr/bin/env python3
"""01_fetch.py: download the single-cell series in config.yaml from GEO (about 1.4 GB).

Each file is streamed to data/raw/geo and recorded in data/raw/MANIFEST.json; files already
recorded with a matching hash are not downloaded again.
"""

from research.config import load_config
from research.fetch import geo_supplementary


def main() -> None:
    sc = load_config()["single_cell"]
    files = [
        (acc, spec[k])
        for acc, spec in sc["lee"].items()
        for k in ("counts", "annotation")
    ]
    files += [
        (acc, spec[k])
        for acc, spec in sc["pelka"].items()
        for k in ("counts", "clusters", "metadata")
    ]
    for acc, name in files:
        path = geo_supplementary(acc, name)
        print(f"{acc}: {path}")


if __name__ == "__main__":
    main()
