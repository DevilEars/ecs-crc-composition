"""Fetch public data or skip cleanly when offline."""

from pathlib import Path

import requests

from research.manifest import is_current, record_download


def fetch(url: str, dest: Path) -> bool:
    """Download url to dest. Return True on success, False if skipped (no network)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        resp = requests.get(url, timeout=10)
        resp.raise_for_status()
        dest.write_bytes(resp.content)
        record_download(url, dest)
        return True
    except requests.RequestException, OSError:
        # Skip cleanly when offline or unreachable.
        return False


GEO_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}nnn/{acc}/suppl/{file}"


def geo_supplementary(
    accession: str, filename: str, dest_dir: Path = Path("data/raw/geo")
) -> Path:
    """Stream one of a GEO series' supplementary files to dest_dir and record it.

    Large files (single-cell matrices run to gigabytes) are written in chunks, never held in
    memory. A file already recorded with a matching hash is not downloaded again.
    """
    dest = dest_dir / filename
    if is_current(dest):
        return dest
    url = GEO_SUPPL.format(stub=accession[:-3], acc=accession, file=filename)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with tmp.open("wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    tmp.replace(dest)
    record_download(url, dest)
    return dest
