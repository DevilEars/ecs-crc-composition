"""Record downloads in data/raw/MANIFEST.json."""

import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path


def file_sha256(path: Path) -> str:
    """SHA-256 of a file, read in chunks so that large files fit in memory."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def is_current(
    path: Path, manifest_path: Path = Path("data/raw/MANIFEST.json")
) -> bool:
    """True when path exists and its latest manifest record has the same hash."""
    if not path.exists() or not manifest_path.exists():
        return False
    with manifest_path.open() as f:
        records = [r for r in json.load(f) if r["path"] == str(path)]
    return bool(records) and records[-1]["sha256"] == file_sha256(path)


def record_download(
    url: str, path: Path, manifest_path: Path = Path("data/raw/MANIFEST.json")
) -> None:
    """Append a download record with URL, date and SHA-256."""
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    if manifest_path.exists():
        with manifest_path.open() as f:
            manifest = json.load(f)
    else:
        manifest = []
    sha256 = file_sha256(path)
    manifest.append(
        {
            "url": url,
            "path": str(path),
            "date": datetime.now(UTC).isoformat(),
            "sha256": sha256,
        }
    )
    with manifest_path.open("w") as f:
        json.dump(manifest, f, indent=2)
