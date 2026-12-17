"""Check the preserved original files in the Git-ready 1.7.7 layout."""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
manifest = json.loads((root / "release/preserved_files.json").read_text())
for name, expected in manifest.items():
    path = root / name
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit(f"Missing or changed original file: {name}")
print(f"Verified {len(manifest)} preserved files from MOBS Core 1.7.7")
