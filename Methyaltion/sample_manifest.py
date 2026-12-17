"""Match private annotations to beta files in manifest order."""
import csv
from pathlib import Path


def read_samples(manifest, folder):
    columns = ["filename", "group", "cell_type", "compartment", "tissue"]
    if not manifest.is_file():
        raise FileNotFoundError("The private samples.tsv manifest is required.")
    with manifest.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, []) != columns:
            raise ValueError("Unexpected sample manifest columns.")
        rows = list(reader)
    seen = set()
    for row in rows:
        if len(row) != len(columns) or any(not s.strip() for s in row):
            raise ValueError("Incomplete sample manifest row.")
        name = row[0]
        if (Path(name).name != name or "\\" in name or not name.endswith(".beta")
                or name in seen or not (folder / name).is_file()):
            raise ValueError("Missing, duplicate or invalid beta filename.")
        seen.add(name)
    if not rows or seen != {p.name for p in folder.glob("*.beta") if p.is_file()}:
        raise ValueError("Beta files and manifest do not match.")
    if {row[1] for row in rows} != set("123456"):
        raise ValueError("This analysis requires all six cell groups.")
    return rows
