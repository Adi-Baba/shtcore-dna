#!/usr/bin/env python3
"""Extract named DNA inserts from the eLife supplementary DOCX.

The paper publishes construct sequences in Supplementary file 2. This helper
keeps sequence identity/provenance separate from the still-unavailable raw
plectoneme-density labels; it does not scrape values from plotted figures.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import re
import zipfile
from xml.etree import ElementTree

NAMES = [
    "SeqA",
    "SeqB",
    "SeqC",
    "seqCopy A-G mutation",
    "seqCopy A-T mutation",
    "seqCopy",
    "SeqB -base shuffle",
    "SeqB -AT-tracts shuffle",
    "curved250",
    "TSS- rrsB",
    "TSS- polA",
    "AT-0.25 kb",
    "AT-0.5 kb",
    "AT- 1kb",
    "AT- 3 kb",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--docx", type=pathlib.Path, required=True)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    args = parser.parse_args()
    text = read_docx(args.docx)
    extracted = extract(text)
    if not extracted:
        raise SystemExit("no named sequences found")
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["construct_id", "sequence", "source", "control_class"])
        for name, sequence in extracted:
            writer.writerow([name, sequence, "eLife 7:e36557 Supplementary file 2", classify(name)])
    print(f"extracted\t{len(extracted)}")
    print(f"output\t{args.output}")
    return 0


def read_docx(path: pathlib.Path) -> str:
    with zipfile.ZipFile(path) as archive:
        root = ElementTree.fromstring(archive.read("word/document.xml"))
    text = " ".join(node.text or "" for node in root.iter() if node.tag.endswith("}t"))
    return re.sub(r"\s+", " ", text)


def extract(text: str) -> list[tuple[str, str]]:
    ordered = sorted(NAMES, key=len, reverse=True)
    starts = []
    for name in ordered:
        match = re.search(re.escape(name) + r"\s*\(", text, flags=re.IGNORECASE)
        if match:
            starts.append((match.start(), name, match.end()))
    starts.sort()
    result = []
    for index, (_, name, end) in enumerate(starts):
        stop = starts[index + 1][0] if index + 1 < len(starts) else len(text)
        segment = text[end:stop]
        # Keep only complete A/C/G/T words. Figure captions and labels are
        # intentionally dropped; the next named construct is the boundary.
        chunks = re.findall(r"\b[ACGT]+\b", segment, flags=re.IGNORECASE)
        sequence = "".join(chunks).upper()
        if len(sequence) >= 20:
            result.append((name, sequence))
    dedup = {}
    for name, sequence in result:
        dedup[name] = sequence
    return list(dedup.items())


def classify(name: str) -> str:
    lower = name.lower()
    if "shuffle" in lower:
        return "shuffle_control"
    if "mutation" in lower:
        return "mutation_control"
    if lower.startswith("at-"):
        return "at_insert_control"
    if "curved" in lower:
        return "curvature_design"
    return "published_construct"


if __name__ == "__main__":
    raise SystemExit(main())

