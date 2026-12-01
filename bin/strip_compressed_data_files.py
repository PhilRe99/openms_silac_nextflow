#!/usr/bin/env python3

import re
import sys

GZIPPED = re.compile(r"(?i)(\.(?:raw|mzml))\.gz$")


def main(source, target):
    with open(source, newline="") as handle:
        lines = handle.read().splitlines()

    header = lines[0].split("\t")
    columns = [i for i, name in enumerate(header) if name.strip().lower() == "comment[data file]"]
    if not columns:
        raise SystemExit(f"{source} has no comment[data file] column")

    output = [lines[0]]
    for line in lines[1:]:
        fields = line.split("\t")
        for i in columns:
            if i < len(fields):
                fields[i] = GZIPPED.sub(r"\1", fields[i].strip())
        output.append("\t".join(fields))

    with open(target, "w", newline="") as handle:
        handle.write("\n".join(output) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:3])
