#!/usr/bin/env python3
"""Check the RFD4 sets' sequence ids against every map that has handed out ids (docs/rfd4-sets.md).

A map is ``seq_id<TAB>sequence``; the id's letter is the molecule type, its number comes from one counter shared by all maps.
Streams the other maps (the release's has 2e7 lines) and holds only the rfd4 map. Fails if

* the rfd4 map repeats an id, a number or a (type, sequence);
* the rfd4 map does not give a sequence the id of the first of the other maps (in the order given) that holds it;
* an id number the rfd4 map uses is used by another map for another (type, sequence);
* a sequence no other map holds is numbered at or below the highest number of the other maps;
* a number reaches the range of the record-local ids (``transforms.rfd4_attach.CUSTOM_BASE``).

Run on a compute node: python scripts/rfd4/check_seq_ids.py <rfd4 map> <other map> [<other map> ...]
"""

from __future__ import annotations

import sys
from pathlib import Path

from structcooker.instructions.transforms.rfd4_attach import CUSTOM_BASE


def read_map(path: str):  # noqa: ANN201
    """Yield ``(seq_id, number, "<type letter><sequence>")`` of a map."""
    with Path(path).open() as handle:
        for line in handle:
            seq_id, sequence = line.rstrip("\n").split("\t")
            yield seq_id, int(seq_id[1:]), seq_id[0] + sequence


def main() -> int:
    mine_path, *others = sys.argv[1:]
    by_key: dict[str, str] = {}
    by_number: dict[int, str] = {}
    errors: list[str] = []
    for seq_id, number, key in read_map(mine_path):
        if key in by_key:
            errors.append(f"sequence twice in the rfd4 map: {by_key[key]} {seq_id}")
        if number in by_number:
            errors.append(f"number twice in the rfd4 map: {number}")
        by_key[key] = seq_id
        by_number[number] = key
    held: set[str] = set()  # rfd4 keys another map holds
    top = 0
    second = 0  # rfd4 sequences that have another id in a later map
    for path in others:
        n = 0
        for seq_id, number, key in read_map(path):
            n += 1
            top = max(top, number)
            if key in by_key:
                if key not in held and by_key[key] != seq_id:
                    errors.append(
                        f"not the first map's id: {seq_id} ({path}) vs {by_key[key]}"
                    )
                elif by_key[key] != seq_id:
                    second += 1
                held.add(key)
            if number in by_number and by_number[number] != key:
                errors.append(f"one number, two sequences: {seq_id} ({path})")
        print(f"{path}: {n} ids, highest number so far {top}")
    new = [int(by_key[k][1:]) for k in by_key.keys() - held]
    low = [n for n in new if n <= top]
    if low:
        errors.append(
            f"{len(low)} new sequences are numbered at or below {top}, e.g. {min(low)}"
        )
    if max(top, max(by_number)) >= CUSTOM_BASE:
        errors.append("the shared counter reached the record-local range")
    print(
        f"rfd4 map: {len(by_key)} ids; {len(held)} reused from the other maps, {len(new)} new"
        + (f" in {min(new)}..{max(new)}" if new else "")
    )
    print(f"{second} rfd4 sequences have a second id in a later map (not used)")
    for e in errors[:20]:
        print("ERROR", e)
    print(f"errors: {len(errors)}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
