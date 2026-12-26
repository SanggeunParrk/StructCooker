"""Which deposited polymer chains the unit DB holds, and which it does not.

The unit records name each node's chain instance (``node_chain_ids``, ``<asym>_<operator>``), so the asyms the DB
carries can be compared with the asyms the source assemblies name. Two steps, because the first reads every entry of
the CIF DB and is worth sharding:

    # per shard, over the CIF DB: pdb_id, status, n_asyms, n_asyms_under_cap, asyms, asyms_under_cap
    python chain_coverage.py dump --cif <cif_pdb.lmdb> --ids ids.txt --out asyms_0.tsv --shard 0 --nshard 16
    # once, over the manifest and the dumps
    python chain_coverage.py compare --db <unit/pdb> --dumps 'asyms_*.tsv' --cif <cif_pdb.lmdb>

``dump`` reads the chain table of each assembly straight out of the record: no CIFMol, no operator expansion.
``under_cap`` are the asyms of the assemblies the build actually extracts, so the chains the chain cap leaves out are
counted apart from the rest.

``compare`` splits what is missing three ways: only in assemblies over the chain cap; another chain of the same entity
is stored (the complex is in the DB under the asym of the placement the copy index kept); in no unit at all.
See docs/unit-db.md, "Which polymer chains the DB holds".
"""

from __future__ import annotations

import argparse
import csv
import glob
import sys
import traceback
from pathlib import Path

from datacooker.lmdb.sharded import open_env

from structcooker.instructions.transforms.codecs import from_bytes
from structcooker.instructions.unit.units import (
    NA_TYPES,
    entry_pdb_id,
    select_assembly_keys,
)


def _is_polymer(entity_type: object) -> bool:
    t = str(entity_type)
    return t.startswith("polypeptide") or t in NA_TYPES


def _chain_table(entry: dict, key: str):
    """chain_id, entity_id and entity_type of one assembly, read off the stored record."""
    nodes = entry["assembly_dict"][key]["chains"]["nodes"]
    return (
        nodes["chain_id"]["value"],
        nodes["entity_id"]["value"],
        nodes["entity_type"]["value"],
    )


def dump(args: argparse.Namespace) -> None:
    """Polymer asyms of every entry, over all its assemblies."""
    ids = [line.strip() for line in open(args.ids) if line.strip() and not line.startswith("#")]
    ids = ids[args.shard :: args.nshard]
    env = open_env(args.cif, readonly=True, lock=False, readahead=False)
    with open(args.out, "w") as fh:
        for i, pid in enumerate(ids):
            try:
                with env.begin() as txn:
                    raw = txn.get(pid.encode())
                if raw is None:
                    fh.write(f"{pid}\tNONE\t0\t0\t\t\n")
                    continue
                entry = from_bytes(bytes(raw))
                name = entry_pdb_id(entry["metadata_dict"])
                every: set[str] = set()
                under: set[str] = set()
                for key in select_assembly_keys(entry["assembly_dict"]):
                    chain_id, _, entity_type = _chain_table(entry, key)
                    here = {
                        str(c).split("_")[0]
                        for c, t in zip(chain_id, entity_type, strict=True)
                        if _is_polymer(t)
                    }
                    every |= here
                    if sum(_is_polymer(t) for t in entity_type) <= args.cap:
                        under |= here
                fh.write(
                    f"{name}\tOK\t{len(every)}\t{len(under)}\t"
                    f"{','.join(sorted(every))}\t{','.join(sorted(under))}\n"
                )
                del entry
            except Exception as exc:  # noqa: BLE001
                fh.write(f"{pid}\tERROR\t0\t0\t\t{exc!r:.150}\n")
                print(traceback.format_exc()[-300:], file=sys.stderr)
            if i % 500 == 0:
                fh.flush()
                print(f"{i}/{len(ids)}", file=sys.stderr, flush=True)


def _held(db: Path) -> dict[str, set[str]]:
    """Polymer asyms the stored units carry, per entry."""
    out: dict[str, set[str]] = {}
    with open(db / "manifest.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            seen = out.setdefault(row["pdb_id"], set())
            for kind, cid in zip(
                row["node_kinds"].split("|"), row["node_chain_ids"].split("|"), strict=True
            ):
                if kind in ("protein", "na"):
                    seen.add(cid.rsplit("_", 1)[0])
    return out


def compare(args: argparse.Namespace) -> None:
    """Count the deposited polymer chains the DB does not hold, by reason."""
    held = _held(Path(args.db))
    missing: dict[str, set[str]] = {}
    chains = entries = 0
    cap_only = 0
    for path in sorted(glob.glob(args.dumps)):
        for line in open(path):
            part = line.rstrip("\n").split("\t")
            if len(part) < 6 or part[1] != "OK":
                continue
            entries += 1
            every = set(part[4].split(",")) if part[4] else set()
            under = set(part[5].split(",")) if part[5] else set()
            chains += len(every)
            gone = every - held.get(part[0], set())
            cap_only += len(gone - under)
            if gone & under:
                missing[part[0]] = gone & under
    # of what the cap does not explain: is another chain of the same entity stored?
    env = open_env(args.cif, readonly=True, lock=False, readahead=False)
    sibling = orphan = 0
    orphans: list[tuple[str, str]] = []
    for pdb in sorted(missing):
        with env.begin() as txn:
            raw = txn.get(pdb.encode())
        entry = from_bytes(bytes(raw))
        entity = {}
        for key in select_assembly_keys(entry["assembly_dict"]):
            chain_id, entity_id, entity_type = _chain_table(entry, key)
            for c, e, t in zip(chain_id, entity_id, entity_type, strict=True):
                if _is_polymer(t):
                    entity[str(c).split("_")[0]] = str(e)
        stored = {entity[a] for a in held.get(pdb, ()) if a in entity}
        for asym in sorted(missing[pdb]):
            if entity.get(asym) in stored:
                sibling += 1
            else:
                orphan += 1
                orphans.append((pdb, asym))
        del entry
    print(f"entries {entries}, deposited polymer chains {chains}")
    print(f"in no stored unit: {cap_only + sibling + orphan}")
    print(f"  only in assemblies over the chain cap: {cap_only}")
    print(f"  another chain of the same entity is stored: {sibling}")
    print(f"  in no unit at all: {orphan} ({len({p for p, _ in orphans})} entries)")
    if args.orphans:
        Path(args.orphans).write_text("".join(f"{p}\t{a}\n" for p, a in orphans))
        print(f"written: {args.orphans}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dump")
    d.add_argument("--cif", required=True)
    d.add_argument("--ids", required=True)
    d.add_argument("--out", required=True)
    d.add_argument("--shard", type=int, default=0)
    d.add_argument("--nshard", type=int, default=1)
    d.add_argument("--cap", type=int, default=300, help="assembly.max_polymer_chains of the build")
    d.set_defaults(func=dump)
    c = sub.add_parser("compare")
    c.add_argument("--db", required=True, help="the unit DB directory, holding manifest.tsv")
    c.add_argument("--dumps", required=True, help="glob of the dump TSVs")
    c.add_argument("--cif", required=True)
    c.add_argument("--orphans", help="write the chains in no unit at all here")
    c.set_defaults(func=compare)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
