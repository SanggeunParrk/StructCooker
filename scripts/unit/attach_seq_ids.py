"""Unit DB -> its attached form: ``seq_id`` and ``cluster_id`` on every node.

The ids are the ones ``pdb/cif_attached`` (same release) holds for the same chain: record ``<pdb_id>``, assembly entry
``<assembly>_<model>_<alt>``, chain ``chain_id`` (``asym_oper``). Everything else of a unit record is unchanged. A node whose chain is not
found gets ``""`` and is counted and listed (``<out>.unmatched.tsv``).
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
from collections import Counter, deque
from pathlib import Path

import lmdb
import numpy as np

from structcooker.instructions.transforms.codecs import from_bytes, to_bytes

STATE: dict = {}


def _open(path: str) -> lmdb.Environment:
    return lmdb.open(path, readonly=True, lock=False, readahead=False, subdir=True, max_readers=512)


def _init(unit_db: str, pdb_db: str) -> None:
    STATE["unit"] = _open(unit_db).begin()
    STATE["pdb"] = _open(pdb_db).begin()


def _chains(record: dict, assembly_key: str) -> dict[str, tuple[str, str]]:
    nodes = record[assembly_key]["cifmol_attached_dict"]["chains"]["nodes"]
    ids = nodes["chain_id"]["value"] if "chain_id" in nodes else nodes["id"]["value"]
    return {str(c): (str(s), str(k)) for c, s, k in zip(ids, nodes["seq_id"]["value"], nodes["cluster_id"]["value"], strict=True)}


def _attach(keys: list[str]) -> tuple[list, Counter, list]:
    out, count, missing = [], Counter(), []
    cache: dict[str, dict | None] = {}
    for key in keys:
        unit = from_bytes(bytes(STATE["unit"].get(key.encode())))
        meta = unit["meta"]
        pdb_id = str(meta["pdb_id"])
        if pdb_id not in cache:
            value = STATE["pdb"].get(pdb_id.encode())
            cache[pdb_id] = None if value is None else from_bytes(bytes(value))
        record = cache[pdb_id]
        assembly = f"{meta['assembly_id']}_{meta['model_id']}_{meta['alt_id']}"
        if record is None:
            chains, why = {}, "entry not in cif_attached"
        elif assembly not in record:
            chains, why = {}, f"assembly {assembly} not in cif_attached"
        else:
            chains, why = _chains(record, assembly), "chain not in cif_attached"
        seq_ids, clusters = [], []
        for kind, chain in zip(unit["nodes"]["kind"], unit["nodes"]["chain_id"], strict=True):
            found = chains.get(str(chain))
            count[f"{kind} nodes"] += 1
            if found is None:
                count[f"{kind} unmatched"] += 1
                missing.append((key, str(chain), str(kind), why))
                found = ("", "")
            seq_ids.append(found[0])
            clusters.append(found[1])
        unit["nodes"]["seq_id"] = np.array(seq_ids, dtype=str)
        unit["nodes"]["cluster_id"] = np.array(clusters, dtype=str)
        count["units"] += 1
        out.append((key, to_bytes(unit)))
    return out, count, missing


def _bounded(pool, chunks: list, window: int):
    """Results in order with at most ``window`` chunks in flight: the single writer is slower than the workers and ``imap`` queues without limit."""
    pending: deque = deque()
    for chunk in chunks:
        pending.append(pool.apply_async(_attach, (chunk,)))
        if len(pending) >= window:
            yield pending.popleft().get()
    while pending:
        yield pending.popleft().get()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--unit-db", required=True)
    ap.add_argument("--pdb-attached", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--limit", type=int, default=0, help="test run: every (n_units // limit)-th unit")
    args = ap.parse_args()
    out = Path(args.out)
    if out.exists():
        msg = f"{out} exists; remove it or choose another path"
        raise SystemExit(msg)
    # Keys from the index sidecar: walking the LMDB cursor would read every value.
    lines = [x for x in Path(f"{args.unit_db}.index.tsv").read_text().splitlines() if not x.startswith("#")]
    keys = sorted(x.split("\t")[0] for x in lines[1:])
    with _open(args.unit_db).begin() as txn:
        if len(keys) != txn.stat()["entries"]:
            msg = f"index lists {len(keys)} keys, the DB holds {txn.stat()['entries']}"
            raise SystemExit(msg)
    if args.limit:
        keys = keys[:: max(1, len(keys) // args.limit)]
    print(f"{len(keys)} units", flush=True)
    tmp = out.with_name(out.name + ".partial")
    tmp.mkdir(parents=True, exist_ok=False)
    env = lmdb.open(str(tmp), map_size=2**41, subdir=True)
    count, total, longest, index, missing = Counter(), 0, 0, [], []
    chunks = [keys[i : i + 100] for i in range(0, len(keys), 100)]
    with mp.get_context("spawn").Pool(args.workers, initializer=_init, initargs=(args.unit_db, args.pdb_attached)) as pool:
        for i, (records, c, miss) in enumerate(_bounded(pool, chunks, 2 * args.workers)):
            with env.begin(write=True) as txn:
                for key, value in records:
                    txn.put(key.encode(), value, append=True)
                    index.append((key, len(value)))
                    total += len(value)
                    longest = max(longest, len(value))
            count.update(c)
            missing += miss
            if i % 100 == 0:
                print(f"{count['units']} / {len(keys)}", flush=True)
    entries = env.stat()["entries"]
    env.sync()
    env.close()
    if entries != len(keys):
        msg = f"wrote {entries} of {len(keys)} units"
        raise SystemExit(msg)
    tmp.rename(out)
    Path(f"{out}.index.tsv").write_text("key\tbytes\n" + "".join(f"{k}\t{n}\n" for k, n in index))
    meta = {"schema": "J", "key_convention": "unit_id", "codec": "biomol_zstd", "entries": entries, "total_bytes": total, "max_bytes": longest,
            "source": args.unit_db, "recipe": "scripts/unit/attach_seq_ids.py", "extra": {"ids_from": args.pdb_attached, "counts": dict(count)}}
    Path(f"{out}.meta.json").write_text(json.dumps(meta, indent=2))
    Path(f"{out}.unmatched.tsv").write_text("unit\tchain\tkind\twhy\n" + "".join("\t".join(m) + "\n" for m in missing))
    print(json.dumps(dict(sorted(count.items())), indent=1), flush=True)
    print("ATTACH_DONE", flush=True)


if __name__ == "__main__":
    main()
