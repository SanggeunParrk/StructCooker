"""Attached form of Re-Glyco (``glycan/reglyco``): ``seq_id`` / ``cluster_id`` on every chain, the delta layout kept.

``fasta``  : every distinct (entity type, chain sequence, PDB entry, author chain) once. One conformer of each (site, glycan) group is read: conformers share
             their sequences (``attach`` fails on a sequence the fasta missed).
``attach`` : per assembly ``cifmol_attached_dict`` (as ``rfd4/<set>_attached``), re-encoded with ``delta_codec.encode_entry``; read with
             ``delta_codec.DeltaReader``. Needs the seq_id map and the cluster table (db code RGL) of the fasta.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import re
from collections import Counter, deque
from pathlib import Path

import lmdb
from datacooker.lmdb.sharded import open_env

from structcooker.instructions.transforms import delta_codec as dc
from structcooker.instructions.transforms.cifmol import convert_to_cifmol_dict
from structcooker.instructions.transforms.rfd4_attach import attach_metadata_rfd4
from structcooker.instructions.transforms.sequence import extract_sequence_from_cifmol, filter_water, mol_type_map
from structcooker.utils.mapping import cluster_id

STATE: dict = {}
KEY = re.compile(r"(.+)_conf(\d+)")


def _init(db: str, ids: dict | None) -> None:
    STATE["env"] = open_env(db, readonly=True, lock=False).__enter__()
    STATE["ids"] = ids


def _chains(record: dict):
    """Per assembly: (cifmol, [(chain id without operator, entity type, sequence, header)])."""
    for key, wrapper in convert_to_cifmol_dict(record).items():
        cifmol = filter_water(wrapper["cifmol"])
        if cifmol is None:
            yield key, wrapper["cifmol"], []
            continue
        seqs, _ = extract_sequence_from_cifmol(cifmol)
        chains = []
        for full, auth in zip(cifmol.chains.chain_id.value, cifmol.chains.auth_asym_id.value, strict=True):
            kind = cifmol.chains[cifmol.chains.chain_id == full].entity_type.value[0]
            head = f"{cifmol.id[0]}_{full.split('_')[0]}_{cifmol.alt_id}"
            chains.append((head, str(kind), seqs[full], str(auth)))
        yield key, wrapper["cifmol"], chains


def _fasta(entry: list[str]) -> dict[tuple[str, str, str, str], str]:
    reader = dc.DeltaReader(STATE["env"])
    first: dict[str, str] = {}
    for key in entry:
        first.setdefault(KEY.fullmatch(key)[1], key)
    found: dict[tuple[str, str, str, str], str] = {}
    for key in first.values():
        for _, _, chains in _chains(reader.read(key)):
            for head, kind, seq, auth in chains:
                line = f">{head} | {kind} | Auth:{auth}"
                group = (kind, seq, head.split("_")[0], auth)
                if group not in found or line < found[group]:
                    found[group] = line
    return found


def _attach(entry: list[str]) -> list[tuple[str, bytes]]:
    reader, ids = dc.DeltaReader(STATE["env"]), STATE["ids"]

    def convert(key: str) -> dict:
        out = {}
        for assembly, cifmol, chains in _chains(reader.read(key)):
            table = {head: ids[mol_type_map.get(kind, "X") + seq] for head, kind, seq, _ in chains}
            attached = attach_metadata_rfd4(cifmol, table)
            if attached is not None:
                out[assembly] = {"cifmol_attached_dict": attached}
        return out

    refs = [dc.RecordRef(k, KEY.fullmatch(k)[1], int(KEY.fullmatch(k)[2])) for k in entry]
    return list(dc.encode_entry(refs, convert).items())


def _bounded(pool, fn, items: list, window: int):
    pending: deque = deque()
    for item in items:
        pending.append(pool.apply_async(fn, (item,)))
        if len(pending) >= window:
            yield pending.popleft().get()
    while pending:
        yield pending.popleft().get()


def _load_ids(id_map: str, clusters: str) -> dict[str, tuple[str, str]]:
    member: dict[str, str] = {}
    with Path(clusters).open() as handle:
        for line in handle:
            cluster, members = line.rstrip("\n").split("\t")
            member.update(dict.fromkeys(members.split(","), cluster))
    out = {}
    with Path(id_map).open() as handle:
        for line in handle:
            seq_id, seq = line.rstrip("\n").split("\t")
            out[seq_id[0] + seq] = (seq_id, member.get(seq_id, cluster_id("RGL", seq_id)))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["fasta", "attach"])
    ap.add_argument("--db", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seq-id-map")
    ap.add_argument("--clusters")
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--limit-entries", type=int, default=0)
    args = ap.parse_args()
    out = Path(args.out)
    if out.exists():
        raise SystemExit(f"{out} exists")
    lines = [x for x in Path(f"{args.db}.index.tsv").read_text().splitlines() if not x.startswith("#")]
    entries: dict[str, list[str]] = {}
    for key in sorted(x.split("\t")[0] for x in lines[1:]):
        if not KEY.fullmatch(key):
            raise SystemExit(f"unexpected key {key}")
        entries.setdefault(key.split("_")[0], []).append(key)
    work = sorted(entries.values(), key=len, reverse=True)
    if args.limit_entries:
        work = work[:: max(1, len(work) // args.limit_entries)]
    total = sum(map(len, work))
    print(f"{len(work)} entries, {total} records", flush=True)
    ids = _load_ids(args.seq_id_map, args.clusters) if args.step == "attach" else None
    out.parent.mkdir(parents=True, exist_ok=True)
    ctx = mp.get_context("fork")
    with ctx.Pool(args.workers, initializer=_init, initargs=(args.db, ids), maxtasksperchild=20) as pool:
        if args.step == "fasta":
            found: dict[tuple[str, str, str, str], str] = {}
            for i, part in enumerate(_bounded(pool, _fasta, work, 2 * args.workers)):
                for k, line in part.items():
                    if k not in found or line < found[k]:
                        found[k] = line
                if i % 500 == 0:
                    print(f"{i + 1} / {len(work)} entries, {len(found)} sequences", flush=True)
            rows = sorted((line, group[1]) for group, line in found.items())
            out.write_text("".join(f"{line}\n{seq}\n" for line, seq in rows))
            print("distinct sequences", json.dumps(Counter(kind for kind, _ in {(g[0], g[1]) for g in found})), flush=True)
            print("FASTA_DONE", flush=True)
            return
        tmp = out.with_name(out.name + ".partial")
        tmp.mkdir(exist_ok=False)
        env = lmdb.open(str(tmp), map_size=2**40, subdir=True)
        index, done, reported = [], 0, 0
        for records in _bounded(pool, _attach, work, 2 * args.workers):
            with env.begin(write=True) as txn:
                for key, value in records:
                    txn.put(key.encode(), value)
                    index.append((key, len(value)))
            done += len(records)
            if done - reported >= 100_000:
                reported = done
                print(f"{done} / {total}", flush=True)
    n = env.stat()["entries"]
    env.sync()
    env.close()
    if n != total:
        raise SystemExit(f"wrote {n} of {total}")
    tmp.rename(out)
    index.sort()
    Path(f"{out}.index.tsv").write_text("key\tbytes\n" + "".join(f"{k}\t{s}\n" for k, s in index))
    meta = {"schema": "B", "codec": "biomol_zstd_delta", "entries": n, "total_bytes": sum(s for _, s in index),
            "max_bytes": max(s for _, s in index), "source": args.db, "recipe": "scripts/glycan/reglyco_attach.py",
            "extra": {"seq_id_map": args.seq_id_map, "clusters": args.clusters}}
    Path(f"{out}.meta.json").write_text(json.dumps(meta, indent=2))
    print("ATTACH_DONE", flush=True)


if __name__ == "__main__":
    main()
