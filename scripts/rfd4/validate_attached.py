#!/usr/bin/env python3
"""Check ``rfd4/<set>_attached`` against its base DB, its fasta, the rfd4 id map and its clusters (docs/rfd4-sets.md).

Both DBs must hold the same keys. For a random ``--sample`` of them: every assembly of the base record (water removed)
is in the attached value, loads as ``CIFMolAttached`` and has the base's atoms and coordinates; a chain's ``seq_id`` is
the map's id of the sequence the set's fasta gives that chain (a record-local molecule: the id made from the record
key, and in no map); its ``cluster_id`` is the cluster that lists that ``seq_id``. Run on a compute node.
"""

from __future__ import annotations

import argparse
import os
import random
from collections import Counter
from pathlib import Path

import numpy as np
from datacooker.lmdb.sharded import open_env

from structcooker.instructions.mols import CIFMolAttached
from structcooker.instructions.transforms.cifmol import convert_to_cifmol_dict
from structcooker.instructions.transforms.codecs import from_bytes
from structcooker.instructions.transforms.rfd4_attach import (
    CUSTOM_DB_CODE,
    custom_seq_id,
    is_custom_chain,
)
from structcooker.instructions.transforms.sequence import filter_water
from structcooker.utils.mapping import cluster_id, mol_type_map

CODES = {
    "tcr_distill": "TCD",
    "na_complex": "NAC",
    "antibody_distill": "ABD",
    "rna_monomer": "RNM",
    "synthetic_ncaa": "SNC",
    "ncaa_scaffolds": "NSC",
    "omol": CUSTOM_DB_CODE,
}


def read_fasta(path: Path, ids: set[str]) -> dict[str, tuple[str, str]]:
    """Return ``chain key -> (entity type, sequence)`` for the records in ``ids``."""
    out: dict[str, tuple[str, str]] = {}
    key = None
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                head = line[1:].split("|")
                k = head[0].strip()
                key = k if k.rsplit("_", 2)[0] in ids else None
                if key:
                    out[key] = (head[1].strip(), "")
            elif key:
                out[key] = (out[key][0], out[key][1] + line.strip())
    return out


def check_record(key, base, value, fasta, seq_ids, clusters, code, seen):  # noqa: ANN001, ANN201
    """Yield one problem string per thing wrong with a record; count what was checked in ``seen``."""
    expected = {}
    for cif_key, wrapper in convert_to_cifmol_dict(base).items():
        mol = filter_water(wrapper["cifmol"])
        if mol is not None:
            expected[cif_key] = mol
    if set(value) != set(expected):
        yield f"assemblies {sorted(value)} != {sorted(expected)}"
        return
    for cif_key, mol in expected.items():
        seen["assemblies"] += 1
        got = CIFMolAttached.from_dict(value[cif_key]["cifmol_attached_dict"])
        a, b = np.asarray(mol.atoms.xyz.value), np.asarray(got.atoms.xyz.value)
        if a.shape != b.shape or not np.array_equal(a, b, equal_nan=True):
            yield f"{cif_key}: coordinates differ ({a.shape} vs {b.shape})"
        alt = cif_key.split("_")[2]
        for i, full_id in enumerate(mol.chains.chain_id.value):
            seen["chains"] += 1
            sid = str(got.chains.seq_id.value[i])
            cl = str(got.chains.cluster_id.value[i])
            if is_custom_chain(mol, full_id):
                seen["record-local chains"] += 1
                want = custom_seq_id(key, i)
                if sid != want or cl != cluster_id(CUSTOM_DB_CODE, want):
                    yield f"{full_id}: record-local ids {sid} {cl}, expected {want}"
                continue
            chain_key = f"{key}_{full_id.split('_')[0]}_{alt}"
            if chain_key not in fasta:
                yield f"{chain_key}: not in the fasta"
                continue
            entity_type, sequence = fasta[chain_key]
            want = seq_ids.get(mol_type_map.get(entity_type, "X") + sequence)
            if sid != want:
                yield f"{chain_key}: seq_id {sid}, the map says {want}"
            if clusters.get(sid) != cl or not cl.startswith(f"c{code}_"):
                yield f"{chain_key}: cluster_id {cl}, the cluster table says {clusters.get(sid)}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("name", choices=list(CODES))
    ap.add_argument("--sample", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    root = Path(os.environ["BIOMOL_ROOT"])
    code = CODES[a.name]
    kw = {"readonly": True, "lock": False, "readahead": False}
    base = open_env(f"{root}/lmdb/rfd4/{a.name}/{a.name}.lmdb", **kw)
    att = open_env(
        f"{root}/lmdb/rfd4/{a.name}/cif_attached/{a.name}_attached.lmdb", **kw
    )
    rng = random.Random(a.seed)
    sample: list[str] = []  # reservoir: OMol has 5e7 keys
    # a shard collection (OMol) does not iterate in the order of a single LMDB, so the key sets are compared by
    # their sizes and the sampled keys, not in lock step
    with base.begin() as tb:
        n_base = sum(1 for _ in tb.cursor().iternext(values=False))
    n_att = 0
    with att.begin() as ta:
        for k in ta.cursor().iternext(values=False):
            n_att += 1
            if len(sample) < a.sample:
                sample.append(bytes(k).decode())
            elif (j := rng.randrange(n_att)) < a.sample:
                sample[j] = bytes(k).decode()
    if n_base != n_att:
        print(f"{a.name}: base has {n_base} keys, attached {n_att}")
        return 1
    fasta = read_fasta(root / f"materials/intermediate/fasta/rfd4_{a.name}.fasta", set(sample))
    seq_ids: dict[str, str] = {}
    with (root / "metadata/rfd4_seq_id_map.tsv").open() as handle:
        for line in handle:
            sid, sequence = line.rstrip("\n").split("\t")
            seq_ids[sid[0] + sequence] = sid
    clusters: dict[str, str] = {}
    with (root / f"metadata/seq_cluster40_{code}.tsv").open() as handle:
        for line in handle:
            name, members = line.rstrip("\n").split("\t")
            for m in members.split(","):
                clusters[m] = name
    seen: Counter = Counter()
    problems: list[str] = []
    n_bad = 0
    with base.begin() as tb, att.begin() as ta:
        for k in sample:
            try:
                found = list(
                    check_record(
                        k,
                        from_bytes(bytes(tb.get(k.encode()))),
                        from_bytes(bytes(ta.get(k.encode()))),
                        fasta,
                        seq_ids,
                        clusters,
                        code,
                        seen,
                    )
                )
            except Exception as e:  # noqa: BLE001
                found = [f"{type(e).__name__}: {str(e)[:200]}"]
            if found:
                n_bad += 1
                problems.extend(f"{k}: {p}" for p in found[:2])
    print(f"{a.name}: keys base {n_base} = attached {n_att}; sampled {len(sample)}; {dict(seen)}")
    for p in problems[:10]:
        print("  ", p)
    print(f"{a.name}: records with problems: {n_bad}")
    return 1 if n_bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
