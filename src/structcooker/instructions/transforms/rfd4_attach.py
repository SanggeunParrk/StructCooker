"""Sequence ids and clusters for the RFD4-Proteina sets (``rfd4/<set>_attached``, docs/rfd4-sets.md).

The sets are attached like every other structure DB: each chain gets a ``seq_id`` (the shared id space, via ``rfd4/seq_id_map``) and a
``cluster_id`` (this set's own 40 % clustering). One exception: OMol's molecules. A component the CCD does not know (OMol names
them ``A:1``, ``B:1``, a peptide cap ``C:N`` ...) is local to its record, so the one-line sequence ``(A:1)`` would put unrelated molecules
under one id. Those chains are left out of the fasta (and so out of the id map) and get an id made from the record key:

    seq_id     = "L" + zero-padded ``CUSTOM_BASE + record number * CHAIN_SLOTS + chain index``   (above every counter of the shared space)
    cluster_id = ``c<db code>_<seq_id>``                                                        (a singleton: nothing is claimed about similarity)

Ids need no table and no counter, so a parallel rebuild gives the same ids every time.
"""

from __future__ import annotations

from typing import cast

import numpy as np

from structcooker.instructions.mols import CIFMol, CIFMolAttached
from structcooker.instructions.transforms.sequence import extract_sequence_from_cifmol, filter_water
from structcooker.utils.mapping import cluster_id

CUSTOM_BASE = 10_000_000_000  # the shared id space counts up from 0 and is at ~2e7
CHAIN_SLOTS = 256  # chains per record that can be numbered (OMol records have at most a few dozen molecules)
CUSTOM_DB_CODE = "OML"


def is_custom_chain(cifmol: CIFMol, full_chain_id: str) -> bool:
    """Return whether a chain is a record-local molecule: non-polymer / branched with a component named ``X:Y`` (no CCD id has a colon)."""
    chain = cifmol.chains[cifmol.chains.chain_id == full_chain_id]
    if chain.entity_type.value[0] not in {"non-polymer", "branched"}:
        return False
    return any(":" in c for c in chain.residues.chem_comp_id.value)


def build_fasta_rfd4(cifmol_dict: dict[str, dict[str, CIFMol]]) -> dict[str, str]:
    """Build the fasta of a record like ``build_fasta`` (``>id_chain_alt | entity type | Auth:chain``) but without record-local molecules."""
    fasta: dict[str, str] = {}
    for wrapper in cifmol_dict.values():
        cifmol = filter_water(wrapper["cifmol"])
        if cifmol is None:
            continue
        seq_dict, _ = extract_sequence_from_cifmol(cifmol)
        pdb_id, alt_id = cifmol.id[0], cifmol.alt_id
        for full_id, auth_id in zip(
            cifmol.chains.chain_id.value, cifmol.chains.auth_asym_id.value, strict=True
        ):
            chain_id = full_id.split("_")[0]
            key = f"{pdb_id}_{chain_id}_{alt_id}"
            if key in fasta or is_custom_chain(cifmol, full_id):
                continue
            entity_type = cifmol.chains[cifmol.chains.chain_id == full_id].entity_type.value[0]
            fasta[key] = f">{key} | {entity_type} | Auth:{auth_id}\n{seq_dict[full_id]}\n"
    return fasta


def custom_seq_id(record_key: str, chain_index: int) -> str:
    """Return the seq_id of the ``chain_index``-th chain of record ``record_key`` (a decimal number) when it is record-local."""
    if not record_key.isdigit():
        msg = f"record {record_key!r} has a record-local molecule but its key is not a record number"
        raise ValueError(msg)
    if chain_index >= CHAIN_SLOTS:
        msg = f"record {record_key} has more than {CHAIN_SLOTS} chains"
        raise ValueError(msg)
    return f"L{CUSTOM_BASE + int(record_key) * CHAIN_SLOTS + chain_index:020d}"


def attach_metadata_rfd4(
    cifmol: CIFMol, seq_metadata_map: dict[str, tuple[str, str]]
) -> dict | None:
    """Attach ``seq_id`` and ``cluster_id`` to the chains of a record (``transforms.metadata.attach_metadata`` + record-local molecules)."""
    cifmol_nw = filter_water(cifmol)
    if cifmol_nw is None:
        return None
    cifmol = cifmol_nw
    pdb_id, alt_id = cifmol.id[0], cifmol.alt_id
    seq_ids, clusters = [], []
    for i, full_id in enumerate(cifmol.chains.chain_id.value):
        if is_custom_chain(cifmol, full_id):
            sid = custom_seq_id(pdb_id, i)
            seq_ids.append(sid)
            clusters.append(cluster_id(CUSTOM_DB_CODE, sid))
            continue
        key = f"{pdb_id}_{full_id.split('_')[0]}_{alt_id}"
        if key not in seq_metadata_map:
            msg = f"Sequence metadata not found for CIF key {key}."
            raise KeyError(msg)
        sid, cl = seq_metadata_map[key]
        seq_ids.append(sid)
        clusters.append(cl)
    d = cifmol.to_dict()
    d["chains"]["nodes"]["seq_id"] = {"value": np.array(seq_ids, dtype=str)}
    d["chains"]["nodes"]["cluster_id"] = {"value": np.array(clusters, dtype=str)}
    return cast("dict", CIFMolAttached.from_dict(d).to_dict())
