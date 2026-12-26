"""CIFMol -> deduplicated units (everything ``detect`` needs, wired together)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from structcooker.instructions.unit.adapt import Assembly, build_assembly
from structcooker.instructions.unit.config import Config
from structcooker.instructions.unit.detect import (
    Unit,
    drop_ion_subsets,
    find_units,
    monomer_units,
    significant_edges,
)
from structcooker.instructions.unit.duplex import find_duplex
from structcooker.instructions.unit.symmetry import (
    CopyIndex,
    node_instances,
    operator_frames,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    from structcooker.instructions.mols import CIFMol


def _resolved_residues(asm: Assembly) -> np.ndarray:
    """Per node, the number of residues with at least one resolved (finite) atom."""
    ok = np.isfinite(asm.xyz).all(axis=1)
    n = np.zeros(len(asm.kinds), dtype=np.int64)
    if ok.any():
        pairs = np.unique(np.stack([asm.node_idx[ok], asm.res_idx[ok]], axis=1), axis=0)
        np.add.at(n, pairs[:, 0], 1)
    return n


def extract_units(
    cm: CIFMol,
    cfg: Config,
    ab_lookup: Callable[[str], str | None] | None = None,
    frames: dict[str, tuple[int, np.ndarray]] | None = None,
    index: CopyIndex | None = None,
) -> tuple[Assembly, list[Unit], dict[tuple[int, int], int]]:
    """Return ``(assembly, units, duplex)``; units are ion-subset- and symmetry-deduplicated.

    Contact units come first (heaviest first); the monomer units (polymer nodes in no contact unit,
    ``cfg.monomer_*``) follow, so the index of a contact unit does not depend on them. Two units
    numbered ``(group, copy)`` in ``assembly.stats["numbers"]``, copies of one complex sharing a
    group and operator copies dropped (``symmetry.CopyIndex``); pass ``frames`` and ``index`` to
    number against the other assemblies of the same entry.
    """
    asm = build_assembly(cm, cfg.excluded, cfg.min_heavy)
    if not len(asm.kinds):
        return asm, [], {}
    ab = [
        ab_lookup(k[2:]) if (ab_lookup and kind == "protein") else None
        for k, kind in zip(asm.keys, asm.kinds, strict=True)
    ]
    is_na = np.array([k == "na" for k in asm.kinds])[asm.node_idx]
    duplex = {}
    if is_na.any():
        d = cfg.duplex
        duplex = find_duplex(
            asm.xyz,
            asm.node_idx,
            asm.res_idx,
            asm.atom_name,
            asm.res_code,
            is_na,
            d["min_bp"],
            d["min_hbonds"],
            d["hb_cutoff"],
            tuple(d["c1_range"]),
        )
    sizes = _resolved_residues(asm)
    sig = significant_edges(
        asm.xyz,
        asm.node_idx,
        asm.res_idx,
        asm.kinds,
        cfg.contact,
        cfg.unit,
        donor=asm.donor,
        sizes=sizes,
    )
    units = find_units(
        asm.xyz,
        asm.node_idx,
        asm.res_idx,
        asm.kinds,
        cfg.contact,
        cfg.unit,
        donor=asm.donor,
        ab_class=ab,
        duplex=duplex,
        sizes=sizes,
        sig=sig,
        stats=asm.stats,
    )
    asm.stats["units_cut"] = asm.stats.pop("units_found", len(units)) - len(units)
    inst = node_instances(asm, cm)
    if frames is None:
        frames = operator_frames([cm])
    units = drop_ion_subsets(units, asm.kinds)
    # which chains are monomers is read off the units before the copies go, or a chain whose
    # copy carried the unit would look like a chain in no unit at all
    mono = (
        monomer_units(
            units,
            asm.kinds,
            sizes,
            duplex,
            cfg.monomer_min_residues,
            sig=sig if cfg.monomer_attach_small else None,
            ucfg=cfg.unit,
        )
        if cfg.monomer_enabled
        else []
    )
    # significant edges that no unit of the assembly holds: what the caps cost it. Counted
    # before the copies go, since a dropped copy's edge lives on in the copy that stays.
    held = {
        (a, b)
        for u in units + mono
        for i, a in enumerate(u.nodes)
        for b in u.nodes[i + 1 :]
    }
    asm.stats["edges_lost"] = sum(1 for e in sig if e not in held)
    if index is None:
        index = CopyIndex(cfg.unit.weight_bucket)
    units, numbers = index.number(units, inst, frames, asm.keys)
    more, more_numbers = index.number(mono, inst, frames, asm.keys)
    units += more
    numbers += more_numbers
    asm.stats["ab_class"] = ab
    asm.stats["instances"] = inst
    asm.stats["numbers"] = numbers
    return asm, units, duplex
