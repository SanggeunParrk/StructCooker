"""CIFMol -> deduplicated units (everything ``detect`` needs, wired together)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from structcooker.instructions.unit.adapt import Assembly, build_assembly
from structcooker.instructions.unit.config import Config
from structcooker.instructions.unit.detect import (
    Unit,
    dedup,
    drop_ion_subsets,
    find_units,
    monomer_units,
    significant_edges,
)
from structcooker.instructions.unit.duplex import find_duplex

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
    cm: CIFMol, cfg: Config, ab_lookup: Callable[[str], str | None] | None = None
) -> tuple[Assembly, list[Unit], dict[tuple[int, int], int]]:
    """Return ``(assembly, units, duplex)``; units are ion-subset- and symmetry-deduplicated.

    Contact units come first (heaviest first); the monomer units (polymer nodes in no contact unit,
    ``cfg.monomer_*``) follow, so the index of a contact unit does not depend on them.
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
    )
    units = dedup(drop_ion_subsets(units, asm.kinds), asm.keys, cfg.unit.weight_bucket)
    if cfg.monomer_enabled:
        mono = monomer_units(
            units,
            asm.kinds,
            sizes,
            duplex,
            cfg.monomer_min_residues,
            sig=sig if cfg.monomer_attach_small else None,
            ucfg=cfg.unit,
        )
        units += dedup(mono, asm.keys, cfg.unit.weight_bucket)
    asm.stats["ab_class"] = ab
    return asm, units, duplex
