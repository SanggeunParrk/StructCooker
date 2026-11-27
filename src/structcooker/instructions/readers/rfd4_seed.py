"""The seed of ``metadata/rfd4_seq_id_map``: every map that has handed out sequence ids (docs/rfd4-sets.md)."""

from __future__ import annotations

import logging
from pathlib import Path

logger = logging.getLogger(__name__)


def load_seed_seq_id_maps(seq_id_map_paths: list[str | Path]) -> dict[str, str]:
    """Merge seq_id maps (``seq_id<TAB>sequence``) into ``<type letter><sequence>`` -> seq_id, the earlier map winning.

    ``abag.final``'s map was seeded with abag's own map only, so some sequences the release holds got a second id there
    (``readers.abag_final.load_seq_id_maps`` refuses that). Here the first map's id is the sequence's id, and the
    other id stays in the result under a key no sequence has, so that ``build_seq_id_map``, which counts on from the
    highest seeded number, never hands that number out again. Every map must exist.
    """
    merged: dict[str, str] = {}
    second = 0
    for path in seq_id_map_paths:
        with Path(path).open() as handle:
            for line in handle:
                seq_id, text = line.rstrip("\n").split("\t")
                key = seq_id[0] + text
                if merged.setdefault(key, seq_id) != seq_id:
                    merged[f"\0{seq_id}"] = seq_id
                    second += 1
    logger.warning("%d sequences have a second id in a later map; the first one is used", second)
    return merged
