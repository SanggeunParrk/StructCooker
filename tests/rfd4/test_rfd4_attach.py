"""RFD4 attached form: ids of record-local molecules."""

from __future__ import annotations

import pytest

from structcooker.instructions.transforms import rfd4_attach as ra
from structcooker.utils.mapping import DB_CODES, cluster_id


def test_record_local_ids_are_unique_stable_and_above_the_shared_space():
    ids = {ra.custom_seq_id(f"{n:09d}", i) for n in (0, 1, 53_664_159) for i in range(ra.CHAIN_SLOTS)}
    assert len(ids) == 3 * ra.CHAIN_SLOTS
    assert ra.custom_seq_id("000000007", 3) == ra.custom_seq_id("7", 3)
    assert ra.custom_seq_id("000000007", 3) == f"L{ra.CUSTOM_BASE + 7 * ra.CHAIN_SLOTS + 3:020d}"
    assert min(ids) > "L" + f"{10**9:020d}"  # the shared counter is at ~2e7


def test_a_record_that_is_not_numbered_or_has_too_many_chains_fails_by_name():
    with pytest.raises(ValueError, match="not a record number"):
        ra.custom_seq_id("tcr_10", 0)
    with pytest.raises(ValueError, match="more than"):
        ra.custom_seq_id("1", ra.CHAIN_SLOTS)


def test_the_db_codes_of_the_sets_are_known_to_cluster_id():
    for code in ("RNM", "NAC", "ABD", "TCD", "SNC", "NSC", "OML"):
        assert code in DB_CODES
    assert cluster_id(ra.CUSTOM_DB_CODE, "L1") == "cOML_L1"
