"""``graph_key``: the identity of a unit's contact graph, so equal complexes can be grouped."""

from types import SimpleNamespace

import pytest
from fake_cifmol import make_mol, protein_chain

from structcooker.instructions.unit import units
from structcooker.instructions.unit.config import load_config
from structcooker.instructions.unit.record import graph_key
from structcooker.instructions.unit.tables import annotate_rows
from structcooker.instructions.unit.units import entry_records


@pytest.fixture(scope="module")
def cfg():
    return load_config()


@pytest.fixture(autouse=True)
def fake_cifmol(monkeypatch):
    monkeypatch.setattr(
        units, "CIFMol", SimpleNamespace(from_dict=lambda item: item["mol"])
    )
    monkeypatch.setattr(units, "default_classifier", lambda: lambda _seq: None)


def test_the_key_does_not_depend_on_the_node_order():
    assert graph_key(["a", "b", "c"], [(0, 1), (1, 2)]) == graph_key(
        ["c", "b", "a"], [(2, 1), (1, 0)]
    )


def test_isomorphic_graphs_share_the_key():
    # two copies of "a" either side of "b": which copy carries the edge is not a difference
    assert graph_key(["a", "a", "b"], [(0, 2)]) == graph_key(["a", "a", "b"], [(1, 2)])


def test_the_same_nodes_joined_differently_are_different_keys():
    assert graph_key(["a", "b", "b"], [(0, 1)]) != graph_key(["a", "b", "b"], [(1, 2)])


def test_a_path_is_not_a_triangle():
    assert graph_key(["a", "b", "c"], [(0, 1), (1, 2)]) != graph_key(
        ["a", "b", "c"], [(0, 1), (1, 2), (0, 2)]
    )


def _entry(pdb, chains):
    return {
        "assembly_dict": {"1_1_.": {"mol": make_mol(chains)}},
        "metadata_dict": {
            "id": [pdb],
            "release_date": "2020-01-01",
            "deposition_date": "2019-01-01",
            "resolution": 2.0,
        },
    }


def _pair(a, b, seq_b="A"):
    return [
        protein_chain(a, 8, z=0.0, seq="G" * 8),
        protein_chain(b, 8, z=4.0, sign=-1.0, seq=seq_b * 8),
    ]


def test_the_same_complex_in_two_entries_has_one_key(cfg):
    one = entry_records(_entry("1ABC", _pair("A_1", "B_1")), cfg)
    two = entry_records(_entry("2ABC", _pair("C_1", "D_1")), cfg)
    keys = {r["meta"]["graph_key"] for r in (*one.values(), *two.values())}
    assert len(one) == len(two) == 1
    assert len(keys) == 1


def test_another_partner_is_another_key(cfg):
    one = entry_records(_entry("1ABC", _pair("A_1", "B_1")), cfg)
    other = entry_records(_entry("2ABC", _pair("A_1", "B_1", seq_b="W")), cfg)
    assert {r["meta"]["graph_key"] for r in one.values()} != {
        r["meta"]["graph_key"] for r in other.values()
    }


def test_graph_key40_groups_what_the_clusters_call_equal(cfg):
    rows = [
        {
            "pdb_id": "1abc",
            "node_hashes": "h1|h2",
            "node_kinds": "protein|protein",
            "node_edges": "0-1",
        },
        {
            "pdb_id": "2abc",
            "node_hashes": "h3|h4",
            "node_kinds": "protein|protein",
            "node_edges": "0-1",
        },
    ]
    out, _ = annotate_rows(
        rows,
        {"h1": "s1", "h2": "s2", "h3": "s3", "h4": "s4"},
        {"s1": "c1", "s2": "c2", "s3": "c1", "s4": "c2"},  # 40% clusters agree
        {},
    )
    assert out[0]["graph_key40"] == out[1]["graph_key40"]
    assert out[0]["graph_key40"] != graph_key(["c1", "c2"], [])
