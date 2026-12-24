"""Symmetry copies: two units one operator of the assembly maps onto each other are one unit."""

from types import SimpleNamespace

import numpy as np
import pytest
from fake_cifmol import make_mol, protein_chain

from structcooker.instructions.unit import units
from structcooker.instructions.unit.config import load_config
from structcooker.instructions.unit.pipeline import extract_units
from structcooker.instructions.unit.symmetry import (
    CopySieve,
    node_instances,
    operator_frames,
    orbit_key,
)
from structcooker.instructions.unit.units import entry_units


@pytest.fixture(scope="module")
def cfg():
    return load_config()


@pytest.fixture(autouse=True)
def fake_cifmol(monkeypatch):
    monkeypatch.setattr(
        units, "CIFMol", SimpleNamespace(from_dict=lambda item: item["mol"])
    )
    monkeypatch.setattr(units, "default_classifier", lambda: lambda _seq: None)


def _entry(chains, assemblies=("1_1_.",)):
    return {
        "assembly_dict": {k: {"mol": make_mol(chains)} for k in assemblies},
        "metadata_dict": {
            "id": ["1ABC"],
            "release_date": "2020-01-01",
            "deposition_date": "2019-01-01",
            "resolution": 2.0,
        },
    }


def _turn(axis_angle: tuple[float, float, float]) -> np.ndarray:
    """Rotation matrix of a rotation vector (Rodrigues)."""
    v = np.asarray(axis_angle, dtype=float)
    t = float(np.linalg.norm(v))
    if t == 0.0:
        return np.eye(3)
    k = v / t
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(t) * kx + (1 - np.cos(t)) * kx @ kx


def copies(chains, rot=(0.0, 0.0, 0.0), shift=(0.0, 0.0, 0.0), oper="2"):
    """``chains`` under one more operator: what the assembly builder writes out."""
    r, s = _turn(rot), np.asarray(shift, dtype=float)
    out = []
    for c in chains:
        res = [
            {
                **u,
                "atoms": [
                    (n, e, tuple(r @ np.asarray(xyz) + s)) for n, e, xyz in u["atoms"]
                ],
            }
            for u in c["residues"]
        ]
        asym = c["chain_id"].rpartition("_")[0]
        out.append({**c, "chain_id": f"{asym}_{oper}", "residues": res})
    return out


def _interface():
    """One A-B interface, as deposited (operator 1)."""
    return [
        protein_chain("A_1", 8, z=0.0),
        protein_chain("B_1", 8, z=4.0, sign=-1.0),
    ]


def test_an_interface_and_its_operator_copy_are_one_unit(cfg):
    pair = _interface()
    both = [*pair, *copies(pair, rot=(0.0, 0.0, 1.3), shift=(0.0, 0.0, 60.0))]
    assert list(entry_units(_entry(both), cfg, None)) == ["1_1_0"]


def test_an_operator_copy_in_another_assembly_is_dropped_too(cfg):
    pair = _interface()
    both = [*pair, *copies(pair, shift=(0.0, 0.0, 60.0))]
    assert list(entry_units(_entry(both, ("1_1_.", "2_1_.")), cfg, None)) == ["1_1_0"]


def test_two_interfaces_of_one_chain_with_two_copies_are_not_one_orbit(cfg):
    # B_1 and B_2 are copies of one chain, but no single motion takes A_1-B_1 onto A_1-B_2:
    # the operators alone keep the two interfaces apart
    b = [protein_chain("B_1", 8, z=4.0, sign=-1.0)]
    chains = [
        protein_chain("A_1", 16, z=0.0),
        *b,
        *copies(b, rot=(np.pi, 0.0, 0.0), shift=(30.4, 0.0, 0.0)),
    ]
    cm = make_mol(chains)
    frames = operator_frames([cm])
    asm, units, _ = extract_units(cm, cfg, None, frames, CopySieve(None))
    inst = node_instances(asm, cm)
    assert len(units) == 2
    assert len({orbit_key(u, inst, frames) for u in units}) == 2


def test_copies_in_the_deposited_model_are_not_symmetry_copies(cfg):
    # same sequence, two asym units, no operator between them: not an orbit, whatever the
    # older key (which does collapse them) says
    cm = make_mol([protein_chain("C_1", 8, z=0.0), protein_chain("D_1", 8, z=100.0)])
    frames = operator_frames([cm])
    asm, units, _ = extract_units(cm, cfg, None, frames, CopySieve(None))
    inst = node_instances(asm, cm)
    assert len({orbit_key(u, inst, frames) for u in units}) == 2
    assert (
        len(
            entry_units(
                _entry(
                    [protein_chain("C_1", 8, z=0.0), protein_chain("D_1", 8, z=100.0)]
                ),
                cfg,
                None,
            )
        )
        == 1
    )
