import numpy as np

from structcooker.instructions.unit.detect import (
    ContactCfg,
    Edge,
    Unit,
    UnitCfg,
    _cover_first,
    dedup,
    find_units,
    inter_node_pairs,
    select_waters,
)
from structcooker.instructions.unit.ligands import is_binding_ligand, load_excluded


def _chain(x0, n=10, y=0.0, z=0.0):
    """N residues, one atom each, 3.8 A apart along x."""
    return np.array([[x0 + 3.8 * k, y, z] for k in range(n)])


def _build(chains, kinds):
    xyz = np.vstack(chains)
    node = np.concatenate([np.full(len(c), i) for i, c in enumerate(chains)])
    return xyz, node, np.arange(len(xyz)), kinds


def test_pairs_match_bruteforce():
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 30, (300, 3))
    node = rng.integers(0, 5, 300)
    i, j, _ = inter_node_pairs(xyz, node, 5.0)
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    ii, jj = np.nonzero(
        (d < 5.0)
        & (node[:, None] != node[None])
        & (np.arange(300)[:, None] < np.arange(300)[None])
    )
    assert set(zip(i.tolist(), j.tolist(), strict=False)) == set(
        zip(ii.tolist(), jj.tolist(), strict=False)
    )


def test_antibody_antigen_is_one_unit_of_three():
    # H-Ag and H-L share H residues 0..9 -> L joins the H-Ag unit
    H, L, A = _chain(0), _chain(0, y=4.0), _chain(0, y=-4.0)
    xyz, node, res, kinds = _build([H, L, A], ["protein"] * 3)
    assert find_units(xyz, node, res, kinds)[0].nodes == [0, 1, 2]


def test_far_chain_does_not_join():
    # B touches A at A's residues 0-9; C touches B only at B's far end: C must not join A-B via R
    A, B = _chain(0), _chain(0, y=4.0)
    C = _chain(
        40, y=4.0 + 4.0
    )  # contacts B only if x overlaps: here 40..76 vs B 0..34 -> no contact
    xyz, node, res, kinds = _build([A, B, C], ["protein"] * 3)
    units = find_units(xyz, node, res, kinds)
    assert [u.nodes for u in units] == [[0, 1]]


def test_one_hop_no_percolation():
    chains = [
        _chain(0, y=4.0 * k) for k in range(5)
    ]  # a stack, each touches neighbours only
    xyz, node, res, kinds = _build(chains, ["protein"] * 5)
    for u in find_units(xyz, node, res, kinds):
        assert len(u.nodes) < 5


def test_cap_flags_truncated():
    chains = [_chain(0, y=4.0 * k) for k in range(2)] + [
        _chain(0, y=2.0, z=3.5 * k) for k in range(1, 6)
    ]
    xyz, node, res, kinds = _build(chains, ["protein"] * 7)
    units = find_units(xyz, node, res, kinds, ucfg=UnitCfg(max_polymer_chains=3))
    assert all(len(u.nodes) <= 3 for u in units)
    assert any(u.truncated for u in units)


def test_small_contact_rejected():
    a, b = _chain(0, n=10), _chain(0, n=3, y=4.0)
    xyz, node, res, kinds = _build([a, b], ["protein"] * 2)
    assert find_units(xyz, node, res, kinds, ContactCfg(min_residues=5)) == []


def test_ligand_needs_three_atoms():
    p = _chain(0)
    lig3 = np.array([[0, 4, 0], [3.8, 4, 0], [7.6, 4, 0.0]])
    xyz, node, res, kinds = _build([p, lig3], ["protein", "ligand"])
    assert len(find_units(xyz, node, res, kinds)) == 1
    xyz, node, res, kinds = _build([p, lig3[:2]], ["protein", "ligand"])
    assert find_units(xyz, node, res, kinds) == []


def test_ion_bridges_but_does_not_seed_alone():
    A = _chain(0, n=3)
    B = _chain(0, n=3, y=5.6)
    zn = np.array([[3.8, 2.8, 0.0]])  # 2.8 A from both chains
    xyz, node, res, kinds = _build([A, B, zn], ["protein", "protein", "ion"])
    assert find_units(xyz, node, res, kinds)[0].nodes == [0, 1, 2]
    xyz, node, res, kinds = _build(
        [A, np.array([[50.0, 50, 50]]), zn], ["protein", "protein", "ion"]
    )
    assert (
        find_units(xyz, node, res, kinds) == []
    )  # ion touching one chain only: no unit
    far = np.array([[3.8, 3.3, 0.0]])  # 3.3 A: outside the 3.0 A coordination shell
    xyz, node, res, kinds = _build(
        [A, _chain(0, n=3, y=6.6), far], ["protein", "protein", "ion"]
    )
    assert find_units(xyz, node, res, kinds) == []


def test_ion_only_counts_donor_atoms():
    A = _chain(0, n=3)
    B = _chain(0, n=3, y=5.6)
    zn = np.array([[3.8, 2.8, 0.0]])
    xyz, node, res, kinds = _build([A, B, zn], ["protein", "protein", "ion"])
    carbon_only = np.zeros(len(xyz), dtype=bool)
    assert find_units(xyz, node, res, kinds, donor=carbon_only) == []
    assert find_units(xyz, node, res, kinds, donor=~carbon_only)


def test_antibody_pair_is_forced_even_without_touching_the_epitope():
    # antigen A touches H only; L touches H but not A. L must still come along.
    H = _chain(0, y=0.0)
    L = _chain(0, y=-4.0)
    A = _chain(0, y=4.0)
    xyz, node, res, kinds = _build([H, L, A], ["protein"] * 3)
    # shorten L so it shares no residues with the H-A interface: move L away along x
    xyz[node == 1, 0] += 60.0
    # ... and give it a contact with H elsewhere (a tail of H next to L)
    tail = np.array([[60.0 + 3.8 * k, 0.0, 0.0] for k in range(10)])
    xyz = np.vstack([xyz, tail])
    node = np.concatenate([node, np.zeros(10, int)])
    res = np.arange(len(xyz))
    plain = find_units(xyz, node, res, kinds, ucfg=UnitCfg(join_min_residues=3))
    assert all(
        1 not in u.nodes or 2 not in u.nodes for u in plain
    )  # without the rule L is not bundled with A
    forced = find_units(xyz, node, res, kinds, ab_class=["H", "K", None])
    assert any(set(u.nodes) == {0, 1, 2} for u in forced)
    assert not any(
        set(u.nodes) == {0, 1} for u in forced
    )  # the bare H-L unit is redundant now


def test_duplex_partner_is_forced():
    p = _chain(0, y=0.0)
    d1 = _chain(0, y=4.0)  # touches the protein
    d2 = _chain(0, y=40.0)  # far from the protein
    xyz, node, res, kinds = _build([p, d1, d2], ["protein", "na", "na"])
    assert all(2 not in u.nodes for u in find_units(xyz, node, res, kinds))
    units = find_units(xyz, node, res, kinds, duplex={(1, 2): 12})
    assert units[0].nodes == [0, 1, 2]


def test_waters_ignore_unit_unit_contacts():
    # two unit atoms 3 A apart (a unit-unit pair inside the cutoff) must not leak into the water result
    xyz = np.array([[0.0, 0, 0], [3.0, 0, 0]])
    node = np.array([0, 1])
    keep, bridge = select_waters(xyz, node, np.array([[1.5, 3.0, 0.0], [50.0, 0, 0]]))
    assert keep.tolist() == [0]
    assert bridge.tolist() == [True]


def test_waters_context_and_bridging():
    A, B = np.array([[0.0, 0, 0]]), np.array([[6.0, 0, 0]])
    xyz = np.vstack([A, B])
    node = np.array([0, 1])
    w = np.array([[3.0, 0, 0], [0.0, 3.8, 0], [30.0, 0, 0]])
    keep, bridge = select_waters(xyz, node, w)
    assert keep.tolist() == [0, 1]
    assert bridge.tolist() == [True, False]


def test_homodimer_symmetry_dedups():
    chains = [_chain(0), _chain(0, y=4.0), _chain(0, y=2.0, z=3.4)]
    xyz, node, res, kinds = _build(chains, ["protein"] * 3)
    units = find_units(xyz, node, res, kinds, ucfg=UnitCfg(max_polymer_chains=2))
    assert len(dedup(units, ["s1"] * 3)) == 1


def test_exclusion_list():
    ex = load_excluded(["af3_crystallization_aids", "solvent"])
    assert {"SO4", "GOL", "PEG", "HOH"} <= ex
    assert not is_binding_ligand("SO4", 20, ex, 6)
    assert not is_binding_ligand("ATP", 3, ex, 6)
    assert is_binding_ligand("ATP", 31, ex, 6)


def _helix_strands(n_bp):
    """Synthetic duplex: strand A N1/N6 (atoms 2.9 A from strand B's N3/O4), C1' 10.4 A apart."""
    names, xyz, res, strand = [], [], [], []
    for k in range(n_bp):
        x = 3.4 * k
        for sid, y_c1, y_n, _code in ((0, 0.0, 3.5, "A"), (1, 10.4, 6.6, "T")):
            n_a, n_b = ("N1", "N6") if sid == 0 else ("N3", "O4")
            names += ["C1'", n_a, n_b]
            xyz += [[x, y_c1, 0.0], [x, y_n, 0.0], [x + 1.2, y_n, 0.0]]
            res += [2 * k + sid] * 3
            strand += [sid] * 3
    return np.array(names), np.array(xyz), np.array(res), np.array(strand)


def test_find_duplex_counts_base_pairs():
    from structcooker.instructions.unit.duplex import find_duplex

    names, xyz, res, strand = _helix_strands(8)
    code = np.where(strand == 0, "A", "T")
    got = find_duplex(xyz, strand, res, names, code, np.ones(len(xyz), bool), min_bp=4)
    assert got == {(0, 1): 8}
    names, xyz, res, strand = _helix_strands(3)
    code = np.where(strand == 0, "A", "T")
    assert (
        find_duplex(xyz, strand, res, names, code, np.ones(len(xyz), bool), min_bp=4)
        == {}
    )


def test_find_duplex_ignores_stacked_chains():
    from structcooker.instructions.unit.duplex import find_duplex

    names, xyz, res, strand = _helix_strands(8)
    xyz[strand == 1, 1] -= (
        6.5  # strand B 3.9 A from strand A in y: stacked, C1' too close
    )
    code = np.where(strand == 0, "A", "T")
    assert (
        find_duplex(xyz, strand, res, names, code, np.ones(len(xyz), bool), min_bp=4)
        == {}
    )


def _fat_chain(x0, n=10, y=0.0, z=0.0, per_res=4):
    """N residues of ``per_res`` atoms each (0.7 A apart in z), 3.8 A apart along x."""
    xyz = np.array(
        [[x0 + 3.8 * k, y, z + 0.7 * a] for k in range(n) for a in range(per_res)]
    )
    return xyz, np.repeat(np.arange(n), per_res)


def _build_fat(chains, kinds):
    """``chains`` are ``(xyz, res_of_atom)`` pairs: residue ids are made unique per node."""
    xyz = np.vstack([c[0] for c in chains])
    node = np.concatenate([np.full(len(c[0]), i) for i, c in enumerate(chains)])
    res, off = [], 0
    for c in chains:
        res.append(c[1] + off)
        off += int(c[1].max()) + 1
    return xyz, node, np.concatenate(res), kinds


def test_short_peptide_is_an_interface():
    """A 4-mer peptide cannot have 5 contacting residues: it is judged by its own length."""
    prot = _fat_chain(0, n=20)
    pep = _fat_chain(0, n=4, y=4.0)
    xyz, node, res, kinds = _build_fat([prot, pep], ["protein", "protein"])
    assert [u.nodes for u in find_units(xyz, node, res, kinds, sizes=[20, 4])] == [
        [0, 1]
    ]
    # without the sizes the old rule drops it
    assert find_units(xyz, node, res, kinds) == []


def test_na_na_contact_is_an_edge():
    """Two strands in contact are a unit even below the duplex threshold (3KHC's 4-mer)."""
    a = _fat_chain(0, n=8)
    b = _fat_chain(0, n=4, y=4.0)
    xyz, node, res, kinds = _build_fat([a, b], ["na", "na"])
    assert [u.nodes for u in find_units(xyz, node, res, kinds, sizes=[8, 4])] == [
        [0, 1]
    ]


def test_ligand_on_rna_is_a_unit_without_a_protein():
    rna = _fat_chain(0, n=8)
    lig = (
        np.array([[3.8, 3.5, 0.0], [5.0, 3.5, 0.6], [6.2, 3.5, 0.0]]),
        np.zeros(3, int),
    )
    xyz, node, res, kinds = _build_fat([rna, lig], ["na", "ligand"])
    assert [u.nodes for u in find_units(xyz, node, res, kinds, sizes=[8, 1])] == [
        [0, 1]
    ]


def test_min_atom_pairs_rejects_a_thin_brush():
    """Two chains that only graze each other (few atom pairs) are not an interface."""
    a = _fat_chain(0, n=20)
    b = _fat_chain(0, n=20, y=4.9, z=2.0)
    xyz, node, res, kinds = _build_fat([a, b], ["protein", "protein"])
    strict = ContactCfg(min_atom_pairs=10_000)
    assert find_units(xyz, node, res, kinds, ccfg=strict, sizes=[20, 20]) == []
    assert find_units(xyz, node, res, kinds, sizes=[20, 20])


def _unit(nodes, weight):
    """Build a unit over ``nodes`` whose single edge carries ``weight`` residue pairs."""
    rp = np.stack([np.arange(weight)] * 2, axis=1)
    e = Edge(nodes[0], nodes[1], weight, rp, np.arange(weight), np.arange(weight), 3.0)
    return Unit(list(nodes), [e])


def test_the_unit_cap_keeps_an_interface_no_heavier_unit_covers():
    # three heavy units over the same two interfaces, then the only unit holding 3-4
    sig = {(0, 1): None, (0, 2): None, (3, 4): None}
    units = [
        _unit([0, 1, 2], 30),  # covers 0-1 and 0-2
        _unit([0, 1], 20),  # covers nothing new
        _unit([0, 2], 15),  # covers nothing new
        _unit([3, 4], 5),  # the only unit over 3-4
    ]
    kept = _cover_first(units, sig, 3)
    held = {(a, b) for u in kept for a in u.nodes for b in u.nodes if a < b}
    assert set(sig) <= held
    assert [u.nodes for u in kept] == [[0, 1, 2], [0, 1], [3, 4]]


def test_the_unit_cap_still_fills_the_budget_by_weight():
    sig = {(0, 1): None}
    units = [_unit([0, 1, 2], 30), _unit([0, 1], 20), _unit([0, 1], 10)]
    assert len(_cover_first(units, sig, 2)) == 2


def test_the_unit_cap_reports_how_many_units_it_found():
    chains = [_chain(0, y=4.0 * k) for k in range(5)]
    xyz, node, res, kinds = _build(chains, ["protein"] * 5)
    stats: dict = {}
    units = find_units(
        xyz, node, res, kinds, ucfg=UnitCfg(max_units=2), stats=stats, sizes=[10] * 5
    )
    assert len(units) == 2
    assert stats["units_found"] > 2
