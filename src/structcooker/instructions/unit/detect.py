"""Unit detection on plain arrays (no BioMol dependency).

An assembly is a set of *nodes*: polymer chains (``protein`` / ``na``), ligand instances
(a CCD molecule with its covalently attached parts already merged) and ``ion`` atoms.
Water is never a node (see ``select_waters``).

Every significant edge (node pair) seeds one unit: R = the contacting residues of both
sides; every other node with a significant edge that touches R joins (one hop only, so
a complex does not percolate into one blob). Units with the same node set are merged;
symmetry copies are removed by ``unit_signature``.

An edge is significant when both polymer sides have enough contacting residues
(``ContactCfg.polymer_need``: ``min_residues`` for proteins, ``min_na_residues`` for NA, capped by
the chain's own length so that peptides and short oligonucleotides are not silently dropped) and the
contact has at least ``min_atom_pairs`` heavy-atom pairs. Protein, NA, ligand and ion nodes all pair
with each other except ligand-ligand, ligand-ion and ion-ion (``UnitCfg.allowed_pairs``): a ligand
bound to RNA or a strand pairing with a strand is an interface like any other. An ion still seeds a
unit only when it bridges two nodes; a ligand or ion bound to a single chain is kept as part of that
chain's unit, monomer units included (:func:`monomer_units`).
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np

_OFFSETS = (
    np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing="ij"))
    .reshape(3, -1)
    .T
)


@dataclass
class ContactCfg:
    """Thresholds for deciding that two nodes are in contact."""

    cutoff: float = 5.0
    min_residues: int = 5  # protein-protein: contacting residues on BOTH sides
    min_na_residues: int = 3  # na-na / na-protein: contacting residues on the NA side
    min_atom_pairs: int = (
        10  # polymer-polymer: contacting heavy-atom pairs (guards short chains)
    )
    min_ligand_atoms: int = 3  # polymer-ligand: ligand atoms in contact
    min_ligand_residues: int = 2  # polymer-ligand: polymer residues in contact
    ion_cutoff: float = (
        3.0  # coordination distance (MetalPDB / InterMetalDB); only N/O/S donors count
    )
    min_ion_residues: int = 1
    size_aware: bool = True  # cap the residue thresholds by the chains' own lengths (False = pre-2026-12 rule)

    def polymer_need(
        self, kind: str, size: int | None = None, other: int | None = None
    ) -> int:
        """Contacting residues required on one polymer side.

        ``min_residues`` (proteins) or ``min_na_residues`` (NA), capped by the length of *either*
        chain: a 4-residue peptide cannot show five contacting residues, and neither can the
        receptor it binds, so both sides are judged by what the shorter chain makes possible
        (``min_atom_pairs`` keeps thin crystal brushes out instead).
        """
        need = self.min_na_residues if kind == "na" else self.min_residues
        if not self.size_aware:
            return need
        for n in (size, other):
            if n is not None:
                need = min(need, int(n))
        return max(1, need)


@dataclass
class UnitCfg:
    """Limits and rules for assembling contacting nodes into units."""

    max_polymer_chains: int = 6
    max_ligands: int = 4
    max_ions: int = 8
    join_min_residues: int = 3  # joiner's residues touching R
    allowed_pairs: frozenset = frozenset(
        {
            ("protein", "protein"),
            ("na", "protein"),
            ("na", "na"),
            ("ligand", "protein"),
            ("ligand", "na"),
            ("ion", "protein"),
            ("ion", "na"),
        }
    )
    max_polymer_chains_in_assembly: int = 60
    max_units: int = 200
    weight_bucket: int = 5
    max_forced_polymer: int = (
        10  # antibody partners / duplex strands bypass max_polymer_chains up to this
    )


@dataclass
class Edge:
    """Contact between two nodes: residue pairs, contacting atoms and minimum distance."""

    a: int
    b: int
    n_atom_pairs: int
    res_pairs: np.ndarray  # (n, 2) unique residue pairs, column 0 on side a
    atoms_a: np.ndarray  # contacting atom indices on side a
    atoms_b: np.ndarray
    min_dist: float

    @property
    def res_a(self) -> np.ndarray:
        """Unique contacting residues on side a."""
        return np.unique(self.res_pairs[:, 0])

    @property
    def res_b(self) -> np.ndarray:
        """Unique contacting residues on side b."""
        return np.unique(self.res_pairs[:, 1])

    @property
    def weight(self) -> int:
        """Number of contacting residues on both sides."""
        return len(self.res_a) + len(self.res_b)


@dataclass
class Unit:
    """A set of nodes joined by significant edges (one unit)."""

    nodes: list[int]
    edges: list[Edge] = field(default_factory=list)
    seeds: list[tuple[int, int]] = field(default_factory=list)
    truncated: bool = False

    @property
    def weight(self) -> int:
        """Total weight of the unit's edges."""
        return sum(e.weight for e in self.edges)


def inter_node_pairs(
    xyz: np.ndarray, node_idx: np.ndarray, cutoff: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Atom pairs (i < j) of different nodes within ``cutoff`` (cell list, exact)."""
    ok = np.flatnonzero(np.isfinite(xyz).all(axis=1))
    if ok.size < 2:
        e = np.empty(0, dtype=np.int64)
        return e, e, np.empty(0)
    cell = np.floor(xyz[ok] / cutoff).astype(np.int64)
    order = np.lexsort((cell[:, 2], cell[:, 1], cell[:, 0]))
    cs = cell[order]
    chg = np.any(np.diff(cs, axis=0) != 0, axis=1)
    starts = np.concatenate(([0], np.flatnonzero(chg) + 1))
    counts = np.diff(np.concatenate((starts, [len(cs)])))
    ucell = cs[starts]
    # pack cell coordinates into one sortable key
    lo = ucell.min(axis=0) - 1
    span = ucell.max(axis=0) - lo + 2
    key = (ucell - lo) @ np.array([span[1] * span[2], span[2], 1])
    ks = np.argsort(
        key
    )  # ucell is lexsorted so already ordered, kept explicit for safety
    key_sorted = key[ks]
    ii, jj = [], []
    for off in _OFFSETS:
        nk = (ucell + off - lo) @ np.array([span[1] * span[2], span[2], 1])
        pos = np.searchsorted(key_sorted, nk)
        pos[pos >= len(key_sorted)] = 0
        hit = key_sorted[pos] == nk
        if not hit.any():
            continue
        ca = np.flatnonzero(hit)
        cb = ks[pos[hit]]
        na, nb = counts[ca], counts[cb]
        tot = na * nb
        pid = np.repeat(np.arange(len(ca)), tot)
        within = np.arange(tot.sum()) - np.repeat(np.cumsum(tot) - tot, tot)
        ia = starts[ca][pid] + within // nb[pid]
        ib = starts[cb][pid] + within % nb[pid]
        ii.append(order[ia])
        jj.append(order[ib])
    if not ii:
        e = np.empty(0, dtype=np.int64)
        return e, e, np.empty(0)
    i = ok[np.concatenate(ii)]
    j = ok[np.concatenate(jj)]
    keep = (i < j) & (node_idx[i] != node_idx[j])
    i, j = i[keep], j[keep]
    d = np.linalg.norm(xyz[i] - xyz[j], axis=1)
    near = d < cutoff
    return i[near], j[near], d[near]


def node_edges(
    xyz: np.ndarray,
    node_idx: np.ndarray,
    res_idx: np.ndarray,
    kinds: list[str],
    ccfg: ContactCfg,
    donor: np.ndarray | None = None,
) -> dict[tuple[int, int], Edge]:
    """All node-node contacts (no significance filter yet), keyed ``(a, b)`` with a < b.

    Ion edges use ``ion_cutoff`` and, if ``donor`` (bool per atom) is given, only count donor atoms.
    Everything else uses ``cutoff``.
    """
    i, j, d = inter_node_pairs(xyz, node_idx, max(ccfg.cutoff, ccfg.ion_cutoff))
    if i.size == 0:
        return {}
    is_ion = np.array([k == "ion" for k in kinds])
    ion_pair = is_ion[node_idx[i]] | is_ion[node_idx[j]]
    keep = np.where(ion_pair, d < ccfg.ion_cutoff, d < ccfg.cutoff)
    if donor is not None:
        other = np.where(is_ion[node_idx[i]], j, i)
        keep &= ~ion_pair | donor[other]
    i, j, d = i[keep], j[keep], d[keep]
    if i.size == 0:
        return {}
    na, nb = node_idx[i], node_idx[j]
    swap = na > nb
    i, j = np.where(swap, j, i), np.where(swap, i, j)
    na, nb = node_idx[i], node_idx[j]
    nn = int(node_idx.max()) + 1
    pair = na * nn + nb
    order = np.argsort(pair, kind="stable")
    pair_s = pair[order]
    cut = np.concatenate(([0], np.flatnonzero(np.diff(pair_s)) + 1, [len(pair_s)]))
    out = {}
    for lo, hi in itertools.pairwise(cut):
        m = order[lo:hi]
        p = int(pair_s[lo])
        a, b = p // nn, p % nn
        rp = np.unique(np.stack([res_idx[i[m]], res_idx[j[m]]], axis=1), axis=0)
        out[(a, b)] = Edge(
            a, b, len(m), rp, np.unique(i[m]), np.unique(j[m]), float(d[m].min())
        )
    return out


def _significant(
    e: Edge,
    kinds: list[str],
    ccfg: ContactCfg,
    ucfg: UnitCfg,
    sizes: np.ndarray | list[int] | None = None,
) -> bool:
    """Is this contact an interface? ``sizes[n]`` = resolved residues of node n (see ``polymer_need``)."""
    ka, kb = kinds[e.a], kinds[e.b]
    if (ka, kb) not in ucfg.allowed_pairs and (kb, ka) not in ucfg.allowed_pairs:
        return False
    for small, k in (
        ("ion", ccfg.min_ion_residues),
        ("ligand", ccfg.min_ligand_residues),
    ):
        if small in (ka, kb):
            if ka == small:
                atoms, pol_res = e.atoms_a, e.res_b
            else:
                atoms, pol_res = e.atoms_b, e.res_a
            min_atoms = 1 if small == "ion" else ccfg.min_ligand_atoms
            need = (
                min(k, int(sizes[e.b if ka == small else e.a]))
                if sizes is not None and ccfg.size_aware
                else k
            )
            return len(atoms) >= min_atoms and len(pol_res) >= max(1, need)
    sa = None if sizes is None else sizes[e.a]
    sb = None if sizes is None else sizes[e.b]
    return (
        len(e.res_a) >= ccfg.polymer_need(ka, sa, sb)
        and len(e.res_b) >= ccfg.polymer_need(kb, sb, sa)
        and e.n_atom_pairs >= ccfg.min_atom_pairs
    )


def significant_edges(
    xyz: np.ndarray,
    node_idx: np.ndarray,
    res_idx: np.ndarray,
    kinds: list[str],
    ccfg: ContactCfg | None = None,
    ucfg: UnitCfg | None = None,
    *,
    donor: np.ndarray | None = None,
    sizes: np.ndarray | list[int] | None = None,
) -> dict[tuple[int, int], Edge]:
    """Return the interfaces of an assembly: ``node_edges`` filtered by :func:`_significant`."""
    ccfg, ucfg = ccfg or ContactCfg(), ucfg or UnitCfg()
    edges = node_edges(xyz, node_idx, res_idx, kinds, ccfg, donor)
    return {k: e for k, e in edges.items() if _significant(e, kinds, ccfg, ucfg, sizes)}


def partners_of(sig: dict[tuple[int, int], Edge]) -> dict[int, set[int]]:
    """``node -> the nodes it has a significant edge to``."""
    out: dict[int, set[int]] = {}
    for a, b in sig:
        out.setdefault(a, set()).add(b)
        out.setdefault(b, set()).add(a)
    return out


def _side(e: Edge, node: int) -> int:
    return 0 if e.a == node else 1


def _touch(
    c: int, rset: dict[int, np.ndarray], sig: dict[tuple[int, int], Edge]
) -> int:
    """Residues of node ``c`` that contact a residue of R (``rset`` maps node -> residue ids)."""
    mine = [np.empty(0, dtype=np.int64)]
    for m, rm in rset.items():
        e = sig.get((min(c, m), max(c, m)))
        if e is None:
            continue
        sc, sm = _side(e, c), _side(e, m)
        sel = np.isin(e.res_pairs[:, sm], rm)
        mine.append(e.res_pairs[sel, sc])
    return len(np.unique(np.concatenate(mine)))


def find_units(
    xyz: np.ndarray,
    node_idx: np.ndarray,
    res_idx: np.ndarray,
    kinds: list[str],
    ccfg: ContactCfg | None = None,
    ucfg: UnitCfg | None = None,
    *,
    donor: np.ndarray | None = None,
    ab_class: list[str | None] | None = None,
    duplex: dict[tuple[int, int], int] | None = None,
    sizes: np.ndarray | list[int] | None = None,
    sig: dict[tuple[int, int], Edge] | None = None,
    stats: dict | None = None,
) -> list[Unit]:
    """One unit per significant edge (merged by node set); see the module docstring.

    ``ab_class`` (ANARCI chain type per node, None for non-antibody) and ``duplex`` (NA strand pairs
    from ``find_duplex``) add *forced* partners: whenever a unit holds an antibody / TCR chain, its
    best-contacting complementary chain joins; whenever it holds an NA strand, every strand it
    base-pairs with joins. Forced partners bypass ``max_polymer_chains`` (up to ``max_forced_polymer``).
    """
    from structcooker.instructions.unit.antibody import PAIR_PARTNERS

    ccfg, ucfg = ccfg or ContactCfg(), ucfg or UnitCfg()
    abc: list[str | None] = ab_class or [None] * len(kinds)
    duplex = duplex or {}
    if sum(k in ("protein", "na") for k in kinds) > ucfg.max_polymer_chains_in_assembly:
        if stats is not None:
            stats["units_found"] = 0
        return []
    if sig is None:
        sig = significant_edges(
            xyz, node_idx, res_idx, kinds, ccfg, ucfg, donor=donor, sizes=sizes
        )
    partners = partners_of(sig)
    dup_partners: dict[int, set[int]] = {}
    for a, b in duplex:
        dup_partners.setdefault(a, set()).add(b)
        dup_partners.setdefault(b, set()).add(a)

    def forced(n: int) -> set[int]:
        out = set(dup_partners.get(n, ()))
        if abc[n]:
            best, best_w = None, 0
            for m in partners.get(n, ()):
                if abc[m] in PAIR_PARTNERS.get(abc[n] or "", ()):
                    w = sig[(min(n, m), max(n, m))].weight
                    if w > best_w:
                        best, best_w = m, w
            if best is not None:
                out.add(best)
        return out

    def is_bundle_edge(key: tuple[int, int]) -> bool:
        a, b = key
        return bool(abc[a] and abc[b] and abc[b] in PAIR_PARTNERS.get(abc[a] or "", ()))

    # an ion alone is not an interface: it seeds only when it bridges >= 2 nodes
    seeds = [
        k for k in sig if all(kinds[n] != "ion" or len(partners[n]) >= 2 for n in k)
    ]
    limit = {
        "protein": ucfg.max_polymer_chains,
        "na": ucfg.max_polymer_chains,
        "ligand": ucfg.max_ligands,
        "ion": ucfg.max_ions,
    }
    poly = ("protein", "na")
    by_nodes: dict[tuple[int, ...], Unit] = {}
    bundle_only: dict[tuple[int, ...], bool] = {}

    def close(group: list[int], truncated: bool) -> bool:
        queue = list(group)
        while queue:
            for p in forced(queue.pop()):
                if p in group:
                    continue
                if sum(kinds[g] in poly for g in group) >= ucfg.max_forced_polymer:
                    truncated = True
                    continue
                group.append(p)
                queue.append(p)
        return truncated

    for key in seeds:
        seed = sig[key]
        R = {seed.a: seed.res_a, seed.b: seed.res_b}
        group = list(key)
        truncated = close(group, False)
        cands = []
        for c in set(partners[seed.a]) | set(partners[seed.b]):
            if c in group:
                continue
            s = _touch(c, R, sig)
            if kinds[c] in poly:
                # a polymer linked through an ion / ligand is judged by that edge's threshold
                small = [kinds[m] for m in key if kinds[m] in ("ion", "ligand")]
                need = (
                    ccfg.min_ion_residues
                    if "ion" in small
                    else ccfg.min_ligand_residues
                    if "ligand" in small
                    else ucfg.join_min_residues
                )
                if (
                    sizes is not None and ccfg.size_aware
                ):  # a short chain joins with all it has
                    need = max(1, min(need, int(sizes[c])))
            else:
                need = 1
            if s >= need:
                cands.append((s, c))
        cands.sort(key=lambda t: (-t[0], t[1]))
        for _, c in cands:
            if c in group:
                continue
            n_kind = sum(
                (kinds[g] in poly) == (kinds[c] in poly)
                and (kinds[c] in poly or kinds[g] == kinds[c])
                for g in group
            )
            if n_kind >= limit[kinds[c]]:
                truncated = True
                continue
            group.append(c)
            truncated = close(group, truncated)
        gk = tuple(sorted(group))
        if gk in by_nodes:
            by_nodes[gk].seeds.append(key)
            by_nodes[gk].truncated |= truncated
            bundle_only[gk] &= is_bundle_edge(key)
            continue
        members = {(a, b) for a in gk for b in gk if a < b}
        by_nodes[gk] = Unit(
            list(gk), [sig[k] for k in sorted(members) if k in sig], [key], truncated
        )
        bundle_only[gk] = is_bundle_edge(key)
    # a bare H-L (or TCR alpha-beta) unit is redundant when a larger unit holds the pair plus a partner
    sets = {gk: frozenset(gk) for gk in by_nodes}
    for gk in list(by_nodes):
        if bundle_only[gk] and any(sets[gk] < sets[o] for o in by_nodes if o != gk):
            del by_nodes[gk]
    units = sorted(by_nodes.values(), key=lambda u: (-u.weight, u.nodes))
    if stats is not None:
        stats["units_found"] = len(units)
    if len(units) > ucfg.max_units:
        units = _cover_first(units, sig, ucfg.max_units)
    return units


def _cover_first(units: list[Unit], sig: dict, max_units: int) -> list[Unit]:
    """Cut ``units`` down to ``max_units``, spending the budget on distinct interfaces first.

    Cutting the weight-ordered list outright drops whatever the units past the cap were the only
    ones to hold, and a large assembly loses interfaces with nothing in the record to say so. So
    walk the same order but keep a unit the moment it carries a significant edge no kept unit
    has; what is left over fills the rest of the budget, heaviest first. The order of the result
    is the order of the input, so the cut does not renumber the units it keeps.
    """
    covered: set[tuple[int, int]] = set()
    first: list[Unit] = []
    rest: list[Unit] = []
    for u in units:
        e = {
            (a, b)
            for i, a in enumerate(u.nodes)
            for b in u.nodes[i + 1 :]
            if (a, b) in sig
        }
        (first if e - covered else rest).append(u)
        covered |= e
    out = first[:max_units]
    out += rest[: max_units - len(out)]
    return sorted(out, key=lambda u: (-u.weight, u.nodes))


def select_waters(
    unit_xyz: np.ndarray,
    unit_node: np.ndarray,
    water_xyz: np.ndarray,
    near: float = 4.0,
    bridge: float = 3.5,
) -> tuple[np.ndarray, np.ndarray]:
    """Waters (O atoms) kept as context of a unit.

    Returns ``(indices into water_xyz, bridging flag)``; a water is kept when within
    ``near`` of any unit atom and flagged bridging when it is within ``bridge`` of atoms of
    two or more different unit nodes. Water never affects edges or residue sets.
    """
    if len(water_xyz) == 0 or len(unit_xyz) == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=bool)
    n_u = len(unit_xyz)
    xyz = np.vstack([unit_xyz, water_xyz])
    node = np.concatenate(
        [unit_node, np.full(len(water_xyz), int(unit_node.max()) + 1)]
    )
    i, j, d = inter_node_pairs(xyz, node, max(near, bridge))
    # inter_node_pairs orders i < j, so a unit-water pair has the unit atom as i and the water as j
    is_uw = j >= n_u
    i, j, d = i[is_uw], j[is_uw], d[is_uw]
    w = j - n_u
    keep_mask = d < near
    kept = np.unique(w[keep_mask])
    bridging = np.zeros(len(kept), dtype=bool)
    near_b = d < bridge
    pair = np.unique(np.stack([w[near_b], unit_node[i[near_b]]], axis=1), axis=0)
    if len(pair):
        ids, counts = np.unique(pair[:, 0], return_counts=True)
        two = set(ids[counts >= 2].tolist())
        bridging = np.array([k in two for k in kept.tolist()], dtype=bool)
    return kept, bridging


def unit_signature(unit: Unit, node_keys: list[str], bucket: int = 5) -> tuple:
    """Symmetry-invariant identity: node keys (seq id / CCD id) + bucketed contact sizes."""
    nodes = tuple(sorted(node_keys[n] for n in unit.nodes))
    es = tuple(
        sorted(
            (*sorted((node_keys[e.a], node_keys[e.b])), round(e.weight / bucket))
            for e in unit.edges
        )
    )
    return nodes, es


def drop_ion_subsets(units: list[Unit], kinds: list[str]) -> list[Unit]:
    """Drop a unit whose nodes are a strict subset of another unit's, the difference being only ions."""
    sets = [frozenset(u.nodes) for u in units]
    keep = []
    for n, u in enumerate(units):
        covered = any(
            sets[n] < sets[m] and all(kinds[x] == "ion" for x in sets[m] - sets[n])
            for m in range(len(units))
            if m != n
        )
        if not covered:
            keep.append(u)
    return keep


def monomer_units(
    units: list[Unit],
    kinds: list[str],
    sizes: list[int] | np.ndarray,
    duplex: dict[tuple[int, int], int] | None = None,
    min_residues: int = 1,
    sig: dict[tuple[int, int], Edge] | None = None,
    ucfg: UnitCfg | None = None,
) -> list[Unit]:
    """Units for the polymer nodes no contact unit holds, with their bound ligands and ions.

    ``sizes[n]`` is the number of resolved residues of node ``n``. Every protein / NA node that is in
    none of ``units`` and has at least ``min_residues`` resolved residues becomes a unit of its own
    (no seeds, so ``n_seed_edges`` stays 0 and a loader still finds monomers by it). Base-paired NA
    strands stay together, as in :func:`find_units`: free strands joined by ``duplex`` pairs form one
    unit. A ligand covalently bonded to the chain is already part of its node
    (``adapt.build_assembly``); with ``sig`` a non-covalent ligand or ion whose significant edges all
    point into the group joins it as well (caps ``max_ligands`` / ``max_ions``), so a lone chain keeps
    the metal or cofactor it was solved with instead of being stored stripped. Ligands and ions never
    make a unit of their own.
    """
    covered = {n for u in units for n in u.nodes}
    free = [
        n
        for n, k in enumerate(kinds)
        if k in ("protein", "na") and n not in covered and sizes[n] >= min_residues
    ]
    root = {n: n for n in free}

    def find(x: int) -> int:
        while root[x] != x:
            root[x] = root[root[x]]
            x = root[x]
        return x

    for a, b in duplex or {}:
        if a in root and b in root:
            root[find(max(a, b))] = find(min(a, b))
    groups: dict[int, list[int]] = {}
    for n in free:
        groups.setdefault(find(n), []).append(n)
    out = []
    for _, g in sorted(groups.items()):
        nodes = sorted(g)
        edges: list[Edge] = []
        if sig is not None:
            u = ucfg or UnitCfg()
            inside = set(nodes)
            # a ligand / ion joins when every node it touches is in this group (nothing shared with
            # a contact unit, nothing bridging to a chain outside)
            small = sorted(
                m
                for m, partners in partners_of(sig).items()
                if kinds[m] in ("ligand", "ion") and partners and partners <= inside
            )
            cap = {"ligand": u.max_ligands, "ion": u.max_ions}
            taken = {"ligand": 0, "ion": 0}
            for m in small:
                if taken[kinds[m]] >= cap[kinds[m]]:
                    continue
                taken[kinds[m]] += 1
                nodes.append(m)
            inside = set(nodes)
            edges = [e for k, e in sorted(sig.items()) if set(k) <= inside]
        out.append(Unit(sorted(nodes), edges))
    return out


def dedup(units: list[Unit], node_keys: list[str], bucket: int = 5) -> list[Unit]:
    """Drop units with a signature already seen, keeping the first."""
    seen, out = set(), []
    for u in units:
        s = unit_signature(u, node_keys, bucket)
        if s not in seen:
            seen.add(s)
            out.append(u)
    return out
