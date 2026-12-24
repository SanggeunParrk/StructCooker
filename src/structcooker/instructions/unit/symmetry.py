"""Exact removal of the copies a biological assembly makes by symmetry.

An assembly is built by applying the operators of ``pdbx_struct_oper_list`` to the
deposited asym units, so every chain instance is a pair ``(asym, operator)`` and carries
it in its chain id (``A_1``). The coordinates of an instance are ``X = M_o R_a``. A unit
is a set of such instances, and two units are the same structure exactly when one rigid
motion ``T`` maps the first onto the second, that is when ``M_o' = T M_o`` holds with the
same ``T`` for every paired node. Writing a unit in the frame of one of its own nodes
cancels ``T``::

    key(U) = min over u in U of sorted((part(v), M_ou^-1 M_ov) for v in U)

Two units are symmetry copies if and only if their keys are equal. The decision uses the
operator matrices alone: no contact size, no distance, no tolerance on the structure.

The operators are not kept in the stored entry, but they are recoverable: two instances
of one asym hold the same atoms in the same order, so ``M_o M_p^-1`` is the rigid motion
between their coordinates, which Kabsch returns at zero RMSD. Operators are resolved once
per entry against a root operator; the resulting matrices are the true ones conjugated by
that root, and a conjugation shared by the whole entry cancels in the comparison above.
Operators that never share an asym with the root form their own component and are never
called equivalent to one from another component.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from structcooker.instructions.unit.detect import unit_signature

if TYPE_CHECKING:
    from structcooker.instructions.mols import CIFMol
    from structcooker.instructions.unit.adapt import Assembly
    from structcooker.instructions.unit.detect import Unit

ROT_DECIMALS = 3  # a rotation entry is dimensionless; operator entries differ by ~1e-1
POS_DECIMALS = 2  # angstrom; copies of one asym sit angstroms apart at the very least
MIN_ATOMS = 3  # a rigid motion needs three non-collinear points
EXACT = 1e-2  # angstrom; an operator reproduces its copy, a mere best fit does not
MAX_ATOMS = 256  # more than enough to pin one down; keeps Kabsch cheap on long chains


def split_chain_id(chain_id: str) -> tuple[str, str]:
    """``A_1`` -> ``("A", "1")``; a chain id without an operator keeps the whole string."""
    asym, _, oper = str(chain_id).rpartition("_")
    return (asym, oper) if asym else (str(chain_id), "")


def _rigid(p: np.ndarray, q: np.ndarray) -> np.ndarray | None:
    """Return the 4x4 rigid motion taking ``p`` onto ``q`` (Kabsch), or None if ``p`` is degenerate."""
    if len(p) < MIN_ATOMS:
        return None
    pc, qc = p.mean(axis=0), q.mean(axis=0)
    u, s, vt = np.linalg.svd((p - pc).T @ (q - qc))
    if s[2] < 1e-6:  # collinear or coincident atoms do not fix a rotation
        return None
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    shift = qc - rot @ pc
    if np.abs(p @ rot.T + shift - q).max() > EXACT:
        return None  # a best fit, not an operator: the two are not copies of each other
    out = np.eye(4)
    out[:3, :3] = rot
    out[:3, 3] = shift
    return out


def instance_atoms(cm: CIFMol) -> dict[str, dict[str, np.ndarray]]:
    """``asym -> operator -> atom indices`` of one assembly, in the stored atom order."""
    out: dict[str, dict[str, np.ndarray]] = {}
    ids = cm.chains.chain_id.value
    for c in range(len(ids)):
        asym, oper = split_chain_id(ids[c])
        out.setdefault(asym, {})[oper] = cm.index_table.chains_to_atoms(np.array([c]))
    return out


def operator_frames(
    cms: list[CIFMol],
) -> dict[str, tuple[int, np.ndarray]]:
    """``operator -> (component, 4x4)`` for one entry, each matrix conjugated by its root.

    Two instances of one asym give the rigid motion between their operators; the motions
    are propagated from the first operator of each connected component.
    """
    pairs: dict[tuple[str, str], np.ndarray] = {}
    opers: set[str] = set()
    for cm in cms:
        xyz = cm.atoms.xyz.value
        for inst in instance_atoms(cm).values():
            ops = sorted(inst)
            opers.update(ops)
            for i, a in enumerate(ops):
                for b in ops[i + 1 :]:
                    if (a, b) in pairs:
                        continue
                    pa, pb = xyz[inst[a]], xyz[inst[b]]
                    if len(pa) != len(pb):
                        continue
                    ok = np.isfinite(pa).all(axis=1) & np.isfinite(pb).all(axis=1)
                    sel = np.flatnonzero(ok)[:MAX_ATOMS]
                    m = _rigid(pa[sel], pb[sel])
                    if m is not None:
                        pairs[(a, b)] = m  # X_b = m X_a, so m = M_b M_a^-1
    frames: dict[str, tuple[int, np.ndarray]] = {}
    adj: dict[str, list[tuple[str, np.ndarray]]] = {o: [] for o in opers}
    for (a, b), m in pairs.items():
        adj[a].append((b, m))
        adj[b].append((a, np.linalg.inv(m)))
    for comp, root in enumerate(sorted(opers)):
        if root in frames:
            continue
        frames[root] = (comp, np.eye(4))
        stack = [root]
        while stack:
            cur = stack.pop()
            for nxt, m in adj[cur]:
                if nxt not in frames:
                    frames[nxt] = (comp, m @ frames[cur][1])
                    stack.append(nxt)
    return frames


def node_instances(asm: Assembly, cm: CIFMol) -> list[tuple[Any, str]]:
    """Per node, ``(part, operator)``: what the node is inside its asym, and which copy it is.

    ``part`` is built from the asym ids and the residue positions inside them, so the copies
    of one node under different operators share it.
    """
    ix = cm.index_table
    ids = cm.chains.chain_id.value
    first_res = {
        c: int(ix.chains_to_residues(np.array([c]))[0]) for c in range(len(ids))
    }
    chain_of_atom = ix.atoms_to_chains(np.arange(len(cm.atoms.xyz.value)))
    res_of_atom = ix.atoms_to_residues(np.arange(len(cm.atoms.xyz.value)))
    out: list[tuple[Any, str]] = []
    for n in range(len(asm.kinds)):
        atoms = asm.atom_ids[asm.node_idx == n]
        chains = chain_of_atom[atoms]
        parts = {
            (
                split_chain_id(ids[int(c)])[0],
                int(res_of_atom[a]) - first_res[int(c)],
            )
            for a, c in zip(atoms.tolist(), chains.tolist(), strict=True)
        }
        oper = split_chain_id(ids[int(chains[0])])[1] if len(chains) else ""
        out.append((tuple(sorted(parts)), oper))
    return out


def _quantize(m: np.ndarray) -> tuple:
    rot = np.round(m[:3, :3], ROT_DECIMALS) + 0.0
    pos = np.round(m[:3, 3], POS_DECIMALS) + 0.0
    return (*rot.ravel().tolist(), *pos.tolist())


def orbit_key(
    unit: Unit,
    inst: list[tuple[Any, str]],
    frames: dict[str, tuple[int, np.ndarray]],
) -> tuple:
    """Write the unit in the frame of each of its nodes and return the smallest (see the module docstring).

    A unit whose operators are not all in one component, or whose operators were not
    resolved, falls back to its own node instances: nothing else is called equal to it.
    """
    nodes = [inst[n] for n in unit.nodes]
    known = [frames.get(o) for _, o in nodes]
    if not nodes or any(k is None for k in known):
        return ("raw", tuple(sorted(nodes)))
    comps = {k[0] for k in known}  # type: ignore[index]
    if len(comps) != 1:
        return ("raw", tuple(sorted(nodes)))
    mats = [k[1] for k in known]  # type: ignore[index]
    views = []
    for mu in mats:
        inv = np.linalg.inv(mu)
        views.append(
            tuple(
                sorted(
                    (part, _quantize(inv @ mv))
                    for (part, _), mv in zip(nodes, mats, strict=True)
                )
            )
        )
    return ("sym", comps.pop(), min(views))


class CopyIndex:
    """Numbers the units of one entry: ``(group, copy)``, copies of one complex sharing a group.

    A unit that an operator of the entry maps onto one already numbered holds the same coordinates
    in a different place and is dropped: there is nothing in it to learn. Anything else that repeats
    a unit under the 2026-11 keys -- the same node sequences and contact size, which is what the
    copies a deposited model carries look like -- is kept and numbered as the next copy of that
    group, so a reader groups by the group number instead of trusting that one was thrown away.
    Keys: the per-edge contact size inside an assembly (buckets of ``bucket``), the total across the
    assemblies of an entry (buckets of ``entry_bucket``). ``bucket=None`` numbers by operators alone.
    """

    def __init__(self, bucket: int | None = 5, entry_bucket: int = 10) -> None:
        self.bucket = bucket
        self.entry_bucket = entry_bucket
        self.orbits: set[tuple] = set()
        self.by_signature: dict[tuple, int] = {}
        self.by_entry_key: dict[tuple, int] = {}
        self.copies: list[int] = []

    def new_assembly(self) -> None:
        """Start another assembly: its per-edge signatures are its own."""
        self.by_signature = {}

    def place(
        self,
        unit: Unit,
        inst: list[tuple[Any, str]],
        frames: dict[str, tuple[int, np.ndarray]],
        node_keys: list[str],
    ) -> tuple[int, int] | None:
        """``(group, copy)`` for this unit, or None when an operator copy of it is already in."""
        orbit = orbit_key(unit, inst, frames)
        if orbit in self.orbits:
            return None
        self.orbits.add(orbit)
        keys: tuple[tuple[dict[tuple, int], tuple], ...] = (
            ()
            if self.bucket is None
            else (
                (self.by_signature, unit_signature(unit, node_keys, self.bucket)),
                (
                    self.by_entry_key,
                    (
                        tuple(sorted(node_keys[n] for n in unit.nodes)),
                        round(unit.weight / self.entry_bucket),
                    ),
                ),
            )
        )
        group = next((d[k] for d, k in keys if k in d), None)
        if group is None:
            group = len(self.copies)
            self.copies.append(0)
        for d, k in keys:
            d.setdefault(k, group)
        copy = self.copies[group]
        self.copies[group] += 1
        return group, copy

    def number(
        self,
        units: list[Unit],
        inst: list[tuple[Any, str]],
        frames: dict[str, tuple[int, np.ndarray]],
        node_keys: list[str],
    ) -> tuple[list[Unit], list[tuple[int, int]]]:
        """Return the units that are not operator copies, with their ``(group, copy)`` numbers."""
        kept: list[Unit] = []
        nums: list[tuple[int, int]] = []
        for u in units:
            n = self.place(u, inst, frames, node_keys)
            if n is not None:
                kept.append(u)
                nums.append(n)
        return kept, nums
