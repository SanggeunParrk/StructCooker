"""Old vs new edge definition on the same sample of cif_pdb entries (sbatch only).

usage: compare_edges.py <cif_pdb.lmdb> <index.tsv> <N> <seed> <out_dir> [max_value_MB]

Runs ``extract_units`` twice per entry: once with the thresholds of the 2026-11 release
(``OLD``: no na-na / na-ligand edge, fixed 5-residue rule, no atom-pair floor, duplex 4 bp, monomer
chains stored without their ligands and ions) and once with ``params/unit.yaml`` as it stands, and
writes what changed (``compare.json``, ``compare.md``): units gained and lost per class, the new
unit types, and examples to look at.
"""

import json
import random
import sys
import time
import traceback
from collections import Counter
from pathlib import Path

from structcooker.instructions.readers.lmdb import read_lmdb
from structcooker.instructions.transforms.cifmol import convert_to_cifmol_dict
from structcooker.instructions.unit.adapt import pick_alt_keys
from structcooker.instructions.unit.antibody import AntibodyClassifier
from structcooker.instructions.unit.config import load_config
from structcooker.instructions.unit.pipeline import extract_units

db, index, n, seed, out = (
    sys.argv[1],
    sys.argv[2],
    int(sys.argv[3]),
    int(sys.argv[4]),
    Path(sys.argv[5]),
)
max_mb = float(sys.argv[6]) if len(sys.argv) > 6 else 200
out.mkdir(parents=True, exist_ok=True)

OLD = {
    "contact.size_aware": False,
    "contact.min_atom_pairs": 0,
    "duplex.min_bp": 4,
    "monomer.attach_small": False,
    "unit.allowed_pairs": [
        ["protein", "protein"],
        ["protein", "na"],
        ["protein", "ligand"],
        ["protein", "ion"],
        ["na", "ion"],
    ],
}
cfg_old, cfg_new = load_config(overrides=OLD), load_config()
ab = AntibodyClassifier()

rows = [
    line.rstrip("\n").split("\t")
    for line in open(index)
    if not line.startswith(("#", "key"))
]
keys = [r[0] for r in rows if int(r[1]) < max_mb * 1e6]
random.Random(seed).shuffle(keys)
keys = keys[:n]


def unit_label(kinds, nodes, seeds):
    """``2protein+1ligand`` style label, with ``monomer:`` for an edge-less unit."""
    c = Counter(kinds[i] for i in nodes)
    body = "+".join(f"{c[k]}{k}" for k in ("protein", "na", "ligand", "ion") if c[k])
    return ("monomer:" if not seeds else "") + body


def describe(asm, units):
    """``{frozenset of node keys: label}`` per unit, so the two runs can be compared by node set."""
    return {
        frozenset((asm.keys[i], i) for i in u.nodes): unit_label(
            asm.kinds, u.nodes, u.seeds
        )
        for u in units
    }


stats = {
    "entries": 0,
    "failed": 0,
    "units_old": 0,
    "units_new": 0,
    "entries_changed": 0,
    "t0": time.time(),
}
gained, lost, examples = Counter(), Counter(), {}

for key in keys:
    try:
        rec = read_lmdb(db, key)
        cms = convert_to_cifmol_dict(rec)
        for ck in pick_alt_keys(cms):
            cm = cms[ck]["cifmol"]
            asm_o, units_o, _ = extract_units(cm, cfg_old, ab)
            asm_n, units_n, _ = extract_units(cm, cfg_new, ab)
            o, nw = describe(asm_o, units_o), describe(asm_n, units_n)
            stats["units_old"] += len(o)
            stats["units_new"] += len(nw)
            for k in nw.keys() - o.keys():
                gained[nw[k]] += 1
                examples.setdefault(nw[k], []).append(f"{key}:{ck}")
            for k in o.keys() - nw.keys():
                lost[o[k]] += 1
                examples.setdefault("LOST " + o[k], []).append(f"{key}:{ck}")
            if o.keys() != nw.keys():
                stats["entries_changed"] += 1
        stats["entries"] += 1
    except Exception:  # noqa: BLE001
        stats["failed"] += 1
        traceback.print_exc(limit=2)

stats["seconds"] = round(time.time() - stats["t0"], 1)
res = {
    "stats": stats,
    "gained": dict(gained.most_common()),
    "lost": dict(lost.most_common()),
    "examples": {k: v[:5] for k, v in examples.items()},
}
(out / "compare.json").write_text(json.dumps(res, indent=1))
lines = [
    "# Old vs new edge definition",
    "",
    f"{stats['entries']} entries ({stats['failed']} failed), "
    f"{stats['units_old']:,} units before, {stats['units_new']:,} after "
    f"({stats['units_new'] - stats['units_old']:+,}); "
    f"{stats['entries_changed']} entries changed.",
    "",
    "| change | unit type | units |",
    "|---|---|---:|",
    *[f"| gained | {k} | {v} |" for k, v in gained.most_common(30)],
    *[f"| lost | {k} | {v} |" for k, v in lost.most_common(30)],
]
(out / "compare.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
