#!/usr/bin/env python3
"""Assemble ``psk_design_db``: one folder that gathers the design / distillation datasets of the release as symlinks.

Nothing is copied: every entry points into ``$BIOMOL_ROOT`` (or the abag tree), so the folder is a view that costs no disk and follows
rebuilds. Send it with ``rsync -aL`` (follow links). Writes ``README.md`` and ``MANIFEST.tsv`` (dataset, link, target, size from the DB's
``.meta.json``/``du``). Rerun to refresh; existing links are replaced, nothing else is touched.

    python scripts/transfer/make_psk_design_db.py [--dest DIR]
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path

ROOT = Path(os.environ.get("BIOMOL_ROOT", "/data/shared/cssb_data/BioMol_clean"))
# dataset -> (what it is, {link name in the dataset folder: path relative to ROOT}); a missing target is skipped and reported
DATASETS: dict[str, tuple[str, dict[str, str]]] = {
    "unit_pdb": (
        "Unit DB of the PDB: 2..N touching molecules of a bioassembly, or a monomer (docs/unit-db.md)",
        {"lmdb": "lmdb/unit/pdb", "metadata/pdb_chain_tags.csv": "metadata/pdb_chain_tags.csv"},
    ),
    "reglyco": (
        "Re-Glyco: GlycoShape glycans rebuilt on PDB sites, delta-coded (docs/reglyco-loader.md; read with DeltaReader)",
        {"lmdb": "lmdb/glycan/reglyco", "metadata/reglyco_examples.parquet": "metadata/reglyco_examples.parquet"},
    ),
    "rfd4_proteina": (
        "RFD4-Proteina sets as BioMol records: omol, rna_monomer, na_complex, antibody/tcr distill, synthetic_ncaa, ncaa_scaffolds (docs/rfd4-sets.md)",
        {
            "lmdb": "lmdb/rfd4",
            **{f"metadata/{p.name}": f"metadata/{p.name}" for p in sorted((ROOT / "metadata").glob("rfd4_*"))},
        },
    ),
    # structures only (the *_attached DBs: the record plus its seq_id / cluster ids); no MSA, no templates
    "afdb_multimer": ("AFDB homo/heterodimers", {"lmdb/cif_attached": "lmdb/afdb_multimer/cif_attached"}),
    "teddymer": (
        "Teddymer / TED domain dimers (the RFD4 Hub's `ted_dimers` is the same source and is not downloaded)",
        {"lmdb/cif_attached": "lmdb/teddymer/cif_attached"},
    ),
    "ofd_short": ("OpenFold distillation, short monomers", {"lmdb/cif_attached": "lmdb/distillation_short/cif_attached"}),
    "ofd_rna": ("OpenFold distillation, RNA", {"lmdb/cif_attached": "lmdb/distillation_rna/cif_attached"}),
    "ofd_disordered": ("OpenFold distillation, disordered", {"lmdb/cif_attached": "lmdb/distillation_disordered/cif_attached"}),
    "ofd_long": ("OpenFold distillation, long monomers (large: send last, or not)", {"lmdb/cif_attached": "lmdb/distillation_long/cif_attached"}),
    "ccd": ("Chemical component dictionary DBs the records resolve against", {"lmdb": "lmdb/ccd"}),
}


def size_of(path: Path) -> int:
    """Return bytes from ``*.meta.json`` files under ``path`` (cheap); fall back to ``du`` for a plain directory/file."""
    metas = [path] if path.name.endswith(".meta.json") else list(path.rglob("*.meta.json")) if path.is_dir() else []
    if metas:
        return sum(json.loads(m.read_text()).get("total_bytes", 0) for m in metas)
    out = subprocess.run(["du", "-sb", "--apparent-size", str(path)], capture_output=True, text=True, check=False)  # noqa: S603, S607
    return int(out.stdout.split()[0]) if out.stdout else 0


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default=str(ROOT.parent / "psk_design_db"))
    a = ap.parse_args()
    dest = Path(a.dest)
    rows, skipped = [], []
    for name, (_, links) in DATASETS.items():
        for link, rel in links.items():
            target = ROOT / rel
            if not target.exists():
                skipped.append(f"{name}/{link}")
                continue
            out = dest / name / link
            out.parent.mkdir(parents=True, exist_ok=True)
            if out.is_symlink():
                out.unlink()
            out.symlink_to(target)
            rows.append((name, link, str(target), size_of(target)))
    (dest / "MANIFEST.tsv").write_text(
        "dataset\tlink\ttarget\tbytes\n" + "".join(f"{n}\t{ln}\t{t}\t{b}\n" for n, ln, t, b in rows)
    )
    per = {n: sum(b for m, _, _, b in rows if m == n) for n in DATASETS}
    lines = [
        "# psk_design_db",
        "",
        "Structure-only design / distillation datasets of the BioMol release gathered in one folder (no MSAs, no templates). Every entry is a symlink (nothing is copied);",
        "send with `rsync -aL`. `MANIFEST.tsv` lists each link, its target and its size. Sizes below are DB payload (`total_bytes`).",
        "",
        "| dataset | what | size |",
        "|---|---|---:|",
        *(f"| `{n}/` | {d} | {per[n] / 1e9:,.1f} GB |" for n, (d, _) in DATASETS.items() if per[n]),
        "",
        "Layout of a dataset folder: `lmdb/` (the DBs, each `<name>.lmdb` with `.index.tsv` and `.meta.json`), `metadata/` (per-record tables, join on the record key).",
        "Records are BioMol values read with `structcooker.instructions.transforms.codecs.from_bytes`; Re-Glyco needs `delta_codec.DeltaReader`.",
        "A `shards.json` collection (omol, OFD long) keeps its shards inside its own directory.",
    ]
    (dest / "README.md").write_text("\n".join(lines) + "\n")
    print(f"{len(rows)} links in {dest}; skipped (missing): {skipped}")
    for n in DATASETS:
        if per[n]:
            print(f"  {n:18s} {per[n] / 1e9:12,.1f} GB")


if __name__ == "__main__":
    main()
