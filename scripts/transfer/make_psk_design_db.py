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

RFD4_SETS = ("omol", "rna_monomer", "na_complex", "antibody_distill", "tcr_distill", "synthetic_ncaa", "ncaa_scaffolds")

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
        "RFD4-Proteina sets, attached form (seq_id / cluster_id on every chain): omol, rna_monomer, na_complex, antibody/tcr distill, synthetic_ncaa, ncaa_scaffolds (docs/rfd4-sets.md)",
        {
            **{f"lmdb/{x}/cif_attached": f"lmdb/rfd4/{x}/cif_attached" for x in RFD4_SETS},
            **{f"metadata/{p.name}": f"metadata/{p.name}" for p in sorted((ROOT / "metadata").glob("rfd4_*"))},
            **{f"metadata/seq_cluster40_{c}.tsv": f"metadata/seq_cluster40_{c}.tsv" for c in ("RNM", "NAC", "ABD", "TCD", "SNC", "NSC", "OML")},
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


RECORDS = {
    "unit_pdb": "944,828 units of 247,987 PDB entries",
    "reglyco": "2,992,448 (11,160 PDB entries)",
    "rfd4_proteina": "55.9 M (omol 53.66 M, synthetic_ncaa 1.46 M, ...)",
    "afdb_multimer": "1,831,003 (homo 1,750,755 + hetero 80,248)",
    "teddymer": "510,454",
    "ofd_short": "430,418",
    "ofd_rna": "126,778",
    "ofd_disordered": "28,567",
    "ofd_long": "16,099,404",
    "ccd": "50,782 components",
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
    # rfd4_proteina/lmdb was once one link to the release's lmdb/rfd4: it has to go first, or the new links would be made inside the release
    old = dest / "rfd4_proteina" / "lmdb"
    if old.is_symlink():
        old.unlink()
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
        "Structure-only design / distillation datasets of the BioMol release, gathered in one folder: no MSAs, no templates.",
        "Every entry is a symlink (nothing is copied); send with `rsync -aL`. `MANIFEST.tsv` lists each link, its target and its size.",
        "Full description: `docs/psk-design-db.md` of the StructCooker repository.",
        "",
        "| dataset | what | records | size |",
        "|---|---|---:|---:|",
        *(f"| `{n}/` | {d} | {RECORDS[n]} | {per[n] / 1e9:,.1f} GB |" for n, (d, _) in DATASETS.items() if per[n]),
        "",
        "Sizes are DB payload (`total_bytes` of each `.meta.json`).",
        "",
        "## Layout",
        "",
        "`<dataset>/lmdb/` holds the DBs (each `<name>.lmdb` with `.index.tsv` and `.meta.json`; a `shards.json` collection keeps its shards inside its own",
        "directory); `<dataset>/metadata/` holds per-record tables. Decode a value with `structcooker.instructions.transforms.codecs.from_bytes`.",
        "Every `cif_attached` DB (`rfd4_proteina`, `afdb_multimer`, `teddymer`, `ofd_*`) holds the attached form: per assembly key (`1_1_.`) a",
        "`cifmol_attached_dict` with `seq_id` and `cluster_id` on every chain. Two datasets differ: `unit_pdb` holds unit records (docs/unit-db.md) and",
        "`reglyco` holds deltas (read them with `delta_codec.DeltaReader`).",
        "",
        "## No duplicates between the datasets",
        "",
        "The datasets come from different sources and none is a copy of another: PDB (`unit_pdb`), RFD4-Proteina (`rfd4_proteina`, `reglyco`),",
        "OpenFold distillation (`ofd_*`), Teddymer, AFDB multimer. The RFD4 Hub's own `ted_dimers`, `afdb_monomer` and PDB-derived sets are not",
        "downloaded (Teddymer is the same source as `ted_dimers`; the PDB sets overlap `unit_pdb`). Not checked: identical *sequences* across datasets",
        "(e.g. `rfd4_proteina/rna_monomer` against `ofd_rna`); the datasets are not clustered against each other.",
    ]
    (dest / "README.md").write_text("\n".join(lines) + "\n")
    print(f"{len(rows)} links in {dest}; skipped (missing): {skipped}")
    for n in DATASETS:
        if per[n]:
            print(f"  {n:18s} {per[n] / 1e9:12,.1f} GB")


if __name__ == "__main__":
    main()
