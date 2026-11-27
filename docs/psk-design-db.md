# psk_design_db

One folder of structure-only datasets for design-model training, assembled from the BioMol release. **No MSAs and no templates.**
Location on the build server: `/data/shared/cssb_data/psk_design_db/` (a sibling of `BioMol_clean`). Built by
`scripts/transfer/make_psk_design_db.py`, which only makes symlinks (no copy; rerun after a rebuild; send with `rsync -aL`).
The folder carries its own `README.md` and a `MANIFEST.tsv` (dataset, link, target, bytes).

## Datasets

| folder | what | source | records | docs |
|---|---|---|---:|---|
| `unit_pdb/` | units of the PDB: 2..N touching molecules of a bioassembly, or a monomer (`n_seed_edges == 0`) | PDB | 944,828 | [unit-db.md](unit-db.md) |
| `reglyco/` | GlycoShape glycans rebuilt on PDB glycosylation sites; delta-coded, read with `DeltaReader` | RFD4-Proteina `reglyco` | 2,992,448 | [reglyco-loader.md](reglyco-loader.md) |
| `rfd4_proteina/` | seven sets, below | RFD4-Proteina Hub, commit `aa86df1e` | 55.9 M | [rfd4-sets.md](rfd4-sets.md) |
| `afdb_multimer/` | AFDB homo- and heterodimers | AFDB multimer release | 1,831,003 | [stages.md](stages.md) |
| `teddymer/` | TED domain dimers | Teddymer | 510,454 | [stages.md](stages.md) |
| `ofd_short/` `ofd_rna/` `ofd_disordered/` `ofd_long/` | OpenFold distillation sets | OpenFold3 | 430,418 / 126,778 / 28,567 / 16,099,404 | [stages.md](stages.md) |
| `ccd/` | CCD DBs the records resolve against | wwPDB CCD | 50,782 | [stages.md](stages.md) |

The seven `rfd4_proteina` sets: `omol` (53,656,064 DFT molecules and complexes), `rna_monomer` (371,017 Protenix-v2 RNA), `na_complex` (20,261 ESMFold2
protein-DNA), `antibody_distill` (75,576 ESMFold2 antibody-antigen), `tcr_distill` (3,941 AF2 TCR-pMHC), `synthetic_ncaa` (1,463,222 PTM/NCAA peptide
conformers), `ncaa_scaffolds` (288,390 NCAA scaffold peptides). Re-Glyco is the Hub's eighth component and sits in its own folder because of its codec.

## What is in each folder

`lmdb/` holds the DBs, `metadata/` the per-record tables (join on the record key: Hub columns of `rfd4_*`, `reglyco_examples.parquet`, the per-residue
`ig_region`/`cdr` of the antibody and TCR sets, `pdb_chain_tags.csv` for PTM / glycan / cyclic tags of PDB chains, `rfd4_omol_unconvertible.tsv`).
For `afdb_multimer`, `teddymer` and `ofd_*` only the `cif_attached` DB is linked (the record plus its seq_id and cluster ids); the base `cif`, `msa*`
and `template` DBs stay in the release. A record is a BioMol value `{assembly_dict, metadata_dict}`, read with `codecs.from_bytes`.

## RFD4 attached form (replacing the base form)

The seven `rfd4_proteina` sets are being replaced by their attached form (`rfd4_proteina/lmdb/<set>/cif_attached/`, [rfd4-sets.md](rfd4-sets.md#attached-form-rfd4set_attached)),
with `rfd4_seq_id_map.tsv` and `seq_cluster40_<CODE>.tsv` in `rfd4_proteina/metadata/`, so that every `cif_attached` DB of the folder reads the same way.
State on 2026-11-27:

| where | attached | base form |
|---|---|---|
| cssb `/public_data02/psk_design_db` | built there; checked | still there |
| H100 `/home/public_data/psk_design_db` (moved from `~/data/`) | sent from cssb; 36 files equal by size, md5 up to 200 MB, 8 random 64 MiB regions of larger ones | still there |
| this server | not yet: `scripts/transfer/fetch_rfd4_attached.sbatch` (its partition is inactive); it rebuilds the view when its checks pass | the view still links it |

`README.md` and `MANIFEST.tsv` on the two servers still describe the base form until the base copies are removed. The base DBs stay in this server's release.

## Duplicates

No dataset is a copy of another: the sources differ. Decisions that keep it so:

* RFD4's `ted_dimers` is the same source as our Teddymer (510,213 vs 510,454 records after filters). It is not downloaded; `teddymer/` is ours.
* The Hub's PDB-derived sets (`pdb_interfaces`, `antibody_interfaces_pdb`, `tcr_interfaces_pdb`, `pdb_dna_interface`, `pdb_ptm`, `pdb_glycan`, `plinder`)
  are not downloaded: they overlap `unit_pdb`. Their PTM / glycan / cyclic information is the tag CSV.
* `abag_distillation` has no structures (pairs, MSAs, templates only) and is not in this folder.

**Not checked:** identical sequences *across* datasets (for instance `rna_monomer` against `ofd_rna`, or AFDB dimer chains against Teddymer domains).
The datasets are not clustered against each other; a loader that mixes them must deduplicate by sequence itself.

## Not downloaded from the Hub

`afdb_monomer` (56 GB), `cpsea_afdb` and `cpsea_pdb` (cyclic peptides), `plinder`, `ted_dimers` and the PDB-derived sets above. Adding one means
a `rfd4/<set>` worklist and stage pair (`COMPONENTS` in `transforms/rfd4_worklist.py`) after the download (`scripts/staging/download_rfd4_proteina.py`).

## Transfer plan (executed 2026-11-18)

State found on 2026-11-17 by reading both servers (`meta.json` entries and bytes compared with the local ones):

| dataset | H100 `~/data/BioMolDB_20261014` | cssb `/public_data02/BioMolDB_20261014` |
|---|---|---|
| `afdb_multimer`, `teddymer`, `ofd_short`, `ofd_rna`, `ofd_long`, `ccd` | present, same entries and bytes | present, same entries and bytes |
| `ofd_disordered` | `cif_disordered_attached` only (no `_precontact`, by design) | both |
| `unit_pdb`, `reglyco`, `rfd4_proteina`, their `metadata/` tables | absent | absent |

New folder on each server, a sibling of the release folder: H100 `~/data/psk_design_db/`, cssb `/public_data02/psk_design_db/` (the way `abag_distillation` sits on cssb).

1. **Already on the server: copy there, no transfer.** `cp -a` (a real copy, not a hard link: the release DBs are patched in place now and then) of each `cif_attached` DB and `ccd` from
   `BioMolDB_20261014/lmdb/...` to `psk_design_db/<dataset>/lmdb/...`. About 1.2 TB on the same disk (981 GB of it `ofd_long`). Check: `meta.json` and `index.tsv` md5 equal to the source.
2. **Missing: send from here** with `rsync -aL --inplace --partial` from `psk_design_db/` (`send_units.sbatch` style: sbatch, a few streams, a rerun resumes):
   `unit_pdb` 321 GB, `rfd4_proteina` 198 GB (omol 216 GB payload, 8 shards, sent whole), `reglyco` 12 GB, tables 2.5 GB. About 0.53 TB; the earlier rate (154 GB in 25 min) puts it near 1.5-2 h per server, both servers at once.
   Check: size of every file, md5 of `meta.json` / `index.tsv`, full md5 under 200 MB and 8 random 64 MiB regions of the larger ones; then `README.md` and `MANIFEST.tsv` last.
3. **Space.** After both steps H100 holds about +1.7 TB (7.3 TB free), cssb the same (9.6 TB free). The existing `lmdb/interface/` (superseded contact-only build) is not touched.
4. **Open decision:** cssb has been a PDB-only server. Send it `rfd4_proteina/` and `reglyco/` too, or only `unit_pdb/` and the copies of step 1.
5. **Open decision:** `ofd_long` is the largest copy (981 GB, 16 M records); keep it on both servers or leave it out of the new folder there.

Done on both servers with `scripts/transfer/send_psk_design_db.sbatch h100|cssb`: every check passed (`ALL OK`), `README.md` and `MANIFEST.tsv` written last. Scratch build dirs (`.*.build`) and `.before_bridge_fix` are excluded from copies and sends. Both decisions went to the default: cssb got every dataset, `ofd_long` included.
