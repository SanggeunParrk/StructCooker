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

## Sending

Not sent anywhere yet. Sizes: about 1.7 TB with `ofd_long` (981 GB), 0.7 TB without. H100 has 7.3 TB free, cssb 9.6 TB (PDB-only server).
