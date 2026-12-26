# Unit DB (PDB)

A DB of **units**: the pieces of one PDB bioassembly a model is trained on, stored with all their
heavy-atom coordinates **and the surrounding waters**. A unit is either a group of 2..N molecules in
contact (the sample for models that need "a binder and its target": antibody + antigen, protein + dsDNA,
protein + ligand + ions, ...) or a **monomer unit**: a polymer chain that touches nothing. The PDB is
cut into units once; which units a model sees (monomers only, complexes only, a class of chains) is a
filter on the manifest, not another DB. Voxelisation or cropping is left to the consumer.

> **State.** Rebuilt on 2026-12-25 with the 2026-12 edge definition and the operator test for copies:
> `$BIOMOL_ROOT/lmdb/unit/pdb` on BioAI holds **1,442,954 units** of 248,000 entries (211.9 GB), keyed
> `<pdb>_<assembly>_<model>_<group>_<copy>`. The build of 2026-11-10 is beside it as `pdb.2026-11`
> (944,828 units, the old key and no stored copies); every count in this file that names a number and
> is not marked otherwise describes the new build. The older `lmdb/interface/pdb` on cssb is older
> still (contact units only, no monomers).

Code: `src/structcooker/instructions/unit/` · thresholds: `src/structcooker/instructions/unit/params/` ·
stages: `db_configs/unit/` (set manifest `db_configs/MANIFEST_unit.yaml`, part of `MANIFEST_all.yaml`) ·
recipes: `src/structcooker/workflows/` · developer tools: `scripts/unit/` · tests: `tests/unit/`. The DB is a normal
part of the release DAG: `structcooker build unit/<stage>`, `build-all`, and `e2e-sample` build it like any other.

## What is a node, what is a unit

A **node** is one of

| kind | what | key |
|---|---|---|
| `protein` | a polypeptide chain | `P:<sequence>` (canonical parent letters) |
| `na` | a DNA / RNA / hybrid chain | `N:<sequence>` |
| `ligand` | a CCD molecule, or a glycan chain; a ligand covalently bonded (`struct_conn` `covale`) to a polymer is merged into that polymer's node (a ligand bonded to two polymers joins the one with the lower node index; the polymers are never fused, see *Node merge fix* below) | `L:<ccd>` or `L:<ccd-ccd>` |
| `ion` | a single-atom non-polymer (Mg, Zn, Ca, ...) | `I:<ccd>` |

Water is never a node.

**Edges** (all thresholds in `src/structcooker/instructions/unit/params/unit.yaml`):

- polymer-polymer: heavy atoms < 5.0 A apart, >= 10 contacting atom pairs, and enough contacting residues on
  *both* sides: 5 between proteins, 3 where a side is NA (`min_residues`, `min_na_residues`). Neither
  threshold can exceed the length of either chain (`size_aware`), so a 4-residue peptide and the groove it sits
  in are judged by the 4 residues that can touch, not dropped for lacking a fifth; `min_atom_pairs` is what keeps
  a thin crystal brush out. Set `contact.size_aware: false` for the fixed 5-residue rule of the 2026-11 release.
- polymer-ligand: >= 3 ligand heavy atoms within 5.0 A and >= 2 contacting polymer residues — on NA as on protein,
  so a riboswitch with its metabolite or an intercalated DNA is a unit (2gdi: RNA + TPP + Mg, nothing before)
- NA-NA: an ordinary polymer-polymer edge. Base pairing is no longer the only way two strands meet: tertiary
  contacts, junctions and short overhangs count (3khc: the 4-nt strand pairing with the 8-mer over the flipped-out
  damaged base was a lone monomer before)
- ion: N / O / S donors of a polymer within 3.0 A (MetalPDB and InterMetalDB use the same distance); an
  ion starts a unit only when it bridges >= 2 nodes (an ion on one chain is not an interface), but it is stored
  with the chain it binds, monomer units included (see *Monomer units*)
- not edges: ligand-ligand, ligand-ion, ion-ion (`unit.allowed_pairs`)

**Units.** Every significant edge seeds one unit. R = the contacting residues of both sides of the seed
edge; every other node that has a significant edge touching R joins (one hop only, so a complex does not
percolate): >= 3 of its residues touch R for a polymer, one contact for an ion or ligand. Caps: 6 polymers,
4 ligands, 8 ions per unit; a unit that hit a cap is flagged `truncated`. Units with the same node set are merged
(`n_seed_edges`), a unit that a symmetry operator of the entry maps onto one already kept is dropped (*Symmetry
copies* below), assemblies with more than 300 polymer chains are skipped.

**What an assembly's caps cost it** (`assembly` in the config). At most `max_units` (400) units are kept per
assembly, counted once the symmetry copies have gone (*Symmetry copies* below), so the copies of one complex do
not spend the budget: a 1,680-chain assembly makes 6,100 units and keeps 14. Cutting before they went threw
away units no other unit covered while keeping their duplicates. The budget goes on distinct interfaces first: the units are walked heaviest first and one is kept
as soon as it carries a significant edge no kept unit holds, and whatever is left over fills the rest of the
budget by weight. Cutting the weight-ordered list outright instead dropped whatever the units past the cap
alone held -- 4% of the polymer-polymer edges of the assemblies that hit the cap, with nothing in the record
to say so. Every record now carries `asm_units_cut` (units the cut dropped from its assembly) and
`asm_edges_lost` (interfaces -- polymer-polymer significant edges -- of that assembly that no unit holds, whether the unit cap or the
300-chain cap is what cost them), so a unit from a thinned assembly says so. `max_polymer_chains` was 60 and
`max_units` 200 until 2026-12: at 60, 2,993 assemblies were skipped and 1,508 entries had no unit at all.

**One chain placed twice.** Two of an assembly's operators can land on the same place, and the instances then
sit on the same coordinates: a node on top of itself, and an "interface" at distance zero. Two nodes with the
same key and atom count that are within 0.1 A of each other at every atom are one node, and the second is
dropped (`n_coincident`). That bound is far below any real second conformer or operator copy. It does not
touch the other way a zero-distance contact arises: an atom on a symmetry axis is its own image under the
operator, so two genuinely different copies touch at that one atom. Those coordinates are right and both
chains stay.

**Forced partners** (bypass the caps, up to 10 polymers):

- *antibody / TCR*: chains are typed from sequence with ANARCI (IMGT): H, K, L, TCR A, B, G, D. A unit that
  holds one gets its best-contacting complementary chain (H with K/L, A with B, G with D). A bare H-L unit
  is dropped when a larger unit contains the pair. Nanobodies and scFvs are single chains.
- *double-stranded NA*: two NA chains are a duplex when they share >= 3 base pairs (C1'-C1' 8-12 A and >= 2
  base N/O pairs within 3.5 A; mismatches, wobble, Hoogsteen count; DNA, RNA and hybrids alike). A unit that holds
  a strand gets every strand it base-pairs with, whether or not the partner touches the protein. The threshold
  was 4 until 2026-12: one flipped-out or mismatched base is enough to lose a pair, and a 4-nt overhang then fell
  out of its own duplex.

**Ligand exclusion** (`src/structcooker/instructions/unit/params/ligand_exclusion.yaml`, categories switched in the config): the AF3
crystallisation aids (SO4, GOL, EDO, PO4, ACT, PEG, DMS, TRS, PGE, PG4, FMT, EPE, MPD, MES, CD, IOD; transcribed
from the AF3 SI from memory, not yet checked against the PDF), further common additives, water, monovalent
ions / halides, detergents and lipids. Other ions are nodes. Ligands below 6 heavy atoms are dropped.

**Monomer units** (`monomer` in `params/unit.yaml`, on by default). After the contact units are found, every
protein / NA node that no contact unit holds becomes a unit of its own: no seed (`n_seed_edges` = 0),
`min_residues` = 4 resolved residues. Free NA strands that base-pair stay
together as one unit, as in a contact unit; this is the only way a monomer unit holds two nodes, so a loader filters
monomers on `n_seed_edges == 0`, not on `n_nodes == 1`. Ligands and ions never make a unit. A ligand that is
covalently bonded to the chain is part of its node, so glycosylated, lipidated and otherwise modified chains arrive
whole; a non-covalent ligand or ion that touches *only* this chain joins the monomer unit as well
(`monomer.attach_small`, caps 4 ligands / 8 ions, and the edges are stored), because a zinc finger without its
zinc or a haem protein without its haem is not the structure that was solved. A chain with a ligand strong enough
to seed an edge is a contact unit instead; `monomer.attach_small: false` restores the stripped chains of the
2026-11 release. A chain of a complex is already in that complex's unit and is not
repeated as a monomer, but a *copy* of its sequence that touches nothing is one (it counts as a monomer of that
sequence). Monomers dedup like every unit: a copy an operator makes, in this assembly or another of the entry,
is kept once, and they are numbered after the contact units, so a contact unit keeps its index. Waters are stored
around a monomer by the same 4.0 A rule; none is `bridging` (that needs two nodes). `novel_pair` of a monomer is
`novel_protein` (its cluster set is one cluster). Switch off with `monomer.enabled: false`, which reproduces the
earlier DB record for record.
Size: in a random sample of 3,000 entries (< 100 MB, `scripts/unit/monomer_census.py`, 2026-11-10) the monomers add 1,109 units
to 11,346 contact units (+9.8%; 1,004 protein, 105 NA); 990 entries (33%) gain at least one, and 646 entries (21.5%) are
monomer-only, i.e. had no unit before (17 still have none: assemblies over the 60-chain cap, or no polymer of 4 resolved residues).

**Water.** Stored as context: every water O within 4.0 A of any unit atom. `bridging` = within 3.5 A of atoms of
two or more different unit nodes. Waters never enter edges or residue sets. Water is absent from `cif_pdb_attached`
(it has no sequence, so it cannot get a seq_id and would break the chain set the FASTA / cluster tables are built
on); the unit DB reads the base `cif_pdb` instead, which keeps it.

**Polymer types.** Only `polypeptide(L)`, `polypeptide(D)` (protein nodes) and the DNA / RNA / hybrid types (NA nodes) are
nodes; any other polymer type is dropped and counted as `skipped_polymer`. Census of `cif_pdb` (assembly 1 of every entry,
`scripts/unit/polymer_type_census.py`, 2026-11-10): 1,523,044 `polypeptide(L)` chains, 773 `polypeptide(D)` (159 entries), 35,143 DNA,
30,429 RNA, 422 hybrid; the dropped types are `peptide nucleic acid` (12 chains in 7 entries, 9% standard one-letter codes) and
`other` (3 chains in 3 entries). `cyclic-pseudo-peptide` and `peptide-like` do not occur: cyclic peptides (cyclosporin, kalata B1,
...) are typed `polypeptide(L)` / `(D)` and are ordinary protein nodes, a non-standard residue reading as `X`. Nothing worth a
node type is lost, so the rule stays as it is.

**Other rules.** First model of each assembly (NMR entries: model 1); altloc: the no-altloc `.` entry, else the first;
modified residues map to their parent through the CCD canonical one-letter code (unknown -> `X` / `N`); atoms with no
coordinates are not stored; every bioassembly of an entry is processed, and units repeated across assemblies are kept once.

## Symmetry copies, 2026-12

An assembly is built by applying the operators of `pdbx_struct_oper_list` to the deposited asym units, so every
chain instance is a pair `(asym, operator)` and says so in its chain id (`A_1`). Its coordinates are `M_o R_a`.
Two units are therefore the same structure exactly when one rigid motion `T` maps the first onto the second, that
is when `M_o' = T M_o` holds with the same `T` for every paired node. Writing a unit in the frame of one of its
own nodes cancels `T`, which gives an identity to compare:

    key(U) = min over u in U of sorted((part(v), M_ou^-1 M_ov) for v in U)

Equal keys mean symmetry copies, unequal keys mean different structures. The operators decide it; no contact
size, distance or tolerance enters (`instructions/unit/symmetry.py`).

The operators are not stored with the entry, but they are recoverable: two instances of one asym hold the same
atoms in the same order, so the rigid motion between their coordinates *is* `M_o M_p^-1`, and it is accepted only
when it reproduces the copy to 0.01 A, never as a best fit. They are resolved once per entry, which is what lets
a copy be caught across the entry's assemblies; operators that never share an asym are kept apart and their units
are never called equal.

Two chains of the *deposited* model with the same sequence (NCS copies) are different coordinates, so no
operator relates them and they are **not** dropped: `CopyIndex` keeps them and gives them one group with a copy
number each, so a reader groups by `(pdb_id, group)` instead of trusting that one was thrown away. Which units
share a group is the 2026-11 keys' decision, unchanged: node sequences with the per-edge contact size in buckets
of 5 inside an assembly, node sequences with the total in buckets of 10 across the assemblies of an entry.
An operator copy is the one thing dropped outright, because it repeats coordinates and holds nothing to learn;
in the released build 4,920 units share an entry and a stored signature, which is what the two buckets
disagreeing let through.

Monomer units are read off the unit list *before* the operator copies go, or a chain whose copy carried the
unit would look like a chain in no unit at all.

## Edge definition, 2026-12

The 2026-11 rules dropped whole classes of structure. NA-NA and NA-ligand were not edges, so a ligand bound to
RNA or DNA without a protein could not form a unit at all (0 of the 944,828 units) and strands met only through
the >= 4 bp duplex rule; a fixed 5 contacting residues on both sides excluded short peptides (the PDB has 2,575
protein chains under 5 residues and 17,471 of 5-9, but only 9,385 units hold a chain under 10, 2,009 of them as
lone monomers); and an ion or ligand bound to a single chain was thrown away with the chain stored stripped.

What changed: NA-NA and NA-ligand are ordinary edges; the residue thresholds are capped by the chains' own
lengths and backed by a 10 atom-pair floor; the duplex threshold is 3 bp; a ligand or ion that touches only one
chain is stored with it, monomer units included. Each is a switch (`contact.size_aware`, `monomer.attach_small`,
`unit.allowed_pairs`, `duplex.min_bp`), so the old definition is still reproducible.

Measured on 3,000 random entries with `scripts/unit/compare_edges.py` (both definitions on the same entries):
18,243 -> 18,422 units (+1.0%), 728 entries (24%) changed. 673 monomer units gain the ions or ligands they were
solved with; NA-only units +111 against 6 lost, 56 of them NA+ligand (riboswitches and aptamers: 4gxy, 1s32,
453d); contact units +610 / -348, most of the losses being smaller units absorbed when a strand or peptide joins.
Worked examples: 3khc (the 4-nt strand over the flipped-out damaged base joins the protein-DNA unit), 2gdi
(bare RNA monomer -> RNA + TPP + Mg), 1a07 and 148l (4-residue peptides that were lone monomers now bind their
receptor), 1aki (no ions, unchanged).

## Stages

Five stages in `db_configs/unit/`, in this order (inputs and outputs in [stages](stages.md#unit-db)):

| Stage | Op | What it does | Code |
|---|---|---|---|
| `unit/antibody_cache` | materialize | ANARCI (IMGT) chain type of every unique PDB protein sequence of length 70-600 -> `antibody_cache.tsv` | `antibody.annotate_antibodies` |
| `unit/unit_pdb` | rebuild, `explode_entries`, schema `J` | every `cif_pdb` entry -> its unit records | `units.explode_units` (reader adapter), `units.build_unit_record` (recipe step), `record.unit_to_record` |
| `unit/manifest` | extract | one row per unit read back from the DB -> `manifest.tsv` | `record.manifest_row`, `tables.write_manifest` |
| `unit/manifest_full` | materialize | manifest + each protein node's seq_id and 40% cluster, `cluster_key40`, `including_NA_entry` -> `manifest_full.tsv`; statistics -> `report.md` | `tables.write_manifest_full` |
| `unit/split` | materialize | date split with leakage flags -> `split.tsv`, `split_summary.md` | `tables.write_split` |

`unit_pdb` is the 1:N rebuild (like `chain/cif_chain`): the engine writes one record per sub-entry the reader adapter
returns. The adapter has to see the whole entry (first model of each assembly, units repeated across assemblies dropped,
assemblies with more than 300 polymer chains skipped), so it finds the units and returns one sub-entry per unit, keyed
`<assembly>_<model>_<index>`; the recipe builds the record, the engine keys it `<pdb id>_<assembly>_<model>_<index>`. The
adapter reads the ANARCI cache through `$UNIT_ANTIBODY_CACHE`, which the stage config declares in
`runtime_environment` (so the cache is a fingerprinted, pinned input of the stage); a sequence missing from the cache is
classified live. Protein nodes are matched to sequences by `md5("P:<sequence>")` over the PDB protein fasta.
The thresholds sit next to the code, not in `db_configs/`: a release runs a frozen copy of `src/`, and changing them
changes the code the release refuses to resume with.

## Where it lives

```
$BIOMOL_ROOT/lmdb/unit/pdb/
  unit_pdb.lmdb             the units (a merged LMDB below 5M records, else a shard collection); the earlier build had 850,925
  unit_pdb.lmdb.index.tsv / .meta.json   written by the engine; what release-docs lists
  manifest.tsv / manifest_full.tsv   one row per unit; _full adds seq_ids and 40% clusters
                                     node_chains is auth_asym_id; node_chain_ids is the chain
                                     instance (<asym>_<operator>), the only column that names
                                     a node (2026-12-25: added to the released manifests too)
  split.tsv, split_summary.md    date split with leakage flags
  report.md                      counts and distributions
$BIOMOL_ROOT/materials/intermediate/unit/antibody_cache.tsv   ANARCI type of every PDB protein sequence
```

The release published on 2026-10-28 (`lmdb/interface/pdb`, contact units only) was built by the earlier driver and is a 141-shard collection with a `shard` column in
the manifests and a per-entry `done.tsv`; the stages produce the same records (checked) but one merged LMDB, no `shard`
column and no `done.tsv` (entries without a unit are counted from `cif_metadata` in `report.md`).

Key = `<pdb>_<assembly>_<model>_<group>_<copy>` (e.g. `1tsr_1_1_0_0`). The last two numbers carry the
redundancy: same `<pdb>` and `<group>` means the same complex, `<copy>` numbers the copies of it the entry
holds, over all of its assemblies (*Symmetry copies* above). Group by `(pdb_id, group)` to take one of each.
Values use the repository codec
(`codecs.to_bytes`: zstd + numpy arrays). Records are self-contained: no lookup into `cif_pdb` is needed.

```python
from structcooker.instructions.unit.db import UnitDB
db = UnitDB("/data/shared/cssb_data/BioMol_clean/lmdb/unit/pdb")
rec = db.get("1tsr_1_1_0")        # reads a merged LMDB, a shard collection or bare shards/
rec["meta"], rec["nodes"], rec["atoms"], rec["residues"], rec["edges"], rec["duplex"], rec["water"]
```

Schema (v1; the docstring of `record.py` is authoritative):

- `meta`: pdb_id, assembly_id, model_id, alt_id, unit_id, resolution, release_date, deposition_date, signature, truncated, n_seed_edges
- `nodes` (per node): kind, key, hash, chain_id (asym_oper), auth_asym_id, entity_id, ab_class.
  `chain_id` is what names a node: operator copies of one asym share an `auth_asym_id`, and a
  ligand carries the `auth_asym_id` of the chain it sits on (`100d`: asym `C` is auth chain `A`).
- `atoms`: xyz (original PDB frame), element, atom_name, node, res, b_factor, occupancy, contact
- `residues`: chem_comp_id, parent, cif_idx (position in the node's sequence), auth_idx (author number, may be `95.A`), node, interface
- `edges`: a, b, n_atom_pairs, n_res_a, n_res_b, min_dist, center, res_pair_ptr / res_pairs
- `duplex`: a, b, n_bp
- `water`: xyz, chain_id, auth_idx, bridging

Why self-contained: a unit holds 1 to 10 chains of an assembly that may have 60, so referencing the source record
would mean decoding up to a 1 GB record per sample; zstd takes most of the overlap between a complex's units out and
the consumer wants random access.

Not stored: buried SASA, the experimental method (X-ray / EM / NMR is not in `cif_pdb`).

## Split

Date based, as in AF3, and per PDB entry (every unit of an entry lands in the same split). `split.tsv`:

| split | rule | units | entries |
|---|---|---:|---:|
| train | released before 2021-09-30, resolution <= 9 A (the rule of `train_20210930`) | 547,194 | 167,321 |
| valid | 2021-09-30 .. 2023-01-12 (AF3's PDB evaluation window), resolution <= 4.5 A | 92,105 | 16,429 |
| test | after 2023-01-12, resolution <= 4.5 A | 262,935 | 47,011 |
| none | no release date, no resolution (NMR), or above the cut | 42,594 | |

Counts of the build of 2026-12-25 (1,442,954 units, monomers and copies included): train 839,874 units
of 167,328 entries, valid 134,282 of 16,432, test 409,018 of 47,011, none 59,780. Of the 1,442,954 units,
935,716 are the first of their group and 507,238 are further copies; 231,997 groups hold more than one
(the largest, `9i00` group 2, holds 145). The paragraph below is the build of 2026-11-10 as patched on
2026-11-11 (944,828 units, monomers included). `none` is purely the resolution rule: no_resolution 16,399,
resolution > 4.5 A 18,408, resolution > 9 A 7,787, and no unit lacks a release date. It grew from 27,595 (the build without monomers,
which had `none` as well) because 14,992 of the new monomers fall under the rule, 11,893 of them NMR chains without a resolution; they
are kept in the DB with split `none`, and a consumer that wants them (monomer training) selects `split in (train, none)` itself.
valid and test units carry leakage flags against the training set (nothing is dropped): `n_prot_c40_in_train`,
`novel_protein` (no protein of the unit has its 40% cluster in train), `novel_pair` (the unit's set of clusters
does not occur in train), `ligands_seen_in_train`. Of the valid units, 9,559 have no protein cluster seen in train and
23,516 have a new cluster combination; filter on these for a strict evaluation set.

## Reproduce

```bash
# On BioAI: the cpu partition refuses --mem and hands out DefMemPerCPU a core, and a cpu-only job gets
# at most 104 of a node's cores. The build of 2026-12-25 ran with
#   DATACOOKER_PARTITION=cpu DATACOOKER_QOS=long DATACOOKER_MEM_PER_CPU_MB=4320 DATACOOKER_MAX_CPUS=104
structcooker build unit/antibody_cache    # once: ANARCI over every unique protein sequence
structcooker build unit/unit_pdb     # the units: rebuild of cif_pdb, sized by the engine from the entry sizes
structcooker build unit/manifest          # manifest.tsv
structcooker build unit/manifest_full     # manifest_full.tsv, report.md
structcooker build unit/split             # split.tsv, split_summary.md
# Chain them with `--depends-on <job id of the previous stage>`: lmdb/unit/pdb of 2026-11-10 was built this way, inside the existing
# release root. `build-all --manifest db_configs/MANIFEST_unit.yaml --workdir <run dir>` also builds the upstream stages (ccd, pdb/cif,
# the metadata), so it needs an empty tree: it refuses an existing output ("Untracked output").
pixi run python scripts/unit/export_unit.py $BIOMOL_ROOT/lmdb/unit/pdb /path/to/cifs 1tsr_1_1_0
pixi run python scripts/unit/validate_db.py $BIOMOL_ROOT/lmdb/unit/pdb 1000   # recompute contacts / flags / waters (a check, not a stage)
```

`structcooker build NAME --show` prints the resolved invocation, `--dry-run` writes the sbatch without submitting. A
change of the thresholds (`params/unit.yaml`) is a code change: rebuild `unit/unit_pdb` and everything after
it into a new tree. `structcooker e2e-sample` builds these stages with the rest of the DAG on a sample and requires its unit
records to equal the release's, key by key (so it needs the rebuilt `lmdb/unit/pdb`; against the earlier,
monomer-less tree every monomer unit is an extra key). Peak memory is ~16x the compressed record (5j7v, a 1.3 GB entry, needed 21 GB
in the earlier driver); the engine plans memory from the entry size (schema `J`, E = 100). `scripts/unit/run_stats.py`
and `run_sample.py` are the sampling tools used to choose the thresholds; `make_viewer.py` builds a 3D viewer page of
example units (`pick_examples.py` selects them).

`export_unit.py` writes mmCIF with B_iso as a marker: 100 interface residue, 50 other contact atom, 20 water (80
bridging), 0 the rest (`--keep-bfactor` keeps the real ones).

## Checks

`tests/unit/` (synthetic geometry: contact search against brute force, joining, caps, forced partners,
duplex, ions, waters, monomer units (`test_monomer.py`); the unit adapter / recipe / explode chain, the antibody cache, manifest, report and split). `validate_db.py` recomputes every edge's min distance, atom-pair count (within 1e-3 A of the
cutoff: coordinates are stored as float32), the contact flags, water distances and the bridging flag from the stored
coordinates alone.

### Which polymer chains the DB holds (2026-12)

Measured over the whole build, chain by chain: the polymer asyms every assembly of an entry names, against the asyms the
stored units carry (`node_chain_ids`, asym before the operator). Of **1,086,582** deposited polymer chains, 44,063 (4.1 %)
appear in no stored unit:

| | chains | |
|---|---:|---|
| only in assemblies over `assembly.max_polymer_chains` | 41,628 | the 467 assemblies the chain cap skips |
| another chain of the same entity is stored | 2,253 | the complex is in the DB, under the asym of the placement the copy index kept |
| in no unit at all | **182** | 107 protein, 75 NA, in 123 entries |

The middle row is not a loss: `9ya0` S-X are whole chains 91 A from their nearest twin, and each is one operator away from a
chain the DB does store, so the unit is there with the representative's label. Of the 182 that are really absent, 78 are
shorter than `monomer.min_residues` and touch nothing, 34 are 4-19 residues, and 70 are 20 residues or more (largest `2v97`
A, 537 residues) -- those 70 are not explained and were left alone.

Two things the build does not notice by itself, worth knowing before trusting `asm_edges_lost`:

- `edges_lost` counts polymer-polymer **edges** no unit holds, so a chain that touches nothing cannot show up in it.
- `cover_first` cuts the monomer units together with the contact units, and a monomer unit has no edge, so it always falls
  to the tail of the budget. That is how 177 chains went in the 19 assemblies that hit `assembly.max_units`.

### Node merge fix (2026-11-11)

The covalent merge of `adapt.build_assembly` joined a ligand to its polymer by a union-find. A ligand bonded to **two**
polymer chains (a covalent inhibitor or cross-link between two proteins, e.g. `9jjb`) therefore pulled both polymer
nodes into one: the node held the atoms and residues of both chains but was keyed (`P:<sequence>`) by one of them.
`validate_db.py` reported it as `residue_beyond_sequence`. Now a ligand joins the polymer with the lowest node index
(independent of the order of the `struct_conn` rows), ligand-ligand bonds are applied after the ligand-polymer ones, and
two polymer nodes are never fused (`stats["n_bridge_skipped"]` counts the skipped links).

Extent: 228 of the 249,676 entries had such a ligand in an assembly the DB reads (`scripts/unit/bridge_entries_scan.py`, exact:
runs `build_assembly` over cif_pdb); `scripts/unit/merged_node_scan.py` finds the same defect from the stored records alone
(222 of the 228 entries, 421 units: it needs a polymer residue whose `cif_idx` breaks the order, so a fused node that is
too regular to show escapes it). The 510 units of those entries became 768 (ids shift: a fused node used to hide chains, and
dedup now sees them). The DB was patched, not rebuilt: `structcooker patch unit/unit_pdb --keys` with the 228 pdb ids, the 44
old ids no new unit overwrote removed by `scripts/unit/drop_unit_ids.py`, then `unit/manifest`, `unit/manifest_full` and `unit/split`
rerun. After it, `merged_node_scan.py` over all 944,828 units reports no node with more than one chain. A fresh build gives the
same units as the patched DB.
