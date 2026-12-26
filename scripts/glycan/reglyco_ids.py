"""seq_id map and 40 % clusters (db code RGL) of the Re-Glyco fasta, as the RFD4 sets (``metadata/rfd4_seq_id_map``, ``seq_cluster``).

Seed = every map that has handed out ids (release, abag, abag final, rfd4): a sequence they hold keeps its id, a new one is numbered above.
``--check`` maps (worklists, archives) must hold no number at or above the first new id.
"""

from __future__ import annotations

import argparse
import os
from collections import Counter
from functools import partial
from pathlib import Path

from structcooker.instructions.readers.rfd4_seed import load_seed_seq_id_maps
from structcooker.instructions.readers.sequence import load_fasta
from structcooker.instructions.transforms import sequence as sq
from structcooker.instructions.writers.projections import write_clusters, write_seq_id_map


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--seed", nargs="+", required=True)
    ap.add_argument("--check", nargs="*", default=[])
    ap.add_argument("--sabdab", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--tmp-dir", type=Path, required=True)
    args = ap.parse_args()
    os.environ["MMSEQS_NUM_THREADS"] = os.environ.get("SLURM_CPUS_PER_TASK", "1")  # mmseqs would start one thread per node core
    fasta = load_fasta(args.fasta)
    seed = load_seed_seq_id_maps(args.seed)
    start = max(int(v[1:]) for v in seed.values()) + 1
    for path in args.check:
        with Path(path).open() as handle:
            highest = max((int(x[1:].split("\t")[0]) for x in handle if x[0].isalpha() and x[1:2].isdigit()), default=-1)
        print(f"check {path}: highest number {highest} (new ids start at {start})", flush=True)
        if highest >= start:
            raise SystemExit("a map outside the seed holds numbers the new ids would reuse")
    id_map = sq.build_seq_id_map(fasta, seed)
    new = Counter(k[0] for k in id_map if int(k[1:]) >= start)
    print("ids by type", dict(Counter(k[0] for k in id_map)), "of them new", dict(new), flush=True)
    map_path = args.out_dir / "reglyco_seq_id_map.tsv"
    write_seq_id_map({"seq_id_map": id_map}, map_path)
    del seed

    # The sabdab match is on ``<PDB ID upper>_<author chain>``; the records name their entry in lower case.
    args.tmp_dir.mkdir(parents=True, exist_ok=True)
    upper = args.tmp_dir / "cluster_input.fasta"
    upper.write_text("".join(f">{h[:4].upper()}{h[4:]}\n{s}\n" for h, s in fasta.items()))
    paths = sq.separate_sequences(args.tmp_dir, map_path, upper, args.sabdab)
    # A T-cell receptor listed with the antibodies stops ANARCI (no chothia numbering for chain D): number antibody chains only; the rest
    # fail and are clustered with the proteins, as any sequence ANARCI cannot number.
    sq.run_anarci = partial(sq.run_anarci, allow={"H", "K", "L"})
    antibody, failed = sq.antibody_cluster(args.tmp_dir, paths)
    protein, protein_d = sq.protein_cluster(args.tmp_dir, map_path, paths, failed, 0.40, 0.8, "0", "1")
    clusters = sq.merge_cluster(paths, protein, protein_d, antibody)
    write_clusters({"cluster_dict": clusters, "db_code": "RGL"}, args.out_dir / "seq_cluster40_RGL.tsv")
    members = {m for v in clusters.values() for m in v}
    print("clusters", len(clusters), "sequences without a cluster (singletons by convention)", len(set(id_map) - members), "failed anarci", len(failed), flush=True)
    print("IDS_DONE", flush=True)


if __name__ == "__main__":
    main()
