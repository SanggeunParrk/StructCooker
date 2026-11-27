from datacooker import RecipeBook

from structcooker.instructions.readers.rfd4_seed import load_seed_seq_id_maps
from structcooker.instructions.readers.sequence import load_fastas
from structcooker.instructions.transforms.sequence import build_seq_id_map

"""``seq_id_map`` of the RFD4 sets: seeded with every map that has handed out ids (one id space, no id ever moves)."""

recipe = RecipeBook()

recipe.step(
    outputs=(("fasta_dict", dict),),
    instruction=load_fastas,
    kwargs={"fasta_paths": ("fasta_paths", list)},
)

recipe.step(
    outputs=(("old_seq_id_map", dict),),
    instruction=load_seed_seq_id_maps,
    kwargs={"seq_id_map_paths": ("old_seq_id_map_paths", list)},
)

recipe.step(
    outputs=(("seq_id_map", dict),),
    instruction=build_seq_id_map,
    kwargs={
        "fasta_dict": ("fasta_dict", dict | None),
        "old_seq_id_map": ("old_seq_id_map", dict | None),
    },
)

RECIPE = recipe
TARGETS = ["seq_id_map"]
