from datacooker import RecipeBook

from structcooker.instructions.mols import CIFMol
from structcooker.instructions.transforms.rfd4_attach import attach_metadata_rfd4

"""Attach seq_id / cluster_id to an RFD4-Proteina record (``metadata/attach.py`` + OMol's record-local molecules)."""

recipe = RecipeBook()
recipe.step(
    outputs=(("cifmol_attached_dict", dict),),
    instruction=attach_metadata_rfd4,
    kwargs={
        "cifmol": ("cifmol", CIFMol),
        "seq_metadata_map": ("seq_metadata_map", object),
    },
)
RECIPE = recipe
TARGETS = ["cifmol_attached_dict"]
