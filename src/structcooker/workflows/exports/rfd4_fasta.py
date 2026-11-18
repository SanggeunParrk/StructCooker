from datacooker import RecipeBook

from structcooker.instructions.mols import CIFMol
from structcooker.instructions.transforms.cifmol import convert_to_cifmol_dict
from structcooker.instructions.transforms.rfd4_attach import build_fasta_rfd4

"""CIFMol -> fasta for an RFD4-Proteina set: ``exports/fasta.py`` without record-local molecules."""

recipe = RecipeBook()
recipe.step(
    outputs=(("cifmol_dict", dict[str, dict[str, CIFMol]]),),
    instruction=convert_to_cifmol_dict,
    kwargs={"value": ("db_data", dict)},
)
recipe.step(
    outputs=(("fasta", str),),
    instruction=build_fasta_rfd4,
    kwargs={"cifmol_dict": ("cifmol_dict", dict[str, dict[str, CIFMol]] | None)},
)
RECIPE = recipe
TARGETS = ["fasta"]
