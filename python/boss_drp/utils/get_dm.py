from pathlib import Path
import warnings

from boss_drp import idlspec2d_dir


class InvalidDataModelWarning(Warning):
    """Custom warning for invalid datamodel path."""


def get_dm(name, generation="sdss5", path=None):
    # This only works for the datamodels called within python, not ideal... idl's will not be versioned.
    # model_dir = Path(idlspec2d_dir) / "python" / "boss_drp" / "etc"
    if generation is None:
        generation = "sdss5"
    model_dir = Path(idlspec2d_dir) / "datamodel"
    model = model_dir / name

    if path is not None:
        man_model = model_dir / path
        gen_model = model.with_stem(model.stem.removesuffix("_dm") + f"_{generation}_dm")

        if Path(path).exists():
            return str(path)
        elif gen_model.exists():
            return str(gen_model)
        elif man_model.exists():
            return str(man_model)
        else:
            warnings.warn(
                f"{path} does not exist",
                InvalidDataModelWarning,
                stacklevel=2,
            )

    if generation != "sdss5":
        gen_model = model.with_stem(f"{model.stem}_{generation}")
        if gen_model.exists():
            return str(gen_model)

    return str(model)