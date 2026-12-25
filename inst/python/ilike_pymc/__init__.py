"""Converting PyMC models to the ilike language.

The conversion has two halves. `export` reads a built PyMC model and returns a
plain description of it (dictionaries, lists and numbers); it knows nothing
about ilike, and is the only part that depends on PyMC. `translate` writes that
description in the ilike language; it needs only Python's standard library.

    from ilike_pymc import convert_pymc_model
    convert_pymc_model(model, output="model.ilike")

R's convert_pymc_model() calls the same code.
"""
import os
import warnings

from .translate import ConversionError, translate, translate_names

__all__ = ["ConversionError", "convert_pymc_model", "export_pymc_model", "load_pymc_model", "translate",
           "translate_names"]


def export_pymc_model(model):
    """The plain description of a built PyMC model."""
    from .export import export_model
    return export_model(model)


def load_pymc_model(file, name=None):
    """Run a Python script and return the PyMC model it builds.

    `name` is the variable holding the model; it may be left out when the
    script builds only one.
    """
    import runpy
    import sys
    import pymc

    folder = os.path.dirname(os.path.abspath(file))
    sys.path.insert(0, folder)
    try:
        values = runpy.run_path(file)
    finally:
        if folder in sys.path:
            sys.path.remove(folder)
    if name is not None:
        if name not in values:
            raise ConversionError(f"{file} has no variable {name}.")
        return values[name]
    models = {id(v): (k, v) for k, v in values.items() if isinstance(v, pymc.Model)}
    if not models:
        raise ConversionError(f"{file} builds no PyMC model outside its functions.")
    if len(models) > 1:
        names = ", ".join(sorted(k for k, _ in models.values()))
        raise ConversionError(f"{file} builds several PyMC models ({names}): give the name of one.")
    return next(iter(models.values()))[1]


def convert_pymc_model(model, output=None, overwrite=False, name=None, ilike_version=None):
    """Convert a PyMC model (or a Python script that builds one) to the ilike language.

    Returns the text, and writes it to `output` if given. What was left out is
    reported as warnings; what cannot be translated raises a ConversionError.
    """
    if isinstance(model, (str, os.PathLike)):
        model = load_pymc_model(os.fspath(model), name)
    text, notes = translate(export_pymc_model(model), ilike_version=ilike_version)
    if output is not None:
        if os.path.exists(output) and not overwrite:
            raise ConversionError(f"{output} exists (use overwrite=True to replace it).")
        with open(output, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    for note in notes:
        warnings.warn(note, stacklevel=2)
    return text


def _convert_for_r(model, name=None, ilike_version=None, data_apart=False):
    # R raises the error and the warnings itself, in its own words
    try:
        if isinstance(model, str):
            model = load_pymc_model(model, name)
        data = {} if data_apart else None
        text, notes = translate(export_pymc_model(model), ilike_version=ilike_version, data_apart=data)
    except ConversionError as e:
        return {"error": str(e), "text": "", "notes": []}
    # (R writes the data to a file, and the sections that read them, at the mark left in the text)
    if data:
        import numpy as np
        data = {k: np.array(values, dtype=float).reshape(shape) for k, (shape, values) in data.items()}
    return {"error": "", "text": text, "notes": list(notes), "data": data or {}}
