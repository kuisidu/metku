"""The steel catalogue must compile without SyntaxWarning (invalid escape sequences)."""

import warnings
from pathlib import Path

import metku.sections.steel.catalogue as catalogue


def test_catalogue_compiles_without_syntax_warning():
    source = Path(catalogue.__file__).read_text(encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("error", SyntaxWarning)
        compile(source, catalogue.__file__, "exec")
