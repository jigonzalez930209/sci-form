"""Deprecated shim package for `sci-form-rs` (`import sci_form`)."""

import warnings

warnings.warn(
    "`sciforma` is deprecated and has been renamed to `sci-form-rs` (`import sci_form`). "
    "Run `pip install sci-form-rs`; `import sci_form` is unchanged.",
    DeprecationWarning,
    stacklevel=2,
)

from sci_form import *  # noqa: F401, F403, E402
from sci_form import __all__, __version__  # noqa: F401, E402
