"""Illustrations for the algorithm diagrams.

Each module registers ``slug -> (height, draw)``. ``draw(c)`` paints on a
``Canvas`` 720 units wide whose origin is the top-left corner of the picture;
``algorithm_flow_svgs.render_flow`` adds the title, the numbered steps and the
scope note. Badge numbers in a picture refer to those steps.
"""

from .kit import FIGURES  # noqa: F401
from . import kinetics, sampling, structure, quantum, spectra, learning, alpha  # noqa: F401,E402
