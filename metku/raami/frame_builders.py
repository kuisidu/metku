"""Parametric frame builders for raami (ports of the frame2d generators)."""
from metku.raami.frame_member import SteelFrameMember
from metku.raami.frame_node import FrameNode
from metku.raami.frame_supports import (FixedSupport, XHingedSupport,
                                        XYHingedSupport, YHingedSupport)
from metku.raami.raami import Raami
from metku.sections.steel.ISection import HEA, IPE

_SUPPORTS = {
    "fixed": FixedSupport,
    "xyhinged": XYHingedSupport,
    "hinged": XYHingedSupport,
    "xhinged": XHingedSupport,
    "yhinged": YHingedSupport,
}


def simple_frame(storeys, bays, storey_height, bay_width, supports="fixed",
                 column_profile=None, beam_profile=None, nel=4, name="simple_frame",
                 create_beams=True):
    """Build a rectangular multi-storey, multi-bay frame (units mm).

    Nodes are numbered column line by column line, bottom to top. Columns are
    ``SteelFrameMember`` with mtype ``'column'`` (default HEA 240) and beams
    with mtype ``'beam'`` (default IPE 360), one beam per bay at every storey top.

    :param supports: ``'fixed'``, ``'xyhinged'`` (alias ``'hinged'``),
        ``'xhinged'``, ``'yhinged'`` or ``None`` for no supports.
    :param nel: number of finite elements per member.
    :return: ``Raami`` with ``columns`` and ``beams`` lists attached.
    """
    if storeys < 1 or bays < 1:
        raise ValueError("storeys and bays must be at least 1")
    key = None if supports is None else str(supports).lower()
    if key is not None and key not in _SUPPORTS:
        raise ValueError(f"Unknown support type: {supports!r}")

    column_profile = column_profile or HEA(240)
    beam_profile = beam_profile or IPE(360)

    frame = Raami(name)
    grid = []
    for i in range(bays + 1):
        line = []
        for j in range(storeys + 1):
            node = FrameNode(i * bay_width, j * storey_height)
            frame.add(node)
            line.append(node)
        grid.append(line)

    columns, beams = [], []
    for i in range(bays + 1):
        for j in range(storeys):
            col = SteelFrameMember([grid[i][j], grid[i][j + 1]], column_profile,
                                   "column", nel=nel)
            frame.add(col)
            columns.append(col)
    if create_beams:
        for j in range(1, storeys + 1):
            for i in range(bays):
                beam = SteelFrameMember([grid[i][j], grid[i + 1][j]], beam_profile,
                                        "beam", nel=nel)
                frame.add(beam)
                beams.append(beam)

    if key is not None:
        for i in range(bays + 1):
            frame.add(_SUPPORTS[key](grid[i][0]))

    frame.columns = columns
    frame.beams = beams
    frame.grid = grid
    return frame
