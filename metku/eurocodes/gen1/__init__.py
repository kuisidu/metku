"""First-generation Eurocodes (EN 199x editions of 2002-2006, e.g.
EN 1993-1-1:2005+AC:2006).

Sub-packages: ``en1991`` ... ``en1995``. National parameters live in
:mod:`metku.eurocodes.gen1.national_annex`. Nothing is re-exported here;
import the part you need explicitly.
"""

from metku.eurocodes.common.edition import EurocodeGen

EDITION = EurocodeGen.GEN1
