#!/usr/bin/env python3
"""Whole modified-oligo transcription against the defining published article."""
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import mario_chem as m
import chem
from checks import Check, Source, have
from chemdraw import bases_pair
from seqprimers import locate
from storage import sources_root

c = Check()
source = Source(sources_root() / HERE.parent.name / "ncomms12023_PMC4931010.xml.txt",
                "Nguyen2016 Methods, Oligonucleotide sequences used in MARIO")
if have(c, source, label="published modified MARIO oligos"):
    text = re.sub(r"\s+", "", source.path.read_text()).upper()
    written = (
        ("RNA linker", "".join("r" + b for b in m.RNA_LINKER_LEFT) + "/iBiodT/" + "".join("r" + b for b in m.RNA_LINKER_RIGHT)),
        ("guard", "T*C*G*C*" + m.LINKER_CDNA[4:]),
        ("RT adapter", "/5rApp/" + m.RT_ADAPTER + "/3ddC/"),
        ("ES-1 RT", "/5Phos/NNAGGTNNN" + m.RT_BODY),
        ("ES-2 RT", "/5Phos/NNCGCCNNNN" + m.RT_BODY),
        ("ES-indirect RT", "/5Phos/NNCATTNNNN" + m.RT_BODY),
        ("Cut oligo", m.CUT_OLIGO + "/3InvdT/"),
        ("DP5", m.DP5), ("DP3", m.DP3), ("PE1", m.PE1), ("PE2", m.PE2),
    )
    for name, oligo in written:
        c(name + " whole source transcription", oligo.upper() in text, True)

g = chem.protocol_graph()
linker_copy = "TCCTCGCATTGCATGGGCTACTAG"
for material, strand in (("hybrid", "cDNA"), ("cdna", "molecule"), ("linear", "molecule")):
    parts = g.materials[material].state.strands[strand].segs
    c(f"{material} retains the inferred linker copy",
      "".join(part.top for part in parts if part.name.startswith("copy of")), linker_copy)
preamp = g.materials["preamp"].state
c("preamp carries the embedded cDNA linker copy",
  "".join(part.top for part in preamp if part.inferred and not part.placeholder), linker_copy)
plan, = g.sequencing.values()
read2 = locate(plan.library, next(primer for primer in plan.primers if primer.role == "Read 2"))
c("Legacy Read 2 pairs over both PE 2.0-derived segments and enters RNA2",
  (read2.strand, read2.free5, read2.covers, read2.reads_from),
  ("top", 0, ("RT adapter copy", "PE 2.0 read-2 arm"), "RNA2 fragment"))
duplex = g.materials['selected_library'].state
top, bottom = duplex.strands['top'], duplex.strands['bottom']
c('Default ES-1 library has two paired unknown insert windows',
  (tuple(part.name for part in top.segs if part.placeholder), bottom.partner, bottom.unpaired),
  (('RNA1 fragment', 'RNA2 fragment'), 'top', ()))
top_cells, bottom_cells = top.cells(), bottom.cells()
c('Every base column in the displayed duplex pairs',
  top_cells.keys() == bottom_cells.keys() and all(
      bases_pair(top_cells[column][0], bottom_cells[column][0]) for column in top_cells),
  True)
c('Paired placeholder widths stay out of the sequencing construct',
  [part.name for part in plan.library if part.is_role_token()], ['RNA1 fragment', 'RNA2 fragment'])
c.report()
