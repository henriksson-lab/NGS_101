#!/usr/bin/env python3
"""Construct the local source-qualified graph and check original transcriptions."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import CircleClosureVisual
from checks import Check, Source, have
from storage import sources_root
graph = chem.protocol_graph()
check = Check()
rt = graph.steps["rt"]
template = graph.materials[rt.inputs[0].material].state
rt_output = graph.materials[rt.outputs[0]].state
check("RT retains the input RNA–DNA-linker strands alongside cDNA",
      [(rt_output.strands[name].segs, rt_output.strands[name].mod3)
       for name in template.strands],
      [(strand.segs, strand.mod3) for strand in template.strands.values()])
selection = graph.steps["cdna_size"]
selected = graph.materials[selection.outputs[0]].state
check("The cDNA gel band keeps only the new stop cDNA", tuple(selected.strands), ("cdna",))
check("The gel fraction excluded from recovery retains the original blocked linker",
      graph.materials[selection.outputs[1]].state.strands["tagged RNA"].mod3, "ddC (blocked)")
pcr = graph.steps["library_pcr"]
circle = graph.materials[pcr.inputs[0].material].state
library = graph.materials[pcr.outputs[0]].state
stop_insert = selected.strands["cdna"].segs[-1]
check("The PCR duplex carries the circular substrate's stop-derived insert",
      (stop_insert in circle.linear.segments, library.strands["top"].segs[2]),
      (True, stop_insert))
pcr_geometry = pcr.geometry
check('unassigned PCR geometry renders the actual closed substrate',
      any(isinstance(visual, CircleClosureVisual)
          for row in pcr_geometry.rows() if isinstance(row.visual, tuple)
          for visual in row.visual), True)
source = Source(sources_root() / HERE.parent.name / "nature12894_PMC3966492.xml.txt",
                "DMS-seq defining original PMC3966492 Library Generation")
if have(check, source):
    raw = "/5rApp/" + chem.DMS_LINKER.top + "/3ddC/"
    check("exact modified linker in the defining Methods", raw in source.path.read_text())
check.report()
