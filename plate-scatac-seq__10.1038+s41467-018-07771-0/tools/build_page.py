#!/usr/bin/env python3
"""Build the Plate-scATAC sequencing readout and molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import plate_scatac as P
import seqprimers as sp
from chemdraw import Scene, annotation_rows, oligo, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "plate-scatac-seq.html"


def render() -> str:
    graph = P.protocol_graph()
    terminal = "sequencing_stock"
    plan = graph.sequencing[terminal]
    lib = plan.library
    contents = {
        "Read 1": "One end of the accessible chromatin fragment",
        "Read 2": "Opposite end of the same fragment",
        "Index 1 (i7)": "N7xx well index",
        "Index 2 (i5)": "S5xx well index",
    }
    reads = tuple(sp.read_spec(role, plan.read_lengths.get(role), contents[role], plan.read_uses[role])
                  for role in plan.acquired_roles)
    return assemble_page(graph, [
        head("Plate_scATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>Plate_scATAC-seq — bulk tagmentation, one nucleus per PCR well</h1>',
        info('<a href="https://doi.org/10.1038/s41467-018-07771-0">Chen et al., Nature Communications (2018)</a>.'),
        '<h2>Sequencing readout</h2>',
        '<p>Paired genomic reads report accessible DNA. The two 8-base index reads '
        'identify the well together. Genomic read lengths are unspecified.</p>',
        sp.read_spec_table(reads),
        AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<h2>Final sequencing library</h2>',
        panel([*Scene.duplex(list(lib), label="library").rows(), *annotation_rows(lib)],
              cls="small", caption="Final Plate_scATAC-seq library, with the well’s dual index pair."),
        '<details><summary>Representative oligo orders and primer placements</summary>',
        '<seq>' + oligo("N701", P.n701()) + oligo("S502", P.s502()) + '</seq>',
        PrimerBindingSection(terminal, "Sequencing primer placement", "Nextera reference"),
        '</details>',
        '<p><a href="01_plate-scatac-seq.html">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
