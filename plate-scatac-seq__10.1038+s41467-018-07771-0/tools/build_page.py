#!/usr/bin/env python3
"""Build the Plate-scATAC sequencing readout and molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import plate_scatac as P
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "plate-scatac-seq.html"


def render() -> str:
    graph = P.protocol_graph()
    terminal = "sequencing_stock"
    plan = graph.sequencing[terminal]
    contents = {
        "Read 1": "One end of the accessible chromatin fragment",
        "Read 2": "Opposite end of the same fragment",
        "Index 1 (i7)": "N7xx well index",
        "Index 2 (i5)": "S5xx well index",
    }
    reads = tuple(SourceRead(role, plan.read_lengths.get(role), contents[role], plan.read_uses[role])
                  for role in plan.acquired_roles)
    return assemble_page(graph, [
        head("Plate_scATAC-seq library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>Plate_scATAC-seq — bulk tagmentation, one nucleus per PCR well</h1>',
        info('<a href="https://doi.org/10.1038/s41467-018-07771-0">Chen et al., Nature Communications (2018)</a>.'),
        '<p><a href="01_plate-scatac-seq.html">Research notes</a></p>',
        '<h2>From bulk tagmentation to one indexed library per well</h2>',
        '<p>Bulk tagmentation marks accessible DNA before individual nuclei '
        'are sorted. Each well has its own primer pair. Gap filling and PCR '
        'create its indexed fragments, then the libraries are pooled and '
        'size-selected.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagmented_nuclei", "nuclei"), ("single_nucleus_wells", "stopped_tagmentation"),
            ("library", "released_fragments"), ("sequencing_pool", "column_eluate"),
        )),
        SequencingReadout(
            terminal, reads=reads,
            note="The inferred paired-end layout reads opposite ends of accessible DNA. "
                 "Together, the two 8-base Nextera index fields identify the PCR well "
                 "containing one nucleus. Exact genomic read lengths and instrument settings "
                 "remain unassigned.",
            caption="Representative Nextera library and compatible sequencing-primer sites.",
        ),
        '<details><summary>Representative PCR oligo orders</summary>',
        '<seq>' + oligo("N701", P.n701()) + oligo("S502", P.s502()) + '</seq>',
        HandoffSection(), '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
