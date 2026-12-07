#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scnome-seq__10.7554+eLife.23203" / "tools"))

from page_parts import cool_priming, final_panel, mark_and_convert, oligos, preamble
import nomecool
from sccool_graph import protocol_graph
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sccool-seq.html"


def render() -> str:
    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    library = graph.materials["library"].state
    sites = {primer.role: sp.locate(library, primer) for primer in plan.primers}
    if any(hit is None for hit in sites.values()):
        raise ValueError("compatible sequencing site missing")
    rows = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "First random primer’s nine-base tract, then converted insert on the reference", "include"),
        sp.read_spec("Index 1 (i7)", None, "Compatible sample-index interval; actual width and mask unassigned",
                     "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                     "Second random primer’s nine-base tract, then opposite insert on the reference", "include"),
    )
    return assemble_page(graph, [
        head(f"{nomecool.SCCOOL} library chemistry"),
        preamble(nomecool.SCCOOL).replace('<div class="wrap">',
                                          '<div class="wrap" data-protocol-complete="true">', 1),
        AnnotationSlot.INTRO,
        '<h2>Read layout</h2>',
        sp.read_spec_table(rows, plan.limitation),
        info(f"The conditional i7 reference would continue as <code>{sites['Index 1 (i7)'].reads}</code> "
             "in reading orientation. This preview does not assign the historical index mask."),
        '<h2>From captured first strands to the retained sequencing library</h2>',
        info("The opening bead-bound DNA already contains the first random tract, copied "
             "from the biotinylated primer. Second-strand synthesis introduces the other "
             "random tract. The full preparation shows accessibility marking and bisulfite conversion."),
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "captured_strands"),)),
        '<details><summary>Oligo orders and molecular reference diagrams</summary>',
        oligos(nomecool.SCCOOL), mark_and_convert(), cool_priming(),
        final_panel(nomecool.SCCOOL), sp.diagram(library, plan.primers),
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
