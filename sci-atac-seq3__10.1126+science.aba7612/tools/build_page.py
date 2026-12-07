#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "sci-atac-seq__10.1126+science.aab1601" / "tools"
sys.path.insert(0, str(SHARED))
from page_parts import preamble
import sciatac
from sci3_graph import CAVEAT, key_oligos, protocol_graph
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sci-atac-seq3.html"


def render() -> str:
    graph = protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    if sp.verify(plan.library, plan.primers, required_roles=plan.acquired_roles):
        raise ValueError("read layout does not match final library")
    specs = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"], "Genomic insert", "include"),
        sp.read_spec("Index 1 (i7)", "10 + 15 dark + 10", "N7 then i7",
                     "extract_and_demultiplex"),
        sp.read_spec("Index 2 (i5)", "10 + 15 dark + 10", "N5 then i5",
                     "extract_and_demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite genomic mate", "include"),
    )
    return assemble_page(graph, [
        head(f"{sciatac.SCI3} library chemistry"),
        preamble(sciatac.SCI3, complete=True, caveat=CAVEAT),
        AnnotationSlot.INTRO,
        '<h2>Read layout</h2>',
        sp.read_spec_table(specs, plan.limitation),
        '<h2>Library generation</h2>',
        protocol_graph_panels(graph),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Primer placement and ordered oligos</summary>',
        sp.diagram(plan.library, plan.primers), key_oligos(),
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
