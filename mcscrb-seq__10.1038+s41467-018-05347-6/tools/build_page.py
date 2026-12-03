#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "scrb-seq__10.1101+003236" / "tools"
sys.path.insert(0, str(SHARED))
from page_parts import render_page
from chem import protocol_graph
import scrb
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "mcscrb-seq.html"
if __name__ == "__main__":
    graph = protocol_graph()
    render_page(scrb.MCSCRB, OUT, graph=graph)
    page = OUT.read_text(encoding="utf-8")
    heading = "<h2>Library generation</h2>"
    annotations = render_annotations(graph, AnnotationSlot.INTRO)
    OUT.write_text(page.replace(heading, annotations + heading, 1), encoding="utf-8")

