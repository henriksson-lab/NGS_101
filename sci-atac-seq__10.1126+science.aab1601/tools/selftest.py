#!/usr/bin/env python3
from selftest_common import run
from build_page import protocol_graph, render
from checks import Check
from chemdraw import workflow_from_protocol_graph
from presentation_audit import measure
import sciatac

if __name__ == "__main__":
    run(sciatac.SCI15)
    graph = protocol_graph()
    route = workflow_from_protocol_graph(graph, "sequencing_library")
    check = Check()
    check("sequencing route starts at the tracked nuclei before first-well pooling",
          route.initial.name, graph.materials["nuclei"].label)
    check("one open graphical library route", measure(render())["visible_workflows"], 1)
    tagged = graph.materials["tagmented_fragments"].state
    check("The tagmented genomic duplex stays together in the drawing",
          [tuple(v.strand for v in row.visual) for row in tagged.rows() if row.visual],
          [("T5 end", "T7 pMENTS"), ("T5 pMENTS", "T7 end")])
    check.report()

