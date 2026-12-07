#!/usr/bin/env python3
"""Build the original Micro-C protocol schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import micro_c as M
import seqprimers as sp
from chemdraw import Scene, annotation_rows, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "micro-c.html"


def render():
    graph = M.protocol_graph()
    (terminal, plan), = graph.sequencing.items()
    lib = graph.materials[terminal].state
    content = {"Read 1": "one nucleosome-derived genomic end",
               "Read 2": "the other nucleosome-derived genomic end"}
    return "\n".join([
        head("Micro-C library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>Micro-C &mdash; nucleosome-resolution proximity ligation</h1>',
        '<p class="research-notes"><a href="01_micro-c.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.05.048">Hsieh et al., <i>Cell</i> (2015)</a>.'),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table([
            sp.ReadContent(role, str(plan.read_lengths.get(role, "not fixed")),
                           content[role], plan.read_uses[role])
            for role in plan.acquired_roles],
            "The analysis extracted 50 bases from each HiSeq mate for mapping. The run cycles, exact adapter and index architecture, and physical primer contacts remain unassigned."),
        panel([*Scene.duplex(list(lib), label="library").rows(), *annotation_rows(lib)],
              cls="small", caption="The retained contact junction lies between the genomic intervals read from opposite ends."),
        '<h2>From labelled nucleosomal ends to the library</h2>',
        info("Earlier MNase digestion yields nucleosomal fragments. End processing and fill-in "
             "with biotin-dATP and biotin-dCTP create the labelled blunt ends shown here. "
             "Proximity ligation places those labels inside the joined DNA for later capture."),
        protocol_graph_panels(graph, cls="long",
                              first_view=((terminal, "labelled_blunt_ends"),)),
        '</div>'
    ])


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
