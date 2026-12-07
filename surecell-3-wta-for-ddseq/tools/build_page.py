#!/usr/bin/env python3
"""Build the commercial SureCell WTA 3' schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import surecell as S
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "surecell-wta3.html"


def sequencing(graph) -> str:
    final = graph.materials["library"].state
    plan = graph.sequencing["library"]
    contents = {
        "Read 1": "Variable phase, three 6-base cell-barcode blocks separated by linkers, and a UMI flanked by ACG and GAC",
        "Index 1 (i7)": "N7xx sample index",
        "Read 2": "Transcript-derived sequence",
    }
    specs = []
    for role in plan.acquired_roles:
        value = plan.read_lengths.get(role)
        cycles = f"{value} (recommended)" if value is not None else "unassigned"
        specs.append(sp.read_spec(role, cycles, contents[role], plan.read_uses[role]))
    return "\n".join((
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(specs, "Illumina recommends the template read lengths shown. "
                           "ddSeeker describes the variable Read 1 phase and attaches the cell "
                           "barcode and UMI to the corresponding transcript Read 2."),
        '<p><a href="https://emea.illumina.com/library-prep-array-kit-selector/kits-and-arrays/surecell-wta-3-library-prep-kit.html">'
        'Illumina kit specifications</a> · <a href="https://doi.org/10.1186/s12864-018-5249-x">'
        'ddSeeker read structure, Figure 1</a></p>',
        panel(S.schematic_duplex(final).rows(), cls="long",
              caption="INFERRED — regional structure of the recovered library. "
              "The supplied custom SP reads the bead-derived side. Exact primer landing, "
              "complete bead and TPP1 oligos, and the index cycle count remain unassigned."),
    ))


def main() -> None:
    graph = S.protocol_graph()
    OUT.write_text("\n".join([
        head("SureCell WTA 3' library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>SureCell WTA 3′ for ddSEQ</h1>',
        info('Illumina kit guide #1000000021452 v01, June 2017. Barcode beads capture '
             'transcript 3′ ends, and library PCR selects fragments carrying the bead-derived end.'),
        sequencing(graph), '<h2>How the library is made</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "captured_rna"),)),
        '</div>',
    ]), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
