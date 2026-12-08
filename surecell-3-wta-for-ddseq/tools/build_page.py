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
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(specs, "Illumina recommends the template read lengths shown. "
                           "Read 1 starts at a variable position within the phase block. "
                           "ddSeeker uses the linkers to place the barcode blocks and UMI."),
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
        '<p class="research-notes"><a href="01_surecell-wta3.html">Research notes</a></p>',
        info('Illumina <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/surecell/surecell-wta3-library-prep-reference-guide-1000000021452-01.pdf">'
             'SureCell WTA 3′ Library Prep Reference Guide 1000000021452 v01</a>, June 2017.'),
        sequencing(graph),
        '<h2>How the bead-derived identifiers stay with the transcript</h2>',
        '<p>The poly(dT) bead oligo primes RNA and carries the barcode blocks and UMI '
        'into first-strand cDNA. Second-strand synthesis makes a duplex for tagmentation. '
        'PCR selects fragments retaining the bead-derived end and adds i7.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(
                                  ("first_strand", "captured_rna"),
                                  ("double_stranded_cdna", "cleaned_first_strand"),
                                  ("tagmented_cdna", "clean_cdna"),
                                  ("amplified_library", "stopped_tagmentation"),
                              )),
        '<details><summary>Read-structure evidence and kit specifications</summary>',
        '<p>Figure 1 of the ddSeeker paper shows the variable phase and two linkers. '
        'The cell barcode is the combination of all three six-base blocks. '
        'The kit guide loads the supplied SP as custom Read 1 primer. '
        '<a href="https://doi.org/10.1186/s12864-018-5249-x">ddSeeker read structure</a> · '
        '<a href="https://emea.illumina.com/library-prep-array-kit-selector/kits-and-arrays/surecell-wta-3-library-prep-kit.html">'
        'Illumina recommended read lengths</a></p>',
        '</details>',
        '</div>',
    ]), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
