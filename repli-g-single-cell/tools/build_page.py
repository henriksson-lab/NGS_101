#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import repli_g_single_cell as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "repli-g-single-cell.html"
COMPATIBLE_PRIMERS = tuple(sp.NEXTERA[role] for role in ("R1", "I1", "R2"))


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<p>REPLI-g amplifies the single-cell genome by strand displacement. '
        'The August 2014 QIAGEN RG35 guide uses this DNA to make a Nextera library.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Read 1", None, "Compatible: MDA-derived genomic DNA from the S5 side", "include"),
            sp.read_spec("Index 1 (i7)", None, "Compatible: N7XX sample index region", "demultiplex"),
            sp.read_spec("Index 2 (i5)", None, "Compatible: N5XX sample index region", "demultiplex"),
            sp.read_spec("Read 2", None, "Compatible: MDA-derived genomic DNA from the S7 side", "include"),
        ], plan.limitation + " The rows describe compatible roles on the representative library."),
        panel(duplex_rows(plan.library, label="RG35 Nextera library"), cls="long",
              caption="The mates enter the insert from opposite ends. The physical "
                      "i7 and i5 index regions are each eight bases."),
        '<h2>How the MDA product acquires Nextera sequencing ends</h2>',
        '<p>Phi29 produces branched copies from the genomic template. RG35 takes '
        'an aliquot of the amplified material for tagmentation. Gap filling provides '
        'the two PCR contacts, and indexed PCR supplies the flow-cell arms and sample indexes.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("mda_product", "neutralized_dna"),
            ("tagged", "library_input"),
            ("indexed", "minelute_eluate"),
        )),
        '<details><summary>Oligo orders, compatible primer positions and historical kit scope</summary>',
        info(M.SOURCE),
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, COMPATIBLE_PRIMERS, heading="Compatible Nextera primer positions",
                   required_roles=(), acquisition_unspecified=True, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
