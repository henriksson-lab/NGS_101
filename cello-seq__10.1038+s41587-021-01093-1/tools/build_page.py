#!/usr/bin/env python3
"""Build original CELLO-seq library workflow and nanopore readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "cello-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    endpoint = graph.materials["ont_loaded_library"].state
    strand, = plan.acquired_roles
    readout = sp.read_spec_table((
        sp.ReadContent(strand, "variable",
                       "Inline cell barcode and patterned 22-base UMI with transcript-derived cDNA",
                       sp.READ_USES[plan.read_uses[strand]]),
    ), plan.limitation)
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the illustrated mouse two-cell blastomere library, the variable-length '
        'nanopore strand carries the transcript-derived sequence and both inline '
        'identifiers. The shown idx1 cell barcode is 24 bases. The patterned '
        '22-base UMI groups copies for consensus correction.</p>',
        readout,
        panel(endpoint.rows(), cls="long",
              caption="INFERRED — representative indexed cDNA duplex with an AMX arm "
                      "and AATGT read-start bases at each dA-tailed end. ONT does not publish the motor protein or leader, and "
                      "which adapted strand is read remains unassigned."),
        '<h2>From the full-length cDNA to a nanopore library</h2>',
        '<p>The splint ligates the cell barcode and UMI onto the copied '
        'transcript before amplification. PCR makes duplicate families, '
        'and ONT ligation attaches the motor adapter.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched_cdna", "rna"), ("identifier_ligated_cdna", "splint_ready_cdna"),
            ("umi_families", "family_pcr_first_duplex"),
            ("ont_adapted_families", "ont_prep_input"),
        )),
        '<details><summary>Full oligo orders, primer choices and kit scope</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), HandoffSection(),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
