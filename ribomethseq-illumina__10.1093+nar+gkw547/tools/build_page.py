#!/usr/bin/env python3
"""Build the distinct paired-end and single-read Illumina RiboMethSeq readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "ribomethseq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    parts = [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("RNA 2′-O-methylation reduces alkaline cleavage immediately after the modified "
             "ribose. Read endpoints map the resulting fragment boundaries. Their depletion "
             "at a position supports an inferred modification site."),
    ]
    endpoints = (
        ("library_pe75", "Paired-end MiSeq library",
         "INFERRED — named E7330S route, with endpoint-preserving cDNA and unresolved native kit ends"),
        ("library_sr50", "Independent single-read HiSeq 1000 library",
         "Source-limited library from the independent yeast total-RNA run; historical kit and adapter arms unassigned"),
    )
    for terminal, heading, caption in endpoints:
        plan = graph.sequencing[terminal]
        library = graph.materials[terminal].state
        unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((
            f'<h3>{heading}</h3>',
            sp.unresolved_read_content_table(
                library, plan.limitation, read_lengths=plan.read_lengths,
                acquired_roles=plan.acquired_roles, declared_only=True,
                read_uses=plan.read_uses, read_length_basis=plan.read_length_basis),
            panel(duplex_rows(library, label="library", unpaired=unpaired), caption=caption),
            sequencing_limitation(plan),
        ))
    parts.extend((
        '<h2>From alkaline RNA cleavage to the paired-end library</h2>',
        info("The retained RNA fragments undergo 3′ dephosphorylation and 5′ phosphorylation. "
             "Direct adapter ligation preserves cleavage boundaries through copying and "
             "amplification. The illustrated E7330S route supplies the MiSeq example. "
             "The independent HiSeq library is retained in the full preparation view."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("hydrolyse_product", "input"),
            ("dephosphorylate_product", "hydrolysis_resuspended_rna"),
            ("phosphorylate_product", "phosphatase_inactivated"),
            ("library_pre_run", "minelute_product"),
        )),
        '<details><summary>E7330S adapter and RT-primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), '</details>',
        '<details><summary>Conditional E7330S PCR contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Earlier Ion Torrent implementation</summary>',
        info(M.ION_REFERENCE), '</details></div>',
    ))
    return assemble_page(graph, parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
