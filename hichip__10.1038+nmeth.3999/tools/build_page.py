#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import hichip as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "hichip.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The Methods report 75 bases for each mate. Read 1 and Read 2 start from opposite ends of each '
        'protein-enriched library fragment. The analysis maps each mate to a genomic '
        'MboI restriction fragment and keeps valid pairs for the contact matrix. '
        'The internal <code>GATCGATC</code> junction records the proximity join. '
        'The illustrated Ad2 i7 labels the sample library. The native index-read '
        'setup remains open.</p>',
        panel(duplex_rows(plan.library, label="sequencing library"), cls="long",
              caption="Representative single-i7 Nextera-compatible library with source-printed "
                      "Ad1_noMX and Ad2.1. The source named multiple Ad2 members."),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the protein-associated contact to the indexed library</h2>',
        '<p>Filled MboI ends record in situ contacts. After shearing, ChIP '
        'enriches fragments associated with the antibody target. DNA is released '
        'from the ChIP material and purified before binding to streptavidin. '
        'This second capture selects biotin-bearing ligation products. Tn5 acts '
        'on the retained DNA. Fill-in and indexed PCR create the library recovered '
        'in the representative 300–700 bp PAGE interval. The source also describes '
        'a bead-based size selection.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "digested_chromatin"),
            ("sheared_contacts", "contacts"),
            ("protein_contacts", "precleared_chromatin"),
            ("reverse_crosslinked_dna", "combined_ip_eluate"),
            ("captured_contacts", "post_chip_capture_input"),
            ("amplified_library", "captured_contacts"),
            ("page_selected_library", "page_input"),
        )),
        '<details><summary>Read table and acquisition details</summary>',
        f'<p>The matched GM12878 replicate deposits variable mate lengths in '
        f'<a href="{M.GM_RUN_URL}">{M.GM_RUN}</a>. The archive reports means of '
        f'{M.GM_READ_STATS[0][0]:.2f} and {M.GM_READ_STATS[1][0]:.2f} bases, with standard '
        f'deviations of {M.GM_READ_STATS[0][1]:.2f} and {M.GM_READ_STATS[1][1]:.2f}. '
        'The run record leaves the actual cycle settings open.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        '</details>',
        '<details><summary>Primer placement, oligo orders and processing variants</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, unassigned_roles=plan.unassigned_roles,
                   show_read_content=False),
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '<p>The displayed product follows the conventional PCR and PAGE route. '
        'The Methods also describe optional post-pooling amplification using short '
        'primers on libraries that already carry their indexes.</p>',
        info(M.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
