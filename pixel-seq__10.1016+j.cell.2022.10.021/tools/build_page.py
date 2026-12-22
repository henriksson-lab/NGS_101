#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "pixel-seq.html"


def render():
    graph = chem.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>A pre-mapped copy gel captures endogenous polyadenylated RNA in the tissue section. '
        'Each retained library molecule links transcript sequence to its polony position.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        sp.diagram(plan.library, plan.primers,
                   caption="Inferred informative fragment. Read 1 enters from the TruSeq end "
                           "toward the seven-base UMI and 24-base polony barcode. Read 2 "
                           "enters the transcript from the Nextera end."),
        '<p>The transcript-library barcode is matched to a separately imaged polony map. '
        'The retained construct has one Nextera i7-side index position. The authors do not print '
        'the index members, index-read acquisition or mate cycle counts.</p>',
        '<h2>How captured RNA acquires location and molecule identifiers</h2>',
        '<p>The exposed poly(dT) probe primes reverse transcription next to the polony barcode. '
        'After second-strand recovery, primer extension introduces the UMI. '
        'Library PCR selects the tagmented class that retains both identifiers and transcript cDNA.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("barcoded_cdna", "tissue_rna"),
            ("umi_cdna", "eluted_second_strands"),
            ("tagmented_cdna", "amplified_cdna"),
            ("sequencing_library", "tagmented_cdna"),
        )),
        '<details><summary>Oligo orders, compatible primer sites and read limits</summary>',
        f'<p>{chem.CAVEAT}</p><p>{chem.SEQUENCING_INTRO}</p>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
