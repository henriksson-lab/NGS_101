#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pairedtag
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "pairedtag.html"


def render() -> str:
    graph = pairedtag.protocol_graph()
    graph.require_publishable()
    readouts = tuple(zip(
        ("dna_loaded_library", "rna_loaded_library"), pairedtag.FINAL_LIBRARIES, strict=True,
    ))
    parts = [
        head(pairedtag.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{pairedtag.TITLE}</h1>', info(pairedtag.SOURCE),
        f'<p class="research-notes"><a href="{pairedtag.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 maps antibody-targeted chromatin DNA or transcript cDNA. '
        'Read 2 gives the 10-base UMI and the three nuclear barcodes in the '
        'order BC3, BC2, BC1. The i7 read acquires the six-base sample index '
        'in seven cycles. Index 2 acquisition remains unassigned.</p>',
        sequencing_limitation(graph.sequencing["dna_loaded_library"]),
    ]
    for terminal, final in readouts:
        heading, _, _, caption, _ = final
        plan = graph.sequencing[terminal]
        parts.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption),
            sp.read_content_table(
                plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
            ),
        ))
    parts.extend((
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the first nuclear barcode to the two indexed libraries</h2>',
        '<p>Antibody-tethered Tn5 tags histone-mark DNA while reverse transcription '
        'labels RNA-derived cDNA. The matched nuclear barcode grows through two '
        'splinted ligations. Poly(C) tailing and Anchor extension support a common '
        'preamplification. After restriction digestion, the DNA aliquot receives '
        'a P5–FokI adapter, and the RNA aliquot receives an N5 transposase arm '
        'before separate indexing PCRs.</p>',
        info('The final views use the published zero-phase round-3 member. '
             'Complete native end assembly is inferred.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("copied", "nuclei"),
            ("round2", "rt_recovery_clean"),
            ("round3", "stopped2"),
            ("extended", "denatured"),
            ("paired_preamp_input", "extended"),
            ("dna_adapted", "dna_digest_cleanup_clean"),
            ("dna_final_cleanup_clean", "dna_initial_extension_product"),
            ("rna_tagged", "rna_digest_cleanup_clean"),
            ("rna_final_cleanup_clean", "rna_initial_extension_product"),
        )),
        '<details><summary>Computed primer sites and identifier cycles</summary>',
    ))
    for terminal, final in readouts:
        heading, _, _, _, intro = final
        plan = graph.sequencing[terminal]
        parts.append(sp.section(
            plan.library, plan.primers, heading=heading, intro=intro,
            required_roles=plan.required_roles, read_lengths=plan.read_lengths,
            read_uses=plan.read_uses, show_read_content=False,
            unassigned_roles=plan.unassigned_roles,
        ))
    parts.extend((
        '</details>',
        '<details><summary>Barcode, FokI adapter and indexing oligo orders</summary><seq>',
        *oligo_rows(pairedtag.oligos()), '</seq></details>',
        '<details><summary>Primer provenance and native end evidence</summary>',
        info(pairedtag.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
