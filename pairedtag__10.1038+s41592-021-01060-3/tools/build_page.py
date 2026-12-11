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
        '<p>Read 1 maps histone-mark-associated DNA or transcript cDNA, '
        'depending on the library. Read 2 supplies a 10-base UMI and the '
        'BC3, BC2 and BC1 barcodes. Their combination links DNA and RNA '
        'reads assigned to the same nucleus. The i7 read identifies the '
        'sequencing library. The source gives a six-base i7 in a seven-cycle '
        'read, with the last cycle inferred to read the adjacent primer '
        'base. Index 2 acquisition remains unassigned.</p>',
        '<p>The reported runs use either 50 or 100 bases for Read 1 and '
        '100 bases for Read 2. The diagrams show the 100-base Read 1 option.</p>',
    ]
    for terminal, final in readouts:
        heading, _, _, caption, _ = final
        plan = graph.sequencing[terminal]
        parts.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption),
        ))
    parts.extend((
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the first nuclear barcode to the two indexed libraries</h2>',
        '<p>Antibody-tethered Tn5 tags histone-mark DNA while reverse transcription '
        'labels RNA-derived cDNA. The matched nuclear barcode grows through two '
        'splinted ligations. Poly(C) tailing and Anchor extension support a common '
        'preamplification. The mixed amplicons are then divided. The DNA '
        'aliquot uses SbfI and FokI digestion before P5-adapter ligation. '
        'The RNA aliquot uses NotI digestion before N5 tagmentation. '
        'Separate indexing PCRs finish the two libraries.</p>',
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
            ("preamp", "preamp_founder"),
            ("dna_cut", "dna_branch"),
            ("dna_adapted", "dna_digest_cleanup_clean"),
            ("dna_amplified", "dna_initial_extension_product"),
            ("dna_final_cleanup_clean", "dna_amplified"),
            ("rna_cut", "rna_branch"),
            ("rna_tagged", "rna_digest_cleanup_clean"),
            ("rna_amplified", "rna_initial_extension_product"),
            ("rna_final_cleanup_clean", "rna_amplified"),
        )),
        '<details><summary>Read tables, computed primer sites and identifier cycles</summary>',
    ))
    parts.append(sequencing_limitation(graph.sequencing["dna_loaded_library"]))
    for terminal, final in readouts:
        heading, _, _, _, intro = final
        plan = graph.sequencing[terminal]
        parts.extend((f'<h3>{heading} read roles</h3>',
                      sp.read_content_table(
                          plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                          plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                      )))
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
