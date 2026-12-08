#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "paired-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    readouts = tuple(zip(("rna_final_clean", "atac_final_clean"), chem.FINAL_LIBRARIES, strict=True))
    parts = [
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The 53-base Read 1 maps transcript cDNA or accessible chromatin, '
        'depending on the library. The 130-base Read 2 starts with the UMI '
        'and traverses BC4, BC3, BC2 and BC1. The four-barcode combination '
        'links the RNA and accessibility reads assigned to a nucleus. '
        'The seven-cycle i7 read identifies the pooled library. The printed '
        'i7 sequence is six bases, so the seventh cycle is inferred to read '
        'the adjacent primer base. The physical i5 sequence is shown with '
        'its acquisition unassigned.</p>',
    ]
    for terminal, final in readouts:
        heading, _, _, caption, _ = final
        plan = graph.sequencing[terminal]
        parts.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption),
        ))
    parts.extend((
        info('The library diagrams use the published zero-phase round-4 barcode. The '
             'first indexing-PCR contacts and native endpoint assembly remain conditional.'),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the four barcode rounds to the RNA and chromatin libraries</h2>',
        '<p>The indexed transposome and the RNA primer give chromatin and cDNA '
        'matching first-round labels. Three splinted ligations add BC2–BC4 and the '
        'UMI. Poly(C) tailing and the Anchor primer allow a common preamplification. '
        'The mixed preamplified stock then splits into two tubes. NotI '
        'interrupts the chromatin architecture in the RNA tube. SbfI '
        'interrupts the cDNA architecture in the accessibility tube. Each '
        'tube is retagmented and indexed independently, then the final '
        'indexed material is recovered by SPRI cleanup.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged", "nuclei"),
            ("copied", "tagment_recovery_clean"),
            ("round_2", "rt_recovery_clean"),
            ("round_3", "stopped_round_2"),
            ("round_4", "stopped_round_3"),
            ("tailed", "denatured"),
            ("preamp", "inactivated_tailing_mixture"),
            ("rna_cut", "rna_aliquot"),
            ("rna_tagged", "rna_restriction_cleanup_clean"),
            ("rna_amp", "rna_index_held"),
            ("atac_cut", "atac_aliquot"),
            ("atac_tagged", "atac_restriction_cleanup_clean"),
            ("atac_amp", "atac_index_held"),
        )),
        '<details><summary>Read tables, computed primer sites and identifier cycles</summary>',
    ))
    for terminal, final in readouts:
        heading, _, _, _, intro = final
        plan = graph.sequencing[terminal]
        parts.extend((f'<h3>{heading} read roles</h3>',
                      sp.read_spec_table(chem.READ_SPECS[heading], chem.READ_SPECS_NOTE)))
        parts.append(sp.section(
            plan.library, plan.primers, heading=heading, intro=intro,
            required_roles=plan.required_roles, read_lengths=plan.read_lengths,
            read_uses=plan.read_uses, show_read_content=False,
        ))
    parts.extend((
        '</details>',
        '<details><summary>Barcode, Anchor and indexing oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Native template and endpoint evidence</summary>',
        info(chem.CAVEAT), sequencing_limitation(graph.sequencing["rna_final_clean"]),
        handoff_section(graph), render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
