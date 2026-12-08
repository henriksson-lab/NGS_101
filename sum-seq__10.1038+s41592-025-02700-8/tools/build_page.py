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
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "sum-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    readouts = tuple(zip(
        ("rna_sequencing_stock", "atac_sequencing_stock"), chem.FINAL_LIBRARIES, strict=True,
    ))
    parts = [
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The sample index and the 16-base droplet barcode are used together to '
        'identify a nucleus. Index 2 reads the droplet barcode in both modalities. RNA Read 1 '
        'maps cDNA, and RNA Read 2 carries the 10-base UMI and 11-base sample index. '
        'Both ATAC mates map genomic sequence. ATAC Index 1 carries its sample index.</p>',
        info('The tables show the Illumina recipe reported for the benchmark and '
             'macrophage libraries. RNA Index 1 reads the optional library-index '
             'position. In the ATAC library this position lies beyond the Index 1 '
             'read. The optional index length and 10x bead-derived sequence in the '
             'final drawings are inferred.'),
    ]
    for terminal, final in readouts:
        heading, _, _, caption, _ = final
        plan = graph.sequencing[terminal]
        parts.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(plan.library, label="library"), cls="long", caption=caption),
            sp.read_content_table(
                plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                plan.acquired_roles,
            ),
        ))
    parts.extend((
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the sample-indexed nuclei to the two sequencing libraries</h2>',
        '<p>Sample-specific Tn5 indexes chromatin and the RNA primer indexes '
        'transcripts. After pooling nuclei, hybrid tagmentation gives RNA-derived '
        'molecules the shared Read 1 arm. Droplet extension then adds barcode '
        'identity to both molecule classes. The mixed preamplification feeds '
        'separate RNA and ATAC indexing PCRs.</p>',
        info('The macrophage experiment omitted the ATAC hopping blocker shown '
             'at droplet barcoding. Final PCR contacts are computed on representative preamplified '
             'templates. The native strands and contacts of the first mixed '
             'preamplification remain unresolved.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagmented_nuclei", "nuclei"),
            ("rt_nuclei", "stopped_nuclei"),
            ("droplet_products", "pooled_nuclei"),
            ("preamplified", "recovered"),
            ("rna_amplified", "rna_precursor"),
            ("rna_library", "rna_endpoint_product"),
            ("atac_amplified", "atac_precursor"),
            ("atac_library", "atac_endpoint_product"),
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
        ))
    parts.extend((
        '</details>',
        '<details><summary>Sample-indexing and library oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Platform provenance, barcode hopping and inferred template evidence</summary>',
        info(chem.CAVEAT), handoff_section(graph), render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
