#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PlanLimitationSection, handoff_section, render_annotations
from seqprimers import READ_USES, ReadContent, read_spec, read_spec_table

OUT = HERE.parent / "chair.html"


def render():
    graph = chem.protocol_graph()
    graph.require_publishable()
    dna_library = graph.sequencing["dna_sequencing_stock"].library
    rows = duplex_rows(
        dna_library, label="library",
        unpaired=tuple(part.name + "'" for part in dna_library if part.is_role_token()),
    )
    return "\n".join((
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>ChAIR-DNA</strong> uses FASTQ R1 and R3 for the genomic mates '
        'and R2 for the cell barcode. Linker processing distinguishes chromatin '
        'contacts from accessible DNA in the same library. <strong>ChAIR-RNA</strong> '
        'uses the cell barcode to link transcript and UMI counts to the DNA measurements.</p>',
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<details><summary>ChAIR-DNA FASTQ file roles</summary>',
        read_spec_table((
            ReadContent("FASTQ R1", "not reported", "First genomic mate", READ_USES["include"]),
            ReadContent("FASTQ R2", "not reported", "10x cell barcode", READ_USES["extract"]),
            ReadContent("FASTQ R3", "not reported", "Second genomic mate", READ_USES["include"]),
        ), "File roles follow the Cell Ranger ARC convention used by the authors’ K562 example. "
           "These are FASTQ names. ChAIR does not report instrument cycles."),
        '</details>',
        info("Sample indexes identify pooled libraries. ChAIR does not report the sample-index "
             "wells, whether index reads were acquired, or which CG000338 revision it followed."),
        '<h2>From dA-tailed chromatin to the retained ChAIR-DNA library</h2>',
        '<p>The biotinylated bridge links the dA-tailed chromatin fragments. After '
        'tagmentation and droplet barcoding, streptavidin retains the DNA fraction '
        'for amplification, indexing and size selection. The supernatant supplies '
        'the RNA library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(
                ("contacts", "a_tail_stopped"),
                ("gems", "filtered_nuclei"),
                ("dna_indexed", "cleaned"),
                ("dna_library", "dna_size_aliquot"),
            ),
        ),
        '<details><summary>Separate RNA library from the streptavidin supernatant</summary>',
        read_spec_table((
            read_spec("Read 1", "not reported", "Cell barcode and RNA UMI in the 10x guide", "extract"),
            read_spec("Read 2", "not reported", "Transcript-derived insert in the 10x guide", "include"),
        ), "10x Multiome guide reference for the separately prepared ChAIR-RNA library. "
           "ChAIR does not report its read lengths."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_sequencing_stock", stop_steps={"streptavidin_capture"})),
        PlanLimitationSection("rna_sequencing_stock").render(graph),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Bridge-linker orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Multiome guide provenance and preparation discrepancies</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        PlanLimitationSection("dna_sequencing_stock").render(graph),
        render_annotations(graph, AnnotationSlot.INTRO), '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
