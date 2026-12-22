#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import diagram, read_content_table, section

OUT = HERE.parent / "wellDA-seq.html"


def library_rows(library):
    unknown = tuple(s.name + "'" for s in library if s.is_role_token())
    return duplex_rows(library, label="library", unpaired=unknown)


def retained_routes(graph, atac_rows, dna_rows):
    filled = graph.materials["gap_filled"].state
    atac = Workflow(MolecularState("Gap-filled DEpi-tagged ATAC fragment",
                                    tuple(library_rows(filled.strands["gap-filled ATAC fragment"].segs))),
                    track_graph=False)
    atac.react("Add the two ATAC well barcodes", atac_rows,
               name="Recovered ATAC duplex",
               note="Shared well PCR installs both identifiers. ATAC enrichment preserves them on the final library.")
    dna = Workflow(MolecularState("Gap-filled Nextera-tagged genomic DNA fragment",
                                   tuple(library_rows(filled.strands["gap-filled DNA fragment"].segs))),
                   track_graph=False)
    mixed = graph.materials["coindexed"].state
    coindexed = mixed.strands["co-indexed DNA product"].segs
    dna.react("Add the matched DNA well barcode pair", library_rows(coindexed),
              name="Co-indexed genomic fragment",
              note="The DNA-directed primer pair acts in the same well PCR as the ATAC pair.")
    dna.react("Enrich the genomic DNA library and add DNA_CB3", dna_rows,
              name="Recovered whole-genome library",
              note="The off-chip reverse primer adds the outer DNA_CB3 slot and completes the P7 side.")
    return [
        '<h3>Accessible chromatin route</h3>',
        workflow_panel(atac, cls="long"),
        '<h3>Whole-genome DNA route</h3>',
        workflow_panel(dna, cls="long"),
    ]


def render_page():
    graph = chem.protocol_graph().require_publishable()
    atac = graph.sequencing["atac_library"]
    dna = graph.sequencing["dna_library"]
    atac_rows = library_rows(atac.library)
    dna_rows = library_rows(dna.library)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile chromatin accessibility and whole-genome DNA from the same nucleus. '
        '<a href="https://doi.org/10.1101/2024.09.06.611519">Defining preprint (2024)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Accessible chromatin library</h3>',
        '<p>The four custom NextSeq 2000 primers read the accessible chromatin insert and '
        'the two ATAC well barcodes. Acquisition lengths remain open.</p>',
        read_content_table(atac.library, atac.primers, acquired_roles=atac.acquired_roles),
        diagram(atac.library, atac.primers, caption=chem.FINAL_CAPTION, short_labels=True),
        '<h3>Whole-genome DNA library</h3>',
        '<p>The mapped genomic reads support copy-number analysis. The physical library carries '
        'the matched DNA well barcode pair and outer DNA_CB3. The standard Nextera primers '
        '(inferred) read the insert and the inner barcodes. The preprint does not say which '
        'reads were acquired or how DNA_CB3 enters the cell assignment.</p>',
        read_content_table(dna.library, dna.primers, acquisition_unspecified=True),
        diagram(dna.library, dna.primers, caption=chem.EXTRA_MOLECULAR_STATES[0][2], short_labels=True),
        AnnotationSlot.SEQUENCING,
        '<p>Extended Data Fig. 1a draws six extra bases on the ATAC P7 side. The Methods and '
        'all printed N7XX primers support the sequence shown here.</p>',
        '<h2>Retained molecular routes</h2>',
        '<p>Accessible chromatin receives DEpi tags before nuclei are separated. A second '
        'tagmentation in each well supplies Nextera-tagged whole-genome DNA. After gap filling, '
        'the two tagged classes acquire matched well identities together.</p>',
        *retained_routes(graph, atac_rows, dna_rows),
        '<details><summary>Full dual tagmentation, shared well indexing and library recovery</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Printed primer orders, modeled contacts and source discrepancies</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        section(atac.library, atac.primers, heading="ATAC sequencing primers",
                required_roles=atac.required_roles, show_read_content=False),
        section(dna.library, dna.primers, heading="DNA sequencing primers (inferred standard Nextera)",
                acquisition_unspecified=True, show_read_content=False, show_diagram=False),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
