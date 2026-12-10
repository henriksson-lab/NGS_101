#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import sccare_seq as chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table, section

OUT = HERE.parent / "sccare-seq.html"


def strand_rows(material, strand_name, label):
    strand = material.state.strands[strand_name]
    view = Scene()
    view.strand(strand_name, strand.segs, label=label, mod5=strand.mod5, mod3=strand.mod3)
    return view.rows()


def library_rows(library, label="library"):
    unknown = tuple(s.name + "'" for s in library if s.is_role_token())
    return duplex_rows(library, label=label, unpaired=unknown)


def retained_routes(graph, dna_rows, rna_rows):
    nucleus = graph.materials["nuclei"]
    dna_route = Workflow(MolecularState("Chromatin in a shared nucleus",
                                        tuple(strand_rows(nucleus, "dna", "Chromatin DNA"))),
                         track_graph=False)
    dna_route.react("Record a contact in genomic DNA", chem._contact_scene().rows(),
                    name="Inferred contact-junction region",
                    note="Direct ligation of digested ends reconstitutes a GATC junction at the contact.")
    dna_route.react("Tag and preamplify the DNA-contact product",
                    library_rows(chem.DNA_PREAMP, label="Inferred preamplified contact duplex"),
                    note="The selected preamplified product retains the contact between the N5 and N7 arms.")
    dna_route.react("Index the DNA-contact product", dna_rows, name="DNA-directed indexed duplex",
                    note="DNA-directed indexing receives one aliquot of the mixed well.")
    rna_route = Workflow(MolecularState("RNA in the same nucleus",
                                        tuple(strand_rows(nucleus, "rna", "Native RNA"))),
                         track_graph=False)
    rna_route.react("Attach the UMI and RT barcode while copying RNA",
                    strand_rows(graph.materials["copied"], "cdna", "First-strand cDNA"),
                    name="Barcoded first-strand cDNA",
                    note="The oligo(dT) primer supplies the two identifiers before the common well workup.")
    rna_route.react("Tag and preamplify the transcript-derived product",
                    library_rows(chem.RNA_PREAMP, label="Inferred preamplified cDNA duplex"),
                    note="After second-strand synthesis, the preamplified cDNA retains the RT barcode "
                         "and UMI between the RT-derived and Tn5-derived ends.")
    rna_route.react("Index the transcript-derived product", rna_rows,
                    name="RNA-directed indexed duplex",
                    note="RNA-directed indexing receives a separate aliquot of the same mixed well.")
    return [
        '<h3>DNA-contact route</h3>',
        workflow_panel(dna_route, cls="long"),
        '<h3>Transcript route</h3>',
        workflow_panel(rna_route, cls="long"),
    ]


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna_plan = graph.sequencing["dna_loading_stock"]
    rna_plan = graph.sequencing["rna_loading_stock"]
    dna_rows = library_rows(dna_plan.library)
    rna_rows = library_rows(rna_plan.library)
    _, _, _, dna_caption, _ = chem.FINAL_LIBRARIES[0]
    _, _, _, rna_caption, rna_intro = chem.FINAL_LIBRARIES[1]
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Measure genomic contacts and endogenous transcripts from the same nucleus. '
        f'{chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3 id="sequencing-library-1">DNA-contact library</h3>',
        '<p>The published analysis pairs genomic mates for contact calling.</p>',
        read_spec_table(chem.READ_SPECS["DNA-contact library"], chem.READ_SPECS_NOTE),
        panel(dna_rows, cls="long", caption=dna_caption),
        '<h3 id="sequencing-library-2">Transcript library</h3>',
        f'<p>{rna_intro}</p>',
        read_spec_table(chem.READ_SPECS["RNA library"], chem.READ_SPECS_NOTE),
        panel(rna_rows, cls="long", caption=rna_caption),
        AnnotationSlot.SEQUENCING,
        '<p>The Methods call the loaded Tn5 adapters barcoded, while Supplementary Table 1 '
        'prints unbarcoded N5/N7 transposon arms. The library diagrams follow the printed sequences.</p>',
        '<h2>Retained molecular routes</h2>',
        '<p>Both products undergo common processing in one well. The two indexing reactions '
        'receive separate aliquots that each contain both classes of material.</p>',
        *retained_routes(graph, dna_rows, rna_rows),
        '<details><summary>Full shared-nucleus preparation, indexing and library QC</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Oligo orders, computed primer sites and source evidence</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        *[section(plan.library, plan.primers,
                  heading=f"{label} compatible primer sites",
                  required_roles=plan.required_roles, show_read_content=False,
                  acquisition_unspecified=plan.acquisition_unspecified)
          for label, plan in (("DNA-contact", dna_plan), ("Transcript", rna_plan))],
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
