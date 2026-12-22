#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import eccdna_circle as chem
from chemdraw import MolecularState, Workflow, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, WorkflowSection, assemble_page

OUT = HERE.parent / "eccdna-circle-seq.html"


def retained_route(graph):
    extracted = graph.materials["circle_enriched_fraction"]
    workflow = Workflow(MolecularState("Extracted mixture of circles and linear DNA",
                                       tuple(extracted.state.rows())), track_graph=False)
    cut = graph.materials["noti_treated"]
    workflow.react("Cut susceptible DNA in the circle-enriched mixture", cut.state.rows(),
                   name="Cut DNA and surviving circles",
                   note="The NotI drawing shows one susceptible chromosomal interval.")
    circles = graph.materials["native_circles"]
    workflow.react("Deplete free-ended DNA", circles.state.rows(),
                   name="Enriched pre-existing DNA circles",
                   note="After heat treatment of the NotI digest, exonuclease depletes free-ended DNA. "
                        "Surviving circles and possible residual material remain.")
    amplified = graph.materials["rca_product"]
    workflow.react("Amplify the retained circles", amplified.state.rows(),
                   name="Circle-derived rolling-circle products",
                   note="A 1% aliquot of the heat-treated exonuclease digest supplies the circles for amplification. "
                        "Phi29 copies each retained circle into repeated DNA before fragmentation.")
    fragments = graph.materials["fragments"]
    workflow.react("Sonicate the amplified DNA", fragments.state.rows(),
                   name="Linear fragments of the circle-derived copies",
                   note="Shearing sets the physical ends of the roughly 300-nucleotide inserts.")
    library = graph.materials["sequencing_library"]
    workflow.react("Add adapters and sample barcodes on Apollo 324", library.state.rows(),
                   name="Linear indexed library",
                   note="A 300 ng aliquot of the concentration-adjusted sonicated DNA enters Apollo 324. "
                        "The Z4 read-through identifies the distal arm and six-base barcode "
                        "on the retained product. The P5/Read 1 universal arm at the other end is "
                        "inferred. The paper names Apollo 324 adapters but prints no adapter "
                        "sequences or ligation chemistry, and ACTGAT abuts P7 without the two bases "
                        "that follow it in the TruSeq LT adapter, so the stock is not a TruSeq LT "
                        "indexed adapter as printed by Illumina.")
    loaded = graph.materials["submitted_library"]
    workflow.react(graph.steps["submit_library"].label, loaded.state.rows(),
                   name="Z4 library at acquisition",
                   note="The archive reports a single-end run. Loading chemistry and any "
                        "intervening PCR remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    readout = SequencingReadout(
        "submitted_library", caption=chem.FINAL_CAPTION, reads=(chem.READ_SPEC,),
        after_html=(
            f'<p>The matched archive identifies <strong>{chem.ARCHIVE_LIBRARY}</strong> as '
            f'<a href="{chem.EXPERIMENT_XML_URL}">{chem.EXPERIMENT_ACCESSION}</a> '
            f'and <a href="{chem.RUN_XML_URL}">{chem.RUN_ACCESSION}</a>. The submitted filename '
            f'is <code>{chem.ARCHIVE_FILE}</code>. The physical lane remains unassigned. '
            'NCBI records one original FASTQ and one fixed-length deposited read per spot. '
            'The paper separately reports 141-base routine reads and a 215-base long-read subset '
            'that includes Z4.</p>'
        ),
    )
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Enrich and sequence pre-existing extrachromosomal DNA circles from yeast. '
        '<a href="https://doi.org/10.1073/pnas.1508825112">Møller et al. (2015)</a>.</p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<details><summary>Full circle recovery, depletion and library preparation</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<h2>From native circles to an indexed linear library</h2>',
        retained_route(graph),
        readout.render(graph),
        '<p>The reported depth differs between Methods (up to 100 Mb) and Results '
        '(40–100 million reads per population).</p>',
        AnnotationSlot.SEQUENCING,
        '<details><summary>Historical Apollo reference and source limits</summary>',
        f'<p>{chem.SOURCE}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '</main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
