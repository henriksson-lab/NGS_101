#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import MolecularState, Scene, Segment, Workflow, duplex_rows, panel, revcomp, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_model import role
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "tuc-seq.html"


def library_rows(library, label):
    unknown = tuple(s.name + "'" for s in library if s.is_role_token())
    return duplex_rows(library, label=label, unpaired=unknown)


def labelled_rna_rows(material):
    strand = material.state.strands["new"]
    view = Scene()
    view.strand("retained RNA", strand.segs, label=strand.label)
    return view.rows()


def endogenous_amplicon_rows(graph, library):
    forward = next(p for p in graph.materials["amplicon_forward"].state if p.name == "CcnA2_fw")
    reverse = next(p for p in graph.materials["amplicon_reverse"].state if p.name == "CcnA2_rv")
    return library_rows((library.segments[1], forward.segments[1],
                         role("endogenous CcnA2 amplicon interior"),
                         Segment("Copied CcnA2 reverse primer core", revcomp(reverse.segments[1].top),
                                 inferred=True),
                         library.segments[3]), "Inferred endogenous CcnA2 amplicon region")


def retained_route(graph, final):
    precursor = graph.materials["rna_for_conversion"]
    workflow = Workflow(MolecularState("Recovered pulse-labelled HEK293 RNA",
                                       tuple(labelled_rna_rows(precursor))), track_graph=False)
    converted = graph.materials["recoded_rna"]
    workflow.react("Convert an incorporated 4sU to cytidine", labelled_rna_rows(converted),
                   name="RNA with a representative recoded site",
                   note="The change occurs in the RNA before cDNA synthesis.")
    cdna = graph.materials["cdna"]
    copy = Scene()
    copy.strand("cDNA", tuple(cdna.state), label="Random-primed first-strand cDNA")
    workflow.react("Copy the recovered recoded RNA", copy.rows(), name="cDNA",
                   note="The complementary first strand carries G opposite a recoded RNA C.")
    workflow.react("Make and recover barcoded target amplicons",
                   endogenous_amplicon_rows(graph, final),
                   name="Representative amplicon from published primer cores",
                   note="The source primers supply both barcode overhangs. Their sequences "
                        "and widths remain unresolved for the depicted amplicon.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["submitted_hiseq_library"]
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Measure pulse-labelled endogenous transcripts in selected HEK293 targets. '
        '<a href="https://doi.org/10.1002/anie.201707465">Riml et al. (2017)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The analysis calls U-to-C changes in aligned target amplicons, using sites within '
        '146 bases of an amplicon end. That distance defines the analysis window. The actual '
        'HiSeq read lengths and starts remain unresolved.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(library_rows(plan.library, "Provider library, regional view"),
              cls="long", caption=chem.FINAL_CAPTION),
        '<p>Demultiplexing uses the forward and reverse amplicon barcodes. Their assignment '
        'to acquisition reads and the service-provider adapter arrangement remain open.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, plan.library),
        '<p>The amplicon method points to Supporting Table 1 for primer orders. The orders '
        'appear in Supporting Table 4. The original Experimental Section for the full '
        'conversion remains unavailable.</p>',
        '<details><summary>Full RNA preparation, amplicon workup and sequencing handoff</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Supporting Information, original-article access and provider limits</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
