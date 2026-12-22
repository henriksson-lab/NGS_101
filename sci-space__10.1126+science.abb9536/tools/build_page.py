#!/usr/bin/env python3
"""Build a retained-nuclei view of sci-Space and its reported acquisition."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Construct, MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "sci-space.html"


def render() -> str:
    graph = M.protocol_graph()
    source = graph.materials["tissue"]
    workflow = Workflow(MolecularState(source.label, tuple(source.state.rows())), track_graph=False)
    for endpoint, label, note, strands in (
        ("grid_transfer_out", "Introduce three independent DNA hashes",
         "The section hash diffuses into the nuclei during permeabilization. The grid then adds the "
         "independent spot and sector hashes. The illustrated spot sequence comes from the author’s v2 map.",
         None),
        ("rt_anneal_out", "Pair the indexed RT primer with the captured templates",
         "The primer can pair dT30 to the spot or sector poly(A) tail. In the illustrated register "
         "V pairs with the preceding B base and N pairs with the last barcode base. RNA and section DNA "
         "remain in the same wells with their individual pairing registers open.",
         None),
        ("rt_out", "Copy transcripts and each separate hash",
         "The primer supplies the UMI and RT well barcode. Copying continues through the remaining "
         "nine spot or sector barcode bases and the grid’s existing N7 prefix. The corresponding "
         "section-hash register remains open.",
         {"transcript", "spot", "section"}),
        ("seeded", "Pool indexed nuclei and sort 200 into each PCR well",
         "On slides 1–6, the RT identities stay on each copy as the nuclei acquire a second well assignment.",
         {"transcript", "spot", "section"}),
        ("second_strand_out", "Copy the first DNA strands",
         "Second-strand synthesis makes each indexed transcript or hash copy double stranded.",
         {"transcript", "transcript complement", "spot", "spot complement", "section", "section complement"}),
        ("tagment_out", "Tagment with N7-loaded Tn5",
         "The retained RT-bearing transcript fragment acquires N7 at its distal cut. An intact spot "
         "copy can retain its original N7-derived end. The section view follows the known RT-derived "
         "strand, with its opposite-end handoff open.",
         {"transcript", "transcript complement", "short ME strand", "spot", "spot complement", "section"}),
        ("initial_extension_out", "Fill the retained transcript’s tagmentation gap",
         "After recovery into the PCR well, an initial extension before cycling can copy the distal "
         "N7 arm onto the recessed strand.",
         {"transcript", "transcript complement", "spot", "spot complement", "section"}),
        ("amplified", "Add flow-cell arms and PCR-well indexes",
         "The P5 family binds the copied RT handle. The P7 family binds the N7 end of the tagged "
         "transcript or the intact grid-hash copy. The section daughter is inferred to acquire both arms "
         "from this same indexed PCR. Its native P7 contact remains open.",
         {"daughter transcript", "daughter transcript complement", "daughter spot", "daughter spot complement",
          "section"}),
        ("retained_library", "Recover the pooled libraries",
         "The pooled DNA is concentrated and bead cleaned before the retained duplex library is "
         "denatured and diluted for loading.",
         {"daughter transcript", "daughter transcript complement", "daughter spot", "daughter spot complement",
          "section"}),
    ):
        output = graph.materials[endpoint]
        if strands is None:
            rows = output.state.rows() if callable(getattr(output.state, "rows", None)) else output.state
        else:
            rows = output.state.rows(omit=tuple(key for key in output.state.strands if key not in strands))
        workflow.react(label, rows, name=output.label, note=note)

    spot_readout = sp.diagram(
        M.final_library("spot"), M.SEQ_PRIMERS, short_labels=True, label_segments=True,
        caption="Compatible intact spot-hash duplex, illustrated with the author’s v2 RT_1261 example",
    )
    section = Construct(M.section_library_parts())
    section_primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I2"])
    section_readout = sp.diagram(
        section, section_primers, short_labels=True, label_segments=True,
        caption="Inferred section-hash library with shared PCR ends",
    )
    section_readout += (
        '<p>The published hash filter matches the barcode at Read 2 bases 1–10 '
        'and checks for poly(A) at bases 12–16 before assigning sections. '
        'The section oligo and its capture junction remain open, as do the exact Index 1 and Read 2 primer contacts.</p>'
    )
    return assemble_page(graph, (
        head(M.TITLE),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The mouse embryo workflow links cellular RNA to three independent DNA hashes '
        'through a shared nucleus barcode. This view follows slides 1–6, where 200 nuclei '
        'were sorted into each downstream PCR well. The spot sequence illustrates a linked '
        'v2 order and grid position.</p>',
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow, cls="long"),
        '<details><summary>Full tissue transfer, library cleanup and loading</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Oligo orders, cohort scope and capture evidence</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<p>Grid order Hash_oligo_1261 comes from the step 7.1 ordering workbook. '
        'The v2 map places it at Plate18_L4 in sector 16.</p>',
        '<p>Slides 7–14 used an independent dilution to 250 nuclei per well.</p><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        SequencingReadout(
            "nextseq_loading_library", caption="Inferred retained transcript library before loading",
            note="Transcript and hash libraries use the same indexing scheme. The section-hash view shows "
                 "the inferred fixed ends added by the shared PCR.",
            reads=(
                SourceRead("Read 1", 18, "8-base UMI, then 10-base RT well barcode", "extract"),
                SourceRead("Index 1 (i7)", 10, "First 10-base PCR-well index", "demultiplex"),
                SourceRead("Index 2 (i5)", 10, "Second 10-base PCR-well index", "demultiplex"),
                SourceRead("Read 2", 52, "Transcript cDNA or an independent DNA hash. In the illustrated "
                           "spot register it first reads the 10-base spatial barcode.",
                           "extract_then_include"),
            ),
            after_html="\n".join((spot_readout, section_readout)),
        ),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
