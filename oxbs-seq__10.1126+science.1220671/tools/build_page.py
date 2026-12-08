#!/usr/bin/env python3
"""Build the oxBS and matched bisulfite schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import (MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "oxbs-seq.html"


def retained_oxidative_route(graph):
    aliquot = graph.materials["ox_aliquot"].state
    workflow = Workflow(MolecularState("Adapted DNA reserved for oxBS", tuple(aliquot.rows())),
                        track_graph=False)
    for key, action, note in (
        ("denatured_dna", "Prepare single-stranded DNA for oxidation",
         "The selected DNA is buffer-exchanged and denatured. Both original strand populations continue."),
        ("oxidized_dna", "Oxidize 5hmC to 5fC",
         "Original C and 5mC remain through oxidation."),
        ("oxbs_converted", "Treat with bisulfite and desulfonate",
         "Bisulfite and column workup leave uracil at positions originally occupied by C or 5hmC."),
        ("oxbs_amplified", "Copy the converted DNA into a PCR library",
         "PCR reports the uracil-derived positions as T and retained 5mC as C."),
    ):
        material = graph.materials[key]
        rows = (duplex_rows(material.state, label="Amplified library",
                            unpaired=tuple(s.name + "'" for s in material.state if s.is_role_token()))
                if key == "oxbs_amplified" else material.state.rows())
        workflow.react(action, rows, name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    endpoints = []
    for title, library, caption in (
        ("2013 oxBS reference endpoint", spec.FINAL_LIBRARY, spec.FINAL_CAPTION),
        *spec.EXTRA_MOLECULAR_STATES,
    ):
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        endpoints.extend((f"<h3>{title}</h3>",
                          panel(duplex_rows(library, label="library", unpaired=unpaired),
                                cls="long", caption=caption)))
    return assemble_page(graph, (
        head(spec.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE),
        '<p>The displayed libraries follow the published 2013 sonicated TruSeq '
        'reference. The defining 2012 oxRRBS library construction has a separate '
        'source scope.</p>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Expressed in the original DNA strand’s orientation, both libraries report unmodified C as T '
        'and 5mC as C. Original 5hmC reports C in ordinary BS and T in oxBS. '
        'Compare C calls at the same genomic position in the matched libraries to '
        'estimate 5hmC. The 2013 reference names MiSeq or HiSeq. Mate direction, '
        'index acquisition, read-primer sites and cycle counts remain open.</p>',
        '<p>The 2013 reference shows inferred TruSeq dT and insert dA junction bases. '
        'The complete historical strand orders remain open.</p>',
        *endpoints[:2], AnnotationSlot.INTRO,
        '<h2>From adapted DNA to the oxidative bisulfite library</h2>',
        '<p>Form the adapted DNA and split it into matched aliquots. '
        'The ordinary BS aliquot goes directly to bisulfite. The route below '
        'traces the aliquot that receives oxidation first.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "adapted_dna", stop_steps={"spike_controls"}), cls="long"),
        retained_oxidative_route(graph),
        '<details><summary>Ordinary BS comparison and final library</summary>',
        *endpoints[2:],
        workflow_panel(workflow_from_protocol_graph(graph, "bs_amplified",
                                                   stop_steps={"reserve_bs_aliquot"},
                                                   omit_unchanged={"bs_epitect_bind",
                                                                   "bs_epitect_recover"}), cls="long"),
        '</details>',
        '<details><summary>Acquisition scope and readout table</summary>',
        sp.read_spec_table(spec.READ_SPECS),
        info(spec.SEQUENCING_ENDING),
        '</details>',
        '<details><summary>Full preparations, control DNA and library acquisition</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Historical library roles and source interpretation</summary>',
        info(spec.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
