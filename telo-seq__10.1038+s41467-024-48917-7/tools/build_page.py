#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import teloseq as M
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "telo-seq.html"
protocol_graph = M.protocol_graph


def retained_route(graph):
    states = graph.materials
    route = Workflow(MolecularState("Native human chromosome end",
                                    tuple(states["genomic_dna"].state.rows())),
                     track_graph=False)
    route.react("Join a phase-matched telorette to the chromosome end",
                states["telorette_ligated"].state.rows(), name="Tagged C-rich strand",
                note="A telorette pairs with the native G-rich overhang and joins the recessed C-rich strand.")
    route.react("Shorten the tagged fragment and dA-tail the distal cut end",
                states["distal_tailed"].state.rows(), name="Tagged terminal fragment",
                note="EcoRV cuts on the internal side. The added distal dA reduces concatemer ligation.")
    route.react("Anneal the S1 splint to the telorette",
                states["s1_annealed"].state.rows(), name="Splinted chromosome end")
    route.react("Attach AMII at the splinted end",
                states["loaded_library"].state.rows(), name="INFERRED — local motor-adapter contact",
                note="The S1 sequence supports the local contact. The full historical motor assembly remains open.")
    return workflow_panel(route, cls="long")


def render():
    graph = protocol_graph()
    library = graph.materials["loaded_library"]
    plan = graph.sequencing[library.id]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>Measure telomere length from individual human chromosome ends, with '
        'adjacent sequence to assign reads to chromosome arms where possible.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "One nanopore DNA strand, read 5′→3′ from the C-rich telomere into the subtelomere",
                         "include"),
        ], plan.limitation),
        panel(library.state.rows(), cls="long",
              caption="Representative telorette-tagged endpoint with the inferred S1–AMII contact."),
        '<p>The repeat tract supplies the length measurement after read filtering. The adjacent '
        'subtelomere supports chromosome-arm assignment. The historical AMII motor assembly remains open.</p>',
        '<p>Supplementary Table 7 labels two distinct telorettes T3 and omits the label T4. '
        'The diagram uses all six published sequences.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full telorette ligation, restriction, bead cleanup and flow-cell loading</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Basecalling, read filtering and telomere measurement</summary>',
        AnnotationSlot.SEQUENCING, '</details>',
        '<details><summary>Oligo orders and the published telorette labels</summary>',
        info(M.SOURCE),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{M.DISCREPANCY}</div><seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        '<p class="research-notes"><a href="01_telo-seq.html">Research notes</a></p></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
