#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import fs_pcrfree as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT=HERE.parent/"nebnext-ultra-ii-fs-dna-pcr-free.html"


def retained_route(graph):
    states = graph.materials
    route = Workflow(MolecularState("Intact genomic DNA", tuple(states["dna"].state.rows())),
                     track_graph=False)
    route.react("INFERRED end class — fragment, polish and add dA tails in one reaction",
                states["tailed"].state.rows(), name="Duplex fragments with opposed 3′ dA tails")
    route.react("INFERRED local contacts — ligate full-length UDI–UMI adapters",
                states["ligated"].state.rows(), name="Forked and indexed DNA",
                note="Each inferred dA/dT contact joins an adapter to an insert end. "
                     "The production library retains single-stranded adapter regions.")
    route.react("Recover the selected 350 bp target library fraction",
                states["library"].state.rows(), name="Retained PCR-free library",
                note="Two bead recoveries clean and size-select the ligation products. "
                     "Separate aliquots go to sizing and analytical quantification.")
    return workflow_panel(route, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    state = graph.materials["library"].state
    reads = (sp.read_spec("Sequencing output", "run-dependent",
                          "Genomic insert with dual-index and UMI regions in the library",
                          "undetermined"),)
    return assemble_page(graph, [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        '<p>The selected high-input genomic route ligates full-length UDI–UMI adapters '
        'and retains their forked ends.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(reads, "The preparation defines an Illumina-compatible library. "
                           "Run roles, cycles, and exact primer landing remain unassigned."),
        panel(state.rows(), cls="long", caption=(
            "INFERRED — recovered library with the local ligation contacts and read-through intervals. "
            "Exact adapter stems and identifier positions remain unassigned.")),
        '<p>The preparation guide shows read-through motifs on opposite sides of the genomic '
        'insert. The dual indexes identify the sample and the UMI identifies molecules. Their '
        'exact physical positions and the run settings for the selected route remain unassigned.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full fragmentation, ligation, bead recovery and analytical aliquots</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Vendor source revisions and later sequencing recommendations</summary>',
        info(M.SOURCE), info(M.SOURCE_LIMITATION),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
