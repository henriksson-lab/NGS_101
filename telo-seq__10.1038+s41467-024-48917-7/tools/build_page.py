#!/usr/bin/env python3
from html import escape
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import teloseq as M
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "telo-seq.html"
protocol_graph = M.protocol_graph


def retained_route(graph, library):
    states = graph.materials
    route = Workflow(MolecularState("Native human chromosome end",
                                    tuple(states["genomic_dna"].state.rows())),
                     track_graph=False)
    route.react("Join a phase-matched telorette to the chromosome end",
                states["telorette_ligated"].state.rows(), name="Tagged C-rich strand",
                note="A telorette pairs with the native G-rich overhang and joins the recessed C-rich strand.")
    route.react("Cut the distal side with EcoRV",
                states["ecorv_cut"].state.rows(), name="Blunt-ended terminal fragment",
                note="The tagged chromosome end stays intact when EcoRV cuts within the subtelomeric or more internal DNA.")
    route.react("Add dA to the distal 3′ end",
                states["distal_tailed"].state.rows(), name="dA-tailed terminal fragment",
                note="On the C-rich strand destined to be sequenced, the distal EcoRV half-site now ends in one unpaired dA.")
    route.react("Recover dA-tailed DNA from the first bead purification",
                states["ampure_1x_eluate"].state.rows(), name="Recovered tagged terminal fragments")
    route.react("Anneal the S1 splint to the telorette",
                states["s1_annealed"].state.rows(), name="Splinted chromosome end")
    route.react("Recover the splinted terminal fragments for adapter ligation",
                states["ampure_05x_eluate"].state.rows(), name="Recovered S1-annealed DNA")
    route.react("Attach AMII at the splinted end",
                states["library"].state.rows(), name="INFERRED — local motor-adapter contact",
                note="The S1 extension pairs with the inferred AMII tip. The linked C-rich strand carries the distal dA.")
    route.react("Recover the motor-adapted library",
                states["recovered_library"].state.rows(), name="INFERRED — bead-recovered library",
                note="Both related AMII workups recover the ligated molecule in the bead eluate. "
                     "The exact study wash and loading mixture remain open.")
    route.react("Load the recovered library on GridION",
                library.state.rows(), name="Loaded native telomere library",
                note="Each library used one dedicated MinION-format R9.4.1 flow cell.")
    route.graph_sequencing_endpoint = library.id in graph.sequencing
    return workflow_panel(route, cls="long")


def render():
    graph = protocol_graph()
    library = graph.materials["loaded_library"]
    plan = graph.sequencing[library.id]
    strand = library.state.strands["motor-adapted chromosome"]
    readout = Scene()
    readout.strand(strand.name, strand.segs, label=strand.label, mod3=strand.mod3,
                   sequencing_template=strand.sequencing_template)
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>Measure telomere length from individual human chromosome ends, with '
        'adjacent sequence to assign reads to chromosome arms where possible.</p>',
        '<p>Supplementary Table 7 labels two distinct telorettes T3 and omits the label T4. '
        'The diagram uses all six published sequences.</p>',
        '<details><summary>Full telorette ligation, restriction, bead cleanup and flow-cell loading</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(readout.rows(), cls="long",
              caption="INFERRED at the AMII tip — nanopore input strand of the 2024 human library from the inferred 17-base AMII arm and six-base tip to the EcoRV dA end, one representative telorette phase. ONT does not publish the AMII 5′ start for this kit, its leader or motor, which continue the same strand upstream of this view."),
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "C-rich DNA advances 5′→3′ from the telomere-side motor into the subtelomere",
                         "include"),
        ], plan.limitation),
        '<p>The depicted EcoRV fragment has a distal 3′ dA. The HG002 subtelomere length distribution '
        'supports the expected nearest cut for most fragments. The strand view starts at the inferred AMII arm, not at the physical 5′ AMII end. '
        'The arm is the stretch shared by ONT\'s Dorado adapter templates and the printed Native Adapter strands; '
        'the start (AATGT or CCTGT), leader and motor are not published for SQK-NBD111. The last emitted base of an individual read remains open. '
        f'<a href="{M.PEER_REVIEW_URL}#page=20">Published author response</a></p>',
        '<p>The C-rich repeat tract supplies the telomere length measurement after filtering. '
        'C-strand reads account for 99.19% and 99.07% of telomeric reads in HG002 replicates 1 and 2. '
        'Adjacent subtelomere sequence supports chromosome-arm assignment. '
        f'<a href="{M.HG002_TABLE_URL}">Supplementary Table 1</a></p></section>',
        '<details><summary>Basecalling, read filtering and telomere measurement</summary>',
        AnnotationSlot.SEQUENCING,
        '<p>The HG002 archive records list one original FASTQ for each replicate, with Bonito 0.6.2 '
        'and the Telo-seq model in both filenames. The records deposit these basecalled FASTQ '
        'files only, with no raw nanopore signal files, and neither they nor the Methods state '
        'whether adapter sequence was trimmed before deposit. '
        f'<a href="{escape(M.HG002_ARCHIVE_METADATA_URL, quote=True)}">NCBI SRA submission metadata</a></p>',
        '</details>',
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
