#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from batch_page import oligo_rows
from chemdraw import Construct, MolecularState, Workflow, strand_row, workflow_panel
import chem
from page import head, info
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "sctem-seq.html"


def route(graph, start, reactions):
    initial = graph.materials[start]
    state = initial.state
    rows = (strand_row(state),) if isinstance(state, Construct) else tuple(state.rows())
    workflow = Workflow(MolecularState(initial.label, rows), track_graph=False)
    for endpoint, label, note in reactions:
        material = graph.materials[endpoint]
        state = material.state
        rows = (strand_row(state),) if isinstance(state, Construct) else tuple(state.rows())
        workflow.react(label, rows, name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render() -> str:
    graph = chem.protocol_graph()
    dna_route = route(graph, "dna_branch", (
        ("te_amplicons", "Convert and amplify genomic Alu DNA",
         "The selected second-generation A1 primers contribute distinct internal well indexes. "
         "Each successful copy inherits the matching partial adapter."),
        ("pooled_amplicons", "Pool purified well amplicons",
         "After quantification and normalization, each amplicon retains its internal index pair."),
        ("dna_library", "Add NEBNext flow-cell and pool-index regions",
         "The named kit’s compatible primer families extend inward from the two partial adapters."),
        ("dna_sequencing_pool", "Recover and combine indexed pools",
         "The purified Alu library retains the two internal and two outer index regions."),
    ))
    rna_route = route(graph, "rna_branch", (
        ("rna_switched_cdna", "Copy matched bead-bound RNA and switch templates",
         "The inherited G&T capture oligo primes RT. The TSO supplies the other ISPCR site."),
        ("rna_purified_cdna", "Amplify and recover cDNA",
         "ISPCR copies from the template-switch site and the captured end to form the duplex."),
        ("rna_tagged_cdna", "Tagment mature cDNA",
         "A compatible Nextera XT transcript fragment receives different S5 and S7 arms on opposite strands."),
        ("rna_xt_filled", "Copy the transferred arms through the staggered ends",
         "The initial PCR hold can fill the recessed sites after tagmentation is stopped."),
        ("rna_sequencing_pool", "Add flow-cell arms and recover the matched RNA library",
         "Index PCR amplifies the filled duplex. The final library keeps the inherited Nextera RNA "
         "pool-index architecture."),
    ))
    dna = SequencingReadout(
        "dna_sequencing_pool", caption="Compatible NEBNext-indexed second-generation SINE Alu A1 library",
        note="The Methods report paired MiSeq reads. Both internal well indexes are separate from the outer pool indexes.",
        reads=(SourceRead("Read 1", None, "A1 forward internal index, then the Alu CpG interval", "extract_then_include"),
               SourceRead("Index 1 (i7)", None, "Outer Illumina pool index", "demultiplex"),
               SourceRead("Index 2 (i5)", None, "Outer Illumina pool index", "demultiplex"),
               SourceRead("Read 2", None, "A1 opposite internal index, then the Alu CpG interval", "extract_then_include")),
    )
    rna = SequencingReadout(
        "rna_sequencing_pool", caption="Compatible Nextera XT matched transcriptome library",
        note="The study reports paired-end NextSeq processing. The compatible RNA contacts follow "
             "the inherited kit family. Native mate lengths and index acquisition remain open.",
        reads=(SourceRead("Read 1", None, "Transcript-derived DNA", "include"),
               SourceRead("Read 2", None, "Transcript-derived DNA", "include")),
    )
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        '<h2>Retained molecular routes</h2>',
        '<h3>Targeted genomic DNA</h3>', dna_route,
        '<h3>Matched transcriptome</h3>', rna_route,
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>Targeted genomic DNA · MiSeq</h3>', dna.render_library(graph),
        '<h3>Matched transcriptome · NextSeq</h3>', rna.render_library(graph), '</section>',
        '<details><summary>Full separation, amplification and library recovery</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Alu orders and matched transcriptome source scope</summary>',
        f'<p>{chem.CAVEAT}</p>', '<seq>', *oligo_rows(chem.oligos()), '</seq></details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
