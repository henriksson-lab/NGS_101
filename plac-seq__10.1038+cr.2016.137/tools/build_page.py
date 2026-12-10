#!/usr/bin/env python3
"""Build native PLAC-seq library workflow and paired-read interpretation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head, info
from protocol_views import HandoffSection, WorkflowSection, assemble_page

OUT = HERE.parent / "plac-seq.html"


def retained_route(graph):
    states = graph.materials
    start = states["digested"]
    workflow = Workflow(MolecularState("MboI-cut ends in fixed mouse chromatin",
                                       tuple(start.state.rows())), track_graph=False)
    for endpoint, title, label, note in (
        ("filled", "Fill the restriction ends", "Separate biotin-bearing ends",
         "Fill-in incorporates biotin at each of the two ends before they join."),
        ("contacts", "Join nearby ends in the nucleus", "Biotin-bearing contact junction",
         "The two filled ends form the GATCGATC junction joining the two represented loci."),
        ("chip", "Select antibody-associated chromatin", "Immunoprecipitated contacts",
         "After shearing, immunoprecipitation enriches fragments associated with the selected protein or histone mark."),
        ("enriched", "Retain the tagged junctions", "Biotin-enriched contact DNA",
         "Reversal releases DNA from the recovered chromatin. Streptavidin retains the biotin-bearing fraction of that DNA."),
        ("a_tailed", "Prepare the selected fragment ends", "Repaired DNA with opposed 3′ dA ends",
         "End repair blunts the sheared fragment. A-tailing provides the two outer ligation ends."),
        ("adapter_ready", "Ligate sequencing adapters", "Adapter-bearing contact DNA",
         "The inherited procedure supports adapter ligation. The compatible dT interface is inferred."),
        ("library_library", "Copy and recover the contact library", "Eluted contact sequencing library",
         "Amplification copies the genomic junction and preserves the inferred dA/dT adapter interfaces."),
    ):
        workflow.react(title, states[endpoint].state.rows(), name=label, note=note)
    return workflow_panel(workflow, cls="long")


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    reads = sp.read_spec_table(tuple(
        sp.read_spec(role, "unassigned", "Genomic mate aligned independently before contact pairing",
                     plan.read_uses[role])
        for role in plan.acquired_roles
    ), plan.limitation)
    return assemble_page(graph, (
        head(spec.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE), info(spec.SUMMARY),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 start at opposite ends of one enriched contact '
        'fragment. Each mate is aligned separately. The alignment pair links '
        'the two genomic loci represented by the fragment.</p>',
        reads,
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption="Inferred dA/dT interfaces flank the genomic contact. "
                                  "Outer adapter sequences and index placement remain open."),
        '<h2>From proximity ligation to a protein-anchored library</h2>',
        retained_route(graph),
        '<details><summary>Full contact preparation, controls and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Source scope and contact-pair filtering</summary>',
        '<p>The H3K27ac sample record confirms end repair, dA addition and Illumina adapter '
        'ligation. The series identifies HiSeq 4000. '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295898">Sample GSM2295898</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86150">Series GSE86150</a></p>',
        info(spec.FINAL_CAPTION), info(spec.CAVEAT), HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
