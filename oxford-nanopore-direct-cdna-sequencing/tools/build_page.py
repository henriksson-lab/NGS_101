#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import direct_cdna as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Construct, Scene, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "direct-cdna.html"


def entry_rows(construct, mod5):
    """One pore-entry strand drawn from its ligation seam; the adapter side stays in the 5′ label."""
    scene = Scene()
    scene.strand("pore-entry strand", list(construct), label="pore entry", mod5=mod5)
    scene.labels("pore-entry strand")
    return scene.rows()


def render(model) -> str:
    graph = model.protocol_graph()
    plan = graph.sequencing["loaded_cdna_library"]
    second_entry = Construct(graph.materials["loaded_cdna_library"].state.strands["bottom"].segs,
                             name="Conditional PR2-bearing pore-entry strand")
    return "\n".join([
        head(model.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{model.TITLE}</h1>', info(model.VENDOR_PROTOCOL),
        f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>How a native transcript becomes a PCR-free nanopore template</h2>',
        '<p>VNP primes on the RNA poly(A) tail. SSP is present when reverse transcription begins. '
        'The same reaction copies the transcript and switches to the SSP handle. PR2 directs synthesis of the complementary '
        'strand after RNA removal. End preparation creates the dA ends for motor-adapter ligation.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("hybrid", "rna"), ("single_cdna", "hybrid"),
            ("primed_cdna", "clean_first_cleaned"), ("duplex", "primed_cdna"),
            ("tailed", "cdna_for_end_prep"), ("library", "clean_end_cleaned"),
            ("loaded_cdna_library", "library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(entry_rows(plan.library, model.MOTOR_FIVE_PRIME['top']),
              caption="VNP-side entry reads the first cDNA strand, antisense to the input RNA"),
        panel(entry_rows(second_entry, model.MOTOR_FIVE_PRIME['top'].replace('VNP-side', 'PR2-side')),
              caption="PR2-side entry reads the second cDNA strand in the input RNA’s sense orientation"),
        sp.read_spec_table((sp.ReadContent(plan.acquired_roles[0], "variable",
                                         "One cDNA strand per pore entry, from its motor-adapted 5′ end. "
                                         "VNP-side entry reaches the oligo(dT)-derived region before the transcript "
                                         "copy. PR2-side entry approaches the transcript from the strand-switch end.",
                                         sp.READ_USES["include"]),), plan.limitation),
        '<p>The copied SSP bases are inferred from matching recognition targets in the period ONT '
        'Pychopper reference and the separate DCS109 MinION study. The illustrated PR2 contact '
        'for complementary-strand synthesis '
        'spans the last 22 bases of the first-strand SSP copy. The supplied PR2 order remains open. '
        'INFERRED — the Adapter Mix DNA strands (AATGT start, 22-base arm, 3′ dT and 22-base partner) '
        'follow ONT\'s Dorado SQK-LSK109 adapter templates for this R9-era kit; ONT does not publish the '
        f'motor protein, leader or the partner strand beyond the arm. {model.DUAL_ENTRY_EVIDENCE}</p>',
        '</section>',
        '<details><summary>Historical kit and primer sequence evidence</summary>',
        info(model.SOURCE), info(model.CAVEAT), info(model.PR2_CONTACT_EVIDENCE),
        f'<p><code>/5Phos/{model.V14_PR2}</code> is the separately printed V14 '
        'PR2 order. The 5′ modification is unassigned for the Rev L stock.</p>',
        f'<p>The authors’ SSP recognition motif is <code>{model.SSP_MOTIF}</code>.</p>',
        '<seq>', *oligo_rows(model.oligos()), '</seq>',
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
