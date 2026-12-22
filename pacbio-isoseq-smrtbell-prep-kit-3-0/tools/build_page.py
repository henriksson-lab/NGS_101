#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import isoseq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from dumbbell import dumbbell_rows
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "pacbio-isoseq.html"


def render(model) -> str:
    graph = model.protocol_graph()
    plan = graph.sequencing["sequencing_ready_library"]
    template = graph.materials["sequencing_ready_library"].chemical_state
    if plan.library.top().upper() != template.pass_sequence.upper():
        raise ValueError("the displayed Iso-Seq circle differs from the sequencing circuit")
    return assemble_page(graph, (
        head(model.TITLE), '<div class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        f'<h1>{model.TITLE}</h1>', info(model.SOURCE),
        '<p>The monomer workflow converts native polyadenylated transcripts to '
        'sample-barcoded cDNA in circular SMRTbell templates.</p>',
        f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
        '<h2>How native transcripts become circular sequencing templates</h2>',
        '<p>Reverse transcription and template switching make cDNA with two terminal '
        'handles. PCR incorporates the sample barcode. The first bead cleanup can '
        'favor longer cDNA. A separate cleanup supplies the input to end repair and A-tailing, which '
        'prepare the cDNA for hairpin ligation. Nuclease treatment and bead cleanup '
        'remove unligated cDNA and excess adapters, enriching the closed templates. '
        f'<a href="{model.AMPLICON_TRAINING}#page=29">PacBio amplicon overview, pp. 29–30</a></p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("full", "annealed_rna"),
            ("amplified", "full_clean"),
            ("amplified_clean", "amplified"),
            ("spk3_input", "amplified_clean"),
            ("tailed", "spk3_input"),
            ("closed", "tailed"),
            ("digested", "closed_clean"),
            ("library", "digested"),
            ("polymerase_bound_library", "library"),
            ("sequencing_ready_library", "polymerase_bound_library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(dumbbell_rows(template), cls="long",
              caption="Representative bc01 monomer with two matching hairpins"),
        f'<p>The selected Revio SPRQ route uses Standard primer {model.STANDARD_PRIMER_STOCK} '
        'at a loop. The two hairpins close the cDNA into one molecule. The inferred '
        'dA/dT base pair is shown at each closure. The complete seam sequences, '
        'primer footprint and first copied base remain unresolved. ' +
        model.STANDARD_LIBRARY_SOURCE + '</p>',
        '<p>The June 2025 and May 2026 Iso-Seq checklists name Standard primer in §7.1 '
        'and Kinnex primer in Appendix A1. The selected current monomer procedure '
        'names Standard in its procedure and appendix. '
        f'<a href="{model.LEGACY_MONOMER_GUIDE}">June 2025 checklist</a> · '
        f'<a href="{model.MAY_2026_MONOMER_GUIDE}#page=19">May 2026 checklist</a></p>',
        '<p>The 26 µL loading dilution contains the Iso-Seq library and a separate '
        'sequencing control. A 23 µL portion goes onto the SPRQ plate. The diagram '
        'shows the retained Iso-Seq cDNA molecule.</p>',
        sp.read_spec_table(model.READ_SPECS, "Repeated passes through both strands of the "
                           "same cDNA give a HiFi consensus. The inline cDNA barcode identifies the sample."),
        '<p>The instrument traverses the hairpins during the full polymerase read. The Revio '
        'HiFi output reports the cDNA insert consensus. The later Iso-Seq analysis uses '
        'the barcoded cDNA PCR primer to assign the sample and clips both cDNA PCR primer '
        'sequences. Transcript refinement subsequently removes the poly(A) tail. '
        '<a href="https://pacbiofileformats.readthedocs.io/en/13.1/Primer.html#bam-everywhere">'
        'PacBio file format specification</a> · '
        '<a href="https://isoseq.how/clustering/cli-workflow.html#step-2---primer-removal-and-demultiplexing">'
        'PacBio Iso-Seq analysis</a></p>',
        '</section>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Barcoded cDNA intermediate</summary>',
        HandoffSection(), '</details>',
        '<details><summary>Oligo orders, full sequencing circuit and revision evidence</summary>',
        AnnotationSlot.SEQUENCING, f'<div class="caveat">{model.CAVEAT}</div>',
        info(plan.limitation),
        f'<p><a href="{model.SPRQ_TRAINING}#page=35">PacBio Revio SPRQ loading workflow</a> '
        'shows the separate sequencing control in the calculated plate mix.</p>',
        '<seq>', *oligo_rows(model.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
