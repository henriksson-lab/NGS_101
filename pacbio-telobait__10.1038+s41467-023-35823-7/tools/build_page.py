#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import telobait as M
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "pacbio-telobait.html"
TITLE = "PacBio telobait HiFi sequencing"
CITATION = ('Tham et al. 2023, <a href="https://doi.org/10.1038/s41467-023-35823-7">'
            'doi:10.1038/s41467-023-35823-7</a>.')
CAVEAT = ("The Express 2.0 handoff follows PacBio guide 101-853-100 v05 as a reference. "
          "It digests single-stranded overhangs before damage repair and dA-tailing. "
          "Tham et al. names the kit without identifying the guide revision or specifying "
          "the fate of the EcoRI overhang in its libraries.")


def render():
    graph = M.protocol_graph()
    molecule = M.SMRTBELL
    plan = graph.sequencing["library"]
    if plan.library.top() != molecule.pass_sequence:
        raise ValueError("the representative SMRTbell must match the modeled sequencing pass")
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_pacbio-telobait.html">Research notes</a></p>',
        info(CITATION),
        '<p>Telobaits enrich native human chromosome ends for sequencing.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "HiFi consensus covering subtelomeric DNA, telomeric repeats and the "
                         "telobait marker with an 8-base sample barcode",
                         "extract_then_include"),
        ], "Repeated polymerase passes generate one consensus for the insert. " + plan.limitation),
        panel(M.dumbbell_rows(molecule), cls="long",
              caption="Representative circular template with retained F01 tag and symbolic hairpins."),
        AnnotationSlot.SEQUENCING,
        '<h2>How the native chromosome end gets a sequenceable tag</h2>',
        '<p>Telobait ligation adds the barcode and a biotin handle. EcoRI releases '
        'the tagged telomere from the beads for SMRTbell preparation. The published '
        'Results and Methods disagree on when the gap is filled. The diagram follows '
        'the Methods and shows gap filling after bead capture.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged_telomeres", "genomic_dna"),
            ("gap_filled", "tagged_telomeres"),
            ("released", "gap_filled"),
            ("tailed", "damage_repaired"),
            ("library", "tailed"),
        )),
        '<details><summary>Capture-order evidence and historical SMRTbell preparation</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{CAVEAT} <a href="{M.KIT_GUIDE}">PacBio Express 2.0 guide v05</a>.</div>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
