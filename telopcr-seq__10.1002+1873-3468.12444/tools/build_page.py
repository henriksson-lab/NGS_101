#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import telopcr as M
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "telopcr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["submitted_library"]
    if plan.library.top() != M.SMRTBELL.pass_sequence:
        raise ValueError("the displayed telomere circle differs from the sequencing circuit")
    return assemble_page(graph, (
        head("TeloPCR-seq"),
        '<div class="wrap" data-protocol-complete="true"><h1>TeloPCR-seq</h1>',
        '<p class="research-notes"><a href="01_telopcr-seq.html">Research notes</a></p>',
        info('Bennett et al. (2016), <a href="https://doi.org/10.1002/1873-3468.12444">FEBS Letters</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "PacBio RS circular consensus of the fission yeast telomere amplicon",
                         "include"),
        ], "Repeated passes traverse the insert through the SMRTbell hairpins. "
           "The sequencing-primer bases and native hairpin junctions remain unassigned."),
        panel(M.dumbbell_rows(M.SMRTBELL),
              caption="Representative circular template with a telomere amplicon between two hairpins"),
        '<p>Read filtering kept consensus sequences with both PCR primer regions and '
        'at least one GGTTAC telomeric repeat core. The diagram shows one representative amplicon.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>How native telomeres become circular sequencing templates</h2>',
        '<p>A blocked anchor joins the native telomere 3′ end. Amplification with '
        'the anchor and a subtelomeric primer preserves the terminal repeat tract '
        'between those two ends. Hairpins close the amplicon for circular consensus sequencing.</p>',
        '<p>The period 250-bp checklist supports a conditional A/T junction. '
        'The exact Yale kit revision remains unresolved. The article’s Methods and Figure 1A '
        'name different concentrators for primer removal.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("anchored_end", "chromosome_end"),
            ("amplicon", "anchored_pcr_aliquot_1"),
            ("polished_amplicon", "purified"),
            ("tailed_amplicon", "recover_end_repair_eluate"),
            ("library", "recover_a_tailed_eluate"),
        )),
        '<details><summary>Oligo orders, filter discrepancy and conditional hairpin contacts</summary>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        '</div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
