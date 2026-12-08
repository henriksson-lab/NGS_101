#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chip_seq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "chip-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The original 1G analyzer acquired one 27-base genomic read '
        'from each ChIP-enriched fragment. It maps one end of the '
        'fragment. The historical unindexed arrangement is inferred.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        panel(duplex_rows(plan.library, label="representative 2007 single-read library"),
              cls="long", caption=M.FINAL_CAPTION),
        info(plan.limitation),
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        '<h2>From the immunoprecipitated fragment to the original library</h2>',
        '<p>Sonication creates genomic fragments. Immunoprecipitation selects '
        'the DNA associated with the antibody target. The study selected '
        'fragment sizes before adapter ligation, then amplified the library.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_chromatin", "fixed_chromatin"),
            ("size_selected", "recovered_dna"),
            ("end_repaired", "gel_recovery_eluate"),
            ("da_tailed", "recover_repaired_dna_retained"),
            ("adapter_ligated", "recover_tailed_dna_retained"),
            ("amplified_dna", "pcr_input_10"),
        )),
        '<details><summary>Historical primer contacts, guide and alternate PCR</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   show_read_content=False),
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
