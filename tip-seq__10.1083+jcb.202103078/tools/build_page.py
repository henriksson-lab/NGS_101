#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "tip-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The single-cell sciTIP library reports native mammalian protein–chromatin '
        'binding sites through genomic sequence near antibody-targeted insertions.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(M.SEQUENCING_INTRO),
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        '<p>The modeled Index 2 follows the Methods’ r5-first direction. Table S1 prints '
        'a primer that would place i5 first. The model places the eight-base i5 at cycles '
        '22–29 after the spacer, while the Methods print 21–29.</p>',
        '<h2>How native chromatin acquires its two well identifiers</h2>',
        '<p>Promoter tagging adds r5 to DNA near the antibody-bound target. '
        'Transcription amplifies the adjacent genomic interval, which is copied back into DNA. '
        'The second tagmentation supplies the opposite sequencing end, and PCR adds i5 and i7.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("promoter_tagged", "target_chromatin"),
            ("t7_rna", "recovered_promoter_dna"),
            ("first_cdna", "recovered_t7_rna"),
            ("meb_tagged_cdna", "clean_cdna"),
            ("indexed_product", "meb_cleaned"),
        )),
        '<details><summary>Oligo orders, Index 2 discrepancy and primer placement</summary>',
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
