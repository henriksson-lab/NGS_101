#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tgirt_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "tgirt-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The original human-plasma method makes a paired-end cDNA library from native RNA.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              caption="Original single-index duplex. The R1R side reads into the RNA-derived "
                      "insert from the copied RNA 5′ end. The R2R side enters from its 3′ end."),
        '<h2>How native plasma RNA acquires the two read ends</h2>',
        '<p>The starter DNA base pairs to the target RNA 3′ end and becomes the first cDNA '
        'base. Template switching and extension install the Read 2 side. After RNA '
        'hydrolysis, R1R ligates to the cDNA’s open 3′ end. PCR adds the outer arms '
        'and the single sample-index region.</p>',
        '<p>The ordered R1R oligo carries a 5′ phosphate, whereas the ligation Methods '
        'require the adenylated form. Its activation remains open.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("extended_dna", "prepared_target"),
            ("alkaline_cdna", "extended_dna"),
            ("two_adapter_cdna", "completed_cdna"),
            ("amplified", "cleaned_ligation"),
        )),
        '<details><summary>Oligo orders, activation evidence and variant scope</summary>',
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()),
        '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
