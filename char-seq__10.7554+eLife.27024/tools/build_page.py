#!/usr/bin/env python3
"""Build the endogenous fly ChAR-seq library page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "char-seq.html"
METRICS = "https://cdn.elifesciences.org/articles/27024/elife-27024-supp1-v2.xlsx"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["submitted_library"]
    unpaired = tuple(part.name + "'" for part in plan.library if part.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(plan.library, label="one compatible contact library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<p>The defining fly contact libraries used single-end sequencing on MiSeq and NextSeq. '
        'The diagram shows one compatible read orientation. The 2018 bridge carries no UMI. '
        f'The separate RNase control used paired 75-base reads in <a href="{METRICS}">'
        'Supplementary file 1</a>.</p>',
        '<h2>From an attached RNA fragment to a sequenced contact</h2>',
        '<p>The opened bridge joins one chromatin-associated RNA to nearby genomic DNA. '
        'After second-strand synthesis and crosslink reversal, the original lower bridge strand '
        'still carries the affinity tag. Shearing and selection recover the tagged junction. '
        'Library finishing retains the junction with its RNA-derived and genomic flanks.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contact_duplex", "fragmented_contact"),
            ("captured_contacts", "reversed_dna"),
            ("opened_library", "captured_contacts"),
            ("pcr1", "washed_opened_library"),
            ("polished_eluate", "pcr2_mix"),
        )),
        '<details><summary>2018 bridge strands and the later UMI-bearing design</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details>',
        '<details><summary>Compatible Read 1 landing and kit limits</summary>',
        PrimerBindingSection("submitted_library", "Read 1 primer landing",
                             "Compatible Illumina sites", show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
