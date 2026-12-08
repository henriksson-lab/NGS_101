#!/usr/bin/env python3
"""Build native GRID-seq library workflow and single-read interpretation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import grid_seq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "grid-seq.html"


def render(protocol=M) -> str:
    graph = protocol.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(protocol.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>A single 100-base Read 1 traverses the linker and both tags. Either '
        'tag can be read first. Software uses the linker’s orientation to assign '
        'one tag to RNA and the other to genomic DNA, then maps the two tags as '
        'a contact. The linker’s three random bases support duplicate filtering. '
        'The PCR primer’s five-base library barcode is a separate physical '
        'identifier. Index-read acquisition remains open.</p>',
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=protocol.FINAL_CAPTION),
        '<h2>From the RNA–DNA contact to the selected tag pair</h2>',
        '<p>The bivalent bridge captures RNA, primes its copy, and joins a nearby '
        'AluI-cut genomic end. Streptavidin retains bridge-bearing molecules. The '
        'released cDNA-containing strand is copied into a duplex, and MmeI cuts '
        'on both sides of the bridge. Gel selection retains the 85 bp band '
        'with both tags. After Y-adapter ligation, primer #1 adds the multiplex '
        'barcode during PCR. Final gel recovery supplies the sequenced library.</p>',
        info('The 2019 detailed protocol prints linker L1 with one fewer C than '
             'the 2017 paper. The displayed 2017 oligo pairs fully with the L2 strand '
             'printed in both sources. The length of the synthesized 2019 oligo remains open.'),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("rna_copied", "pnk_contact"),
            ("contact_chimera", "washed_nuclei"),
            ("released_ssdna", "extracted_dna"),
            ("tag_pair", "recovered_ssdna"),
            ("y_sealed", "dephosphorylated_tags"),
            ("opposite_pcr_copy", "first_pcr_copy"),
            ("library", "indexed_pcr_template"),
        )),
        '<details><summary>Read table, primer placement and linker source evidence</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        sp.section(plan.library, plan.primers, intro=protocol.SEQUENCING_INTRO,
                   required_roles=plan.required_roles, show_read_content=False),
        info(protocol.SEQUENCING_UNAVAILABLE), info(protocol.CAVEAT), '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
