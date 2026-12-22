#!/usr/bin/env python3
"""Build the original Micro-C protocol schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import micro_c as M
import seqprimers as sp
from chemdraw import duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "micro-c.html"


def render():
    graph = M.protocol_graph()
    (terminal, plan), = graph.sequencing.items()
    lib = graph.materials[terminal].state
    content = {"Read 1": "one nucleosome-derived genomic end",
               "Read 2": "the other nucleosome-derived genomic end"}
    unpaired = tuple(part.name + "'" for part in lib if part.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        '<p class="research-notes"><a href="01_micro-c.html">Research notes</a></p>',
        info(f'{M.SOURCE} {M.SUPPLEMENT}.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The analysis maps 50 bases from each mate independently. Read 1 '
        'and Read 2 come from opposite ends of the selected yeast library '
        'insert. Together the mapped ends '
        'identify a candidate nucleosome contact. The study also assigns '
        'fragment pairs to annotated nucleosomes for some contact maps.</p>',
        panel(duplex_rows(lib, label="one yeast contact library", unpaired=unpaired),
              cls="long", caption="INFERRED — PE primer-derived ends, inline barcodes and adapter dT on one yeast contact library. "
                                  "Example junction bases represent variable nucleosomal ends."),
        f'<p>INFERRED — the adapter is drawn as the Illumina PE adapter with the reported '
        f'{M.BARCODE_LENGTH}-base inline barcode and a dT between its arms and the insert, '
        'so each mate reads the barcode, then T, then the contact. Deposited PE-50 mates '
        '(SRR1980064) start with T after a removed three-base barcode. The barcode '
        'sequences are not printed.</p>',
        '<h2>From two nucleosomal ends to one contact library</h2>',
        '<p>MNase releases nucleosome-protected fragments. End processing restores '
        '5′ phosphates and fill-in adds biotin. Ligation moves the labelled ends '
        'inside the joined duplex. Exonuclease III removes exposed terminal labels, '
        'and gel selection retains 250–350 bp DNA. After adapter ligation, '
        'streptavidin retains molecules with internal labels for bead-bound library PCR.</p>',
        protocol_graph_panels(graph, cls="long",
                              collapse_precursors=True, first_view=(
            ("mononucleosomes", "crosslinked_chromatin"),
            ("protected_contacts", "resected_ends"),
            ("selected_contacts", "rnase_treated_contacts"),
            ("amplified_library", "recovered_selected_contacts"),
        )),
        '<details><summary>Read table, reference primer orders and inline barcode</summary>',
        sp.read_spec_table([
            sp.ReadContent(role, str(plan.read_lengths.get(role, "not fixed")),
                           content[role], plan.read_uses[role])
            for role in plan.acquired_roles],
            "The supplemental yeast protocol specifies PE-50. The analysis extracted and "
            "mapped 50 bases from each mate independently."),
        info(f'INFERRED — the primer orders match the names in Supplemental Experimental '
             f'Procedures §6E to <a href="{M.PRIMER_GUIDE}">Illumina Adapter Sequences v22</a>. '
             'The adapter arms are the Illumina PE Adapters from the same document; the barcode '
             'placement is inferred from primer pairing and deposited reads.'),
        '<seq>',
        oligo("PE PCR Primer 1.0", graph.materials["pcr_forward"].state.segments),
        oligo("PE PCR Primer 2.0", graph.materials["pcr_reverse"].state.segments),
        oligo("Barcoded PE adapter A (inferred)", M.adapter_a()),
        oligo("Barcoded PE adapter B (inferred, 5′ phosphate)", M.adapter_b()),
        '</seq></details>',
        '<details><summary>Upstream yeast fixation and quench</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '</div>'
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
