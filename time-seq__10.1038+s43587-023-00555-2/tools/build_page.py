#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "time-seq.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    content = {
        "Read 1": "Bisulfite-converted target DNA",
        "Index 1 (i7)": "i7 PCR pool index",
        "Index 2 (i5)": "i5 PCR pool index, if used",
        "Read 2": "Five-base Tn5 barcode for the original sample",
    }
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>TIME-seq profiles methylation at targeted loci in mammalian genomic DNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec(role, plan.read_lengths[role], content[role], plan.read_uses[role])
            for role in sp.ROLES if role in plan.acquired_roles
        ], "The table gives the representative short dual-index run. Index 2 is optional. "
           "The published analysis excludes read-end bases from methylation calls "
           "to avoid counting methylated cytosines added during repair."),
        panel(duplex_rows(plan.library, label="library",
                          unpaired=tuple(part.name + "'" for part in plan.library
                                         if part.is_role_token())),
              cls="long", caption=M.FINAL_CAPTION),
        info(M.SEQUENCING_INTRO),
        sequencing_limitation(plan),
        '<h2>How the sample barcode and the pool indexes enter the library</h2>',
        '<p>Tagmentation marks each sample before pooling. Target capture retains selected '
        'loci for bisulfite conversion, and the final PCR adds the pool indexes.</p>',
        '<p>The published adaptor A blocker matches only adaptor A’s mosaic end. '
        'The intended sequence and blocking efficiency remain open.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("a_tagged", "sample_a"),
            ("repaired_pool", "pooled_clean"),
            ("captured_pool", "repaired_clean"),
            ("converted_pool", "captured_pool"),
            ("amplified_pool", "converted_pool"),
        )),
        '<details><summary>Oligo orders, sequencing primer contacts and source discrepancies</summary>',
        f'<div class="caveat">{M.CAVEAT}</div><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   show_read_content=False, read_length_basis=plan.read_length_basis),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
