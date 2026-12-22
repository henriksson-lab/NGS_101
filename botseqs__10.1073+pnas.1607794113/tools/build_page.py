#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "botseqs.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["botseqs_submitted"]
    reference = graph.sequencing["wgs_library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>BotSeqS uses the endpoints of sheared human genomic fragments as their '
        'molecular identifiers.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                         "Genomic sequence from one fragment end", plan.read_uses["Read 1"]),
            sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                         "Genomic sequence from the opposite fragment end", plan.read_uses["Read 2"]),
        ], "HiSeq 2500 rapid mode. The reported mutation-prevalence calculation "
           "uses 88 bases after excluding seven leading and five trailing bases. "
           "The paper does not state whether the adapter's i7 index was read."),
        panel(M.final_rows(), cls="long",
              caption="Inferred standard TruSeq adapters of the named PCR-Free kit. The acquired mates approach "
                      "the original fragment from opposite ends. The paper does not report which index each library carried."),
        '<h2>How native fragment ends identify both strand families</h2>',
        '<p>Shearing creates the genomic endpoints. After Y-adapter ligation, '
        'dilution restricts the molecules entering PCR. PCR generates descendants '
        'that can be grouped by mapped endpoint pairs. The orientation of each '
        'read pair distinguishes the two original strands.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tailed_fragments", "size_selected"),
            ("adapted_pool", "tailed_fragments"),
            ("bottleneck", "botseqs_aliquot"),
            ("amplified_library", "bottleneck"),
        )),
        '<details><summary>Matched WGS reference readout</summary>',
        sp.read_spec_table([
            sp.read_spec("Read 1", reference.read_lengths["Read 1"],
                         "Genomic sequence from one fragment end", "include"),
            sp.read_spec("Read 2", reference.read_lengths["Read 2"],
                         "Genomic sequence from the opposite fragment end", "include"),
        ], reference.limitation),
        '<p>Matched WGS uses an aliquot from the ligated stock before BotSeqS dilution. '
        'Its molecular route appears under Full preparation and material outcomes.</p>',
        '</details>',
        '<details><summary>Oligo orders, sequencing contacts and kit scope</summary>',
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
