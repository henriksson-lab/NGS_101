#!/usr/bin/env python3
"""Build a sequencing-first view of original scNOMe-seq."""
from pathlib import Path

from page_parts import oligos
import nomecool as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = Path(__file__).resolve().parents[1] / "scnome-seq.html"


def protocol_graph():
    return M.protocol_graph(M.SCNOME)


def render() -> str:
    graph = protocol_graph()
    plan = graph.sequencing["sequencing_pool"]
    library = plan.library
    return assemble_page(graph, (
        head("scNOMe-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scNOMe-seq &mdash; accessibility and methylation in single nuclei</h1>',
        info('Defining source: <a href="https://doi.org/10.7554/eLife.23203">'
             'Pott, <i>eLife</i> (2017)</a>.'),
        '<p><a href="01_scnome-seq-sccool-seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        panel(duplex_rows(library, label="GM_3 library"), cls="long",
              caption="GM_3 library with the published INDEX16 primer. Inferred inner junctions remain open."),
        '<p>Both 100-base HiSeq 4000 mates report converted genomic DNA. INDEX16 '
        'identifies the GM_3 well with a six-base sequence. The source leaves '
        'instrument index cycles open. Read processing trims six bases from '
        'both ends for GM12878.</p>',
        '<p>Read C at unambiguous GpC sites reports methylation deposited at accessible '
        'chromatin. Read C at unambiguous CpG sites reports endogenous methylation. '
        'The analysis excludes GCG because the two contexts overlap.</p>',
        '<h2>From the accessible GpC mark to the indexed library</h2>',
        '<p>M.CviPI adds a methyl mark to accessible GpC sites. Bisulfite '
        'deaminates unprotected C to U. The Pico kit copies converted DNA and '
        'adds inner regions whose exact geometry remains open. Published '
        'forward_p5 and INDEX16 supply the outer ends.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("gpc_marked_dna", "genome"),
                        ("converted_dna", "lysed_nucleus"),
                        ("prepamp_first_products", "converted_recovered"),
                        ("pico_products", "prepamp_clean"),
                        ("library", "libraryamp_clean")),
        ),
        '<details><summary>Oligo orders, compatible primer sites and read processing</summary>',
        oligos(M.SCNOME),
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '<p>The analysis aligns mates separately to hg38 in non-directional '
        'mode, retains trimmed reads longer than 20 bases, and removes '
        'duplicates after alignment.</p></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
