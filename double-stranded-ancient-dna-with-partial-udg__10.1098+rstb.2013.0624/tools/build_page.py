#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import partial_udg as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = H.parent / "partial-udg-ds-adna.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["miseq_library"]
    library = plan.library
    reads = (
        sp.read_spec("Read 1", "75 or 150", "Seven-base P5-side extract barcode, then ancient DNA",
                     "extract_then_include"),
        sp.read_spec("Index 1 (i7)", "not reported", "Seven-base P7-side experiment index", "demultiplex"),
        sp.read_spec("Index 2 (i5)", "not reported", "Seven-base P5-side experiment index", "demultiplex"),
        sp.read_spec("Read 2", "75 or 150", "Seven-base P7-side extract barcode, then ancient DNA",
                     "extract_then_include"),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The partial-UDG route preserves a terminal damage signal in ancient human DNA.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(reads, "MiSeq v2 and v3 runs report paired 75- or 150-base "
                           "insert reads and both index reads. The outer indexes distinguish "
                           "experiments. The inline barcode pair identifies the extract."),
        panel(duplex_rows(library, label="library"),
              caption="Inferred full duplex with one representative source-printed extract-barcode pair"),
        '<p>Overlap merging and inline barcode checks are downstream. The paper does not report '
        'the index-read cycle counts or the index pair used for each library.</p>',
        '<h2>How damage-retaining fragments acquire both kinds of identifiers</h2>',
        '<p>Partial USER preferentially removes internal uracils. UDG inhibition and end repair '
        'precede attachment of the two extract-barcode adapters. Fill-in and PreHyb PCR retain '
        'the shorter adapter form. Indexing PCR completes the library ends.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("treated", "ancient_dna"),
            ("repaired", "inhibited"),
            ("filled", "repaired"),
            ("prehyb", "fill_inactivated"),
            ("indexed_products", "index_template"),
        )),
        '<details><summary>Adapter evidence and computed primer placement</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
