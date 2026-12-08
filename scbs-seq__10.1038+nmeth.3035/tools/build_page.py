#!/usr/bin/env python3
"""Generate scbs-seq.html -- the scBS-seq chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import illumina as il
import scbs as S
import seqprimers as sp
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, annotation_rows,
                      complement_segments, oligo, panel, protocol_graph_panels, strand_row,
                      workflow_panel)
from page import head

OUT = HERE.parent / "scbs-seq.html"


def seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


def preamble() -> str:
    return """<div class="wrap">
<h1>scBS-seq &mdash; post-bisulfite random priming</h1>
<p><info>Protocol: <a href="https://doi.org/10.1038/nmeth.3035">Smallwood et al.,
<i>Nature Methods</i> (2014)</a>. Bisulfite conversion comes first; two random-primer
handles are then added without ligation.</info></p>
<p class="research-notes"><a href="01_scbs-seq.html">Research notes</a></p>
"""


def source_scope() -> str:
    return """<p><info>The indexed arm is the eight-base iPCRTag design cited by the paper and printed
in Quail et al. 2012 Supplementary Table&nbsp;1. This is the historical single-index paired-end layout.</info></p>
<p><info>The diagram models Smallwood's 2014 N9 primers and streptavidin capture.
Clark et al. 2017, <i>Nature Protocols</i>, Development of the protocol and Table&nbsp;2,
describes a later N6/SPRI optimization; its 48-index table does not assign an index
member to each 2014 cell. Smallwood's linked GEO GSE56879 sample metadata repeats a
generic iPCRTag recipe but also omits that assignment. The index bases are therefore
shown as a variable family member.</info></p>
<p><info>Quail's ordering table marks a terminal phosphorothioate linkage (`C*T`) on
PE1.0 and the indexed iPCRTag primers. Smallwood's own PE1.0 listing omits that
modification, so the plain bases below follow the defining article.</info></p>
"""

def oligos() -> str:
    pe1 = [seg("P5", il.P5, "p5"),
           seg("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1")]
    rows = [
        oligo("oligo1", S.oligo1_segments(), mods="[Btn]"),
        oligo("oligo2", S.oligo2_segments()),
        oligo("PE1.0 forward PCR primer", pe1),
        oligo("indexed iPCRTag reverse primer", S.ipcrtag_primer_segments()),
    ]
    return f"""<h2>Oligos</h2><seq>{''.join(rows)}</seq>"""


def step_bisulfite() -> str:
    con = Construct([seg("converted genomic DNA", "XXXXXXXXXX...XXXXXXXXXX",
                         placeholder=True)], name="converted DNA")
    return f"""<h3>(1) Bisulfite-convert the single-cell genome</h3>
<p><info>Conversion changes unmethylated C to U and fragments the genome. Adapter
addition happens afterwards, avoiding loss of pre-ligated molecules.</info></p>
{panel([strand_row(con)], caption="Single-stranded, fragmented bisulfite-converted DNA.")}"""


def step_oligo1() -> str:
    product = Construct([*S.oligo1_segments(),
                         seg("copied insert", "XXXXXXXXXX...XXXXXXXXXX", placeholder=True)],
                        name="oligo1 product")
    return f"""<h3>(2) Five rounds of oligo1 priming</h3>
<p><info>The random 3' N9 anneals across converted DNA; Klenow exo&minus; extends it.
Denaturation and fresh primer repeat this four more times.</info></p>
{panel([strand_row(product), *annotation_rows(product)],
       caption="One displaced, biotin-tagged oligo1 product, 5' to 3'.")}"""


def step_oligo2() -> str:
    top = [seg("oligo1 handle", S.OLIGO1_HANDLE, "r1"),
           seg("oligo1 N9", "N" * S.RANDOM_NT, placeholder=True),
           seg("insert", "XXXXXXXXXX...X", placeholder=True),
           seg("oligo2 site", "X" * S.RANDOM_NT, placeholder=True)]
    bottom = [seg("oligo2 handle", S.OLIGO2_HANDLE, "r2"),
              seg("oligo2 N9", "N" * S.RANDOM_NT, placeholder=True),
              *complement_segments(top[:-1])]
    sc = Scene()
    sc.strand("captured product", top, label="biotin product", mod5="[Btn]")
    sc.anneal("oligo2 product", bottom, to="captured product",
              pair=("oligo1 handle'", "oligo1 handle"), label="new strand")
    sc.mark("oligo2 product", "oligo2 handle", "second PCR handle")
    drawing = panel(sc.rows(), caption="Duplex after oligo2 extension. N9 sequences are "
                    "random-primer sequence, not molecular identifiers.")
    return f"""<h3>(3) Capture, wash, then one round of oligo2 priming</h3>
<p><info>Streptavidin beads retain the oligo1 products. Oligo2 primes on-bead and
extends through the captured strand, putting a different handle on the other end.</info></p>
{drawing}"""


def final_library(lib) -> str:
    sc = Scene.duplex(list(lib))
    drawing = panel([*sc.rows(), *annotation_rows(lib)],
                    caption="Final single-index paired-end library using the historical "
                    "eight-base iPCRTag arm.")
    return drawing


def sequencing(graph) -> str:
    from protocol_views import PrimerBindingSection

    endpoint, = graph.sequencing
    primer_table = PrimerBindingSection(
        endpoint, "Primer binding", "Primer binding",
        show_read_content=False, intro_html="The dedicated Quail iPCRTag primer has one eight-base i7 index footprint. "
                   "The library has no i5 index.",
    ).render(graph)
    return (
        '<details><summary>Mate assignments, primer placement and read processing</summary>'
        + sp.read_spec_table((
            sp.read_spec("Read 1", 100, "One end of the converted genomic fragment", "include"),
            sp.read_spec("Index 1 (i7)", None, "Eight-base iPCRTag identifies the cell", "demultiplex"),
            sp.read_spec("Read 2", 100, "Opposite converted fragment end", "include"),
        ))
        + primer_table
        + '<p>The analysis clips the first nine bases and adapter contamination from both '
          'mates. For mouse samples it screens against human GRCh37 in paired-end mode '
          'before aligning the residual reads individually to mouse NCBI37.</p>'
        + '</details>'
    )


def retained_route(graph):
    states = graph.materials
    outgoing = states["converted_dna"]
    workflow = Workflow(MolecularState(outgoing.label, tuple(outgoing.state.rows())),
                        track_graph=False)
    for key, action, note in (
        ("oligo1_products", "Copy converted DNA with the biotinylated N9 primer",
         "Five priming rounds produce displaced copies carrying the first handle."),
        ("captured_products", "Select the biotinylated copies",
         "Streptavidin capture retains copies carrying the first primer."),
        ("dual_handle_products", "Copy a captured strand with the second N9 primer",
         "The second copy installs the opposite handle."),
    ):
        material = states[key]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    workflow.react("Anneal PE1.0 at the checked first contact",
                   graph.steps["indexed_pcr"].geometry.rows(),
                   name="One verified contact in the selected lineage",
                   note="The iPCRTag primer binds a subsequent copy.")
    workflow.react("Add the flow-cell ends and cell index",
                   Scene.duplex(list(states["amplified_library"].state)).rows(),
                   name="Indexed product ready for cleanup and pooling")
    return workflow_panel(workflow, cls="long")


def main() -> None:
    graph = S.protocol_graph()
    first_copy, second_copy = S.initial_pcr_copies()
    plan = graph.sequencing["sequencing_pool"]
    html = "\n".join((
        head("scBS-seq library chemistry"), preamble(),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 enter opposite ends of each library fragment. Both '
        'mates were 100 bases in the main cohort and 150 in two deeply sequenced '
        'MII libraries. The library is non-directional with respect to the original '
        'genome. In the mapped original-strand orientation, unmodified C reports '
        'T and protected 5mC or 5hmC reports C. The eight-base i7 identifies the '
        'cell, with exact acquisition cycles unresolved.</p>',
        '<p>Analysis clips the first nine bases of both mates. Those random '
        'priming tracts precede the informative DNA sequence.</p>',
        final_library(plan.library),
        '<h2>From the converted genome to the indexed 2014 library</h2>',
        '<p>Bisulfite conversion precedes handle addition. A biotinylated N9 '
        'primer copies the converted strand. After capture, the second N9 '
        'primer supplies the opposite handle, and PE1.0 and iPCRTag complete '
        'the library.</p>',
        retained_route(graph),
        sequencing(graph),
        '<details><summary>Full conversion, cleanup and library pooling</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<details><summary>Historical iPCRTag evidence, source variants and molecular references</summary>',
        source_scope(), oligos(),
        panel(first_copy.rows(), caption="PE1.0 binds the copied oligo1 handle."),
        panel(second_copy.rows(), caption="The example iPCRTag binds the copied oligo2 handle."),
        step_bisulfite(), step_oligo1(), step_oligo2(), '</details></div>',
    ))
    html = html.replace('<div class="wrap">',
                        '<div class="wrap" data-protocol-complete="true">', 1)
    OUT.write_text(html, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
