#!/usr/bin/env python3
"""Build the diagram-centric sci-RNA-seq3 chemistry page."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import sci_rna_seq3 as S
import seqprimers as sp
from chemdraw import oligo,protocol_graph_panels
from page import head,info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=HERE.parent/"sci-rna-seq3.html"


def oligos()->str:
    rows=[oligo("5'-phosphorylated RT primer",S.rt_primer(),mods="/5Phos/"),
          oligo("Barcoded dU hairpin adaptor",S.hairpin_oligo()),
          oligo("Indexed P5 PCR primer",S.p5_primer()),oligo("Indexed P7 PCR primer",S.p7_primer())]
    return "<h2>Key oligos</h2>\n<seq>\n"+"\n".join(rows)+"\n</seq>"


def construction(graph)->str:
    return ('<h2>Library construction</h2>\n'
        + protocol_graph_panels(graph, cls="long", collapse_precursors=True)
        + '<details><summary>Hairpin topology</summary>'
        + S.HAIRPIN_TOPOLOGY.folded_panel(
        "The published adaptor folded base by base. Its ten-base ligation barcode and "
        "reverse complement form the stem; dU plus the Read 1 handle form the loop. "
        "The six-base 5′ overhang remains outside the stem and splints ligation to the "
        "RT-primer end.")
        + '</details>')


def sequencing(plan) -> str:
    return (
        info("Read 1 contains the ligation barcode, UMI and RT barcode. Read 2 contains "
             "transcript sequence, and the two index reads identify the PCR well. The cycle "
             "counts describe raw acquisition. Read 2 is adapter-trimmed before alignment.")
        + sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                                plan.read_uses, plan.acquired_roles)
        + info("The published adaptor set mixes 9- and 10-base ligation barcodes. A "
               "9-base member shifts the following fields one cycle earlier.")
        + info('The <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119945">GEO cell annotation</a> '
               'records each observed PCR-group label with its ligation and RT barcodes. '
               'The exact P5/P7 primer pair for each numeric PCR-group label is unverified.'))


def main()->None:
    graph = S.protocol_graph()
    plan = graph.sequencing["novaseq_library"]
    page="\n".join([head("sci-RNA-seq3 library chemistry"),'<div class="wrap" data-protocol-complete="true">','<h1>sci-RNA-seq3 &mdash; three-level combinatorial indexing of nuclei</h1>',info('Defining source: <a href="https://doi.org/10.1038/s41586-019-0969-x">Cao et al., <i>Nature</i> (2019)</a>. The paper\'s Supplementary Table S11 and the <a href="https://github.com/JunyueC/sci-RNA-seq3_pipeline">author primer plate workbook</a> list the RT, ligation and PCR oligos; the author repository also maps RT barcodes to embryos. INFERRED — the selected N7 end uses canonical Tn5 transfer geometry. Exact distal TDE1 assembly and second-strand extent near the hairpin remain unassigned.'),render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Sequencing readout</h2>', sequencing(plan), construction(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Oligo orders and sequencing-primer placement</summary>',
        oligos(),
        sp.section(plan.library, plan.primers, heading="Sequencing primers",
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False),
        '</details>', '</div>'])
    OUT.write_text(page,encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__=="__main__": main()
