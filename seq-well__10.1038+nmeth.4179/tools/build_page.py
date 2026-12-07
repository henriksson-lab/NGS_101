#!/usr/bin/env python3
"""Build the diagram-centric Seq-Well chemistry page."""
from __future__ import annotations
import html,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE.parents[1]/"lib"))
import seq_well as S
import seqprimers as sp
from chemdraw import Segment,oligo,protocol_graph_panels
from page import head,info,table
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=HERE.parent/"seq-well.html"


def sg(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,**kw)


def oligos()->str:
    rows=[oligo("Barcoded bead oligo",S.bead_primer(),five="5'-Bead-Linker-"),
          oligo("Template-switching oligo",S.tso(),three="-3' (terminal rGrGrG)"),
          oligo("SMART PCR primer",[sg("SMART handle",S.SMART_PCR,"tso")]),
          oligo("P5-SMART selective PCR primer",S.p5_hybrid(),three="-3' (two terminal phosphorothioates)"),
          oligo("Custom Read 1 primer",[sg("spacer + handle + AC",S.CUSTOM_R1,"r1")])]
    note=info('Source difference &mdash; P5-SMART modifications: Supplementary Table 1 prints the primer ending <code>&hellip;CAGAGT*A*C</code>, with phosphorothioate bonds before the last two bases. The Protocol Exchange protocol (doi:10.1038/protex.2017.006a) gives the same bases. Its protocols.io import (Version 1, reagent list) prints no <code>*</code>, and the Exchange&rsquo;s own export prints the end as <code>&hellip;CAGAGT**A**C</code> in a reagent list that shows raw formatting marks throughout. The page follows Supplementary Table 1. The Exchange copies are taken to have lost the marks in formatting, which is not confirmed.')
    return "<h2>Key oligos</h2>\n<seq>\n"+"\n".join(rows)+"\n</seq>\n"+note


def construction(graph)->str:
    return ('<h2>Library construction</h2>\n' + protocol_graph_panels(graph, cls="long")
            + render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW))


def sequencing(graph)->str:
    plan = graph.sequencing["nextseq_library"]
    lib = plan.library
    rows=[]
    for p,h in S.primer_landings(lib): rows.append((html.escape(p.role),html.escape(p.name),html.escape(", ".join(h.covers)),f"<code>{html.escape(h.reads)}</code>&hellip;"))
    return f'''<h2>Sequencing</h2>
{info('The Master Protocol gives this layout for multiplexed MiSeq or NextSeq sequencing. Read 1 uses the custom primer. Its length can vary with the bead lot.')}
{sp.diagram(lib,plan.primers)}
{table(("Read","Primer","Primer site","First bases"),rows)}
<h3>Read 1 layout</h3>{table(("Cycles","Content"),S.read1_layout(lib),scroll=False)}
{sp.read_content_table(lib, plan.primers, plan.read_lengths,
    read_uses=plan.read_uses, acquired_roles=plan.acquired_roles,
    read_length_basis=plan.read_length_basis)}
'''


def main()->None:
    graph = S.protocol_graph()
    page="\n".join([head("Seq-Well library chemistry"),'<div class="wrap" data-protocol-complete="true">','<h1>Seq-Well &mdash; barcoded-bead RNA capture in sealed microwells</h1>',info('Defining source: <a href="https://doi.org/10.1038/nmeth.4179">Gierahn et al., <i>Nature Methods</i> (2017)</a>. The inferred panels show one productive template switch and how the SMART primers copy its bead-bound product. The exact untemplated C count and efficiency remain open.'),oligos(),construction(graph),sequencing(graph),'</div>'])
    OUT.write_text(page,encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__=="__main__": main()
