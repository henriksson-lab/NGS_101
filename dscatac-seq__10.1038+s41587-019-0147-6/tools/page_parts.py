"""Sparse individual dscATAC-seq and dsciATAC-seq renderers."""
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import dscatac as D
import nextera as nx
import seqprimers as sp
from chemdraw import (Construct,Scene,Segment,annotation_rows,oligo,panel,
                      protocol_graph_panels,strand_row)
from page import head,info

def seg(n,t,g=None,**kw): return Segment(n,t,g,**kw)
def render_page(protocol, *, graph_factory=None):
    graph=graph_factory() if graph_factory else D.protocol_graph(protocol)
    sci=protocol=="dsciATAC-seq"
    notes=("01_dscatac-seq.html" if not sci else
           "../dscatac-seq__10.1038+s41587-019-0147-6/01_dscatac-seq.html")
    bead=oligo("published 3' portion of bead oligo",D.bead_published_segments())
    tn5=oligo(("barcoded Tn5 Read-1 adaptor" if sci else "Tn5 Read-1 adaptor"),D.tn5_r1(protocol))
    frag=D.filled_fragment(protocol); final=D.final_library(protocol)
    r1=[seg("BC1","N"*7,"cbc",placeholder=True),seg("phase","NN",placeholder=True),
        seg("constant 1",D.C1),seg("BC2","N"*7,"cbc",placeholder=True),seg("constant 2",D.C2),
        seg("BC3","N"*7,"cbc",placeholder=True),seg("s5",nx.S5,"s5")]
    if sci:r1.append(seg("Tn5 barcode","N"*6,"cbc",placeholder=True))
    r1 += [seg("ME",nx.ME,"me"),seg("genome","XXXXXXXX...",placeholder=True)]
    first_view = () if sci else (("purified_library", "gap_filled_droplets"),)
    workflow = ['<h2>Library preparation</h2>',
                protocol_graph_panels(graph, cls="long", first_view=first_view)]
    heading = ('<h2>Sequencing readout</h2>' if sci else
               '<h2 id="sequencing-readout">Sequencing readout</h2>')
    readout = [
      heading,
      sp.read_spec_table([
          sp.read_spec("Read 1",118,
              "bead barcode" + (", Tn5 barcode" if sci else "") + ", then genomic DNA",
              "extract_then_include"),
          sp.read_spec("Index 1 (i7)",8,"sample index","demultiplex"),
          sp.read_spec("Read 2",40,"genomic DNA from the s7 end","include")],
          "The published layout specifies 118/8/40 cycles."),
      panel([strand_row(Construct(r1),prefix="Read 1  ",suffix="")],cls="long",
            caption="Reported Read 1 from BC1 to genomic DNA."),
    ]
    return "\n".join([head(f"{protocol} library chemistry"),'<div class="wrap" data-protocol-complete="true">',
      f'<h1>{protocol} &mdash; droplet-barcoded single-cell ATAC-seq</h1>',
      f'<p class="research-notes"><a href="{notes}">Research notes</a></p>',
      info('Defining source: <a href="https://doi.org/10.1038/s41587-019-0147-6">Lareau et al., <i>Nature Biotechnology</i> (2019)</a>.'),
      '<div class="caveat"><b>Bead and primer sequence boundary.</b> The paper publishes the bead barcode/constant/s5 portion but leaves its linker cell empty. Dotted 5\' sequence marks bases unresolved from the checked originals. Bio-Rad guides identify the custom Read 1 primer as catalog 16005986 but do not print its bases; the publication-era 2018 guide and reagent insert remain unavailable.</div>',
      '<p class="caveat">The model infers the 72 °C Tn5 gap fill and the droplet index '
      'primer. The bead-release chemistry, 85 °C treatment and second-PCR primer orders remain open.</p>',
      *(workflow + readout if sci else [
          '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
          *readout,
          info("The walkthrough starts after bulk Tn5 tagging and the inferred "
               "gap fill that exposes the s5 complement. The bead oligo then installs "
               "the inline cell barcode during the first copy. The later kit guide "
               "identifies the ATAC Primer Mix as PN-16005990 but leaves its "
               "components and contacts on the recovered amplicons open."),
          *workflow,
      ]),
      '<details><summary>Oligo orders and molecular reference diagrams</summary>',
      f'<seq>{tn5}{bead}</seq>',
      ('<h3>(1) Barcode Tn5 in wells, tagment, then pool intact cells</h3>' if sci else '<h3>(1) Tagment intact cells or nuclei in bulk</h3>'),
      panel([*Scene.duplex(list(frag)).rows(),*annotation_rows(frag)],cls="long",caption=("Gap-filled representative fragment; the s5 end carries the first, Tn5 barcode." if sci else "Gap-filled representative s5/s7 fragment.")),
      '<h3>(2) Co-encapsulate tagmented cells with super-loaded barcode beads</h3>',
      panel((D.dsc_bead_extension() if protocol=="dscATAC-seq" else D.bead_priming_scene()).rows(),
            cls="long",caption="The released bead oligo primes through its published 3′ s5 sequence."),
      '<h3>(3) Droplet PCR copies the bead barcode onto s5/s7 fragments</h3>',
      panel([strand_row(final),*annotation_rows(final)],cls="long",caption="INFERRED — complete supported inner structure; dotted bead/P5/Read-1 arm stops where the checked article, Supplementary Table 6 and Bio-Rad guide stop specifying bases."),
      sp.unavailable_diagram(
          final, "the checked originals leave the custom Read 1 and library primer bases open"),
      '</details>',
      '<details><summary>Droplet conditions and barcode processing</summary>',
      '<p>The Methods give 37 °C for 30 min, 85 °C for 10 min, 72 °C for 5 min, then 8 PCR cycles. '
      'Multiple bead barcodes can occur in a droplet and are merged computationally. '
      + ('The inline Tn5 barcode distinguishes cells sharing a droplet. ' if sci else '') +
      'The droplet index uses the Supplementary Table 6 N70X arrangement. '
      'The Methods name Index Kit 12009360.</p></details></div>'])
