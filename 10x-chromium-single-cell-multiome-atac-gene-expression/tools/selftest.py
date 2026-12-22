#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root, sources_root
import multiome
from build_page import render
from chemdraw import revcomp
from checks import Check, Source, have
from presentation_audit import placeholder_outputs
from protocol_graph import SourceDiscrepancy

check = Check()
source_dir = data_root() / "sources" / H.parent.name
rev_b = Source(source_dir / "CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf.txt",
               "10x CG000338 Rev B, Appendix p. 80")
rev_g = Source(source_dir / "10x_CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevG.pdf.pdf.txt",
               "10x CG000338 Rev G, Appendix pp. 80–81")
if have(check, rev_b, rev_g, label="Multiome guide revision discrepancy"):
    old = rev_b.path.read_text(encoding="utf-8")
    new = rev_g.path.read_text(encoding="utf-8")
    short_p5 = "AATGATACGGCGACCACCGAGATCT-N10"
    full_p5 = "AATGATACGGCGACCACCGAGATCTACAC-N10"
    check("Rev B GEX layout omits ACAC before i5", short_p5 in old)
    check("Rev G GEX layout includes ACAC before i5", full_p5 in new)
    check("model follows Rev G P5", multiome.GEX.get("P5").top + "-N10" == full_p5)
primer_source=Source(sources_root()/"10x-chromium-single-cell-atac"/
    "CG000168_ChromiumSingleCellATAC_ReagentKits_UserGuide_RevA.pdf.txt",
    "10x CG000168 RevA Appendix SI-PCR PrimerB PN-2000128")
if have(check,primer_source,label="catalog-linked SI-PCR PrimerB"):
    text=primer_source.path.read_text(encoding="utf-8")
    block=text.rsplit("SI-PCR Primer B",1)[-1]
    check("catalog-linked PrimerB source transcription","5’-"+multiome.SI_PCR_PRIMER_B+"-3’" in block)
cdna_source = Source(
    sources_root() / "10x-chromium-single-cell-5-vdj-v2" /
    "10x_CG000331_ChromiumNextGEMSingleCell5-v2_UserGuide_RevE.pdf.txt",
    multiome.CDNA_PRIMER_SOURCE,
)
if have(check, cdna_source):
    order_table = cdna_source.path.read_text().split("Protocol Step 2.2 – cDNA Amplification", 1)[1]
    orders = order_table.split("Amplified Products", 1)[0]
    for primer in (multiome.CDNA_FORWARD, multiome.CDNA_REVERSE):
        check(primer.name + " matches the same catalogue part",
              f"5’-{primer.top()}-3’" in orders)
graph = multiome.protocol_graph()
check("guide discrepancy is attached to GEX library",
      any(isinstance(note, SourceDiscrepancy) and note.target == "gex_library"
          for note in graph.annotations))
page = render()
check("source discrepancy is visible on page",
      "CG000338 Rev B omits four P5 bases" in page)
check("all visible production outputs carry concrete sequence", placeholder_outputs(page), [])
for key in ("barcoded_gem", "recovered", "preamp_filled", "preamp", "atac_branch"):
    state = graph.materials[key].state
    check(key + " keeps both bead-derived arms on separate molecules",
          (tuple(state.strands["top"].segs[:len(multiome.ATAC_BEAD.segments)]),
           tuple(state.strands["GEX"].segs[:len(multiome.GEX_BEAD.segments)])),
          (tuple(multiome.ATAC_BEAD.segments), tuple(multiome.GEX_BEAD.segments)))
atac_precursor = graph.materials["atac_branch"].state.strands["top"]
atac_product = graph.sequencing["atac_retained_library"].library
p7, index, s7 = graph.materials["atac_reverse"].state.segments
gapped = graph.materials["recovered"].state
filled = graph.materials["preamp_filled"].state
check("ATAC gap fill extends the original strands in place",
      [filled.strands[name].segs[:len(gapped.strands[name].segs)] for name in ("top", "bottom")],
      [gapped.strands[name].segs for name in ("top", "bottom")])
check("The ATAC endpoint preserves the inferred precursor and adds the i7 and P7 arms",
      (atac_product.top()[:-len(index.top) - len(p7.top)],
       atac_product.segments[-2].placeholder, len(atac_product.segments[-2].top),
       atac_product.segments[-1].top),
      ("".join(part.top for part in atac_precursor.segs).upper(),
       True, len(index.top), revcomp(p7.top)))
cdna = graph.materials["cdna"].state.strands["top"]
check("The inferred cDNA ends carry both catalogue-linked primer footprints",
      (cdna.segs[0].top, cdna.segs[-1].top),
      (multiome.CDNA_FORWARD.top(), revcomp(multiome.CDNA_REVERSE.top())))
gex_fragment = graph.materials["tailed"].state.strands["top"]
check("Fragmentation preserves the barcode-bearing end and removes the distal TSO footprint",
      gex_fragment.segs[:-1], cdna.segs[:-1])
gex_product = graph.sequencing["gex_retained_library"].library
check("The published GEX endpoint contains the retained cDNA interval and inferred adapter contact",
      ("".join(part.top for part in gex_fragment.segs[:-1]) in gex_product.top(),
       graph.materials["adapted"].state.strands["top"].segs[-1].top in gex_product.top()),
      (True, True))
check("The GEX adaptor ligation uses the same-part PN-2000094 cohesive dA/dT end",
      graph.steps["ligate"].geometry.availability, "known")
adapter_source = Source(
    sources_root() / "10x-chromium-single-cell-3-ge-v2-v4__10.1038+ncomms14049" /
    "10x_CG000315_ChromiumNextGEMSingleCell3-_GeneExpression_v3.1_DualIndex__RevE.pdf.txt",
    multiome.GEX_ADAPTER_SOURCE)
if have(check, adapter_source):
    block = adapter_source.path.read_text().split("Protocol Step 3.3 – Adaptor Ligation", 1)[1][:400]
    stock = graph.materials["adaptor"].state
    long_strand = stock.strands["long"].segs[0].top
    short_strand = "".join(part.top for part in stock.strands["short"].segs)
    check("PN-2000094 strands match the same-part CG000315 Rev E print",
          ("5’-" + long_strand + "-3’" in block, "3’-" + short_strand[::-1] + "-5’" in block),
          (True, True))
check.report()
