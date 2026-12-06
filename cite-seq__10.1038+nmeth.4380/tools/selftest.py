#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import cite_seq as P
from checks import Check,Source,have
from chemistry_validation import Status,check_graph
from storage import sources_root
from multimodal_page import render
c=Check();render(P)
source=Source(sources_root()/H.parent.name/"nmeth.4380_41592_2017_BFnmeth4380_MOESM3_ESM.pdf.txt","published author protocol version2017-07-11")
if have(c,source,label="author protocol modified oligos"):
 text="".join(source.path.read_text().split())
 for name,seq in (("v2_BC1 5′amine/C12",P.V2_BC1),("PE1.0 P5 phosphorothioates",P.PE1_P5),("RPI1 index primer",P.RPI1)):
  c("published "+name,seq in text,True)
vendor = Source(
    sources_root() / "10x-chromium-single-cell-3-ge-v2" /
    "scg_CG000108_AssayConfiguration_SC3v2.pdf.txt",
    "10x CG000108 Rev A, Figure 4 Step 2.2")
if have(c, vendor, label="vendor v2 primer records"):
    vendor_text = vendor.path.read_text().split("Protocol Step 2.2 – cDNA Amplification Reaction")[1]
    c("printed common cDNA primers", all(seq in vendor_text for seq in
       (P.BEAD_R1_V2, P.V2_CDNA_REVERSE)), True)
    index_table = vendor_text.split("Protocol 3.5 – Sample Index PCR", 1)[1]
    index_orders = index_table.replace("-", "")
    index_geometry = P.protocol_graph().steps["gex_index_pcr"].geometry
    c("both delegated index primer orders in Fig. 4",
      all(primer.sequence in index_orders for primer in (index_geometry.forward, index_geometry.reverse)),
      True)
c("the RPI1 example preserves all four identifier annotations through ADT PCR",
  [claim.status for claim in check_graph(P.protocol_graph())
   if claim.target == "adt_pcr" and claim.question == P.MolecularRelation.PCR_PRODUCT.value],
  [Status.CONDITIONAL])
c.report()
