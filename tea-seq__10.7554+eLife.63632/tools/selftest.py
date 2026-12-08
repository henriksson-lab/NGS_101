#!/usr/bin/env python3
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import tea_seq as M
from checks import Check, Source, have
c=Check()
bundle=data_root()/"sources"/"tea-seq__10.7554+eLife.63632"
guide=Source(bundle/"CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf.txt",M.MULTIOME_GUIDE)
if have(c,guide,label="complete source-owned Multiome endpoints"):
    text=re.sub(r"\s+","",guide.path.read_text())
    products=re.findall(r"5[′’ʹ']-([A-Za-z0-9_-]+)-3[′’ʹ']",text)
    expanded=[]
    for product in products:
        product=product.replace("cDNA_Insert","X"*40)
        product=re.sub(r"-+insert-+","X"*42,product)
        product=re.sub(r"N(\d+)",lambda m:"N"*int(m[1]),product)
        expanded.append(product.replace("-",""))
    c("GEX complete molecule matches the original guide",M.RNA.top() in expanded)
    c("ATAC complete molecule matches the original guide",M.ATAC.top() in expanded)
article=Source(bundle/"eLife.63632_PMC8034981.xml.txt",M.SOURCE)
if have(c,article,label="TEA-specific demultiplexing masks"):
    text=article.path.read_text()
    masks=list(dict.fromkeys(re.findall(r"Y\d+n\*,I\d+(?:n\*)?,(?:I\d+n\*|Y\d+|n\*),Y\d+n\*",text)))
    c("all three source masks located",len(masks),3)
    if len(masks)==3:
        for heading,mask in zip(("RNA library","ATAC library","Antibody-tag library"),masks):
            source_cycles=tuple(int(re.search(r"\d+",x)[0]) if re.search(r"\d+",x) else 0 for x in mask.split(","))
            c(heading+" follows its own published mask",tuple(M.RETAINED_CYCLES[heading].get(role) for role in M.sp.ROLES),source_cycles)
table=Source(bundle/"eLife.63632_elife-63632-supp5-v2.xlsx.txt","TEA Supplementary file 5")
if have(c,table,label="whole ADT amplification primers from original table"):
    rows={line.split("\t")[0]:line.split("\t")[1] for line in table.path.read_text().splitlines() if "\t" in line}
    def bases(name):
        printed=rows[name].split("-",1)[1].rsplit("-",1)[0]
        return re.sub(r"[^ACGTN]","",printed)
    c("whole SI-PCR-Oligo matches Table 5",M.ADT_P5_PRIMER,bases("SI-PCR-Oligo"))
    c("whole ADT-i7 primer matches Table 5",M.il.P7+"N"*8+M.ADT_I7_ARM,bases("ADT-i7 Primer"))
    c("whole ADT-Rev-AMP matches Table 5",M.ADT_CAPTURE[:-1],bases("ADT-Rev-AMP"))

# This original is shared with the curation cache for Prox-seq.
adapter_guide = Source(data_root() / "sources" / "prox-seq__10.1038+s41592-022-01684-z" /
    "CG000317_ChromiumNextGEMSingleCell3-v3.1_CellSurfaceProtein_RevB.pdf.txt",
    "10x CG000317 Rev B Appendix p. 70")
if have(c, adapter_guide, label="catalog-linked GEX adapter and TT primer arms"):
    guide_text = re.sub(r"\s+", "", adapter_guide.path.read_text())
    adapter_text = guide_text.split("PN-2000094PartialRead2", 1)[-1].split("LigationProduct", 1)[0]
    c("p. 70 prints the long adapter strand", M.il.INDEX1_PRIMER in adapter_text)
    c("p. 70 prints the short adapter bottom order", (M.il.STEM_COMPLEMENT + "T")[::-1] in adapter_text)
    c("p. 70 prints the TT forward arm", "N10-" + M.GEX_TT_FORWARD_ARM + "-3" in guide_text)
    c("p. 70 prints the TT reverse arm", "N10-" + M.GEX_TT_REVERSE_ARM + "-3" in guide_text)

primer_b_guide = Source(data_root() / "sources" / "10x-chromium-single-cell-atac" /
    "CG000168_ChromiumSingleCellATAC_ReagentKits_UserGuide_RevA.pdf.txt",
    "10x CG000168 Rev A Appendix Step 4.1")
if have(c, primer_b_guide, label="same-part SI-PCR Primer B order"):
    appendix = primer_b_guide.path.read_text().split("Protocol Step 4.1 – Sample Index PCR", 1)[-1]
    printed = re.search(r"SI-PCR Primer B\s+PN-2000128\b.*?5['’′]-([ACGT]+)-3", appendix, re.S)
    c("CG000168 prints the bases used for the matched Primer B part",
      printed.group(1) if printed else None, M.ATAC_PRIMER_B)

graph = M.protocol_graph()
geometry = graph.steps["rna_pcr"].geometry
precursor = graph.materials["rna_index_input"]
c("GEX PCR checks the product carried through the post-ligation cleanup",
  geometry.template is precursor.chemical_state)

retained_end = graph.materials["rna_ligation_input"].state.strands["bottom"].segs[-1]
c("Local GEX ligation preserves the opposite dA through cleanup",
  precursor.state.strands["bottom"].segs[-1] is retained_end)

from chemistry_validation import check_graph, Status

c("ADT index PCR preserves the indexed reporter's molecular identifiers",
  [claim.status for claim in check_graph(graph)
   if claim.target == "adt_pcr" and claim.question == M.MolecularRelation.PCR_PRODUCT.value],
  [Status.CONDITIONAL])

c.report()
