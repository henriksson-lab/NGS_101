#!/usr/bin/env python3
from pathlib import Path
import sys,re
import xml.etree.ElementTree as ET
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check,Source,have
from storage import sources_root
c=Check()
import chem as M
graph=M.protocol_graph()
rna_geometry=graph.steps["rna_cdna_pcr"].geometry
c("The RNA aliquot PCR uses the native recovered input view",
  rna_geometry.template is graph.materials[graph.steps["rna_cdna_pcr"].inputs[0].material].state, True)
c("The paired RNA-only PCR sites remain a conditional annotation",
  any(a.title == "INFERRED — paired RNA-only aliquot PCR sites" for a in graph.annotations), True)
c("RNA-only bead architecture is not assigned to the Multiome aliquot",
  graph.steps["multi_rna_cdna_pcr"].geometry.availability,"unavailable")
c("Both Multiome pre-amplification primer roles derive from one supplied mix",
  tuple(graph.producer_of(name).id for name in ("multi_pre_primers", "multi_pre_other")),
  ("multi_pre_components", "multi_pre_components"))
atac_pool = graph.materials["atac_amplified"].state
c("ATAC indexing keeps possible cDNA carryover outside the indexed duplex",
  atac_pool.strands["cDNA background"].partner, None)
c("ATAC size selection keeps carryover fate open",
  graph.materials["atac_size_clean"].state is atac_pool, True)
atac_plan = graph.sequencing["atac_size_clean"]
atac_hits = {primer.role: M.sp.locate(atac_plan.library, primer) for primer in atac_plan.primers}
c("Nextera mates enter the ATAC insert from opposing strands",
  tuple(atac_hits[role].reads_from for role in ("Read 1", "Read 2")),
  ("Accessible genomic insert", "Accessible genomic insert"))
c("The 24-base i5 read starts at the reverse-complemented eight-base spacer",
  atac_hits["Index 2 (i5)"].reads[:8], M.revcomp(M.ATAC_SPACER))
c("The Sample Index N site starts the i7 index read",
  atac_hits["Index 1 (i7)"].reads_from, "Sample Index N i7 window")
c("GEM-barcoded and preamplified ATAC views carry the same bead interval",
  graph.materials["multi_copied"].state.strands["ATAC barcode-bearing products"].segs,
  graph.materials["multi_preamp"].state.strands["ATAC barcode-bearing products"].segs)
c("ATAC Methods cycles remain separate from the archived mate",
  (graph.sequencing["atac_size_clean"].read_lengths["Read 2"],
   graph.sequencing["atac_size_clean"].deposited_reads[0].reads[-1]), (49, ("FASTQ R3", 50)))
for experiment, library_name, terminal in (
    ("SRX26306320", "Retina_OAK_scRNA_aliquot1", "multi_rna_library"),
    ("SRX26306325", "Retina_OAK_scATACseq_aliquot1", "atac_size_clean"),
):
    archive = Source(sources_root() / H.parent.name / f"sra-{experiment}-full.xml",
                     f"Matched retinal OAK aliquot 1 archive experiment {experiment}")
    if have(c, archive):
        record = ET.parse(archive.path)
        layout, = graph.sequencing[terminal].deposited_reads
        c(f"{experiment} names the selected library and deposited run",
          (record.findtext(".//LIBRARY_NAME"), record.find(".//RUN").get("accession")),
          (library_name, layout.accession))
        c(f"{experiment} confirms fixed deposited read lengths",
          [(int(r.get("average")), r.get("stdev")) for r in record.findall(".//Statistics/Read")],
          [(length, "0") for _, length in layout.reads])
source=Source(sources_root()/H.parent.name/"s41467-024-53227-z_PMC11499997.xml.txt","Defining2024 OAK published Methods")
if have(c,source):
    text="".join(source.path.read_text().split())
    for name,value in (("TSOrecognition",M.RNA_TSO_PCR),("aliquotI5",M.RNA_ALIQUOT_I5),("partialP5",M.RNA_PARTIAL_P5),("libraryI7",M.RNA_LIBRARY_I7)):
        c("published Methods "+name,value in text,True)
vendor=Source(sources_root()/"10x-chromium-single-cell-3-ge-v3"/"scg_CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf.txt","10x original CG000183RevA Appendix54, inherited only3′v3 RNA-only bead component")
if have(c,vendor):
    text=vendor.path.read_text()
    c("sourcev3 bead barcode/UMI/T30",("CTACACGACGCTCTTCCGATCT-"+"N"*16+"-"+"N"*12+"-"+"T"*30) in text,True)
c.report()
