#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import slide_tags as M
from build_page import render
from checks import Check
from presentation_audit import measure, sequencing_end_problems
from protocol_graph import InputRole
from readout_order import early_output_views


def ancestors(graph, material_id):
    """Step ids that can contribute to one terminal library."""
    seen_materials=set()
    seen_steps=set()
    pending=[material_id]
    while pending:
        material=pending.pop()
        if material in seen_materials:
            continue
        seen_materials.add(material)
        producer=graph.producer_of(material)
        if producer is not None:
            seen_steps.add(producer.id)
            pending.extend(port.material for port in producer.inputs)
    return seen_steps


g=M.protocol_graph()
c=Check()
c("TAGS3′,SLACbrain3′ andMultiome retain source-distinct outputs",len(g.sequencing),7)
c("3′ RNA bypasses Multiome tagmentation","multi_transpose" in ancestors(g,"tags_rna_library"),False)
c("3′ tag bypasses Multiome tagmentation","multi_transpose" in ancestors(g,"tags_tag_library"),False)
c("Multiome ATAC follows tagmentation","multi_transpose" in ancestors(g,"multi_atac_library"),True)
c("3′spatialtagPCR follows actual cDNA/SPRI stages",{"tags_cdna_pcr","tags_spri_split"}.issubset(ancestors(g,"tags_tag_library")),True)
c("Multiome spatialtagPCR follows mixed preamp/SPRI without GEXindexPCR",("multi_preamp_spri" in ancestors(g,"multi_tag_library"),"multi_gex_index_pcr" in ancestors(g,"multi_tag_library")),(True,False))
for design in ("tags", "slac", "multi"):
    transfer = g.steps[design+"_transfer"]
    c(design+" released puck oligo contributes to the library preparation",
      [port.role for port in transfer.inputs if port.material == design+"_freed"],
      [InputRole.STRUCTURAL])
    ligation = g.steps[design+"_gex_ligate"]
    c(design+" GEX ligation uses checked cohesive geometry", ligation.geometry.kind, "cohesive")
    c(design+" GEX indexing inherits the ligated precursor",
      ligation.id in ancestors(g, design+"_gex_index_pcr_product"), True)
page = render()
c("SLAC displays candidate deposited field identities and qualified primer contacts",
  (M.SLAC_ARCHIVE.accession, M.SLAC_ARCHIVE.reads,
   g.sequencing["slac_tag_library"].primers, "Read 1 (candidate)" in page),
  ("SRR26236607", (("SRA spot field 1 (I1 file present)", 8),
                   ("SRA spot field 2 (candidate spatial barcode)", 42),
                   ("SRA spot field 3 (candidate cell barcode and UMI)", 28)), M.SLAC_PRIMERS, True))
slac_region = {interval.name for interval in M.SLAC_PUCK_INTERVAL}
c("The partial SLAC library carries the regional puck interval from the short fraction",
  ("".join(part.top for part in g.materials["slac_tag_input"].state.strands["tagcopy"].segs
           if part.name.removesuffix("'") in slac_region).upper(),
   g.sequencing["slac_tag_library"].library.get("SLAC puck linker").top,
   g.materials["slac_tag_pcr_product"].state),
  ("BB" + M.revcomp("N" * 8 + M.TAGS_LINKER + "N" * 14), M.TAGS_LINKER,
   g.sequencing["slac_tag_library"].library))
puck, extension = M.slac_puck_and_fb1()
c("The SLAC puck and FB1 arms give the unique splint register before photorelease",
  (len(puck[-1]), len(extension[0]), "slac_join_fb1" in ancestors(g, "slac_tag_library")), (12, 14, True))
c("The captured SLAC copy inherits the feature primer and the candidate spatial interval spans 42 bases",
  (tuple(M.slac_first_copy()[:len(M.GEM_FEATURE_PRIMER.segments)]), sum(map(len, M.SLAC_PUCK_INTERVAL))),
  (tuple(M.GEM_FEATURE_PRIMER.segments), 42))
c("The figure-supported SLAC product carries both fixed ends and the retained identifiers",
  (len(M.SLAC_TAG.top()), M.SLAC_TAG.top().startswith(M.SLAC_P5_HYBRID),
   tuple((part.feature.role, len(part)) for part in M.SLAC_TAG
         if part.feature and part.feature.role in ('umi', 'cell_barcode')),
   M.SLAC_TAG.top().upper().endswith(M.revcomp(M.SLAC_STAG_FAMILY.top()))),
  (252, True, (('umi', 12), ('cell_barcode', 16)), True))
c("The open candidate sequencing contacts enter the puck and cell barcode respectively",
  tuple(M.sp.locate(M.SLAC_TAG, primer).reads_from for primer in M.SLAC_PRIMERS),
  ('SLAC puck J8', "cell barcode'"))
c("The amplified SLAC class follows both checked precursor contacts",
  tuple(binding.anneal_nt for binding in g.steps["slac_tag_pcr"].geometry.bindings()),
  (22, 22))
c("TAGS RNA and spatial, SLAC spatial, Multiome spatial, and Multiome ATAC production are visible",
  (measure(page)["visible_workflows"], measure(page)["visible_placeholder_outputs"]), (5, []))
c("The readout follows the open and disclosed production routes", early_output_views(page), ())
c("The open workflow supports every displayed sequencing library's fixed outer boundaries",
  sequencing_end_problems(page), [])
c("the GEX and TAGS PCR products supply the same structures used at readout",
  (g.materials["tags_gex_index_pcr_product"].state, g.materials["tags_tag_pcr_product"].state),
  (g.sequencing["tags_rna_library"].library, g.sequencing["tags_tag_library"].library))
c("the readout follows the three spatial production routes",
  all(page.index(label) < page.index('id="sequencing-readout"') for label in (
      "Amplify the short TAGS copies with the NT indexing primers",
      "Amplify the short SLAC spatial copies with the named PCR primers",
      "Amplify the short Multiome spatial copies with the two custom indexing primers")), True)
c("the GEX and TAGS mates start at source-supported positions",
  tuple(tuple(M.sp.locate(plan.library, p).reads_from for p in (plan.primers[0], plan.primers[-1]))
        for plan in (g.sequencing["tags_rna_library"], g.sequencing["tags_tag_library"])),
  (("Cell barcode", "Transcript cDNA insert"), ("cell barcode", "puck J8 (Read 2 cycles 1-8)")))
multi_tag = g.sequencing["multi_tag_library"]
c("Multiome spatial PCR makes the displayed library",
  g.materials["multi_tag_pcr_product"].state, multi_tag.library)
c("Multiome spatial physical ends are the complete printed PCR orders",
  (multi_tag.library.top().startswith(M.P5_STAG_IP5_A1),
   multi_tag.library.top().endswith(M.revcomp(M.STAG_IP7_A1))), (True, True))
i7 = M.sp.locate(multi_tag.library, multi_tag.primers[0])
c("the candidate i7 primer enters the printed index interval", i7.reads_from, "i7 (complement)")
c("the candidate i7 contact is supported by 21 bases", i7.end - i7.start, 21)
c.report()
