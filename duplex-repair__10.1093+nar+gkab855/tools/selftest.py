#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from checks import Check, Source, have
from storage import sources_root

chem.workflow()
for index in (1, 2):
    chem.ddpcr_contact_scene(index)
graph = chem.protocol_graph()
check = Check()
source = Source(sources_root() / HERE.parent.name / "nar_gkab855_supp_gkab855_supplemental_file.pdf.txt",
                "Published supplementary ddPCR method")
if have(check, source, label="Published ddPCR primer orderings"):
    assay_text = source.path.read_text().split("Quantification of library conversion efficiency by ddPCR:", 1)[1]
    assay_text = assay_text.split("Figure S1:", 1)[0]
    for i, sequence in enumerate(chem.DDPCR_ASSAY_PRIMERS, start=1):
        check(f"Published ddPCR primer {i}", f"Primer {i}: {sequence}" in assay_text, True)
check("Second selection uses material retained in the first",
      graph.steps["hybrid_selection"].inputs[0].material, "captured_library_first")
check("Quantification follows post-capture PCR",
      graph.steps["quantify"].inputs[0].material, "post_capture_amplified")
check("Clinical PCR retains the selected paired insert from the ligated precursor",
      graph.materials["amplified_library"].state.strands["insert complement"].segs,
      graph.materials["ligation_cleanup_kept"].state.strands["insert complement"].segs)
check("Native adapter and PCR evidence remains a publication requirement",
      graph.publication_problems(),
      ["authoritative source item 'native_adapters_and_pcr' is not accounted for"])
check.report()
