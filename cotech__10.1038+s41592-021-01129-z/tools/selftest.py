#!/usr/bin/env python3
"""CoTECH: graph construction plus transcription of the displayed Table S1 oligos."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from build_page import render_page
from presentation_audit import placeholder_outputs, sequencing_end_problems
from readout_order import early_output_views
import storage
from checks import Check, Source, have

check = Check()
graph = chem.protocol_graph()
table = Source(storage.sources_root() / "cotech__10.1038+s41592-021-01129-z"
               / "s41592-021-01129-z_41592_2021_1129_MOESM3_ESM.xlsx.txt",
               "Springer MOESM3 (Supplementary Table 1) of doi:10.1038/s41592-021-01129-z via tools/get_sources.py")
if have(check, table):
    rows = {}
    for line in table.path.read_text(encoding="utf-8").splitlines():
        cells = line.split("\t")
        if len(cells) >= 2:
            rows[cells[0].strip()] = cells[1].strip()
    for name, seq in (*chem.OLIGOS, *chem.INDEX_OLIGOS):
        key = name.split(" (")[0]
        check(f"Table S1 prints {key} as displayed", rows.get(name, rows.get(key)), seq)
dna_template, _, _ = chem._dna_library_states()
reverse_product = []
for primer, footprint in ((chem.FIRST_REVERSE, 22), (chem.FIGURE_FIRST_REVERSE, 25)):
    contact = chem.PrimerExtension(dna_template, chem.Construct([chem.Segment("reverse primer", primer)]),
                                   footprint, "Published Table 1 and Fig. 1a reverse contact")
    reverse_product.append(contact.product().top())
check("Both print variants produce the same T7-side strand", reverse_product[0], reverse_product[1])
check("Chromatin indexing uses the amplicon after Exonuclease I treatment",
      graph.steps['dna_pcr'].inputs[0].material, 'dna_primer_cleared')
check("Transcript indexing uses the tagged cDNA after detergent quenching",
      graph.steps['rna_pcr'].inputs[0].material, 'rna_sds_quenched')
for key in ("dna", "rna"):
    plan = graph.sequencing[key + "_library"]
    check(f"{key} library carries its visible P5 and P7 termini",
          (plan.library.top().startswith(chem.il.P5), plan.library.top().endswith(chem.il.P7_RC)),
          (True, True))
    check(f"{key} reads start on opposite inward-facing arms",
          tuple(chem.sp.locate(plan.library, primer).strand for primer in plan.primers),
          ("bottom", "top"))
    check(f"{key} library preserves its indexed sequence through purification",
          graph.materials[key + "_library"].state is graph.materials[key + "_indexed"].state)
page = render_page()
check("both final libraries have termini supported by their open routes",
      sequencing_end_problems(page), [])
check("the open retained outputs each show sequence", placeholder_outputs(page), [])
check("the readout follows both the visible and folded reaction panels", early_output_views(page), ())
check.report()
