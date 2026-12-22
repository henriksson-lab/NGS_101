#!/usr/bin/env python3
"""Construct the protocol-owned declaration and its graph invariants."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
chem.workflow()

graph = chem.protocol_graph()

from checks import Check, Source, have
from storage import sources_root
check = Check()
source = Source(sources_root() / HERE.parent.name / "PMC8763625_PMC8763625.xml.txt",
                "Cited ASAP-seq original PMC8763625 Methods, transposition and barcoding")
if have(check, source):
    text = source.path.read_text()
    for name in ("BOA", "BOB"):
        check(name + " exact blocked bridge in cited original",
              getattr(chem, "PHOSPHO_" + name) + "/3InvdT/" in text)
from chemdraw import revcomp
import seqprimers as sp

guide = Source(sources_root() / HERE.parent.name /
               "10x_CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevG.pdf.txt",
               "10x CG000209 Rev G Appendix A1")
if have(check, guide):
    text = guide.path.read_text().replace("\n", " ")
    check("ATAC bead P5, cell barcode, and partial Read 1N in guide",
          chem.ATAC_P5 + "-" + "N" * 16 + "-" + chem.BEAD_R1_ARM in text)
    check("Printed 10x index PCR reverse family",
          chem.PHOSPHO_P7_HEAD + "-" + "N" * 8 + "-" + chem.ATAC_SI_P7_ARM in text)

companion = Source(sources_root() / HERE.parent.name / "PhosphoSeq_Protocol.pdf.txt",
                   "November 3, 2023 Phospho-seq ATAC companion")
if have(check, companion):
    text = companion.path.read_text()
    check("Companion ATAC tag PCR P5 variant",
          "Generic P5 Primer: " + chem.ATAC_SI_P5 in text)
    check("Both published RPxx and D7xx orders agree with the author companion",
          chem.PHOSPHO_P7_TSA in text and chem.PHOSPHO_P7_TSB in text)

check("P5 lengths differ with no change to the compatible full P5 end",
      len(chem.PHOSPHO_P5) == 20 and len(chem.ATAC_SI_P5) == 22
      and all(chem.ATAC_P5.startswith(primer) for primer in (chem.PHOSPHO_P5, chem.ATAC_SI_P5)))
check("BOB capture covers the antibody 3′ tract including terminal A bases",
      chem.PHOSPHO_BOB[len(chem.R1.top):] == revcomp(chem.ANTIBODY_CAPTURE + "AA"))
check("BOA capture provides N9V and T30 to the hash copy",
      chem.PHOSPHO_BOA[len(chem.R1.top):] == chem.BOA_UBI.top + "T" * 30)
for key, terminal in graph.sequencing.items():
    first = graph.materials[key.replace("_production", "_first_copy")].chemical_state
    check(key + " full P5 and indexed P7 boundaries come through the first copy",
          terminal.library.top().upper() == revcomp(first.top().upper())
          and terminal.library.top().startswith(chem.ATAC_P5)
          and terminal.library.top().endswith(revcomp(chem.PHOSPHO_P7_HEAD)))
    check(key + " placed read contacts",
          sp.verify(terminal.library, terminal.primers,
                    required_roles=terminal.acquired_roles), [])
check("Hash Read 2 and i7 retain published cycles with unassigned sites",
      tuple((row.read, row.cycles) for row in graph.sequencing["tsa_production"].unplaced_reads),
      (("Index 1 (i7)", "8"), ("Read 2", "34")))
check.report()
