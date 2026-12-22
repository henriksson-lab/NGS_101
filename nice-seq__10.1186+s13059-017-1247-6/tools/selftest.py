#!/usr/bin/env python3
"""Source boundaries and HCT116 library regressions."""
import re
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
from checks import Check, Source, have
from protocol_graph import InputRole
import illumina as il
import seqprimers as sp
import chem

check = Check()
data = data_root() / "sources" / HERE.parent.name
article = Source(data / "s13059-017-1247-6_PMC5488340.xml.txt", "Ponnaluri2017 original Methods, NicE-seq library construction")
if have(check, article, label="Original NicE-seq library method"):
    text = article.path.read_text()
    recipe = text.split("NicE-seq library construction\n", 1)[1].split("ATAC-seq library construction", 1)[0]
    graph = chem.protocol_graph()
    capture_input = next(i.material for i in graph.steps["capture"].inputs if i.role is InputRole.TEMPLATE)
    opened_from = next(i.material for i in graph.steps["user_open"].inputs if i.role is InputRole.TEMPLATE)
    check("source direct ligation-to-capture route has no inserted kit cleanup (USER acts in the ligation mixture)",
          "Without further purification" in recipe and
          opened_from in graph.steps["adapter_ligation"].outputs and
          capture_input in graph.steps["user_open"].outputs)
    pcr_input = next(i.material for i in graph.steps["library_pcr"].inputs if i.role is InputRole.TEMPLATE)
    check("source bead-bound PCR follows capture rather than a free-library substitution",
          "beads were resuspended" in recipe.lower() and
          pcr_input in graph.steps["sample_beads"].outputs and
          graph.steps["sample_beads"].inputs[0].material in graph.steps["wash_capture"].outputs and
          graph.steps["wash_capture"].inputs[0].material in graph.steps["capture"].outputs)
    resuspension, aliquot = re.search(r"resuspended in (\d+)\s*μL.*?and (\d+)\s*μL was used", recipe).groups()
    check("source aliquot volumes and unresolved remainder are preserved",
          (chem.BEAD_RESUSPENSION_UL, chem.PCR_ALIQUOT_UL, chem.BEAD_REMAINDER_UL,
           graph.terminals["bead_remainder"].disposition.value),
          (int(resuspension), int(aliquot), int(resuspension) - int(aliquot), "unresolved"))


geo = Source(data / "geo-GSE97889-all-full.txt", "Original GSE97889 family sample extraction metadata")
if have(check, article, geo, label="Original article/deposit differences"):
    a = article.path.read_text()
    g = geo.path.read_text()
    pairs = (
        (re.search(r"(\d+) U of DNA polymerase I", a)[1], re.search(r"(\d+) U of DNA polymerase I", g)[1]),
        ("overnight", "1 hour"),
        (re.search(r"B&W buffer plus ([\d.]+%)", a)[1], re.search(r"B&W buffer plus ([\d.]+%)", g)[1]),
    )
    check("page retains all three independently located article/deposit differences",
          all(value in chem.CAVEAT for pair in pairs for value in pair))

check.section("HCT116 archive-supported library model")
g = chem.protocol_graph()
plan = g.sequencing["sequencing_library"]
check("library ends contain the inferred P5 and P7 continuations",
      (plan.library.top().startswith(il.P5), plan.library.top().endswith(il.P7_RC)),
      (True, True))
check("Index 4 order produces the observed six-base index before the start of P7",
      plan.library.top()[-(len(il.P7_RC) + 6):][:8], "TGACCAAT")
check("the compatible reciprocal PCR model produces the sequencing library",
      chem.UNIVERSAL_COPY.product().top(), plan.library.top())
check("both modelled genomic primers land on opposite strands",
      tuple(sp.locate(plan.library, primer).strand for primer in plan.primers[:2]),
      ("bottom", "top"))
check("archive mate lengths and index acquisition are independent of instrument cycles",
      (plan.deposited_reads[0].reads, dict(plan.read_lengths), plan.acquired_roles,
       plan.unassigned_roles),
      ((("Read 1", 76), ("Read 2", 76)), {}, ("Read 1", "Read 2"), ("Index 1 (i7)",)))
check("library PCR primers land on the inferred USER-opened bead-bound substrate",
      g.steps["library_pcr"].geometry.availability, "exact")
check.report()
