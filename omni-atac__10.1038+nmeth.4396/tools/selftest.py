#!/usr/bin/env python3
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE),str(HERE.parents[1] / "lib")]
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from chem import ATAC_AD1_NOMX, ATAC_AD2_1, protocol_graph
from checks import Check, Source, have
from storage import sources_root

c = Check()
c.section("original ATAC amplification-primer transcription")
c("Ad1_noMX", ATAC_AD1_NOMX,
  "AATGATACGGCGACCACCGAGATCTACACTCGTCGGCAGCGTCAGATGTG")
c("Ad2.1_TAAGGCGA", ATAC_AD2_1,
  "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGAGATGT")
graph = protocol_graph()
c("Analytical DNA and additional-cycle decision both come from qPCR",
  graph.steps["choose_cycles"].outputs, ("qpcr_product", "extra_cycles"))
c("The additional-cycle decision feeds the retained 45 µl",
  (graph.steps["final_amplify"].inputs[0].material, graph.steps["final_amplify"].inputs[-1].material),
  ("preamp_remainder", "extra_cycles"))
kapa_sheet = Source(
    sources_root() / HERE.parent.name / "KAPA-Library-Quantification-Kit-for-Illumina.pdf.txt",
    "KAPA KR0405 v8.17 (January 2017), manufacturer data sheet p. 2",
)
if have(c, kapa_sheet, label="KK4854 analytical primer transcription"):
    text = kapa_sheet.path.read_text()
    orders = re.findall(r"^Primer [12]: 5'-([ACGT ]+)-3'$", text, flags=re.MULTILINE)
    c("January 2017 KK4854 primer pair",
      tuple(graph.materials[key].state.top() for key in ("kapa_p5", "kapa_p7")),
      tuple(order.replace(" ", "") for order in orders))
c.report()
