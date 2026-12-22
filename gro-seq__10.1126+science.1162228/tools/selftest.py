#!/usr/bin/env python3
"""Original2008 SOM source-boundary regressions; no later recipe substitution."""
import re
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
from checks import Check, Source, have
from protocol_graph import InputRole, StepKind
import chem
import seqprimers as sp

check = Check()
root = data_root() / "sources"
source = Source(root / HERE.parent.name / "594009_9144e1ea58ad4573871ec024827290f3.pdf.txt",
                "Original Core2008 Science1162228 Supporting Online Material")
if have(check, source, label="Original2008 SOM"):
    text = source.path.read_text()
    graph = chem.protocol_graph()
    check("recovered source is the original2008 SOM, not the later implementation",
          "DOI: 10.1126/science.1162228" in text and "Published 4 December 2008" in text)
    lanes = text.split("Lanes: 1) Input", 1)[1].split("Figure S16", 1)[0]
    count = len(set(re.findall(r"Elution[- ](\d)", lanes)))
    check("every original FigureS15 enrichment/elution is represented",
          sum(s.kind is StepKind.AFFINITY_CAPTURE for s in graph.steps.values()), count)
    steps = list(graph.steps)
    check("source FigureS1 5′-then-3′ adapter order remains intact",
          "5’ end follwed by the 3’end" in text and steps.index("ligate5") < steps.index("ligate3"))
    check("each adapter step precedes its own source antibody capture",
          steps.index("ligate5") < steps.index("second_capture") < steps.index("ligate3") < steps.index("third_capture"))
    check("two original DNase treatments remain on the molecular route",
          "another digestion with RNase-free DNaseI" in text and
          steps.index("digest_dna_first") < steps.index("hydrolyse") < steps.index("digest_dna_second"))
    check("source RNA digestion precedes PCR rather than becoming a physical discard",
          "RNAse cocktail" in text and "RNAse H" in text and
          any(i.material == "pcr_template" and i.role is InputRole.TEMPLATE for i in graph.steps["pcr"].inputs))
    reads = int(re.search(r"All reads were (\d+) bases long", text)[1])
    check("original acquired read length is retained",
          chem.READ_LENGTHS == {"Read 1": reads} and
          chem.READ_SPECS[0].cycles == str(reads))
    _, _, _, v1_product = chem._copying_reference(chem.V1_ADAPTER_3, "inverted dT")
    _, _, _, v15_product = chem._copying_reference(chem.V15_ADAPTER_3, "ddC")
    check("calculated v1 and v1.5 adapter-derived lengths",
          tuple(sum(len(part) for part in p if not part.placeholder)
                for p in (v1_product, v15_product)), (70, 73))
    insert_start = len(chem.FINAL_LIBRARY.segments[0]) + len(chem.FINAL_LIBRARY.segments[1])
    insert_end = insert_start + len(chem.RNA_INSERT)
    check("v1.5 adds only ATC at the 3′ insert junction",
          v15_product.top(), v1_product.top()[:insert_end] + "ATC" + v1_product.top()[insert_end:])
    terminal = chem.FINAL_LIBRARY
    check("inferred terminal intervals are fixed across both kit variants",
          all(p.top().startswith(terminal.top()[:insert_start]) and
              p.top().endswith(terminal.segments[-1].top) for p in (v1_product, v15_product)))
    check("Read 1 lands immediately before the insert across both kits and the open view",
          tuple(sp.locate(p, chem.SEQ_PRIMERS[0]).end for p in (v1_product, v15_product, terminal)),
          (insert_start,) * 3)
    check("the drawn library is the Small RNA v1 product with no 3′ junction bases",
          re.sub(r"\[[^]]*\]", "|", terminal.top()), re.sub(r"\[[^]]*\]", "|", v1_product.top()))
    check("the readout retains the production PCR ends",
          graph.materials["amplified"].state is graph.sequencing["library"].library is terminal)
    check("native reported adapter estimate remains independently scoped",
          "90 base adapters" in " ".join(text.split()))
check.report()
