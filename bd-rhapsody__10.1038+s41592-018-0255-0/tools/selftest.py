#!/usr/bin/env python3
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import rhapsody
from build_page import render
from presentation_audit import placeholder_outputs, sequencing_end_problems
from checks import Check  # noqa:E402
check = Check()
graph = rhapsody.protocol_graph()
plan = graph.sequencing["native_library"]
check("native study is PE101", plan.read_lengths, {"Read 1": 101, "Read 2": 101})
check("partitioned cells supply the bead and lysis handoff",
      [(port.material, port.role.value) for port in graph.steps["native_capture"].inputs],
      [("native_partitioned_cells", "template"), ("native_bead", "structural reagent"),
       ("native_lysis", "condition")])
check("native ligation receives double-stranded cDNA",
      graph.steps["native_ligate"].inputs[0].material, "native_second")
check("the study universal PCR receives ligated cDNA",
      graph.steps["native_universal_pcr"].inputs[0].material, "native_adapted")
check("native random priming follows universal PCR",
      graph.steps["native_random_pcr"].inputs[0].material, "native_amplified")
check("sequencing preserves the library made by random-priming PCR",
      graph.materials["native_library"].state is graph.materials["native_enriched_library"].state, True)
check("native selected molecular index is eight bases",
      [len(part) for part in plan.library if part.feature == rhapsody.UMI_FEATURE], [8])
check("three native label sections have no asserted widths",
      [part.length_bp for part in plan.library if part.feature in rhapsody.NATIVE_CLS], [None] * 3)
check("the Alpha Randomer reagent is not imported into the native graph",
      any(m.id == "randomer" for m in graph.materials.values()), False)
page = render()
check("inferred standard Illumina arms give the readout known ends", sequencing_end_problems(page), [])
check("every base-bearing native boundary segment is marked inferred",
      [part.inferred for part in plan.library.segments
       if part.name in ("P5 flow-cell arm", "Read 1 primer site", "Read 2 primer site'", "P7 flow-cell arm'")],
      [True] * 4)
check("Fan's nested-primer flank is the 3′ end of the inferred Read 2 site",
      rhapsody.il.TRUSEQ_READ2.endswith(rhapsody.FAN_NESTED_FLANK), True)
check("The Fan targeted MiSeq readout appears only in its folded precedent",
      page.index("paired 150-base MiSeq sequencing") >
      page.index("<summary>Fan’s CytoSeq bead and targeted-library precedent</summary>"), True)
check("the visible historical route keeps sequence in each reaction output", placeholder_outputs(page), [])
check.report()
