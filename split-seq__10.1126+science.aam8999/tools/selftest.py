#!/usr/bin/env python3
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import splitseq  # noqa:F401,E402
from checks import Check, Source, have  # noqa:E402
from storage import sources_root  # noqa:E402
import re
from chemdraw import revcomp  # noqa:E402
check = Check()
graph = splitseq.protocol_graph()
first = graph.steps["bc0108_first"].geometry
second = graph.steps["bc0062_copy"].geometry
check("BC_0108 lands first on the template-switch product",
      (first.template.name, first.anneal_nt),
      ("template-switched SPLiT-seq native single strand", len(splitseq.BC_0108)))
check("BC_0062 lands on the BC_0108 copy",
      (second.template.name, second.anneal_nt),
      ("first BC_0108-derived copy", len(splitseq.BC_0062)))
for round_number, previous in ((2, "round1_cdna"), (3, "round2_cdna")):
    ligation = graph.steps[f"ligate_round{round_number}"]
    selected = graph.materials[ligation.inputs[0].material]
    pool = graph.steps[f"pool_round{round_number - 1}"]
    check(f"Round {round_number} takes the retained cDNA through pooling and redistribution",
          (selected.id, selected.state is graph.materials[previous].state,
           [port.material for port in pool.inputs]),
          (f"round{round_number}_selected_well", True,
           [previous if round_number == 2 else "round2_blocked_well",
            f"other_round{round_number - 1}_products"]))
tagged = graph.materials["tagged_cdna"].state
check("the selected S5 fragment leaves a nine-base stagger opposite the short partner",
      tagged.strands["S5 short partner"].col - tagged.strands["round-3 end"].end(),
      splitseq.nx.TAGMENTATION_GAP)
template = graph.materials["neutralized_cdna"].state
check("neutralization preserves the selected cut product", template is tagged, True)
library = graph.materials["library"].state
check("computed library incorporates both whole terminal PCR primers",
      (library.top().startswith(splitseq.SPLIT_LIBRARY_FWD),
       library.top().endswith(revcomp(splitseq.SPLIT_LIBRARY_REV))), (True, True))
check("the computed barcode-side read starts at the retained UMI",
      splitseq.sp.locate(library, splitseq.SPLIT_SEQ_PRIMERS[1]).reads_from, "UMI")
retained = graph.materials["recovered_library"]
check("the sequenced library retains the final PCR duplex after its physical recovery",
      (retained.state is library, graph.sequencing[retained.id].read_lengths),
      (True, splitseq.SPLIT_READ_LENGTHS))
source = Source(sources_root() / HERE.parent.name / "biostudies_NIHMS1581077-supplement-Supp_Combined.pdf.txt",
                "Rosenberg et al. 2018 published Supplementary Materials p. 5")
if have(check, source, label="recovered original SPLiT-seq Methods"):
    methods = source.path.read_text().split("Illumina Sequencing", 1)[1]
    matches = re.search(r"Read 1 \((\d+) nt\).*?Read 2 \((\d+) nt\).*?index read \((\d+) nt\)",
                        methods, flags=re.DOTALL)
    check("all three declared read lengths agree with the published Methods",
          tuple(map(int, matches.groups())) if matches else None,
          tuple(splitseq.SPLIT_READ_LENGTHS.values()))
check.report()
