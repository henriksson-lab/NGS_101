#!/usr/bin/env python3
"""Source checks for read minima, parser prefix, and inherited ligation tips."""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import sources_root
import scsprite as M
import seqprimers as sp
from build_page import render
from checks import Check,Source,have
from presentation_audit import Presentation
from protocol_graph import InputRole
c=Check()
bundle=sources_root()/"scsprite__10.1101+2020.08.11.242081"
article=Source(bundle/"PMC11588347_PMC11588347.xml.txt",M.SOURCE)
if have(c,article,label="original published read requirements"):
    source=re.search(r"at least (\d+) bp in Read 1.*?and (\d+) bp in Read 2",article.path.read_text())
    c("published read minima located",source is not None)
    if source:c("read minima follow original",tuple(M.READ_MINIMUMS.values()),tuple(map(int,source.groups())))
first=Source(bundle/"author_config_dpm6_y-stag_scSPRITE.txt","author original parser configuration")
second=Source(bundle/"author_config_dpm6_y-stag_scSPRITE2.txt","author alternate parser configuration")
if have(c,first,second,label="original alternate parser prefix"):
    def dpm(p):
        return {fields[1]:fields[2] for line in p.read_text().splitlines() if (fields:=line.split()) and fields[0]=="DPM"}
    a,b=dpm(first.path),dpm(second.path)
    c("all original alternate DPM patterns use the displayed prefix",bool(a) and a.keys()==b.keys() and all(b[k]==M.PARSER_PREFIX+a[k] for k in a))
table = Source(sources_root() / "sprite__10.1016+j.cell.2018.05.024" / "caltech_mmc5.xlsx.txt",
               "original SPRITE Supplementary Table S5")
if have(c, table, label="Table S5 representative ligating tips"):
    oligos = {}
    for line in table.path.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[-1].startswith("/5Phos/"):
            oligos[fields[1]] = fields[-1].removeprefix("/5Phos/")
    expected = ("DPM6bot1", "Odd2Top1", "Odd2Bo1", "Even2Top1", "Even2Bo1")
    c("all five representative ligating oligos located", all(name in oligos for name in expected))
    if all(name in oligos for name in expected):
        c("DPM genomic overhang follows Table S5", M._DPM_GENOMIC, oligos["DPM6bot1"][-1:])
        c("five 5′ cohesive tips follow Table S5",
          (M._DPM_OUT, M._ODD_IN, M._ODD_OUT, M._EVEN_IN, M._EVEN_OUT),
          tuple(oligos[name][:7] for name in expected))
    c("DPM contact reference preserves the original 3′ spacer",
      oligos.get("Plate6-A1"), M._DPM_TOP_A1 + "/3SpC3/")
graph = M.protocol_graph()
pcr_inputs = {port.material: port.role for port in graph.steps["library_pcr"].inputs}
c("PCR models the unresolved stock, dNTPs and the nonstructural EvaGreen reporter",
  (graph.materials["q5_master_mix"].inferred, pcr_inputs["pcr_nucleotides"], pcr_inputs["evagreen"]),
  (True, InputRole.NUCLEOTIDES, InputRole.CONDITION))
for key in ("digested_nuclei", "washed_tailed_nuclei"):
    scene = graph.materials[key].state
    c(f"{key} retains both restriction-derived 5′ phosphates",
      tuple(strand.mod5 for strand in scene.strands.values()), ("p", "p"))
retained = graph.materials["six_tagged_complexes"].state.strands["retained strand"].segs
c("The carried DPM-bottom interval meets the inherited genomic cut flank",
  next(part.top for part in retained if part.name == "Inherited 5′ HpyCH4V cut flank"), "CA")
plan = graph.sequencing["library"]
hit = sp.locate(plan.library, plan.primers[0])
c("The compatible Read 2 primer can enter the Y-even region",
  hit is not None and hit.reads_from == "Y-even tag", True)
c("The distal end is an inferred P5 plus Read 1 arm copy, not an assigned study primer",
  tuple((x.name, x.inferred) for x in plan.library.segments[-2:]),
  (("Inferred Read 1 arm complement", True), ("Inferred P5 complement", True)))
layout, = plan.deposited_reads
c("The matched archive specifies stored lengths separately from the publication minimum",
  (layout.accession, layout.reads, plan.read_lengths, plan.read_length_basis),
  (M.ARCHIVE_RUN, (("Read 1", 150), ("Read 2", 150)), {"Read 2": 95}, "minimum"))
c("Size selection accepts diluted PCR products and supplies the eluate for sequencing",
  (graph.steps["dilute_for_gel"].inputs[0].material,
   graph.steps["gel_select"].inputs[0].material,
   graph.steps["extract_gel_library"].inputs[0].material,
   graph.steps["allocate_library_qc"].inputs[0].material),
  ("amplified", "diluted_library", "gel_slice", "gel_library_eluate"))
page = render()
presentation = Presentation()
presentation.feed(page)
presentation.close()
(_, route), = presentation.open_workflows()
c("The open route separates amplification, gel selection, recovery and submission",
  [group["label"] for group in route["groups"][-4:]],
  ["Amplify the six-tag library in the 14-cycle real-time PCR", "Run the E-gel and excise the desired interval",
   "Purify the gel fraction on a column and elute in water", "Submit the retained library for paired-end sequencing"])
c("The open route includes nucleus selection and derives its sequencing endpoint from the graph",
  ("Withdraw 1,500 nuclei for spatial-complex indexing" in [group["label"] for group in route["groups"]],
   route["sequencing_endpoint"]), (True, "true"))
c.report()
