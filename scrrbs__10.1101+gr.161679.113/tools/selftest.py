from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import scrrbs as S
import seqprimers as sp
from checks import Check

c = Check()
g = S.protocol_graph()
plan = g.sequencing["qc_released_library"]
c("First PCR geometry uses recovered U-bearing input",
  g.steps["library_pcr"].geometry.template is g.materials["purified"].state, True)
c("Second PCR geometry uses actual first-round transfer",
  g.steps["second_pcr"].geometry.template is g.materials["second_template"].state, True)
c("Only the paired mates are source-declared", plan.acquired_roles, ("Read 1", "Read 2"))
c("Archived read lengths are separate from assigned instrument cycles",
  (plan.deposited_reads[0].reads, dict(plan.read_lengths)), ((("Read 1", 101), ("Read 2", 101)), {}))
c("tRNA is independent of DNA in the recovered scene",
  len(g.materials["purified"].state.strands), 5)
c("The selected input is uracil-bearing after desulfonation",
  [part.top for part in g.materials["purified"].state.strands["mouse genomica"].segs
   if part.name in {"MspI 5′ cohesive end", "retained right genomic base",
                    "Klenow fill-in (ordinary dCTP)"}], ["UG", "U", "UG"])
c("Both PCR outputs carry the retained sequencing architecture",
  all(g.materials[key].chemical_state is plan.library for key in ("first_pcr", "amplified")), True)
c("The original mouse sample carries the read-through-supported index",
  plan.library.get("Sample index").top, "CAGATC")
c("Both full TruSeq read primers land",
  sum(bool(sp.locate(plan.library, primer)) for primer in plan.primers), 2)
c.report()
