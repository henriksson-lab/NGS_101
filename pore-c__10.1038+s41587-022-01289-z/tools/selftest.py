#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
import pore_c as P
from build_page import render
from checks import Check
from presentation_audit import measure, sequencing_end_problems
c=Check(); c.section('Pore-C source transcription')
c('NlaIII recognition site',P.NLAIII.site,'CATG')
c('NlaIII produces a 3-prime cohesive end',P.NLAIII.end,'3-prime')
c('example is multiway',sum(s.name.startswith('contact fragment') for s in P.CONCATEMER),3)
for fragment, expected in (
    ("A", (("top", "3-prime"),)),
    ("B", (("bottom", "3-prime"), ("top", "3-prime"))),
    ("C", (("bottom", "3-prime"),)),
):
    precursor = P.chromatin_locus(fragment)
    source_sites = tuple(seg.top for seg in precursor if seg.name.endswith("NlaIII site"))
    c(f"fragment {fragment} has a precursor CATG for each displayed end",
      source_sites, (P.NLAIII.site,) * len(expected))
    c(f"fragment {fragment} retains its body across digestion and ligation",
      all(segment in precursor and segment in P.CONCATEMER for segment in P.fragment_body(fragment)), True)
    ends = P.restriction_fragment_scene(fragment).ligation_ends
    c(f"fragment {fragment} presents the facing NlaIII ends", tuple((end.strand, end.polarity) for end in ends), expected)
graph = P.protocol_graph()
c("NlaIII receives the crosslinked chromatin after permeabilization, denaturation and quench",
  (tuple(port.material for port in graph.steps["prepare_chromatin_for_digest"].inputs),
   graph.steps["digest"].inputs[0].material),
  (("chromatin", "permeabilization_buffer", "chromatin_denaturant", "chromatin_sds_quench"),
   "digestible_chromatin"))
c("Phenol–chloroform uses the transferred post-reversal mixture and tube rinse",
  (graph.steps["transfer_extraction_input"].inputs[0].material,
   graph.steps["extract_concatemer"].inputs[0].material,
   graph.materials["transferred_concatemer"].state is graph.materials["released_concatemer"].state),
  ("released_concatemer", "transferred_concatemer", True))
recovered = graph.materials["library"].state
loaded = graph.materials["loaded_library"].state
c("loading retains the recovered library state", loaded is recovered, True)
c("the Rev T pre-ligation Qubit aliquot is separate from the AMX ligation input",
  (graph.steps["allocate_end_prepared_dna"].outputs,
   graph.steps["quantify_end_prepared_dna"].inputs[0].material,
   graph.steps["adapter_ligation"].inputs[0].material,
   graph.materials["preligation_concatemer"].state is graph.materials["cleaned_tailed_concatemer"].state),
  (("preligation_concatemer", "endprep_qc_aliquot"), "endprep_qc_aliquot", "preligation_concatemer", True))
c("the Rev AJ Qubit aliquot and retained loading stock are separate",
  (graph.steps["allocate_adapted_library_qc"].outputs,
   graph.steps["quantify_adapted_library"].inputs[0].material,
   graph.steps["allocate_minion_library"].inputs[0].material,
   graph.steps["prepare_minion_library"].inputs[0].material),
  (("retained_adapted_library", "adapted_library_qc"), "adapted_library_qc",
   "retained_adapted_library", "minion_loading_aliquot"))
c("the flow-cell priming mix is separate from the adapted DNA preparation",
  (graph.steps["prime_minion"].inputs[1].material,
   tuple(port.material for port in graph.steps["finish_minion_priming"].inputs),
   graph.steps["prepare_minion_library"].inputs[1].material,
   tuple(port.material for port in graph.steps["load_minion"].inputs)),
  ("first_minion_flush", ("minion_first_primed", "second_minion_flush"),
   "minion_loading_mix", ("minion_loading_input", "primed_minion")))
c("pore-entry strand is carried from the recovered library into the flow cell",
  list(graph.sequencing["loaded_library"].library), list(recovered.strands["top"].segs))
c("the loaded library keeps the concatemer insert between two inferred AMX arms",
  [part.top for part in loaded.strands["top"].segs],
  [P.DORADO_FRONT[:5], P.AMX_TOP_ARM, "T", *(part.top for part in P.CONCATEMER.segments), "A", P.AMX_BOTTOM_ARM])
c("the inferred AMX arm is supported by both Dorado LSK109 motifs", P.DORADO_MOTIF_SUPPORT, True)
c("the unpublished motor-bearing leader stays a 5′ label before the Dorado AATGT bases",
  (bool(loaded.strands["top"].mod5), loaded.strands["top"].segs[0].top), (True, P.DORADO_FRONT[:5]))
page = render()
readout = page.split('id="sequencing-readout"', 1)[1].split('<details>', 1)[0]
c("readout distinguishes deposited runs, unknown basecalling treatment and whole-read filtering",
  all(text in readout for text in ("13 NlaIII MinION runs", "Guppy 3.4.0rc3", "adapter trimming settings",
                                   "Guppy can trim adapter signal before calling bases",
                                   "keeping or rejecting whole reads")), True)
c("later adapter recognition is separate from the native AMX and Guppy boundaries",
  all(text in readout for text in ("Dorado 2.1.0", "front and rear adapter recognition",
                                   "physical AMX boundaries and Guppy trimming remain unresolved")), True)
c("production steps display carried sequence", measure(page)["visible_placeholder_outputs"], [])
c("readout strand has known inferred arm ends at both view edges",
  sequencing_end_problems(page), [])
c.report()
