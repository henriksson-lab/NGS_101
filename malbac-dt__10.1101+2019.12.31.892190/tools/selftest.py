#!/usr/bin/env python3
"""Check the source-qualified original MALBAC and Nextera intervals."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from build_page import render_page
from checks import Check, Source, have
from readout_order import early_output_views
from storage import sources_root

checks = Check()
graph = chem.protocol_graph()
source = Source(sources_root() / HERE.parent.name / "Chapman-2015-PLOS-e0120889.pdf.txt",
                "Original Chapman 2015 Primer sequences")
if have(checks, source):
    text = ''.join(source.path.read_text().split())
    checks("Named predecessor prints the common 27 bases and the seven-position random family",
           all(sequence in text for sequence in (chem.GAT_COMMON, chem.GAT_RANDOM_STOCK.top())), True)
copy = graph.materials["original_looped"].state.strands["GAT-initiated copy"].segs
checks("Candidate GAT-initiated copy retains common handle and seven random positions",
       (copy[0].top, copy[1].top), (chem.GAT_COMMON, "N" * 7))
tagged = graph.materials["original_tagged"].state.strands["cDNA"].segs
finished = graph.materials["original_finished"].state.strands["cDNA"].segs
checks("The selected tagmented strand carries S5 then the entire mosaic end",
       tuple(tagged[:2]), chem.S5_PARTS)
checks("Tru2 primer adds the identifier-side priming region before Tn5",
       tuple(finished[:6]), tuple(reversed(chem.original_identifier_side())))
checks("Selected Tn5 product retains the original Tru2 identifier-side order",
       tuple(tagged[3:]), chem.original_identifier_side())
checks("The original tagged precursor has a native tagmentation reaction",
       graph.steps["original_tagment"].kind, chem.StepKind.TAGMENTATION)
checks("The inferred gap-repair product feeds the original library PCR",
       (graph.steps["original_repair_gap"].inputs[0].material,
        graph.steps["original_library_pcr"].inputs[0].material),
       ("original_tagged", "original_repaired"))
plan = graph.sequencing["original_library"]
checks("Original U2OS record assigns two acquired reads", plan.acquired_roles, ("Read 1", "Read 2"))
checks("Compatible Nextera Read 1 enters the endogenous insert",
       chem.sp.locate(plan.library, plan.primers[0]).reads_from, "Transcribed endogenous insert")
checks("The original S5XX-derived flow-cell arm survives into the readout",
       plan.library.top().startswith(chem.P5), True)
checks("Only library PCR adds the sample-index region beyond the retained Tru2 side",
       (tuple(plan.library.segments[-8:-2]), plan.library.segments[-2].feature),
       (chem.original_identifier_side(), chem.IX))
checks("The selected PCR product retains its state on the HiSeq handoff",
       graph.materials["original_prepared_library"].state is graph.materials["original_library"].state, True)
checks("The recovered library feeds the HiSeq handoff after post-PCR bead selection",
       (graph.steps["original_recover_library"].inputs[0].material,
        graph.steps["original_library_to_hiseq"].inputs[0].material),
       ("original_prepared_library", "original_recovered_library"))
checks("The selected HiSeq archive layout is recorded separately from instrument cycle claims",
       (plan.deposited_reads, plan.read_lengths), ((chem.U2OS_DEPOSIT,), {}))
checks("The sequencing view follows both library routes and their disclosed details",
       early_output_views(render_page()), ())
checks("The automated K562 model preserves its separate primer scope",
       graph.sequencing["automated_library"].primers, ())
checks.report()
