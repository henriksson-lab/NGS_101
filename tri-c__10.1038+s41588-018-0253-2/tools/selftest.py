#!/usr/bin/env python3
"""Check the local Tri-C library ligation boundaries."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check, Source, have
from chem import POST_LM_FORWARD, POST_LM_REVERSE, protocol_graph
from chemdraw import revcomp
import illumina as il
from storage import sources_root

checks = Check()
graph = protocol_graph()
adapter, substrate = graph.steps["adapter_ligation"].geometry.scenes
end = adapter.ligation_ends[0]
tail = adapter.strands[end.strand].segs[-1]
checks("The inferred donor end is a single 3′ dT", (end.polarity, tail.top, tail.inferred),
       ("3-prime", "T", True))
checks("The ligation scene preserves both 3′ dA substrate ends",
       [(e.owner, e.polarity) for e in substrate.ligation_ends],
       [("substrate", "3-prime"), ("substrate", "3-prime")])
checks("USER consumes the actual adapter-ligated DNA",
       graph.steps["user_treatment"].inputs[0].material, "adapter_ligated_dna")
closed = graph.materials["adapter_ligated_dna"].state
opened = graph.materials["user_treated_dna"].state
checks("USER opens the ligated hairpins", opened.closed is closed, True)
checks("The opened arms reconstruct the published adapter",
       opened.left.left_arm + "U" + opened.left.right_arm, il.NEBNEXT_HAIRPIN)
indexed = graph.materials["indexed_library"].state.strands["top"].segs
checks("The universal primer supplies the entire first indexed arm",
       indexed[0].top + indexed[1].top, il.NEBNEXT_UNIVERSAL_PRIMER)
checks("The opposite first-PCR arm retains a six-base indexed primer family",
       revcomp("".join(part.top for part in indexed[-3:])),
       il.P7 + "NNNNNN" + il.TRUSEQ_READ2)
final = graph.materials["sequencing_library"].state.strands["top"].segs
checks("The readout uses the same segments as the retained final library",
       tuple(graph.sequencing["sequencing_library"].library.segments), tuple(final))
checks("Capture enrichment preserves both indexed library ends",
       (final[0].top, final[-1].top), (indexed[0].top, indexed[-1].top))
for round_number in (1, 2):
    for replicate in (1, 2):
        step = graph.steps[f"post_capture_pcr_round{round_number}_replicate{replicate}"]
        geometry = step.geometry
        product = graph.materials[step.outputs[0]].state.strands["top"].segs
        checks(f"Round {round_number} aliquot {replicate} PCR uses flush contacts",
               (geometry.forward_hit.start, geometry.reverse_hit.end),
               (0, len(geometry.template.top())))
        checks(f"Round {round_number} aliquot {replicate} PCR retains both arms and insert",
               tuple(product), tuple(final))
manual = Source(sources_root() / HERE.parent.name / "s13007_019_0486_9.pdf.txt",
                "Schreiber et al., Plant Methods, original same-kit comparator")
if have(checks, manual, label="same-kit published Post-LM-PCR oligos"):
    text = "".join(manual.path.read_text().split()).replace("\u200b", "")
    checks("Same-kit publication prints both independently transcribed primer orders",
           (POST_LM_FORWARD in text, POST_LM_REVERSE in text), (True, True))
checks.report()
