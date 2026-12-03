"""Private downstream preparation from the author-deposited human WBC sample."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry
from protocol_graph import InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S
from protocol_handoff import declare_input_origin
from protocol_model import role

GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586"
GUIDE = "NEBNext Ultra II FS DNA Library Prep E7805/E6177, vendor workflow Figure 1"
FORWARD = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
REVERSE = "GCTCTTCCGATCT"


def adapter_duplex():
    stem = REVERSE[:-1]
    opposite = revcomp(stem)
    if not FORWARD.startswith(opposite):
        raise ValueError("The submitted adapter oligos must share the paired stem")
    sc = Scene()
    sc.strand("phosphorylated arm", [Segment("complementary stem", opposite),
                                   Segment("unpaired arm", FORWARD[len(opposite):])],
              mod5="Phos", mod3="ddC")
    sc.anneal("amino arm", [Segment("stem", stem), Segment("3′ dT", REVERSE[-1])],
              to="phosphorylated arm", pair=("stem", "complementary stem"),
              unpaired=("3′ dT",), mod5="AmMC6")
    sc.ligation_end("amino arm", "3′ dT", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def physical_recovery(graph, template, key, label):
    beads = graph.input(key + "_beads", label, K.SELECTION, source=GEO)
    retained = graph.product(key + "_retained", label + " retained preparation",
                             template.kind, state=template.state)
    other = graph.product(key + "_removed", "Separated bead-workup fractions", K.WASTE)
    graph.react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (beads, R.SELECTION)),
                (retained, other))
    graph.discard(other, "Physical SPRI separation with unquantified recovery and carryover")
    return retained


def protocol_graph():
    graph = ProtocolGraph("CapSeq — GSM8830586 downstream library component", authority=GEO)
    cdna = graph.input("cdna", "Amplified human white-blood-cell cDNA aliquot",
                       K.MOLECULAR, primary=True, source=GEO)
    declare_input_origin(graph, cdna, stage="Amplified capsule-derived cDNA before fragmentation",
                         source=GEO, limitation="Upstream capsule and cDNA preparation not validated for this component.",
                         version="September 2025 GEO sample record", title="CapSeq human white-blood-cell sample", url=GEO)
    fs_mix = graph.input("fs_mix", "NEBNext Ultra II FS E7805S enzyme mix", K.CATALYST, source=GEO)
    fs_buffer = graph.input("fs_buffer", "NEBNext FS reaction buffer and source thermal program",
                            K.CONDITION, source=GEO)
    fragments = graph.product("fragments", "Fragmented amplified cDNA", K.MOLECULAR)
    graph.react("fragment", "Fragment amplified cDNA using the sample-specific FS program",
                S.FRAGMENTATION, ((cdna, R.TEMPLATE), (fs_mix, R.CATALYST),
                                  (fs_buffer, R.CONDITION)), (fragments,))
    region = Construct([role("amplified cDNA insert; exact sequence and barcodes unassigned")])
    prepared = dA_tailed_scene(repair_and_dA_tail(region, inferred=True),
                               label="Inferred end-repaired, dA-tailed representative")
    tailed = graph.product("tailed", "End-repaired and dA-tailed cDNA", K.MOLECULAR,
                           state=prepared, source=GUIDE, inferred=True)
    graph.react("end_prepare", "INFERRED — the same FS mix repairs ends and adds 3′ dA",
                S.END_REPAIR, ((fragments, R.TEMPLATE), (fs_mix, R.CATALYST),
                               (fs_buffer, R.CONDITION)), (tailed,))
    selected = physical_recovery(graph, tailed, "before_ligation", "0.6×–0.8× SPRIselect")
    duplex = adapter_duplex()
    donor = graph.input("adapter", "Annealed author-ordered /5Phos/–/3ddC/ and /5AmMC6/ adapter",
                        K.ADAPTER, state=duplex, source=GEO)
    ligase = graph.input("ligation_mix", "NEBNext Ultra II ligation master mix", K.CATALYST, source=GEO)
    enhancer = graph.input("ligation_enhancer", "NEBNext ligation enhancer", K.CONDITION, source=GEO)
    adapted = Scene()
    adapted.strand("adapter-bearing representative", [
        role("adapter-derived end; full covalent junction unassigned"),
        role("selected cDNA fragment; barcodes and insert unassigned"),
        role("opposite adapter-derived end; full covalent junction unassigned"),
    ])
    ligated = graph.product("ligated", "Adapter-ligated preparation", K.MOLECULAR, state=adapted)
    graph.react("ligate", "Ligate the custom adapter to the dA-tailed cDNA",
                S.LIGATION, ((selected, R.TEMPLATE), (donor, R.STRUCTURAL),
                             (ligase, R.CATALYST), (enhancer, R.CONDITION)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", prepared, duplex,
                    statement="The deposited strands pair over a 12-base stem and leave one 3′ dT. "
                              "The named kit end-preparation mode supplies opposed 3′ dA overhangs."))
    recovered = physical_recovery(graph, ligated, "after_ligation", "0.8× SPRI")
    forward = graph.input("forward_index", "Forward indexing primer cited in Table S25",
                          K.OLIGO, source=GEO)
    reverse = graph.input("reverse_index", "Reverse indexing primer cited in Table S25",
                          K.OLIGO, source=GEO)
    pol = graph.input("pcr_mix", "2× KAPA HiFi HotStart ReadyMix", K.CATALYST, source=GEO)
    copied = graph.product("indexed", "Indexed library preparation", K.LIBRARY)
    graph.react("index_pcr", "Amplify with the two Table S25 primers for 12 cycles",
                S.PCR, ((recovered, R.TEMPLATE), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL), (pol, R.CATALYST)), (copied,),
                geometry=PCRGeometry.unavailable(
                    recovered.state, reason="Table S25 remains inaccessible; exact primer and index geometry are open."))
    library = physical_recovery(graph, copied, "after_pcr", "0.6×–0.8× SPRIselect")
    graph.sequence(library, SequencingPlan(acquired_roles=("Read 1", "Read 2"),
                   limitation="GEO NextSeq 2000 paired-end. Acquired cycles and exact primers remain open."))
    return graph
