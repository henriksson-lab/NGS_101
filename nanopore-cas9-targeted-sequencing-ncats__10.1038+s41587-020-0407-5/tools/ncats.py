"""Molecular model for nanopore Cas9-targeted sequencing (nCATS)."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      annotation_rows, complement_segments, revcomp)
from endprep import LigationJunction, dA_tailed_scene, repair_and_dA_tail
from selective_ligation import dephosphorylate_then_cut
from adapter_ligation import reported_adapter_end
from protocol_graph import (AnnotationSlot, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

def seg(name, top, tag=None, **kw): return Segment(name, top, tag, **kw)


# Supplementary Table 1, gpx1_fwd1. Keep only the published human spacer.
GPX1_SPACER_DNA = "GCAAGGAGGGGTCAATCACC"
GPX1_SPACER = GPX1_SPACER_DNA.replace("T", "U")


def guide_target_region():
    sc = Scene()
    sc.strand("target", [seg("local GPX1 DNA complement", revcomp(GPX1_SPACER),
                             inferred=True)], label="Representative human GPX1 target interval")
    sc.anneal("guide", [seg("published gpx1_fwd1 spacer", GPX1_SPACER)],
              to="target", pair=("published gpx1_fwd1 spacer", "local GPX1 DNA complement"),
              label="Guide RNA spacer")
    return sc


# Supplementary Table 1: gpx1_fwd1 (+ strand, chr3:49352525) and gpx1_rev1 (- strand,
# chr3:49366169) face each other across the GPX1 target. SpCas9 cleaves 3 bp upstream of its
# NGG PAM, so each retained end begins with the last three spacer bases and the PAM. This is a
# representative inferred locus; the PAM N is the genomic base that the source does not print.
GPX1_REV1 = "TAACTTCACCTAGATCCTAT"
CUT_SIDE_LEFT = GPX1_SPACER_DNA[17:]
CUT_SIDE_RIGHT = revcomp(GPX1_REV1[17:])


def _cut_end(name, bases, tag):
    return seg(name, bases, tag, inferred=True,
               note="Representative GPX1 end: last three spacer bases at the Cas9 cut, "
                    "assuming a blunt cut 3 bp from the PAM.")


GENOME = Construct([
    seg("left genomic flank", "X"*22, placeholder=True),
    seg("left Cas9 target PAM-distal 17 nt", GPX1_SPACER_DNA[:17], "me", inferred=True),
    _cut_end("left cut-side spacer bases", CUT_SIDE_LEFT, "me"),
    seg("left PAM N", "N", placeholder=True),
    seg("left PAM GG", "GG", inferred=True),
    seg("region of interest", "X"*44, placeholder=True, length_bp=20000),
    seg("right PAM CC", "CC", inferred=True),
    seg("right PAM N", "N", placeholder=True),
    _cut_end("right cut-side spacer bases", CUT_SIDE_RIGHT, "me"),
    seg("right Cas9 target PAM-distal 17 nt", revcomp(GPX1_REV1[:17]), "me", inferred=True),
    seg("right genomic flank", "X"*22, placeholder=True),
], name="high-molecular-weight genomic DNA")

DEPHOSPHORYLATED = GENOME

CUT_TARGET = Construct([
    GENOME.segments[2], GENOME.segments[3], GENOME.segments[4], GENOME.segments[5],
    GENOME.segments[6], GENOME.segments[7], GENOME.segments[8],
], name="Cas9-flanked target")

SELECTIVE_ENDS = dephosphorylate_then_cut(GENOME, CUT_TARGET)

# Taq adds dA only after Cas9 has exposed ligatable, phosphorylated ends.  The shared
# end-prep object derives opposed 3' A overhangs from the target rather than drawing them.
DA_TARGET = repair_and_dA_tail(CUT_TARGET)

TA_JUNCTION = LigationJunction("T", "A")

# Inferred SQK-LSK109 AMX ends (standard ONT chemistry, 2026-12-20 rule).  The cited
# protocols.io V.2 names the LSK109 Adapter Mix (AMX).  ONT Dorado 2.1.0 custom-primer
# documentation prints the SQK-LSK109 read-start motif AATGTACTTCGTTCAGTTACGTATTGCT and
# read-end motif AGCAATACGTAACTGAACGAAGT.  The rear motif is the insert dA followed by the
# reverse complement of the front motif's ACTTCGTTCAGTTACGTATTGC, so that interval is the
# AMX duplex arm and the front motif's last T is the adapter 3' dT.  These are vendor
# software recognition templates, not oligo orders; ONT does not publish the rest of the
# motor-bearing leader, the motor protein or the adapter modifications.
DORADO_LSK109_EXAMPLE = "https://software-docs.nanoporetech.com/dorado/2.1.0/barcoding/custom_primers/"
DORADO_FRONT = "AATGTACTTCGTTCAGTTACGTATTGCT"
DORADO_REAR = "AGCAATACGTAACTGAACGAAGT"
AMX_TOP_ARM = DORADO_FRONT[5:-1]
AMX_LEADER_BASES = DORADO_FRONT[:5]
if not (DORADO_FRONT.endswith(AMX_TOP_ARM + TA_JUNCTION.adapter_overhang)
        and DORADO_REAR == TA_JUNCTION.insert_overhang + revcomp(AMX_TOP_ARM)):
    raise ValueError("Dorado LSK109 front and rear motifs no longer define one AMX arm")
AMX_UNDISCLOSED = "[motor protein + leader and spacers; ONT does not publish them]"
FINAL_LIBRARY = Construct([
    seg("left AMX arm (inferred)", AMX_TOP_ARM, "r2", inferred=True),
    seg("left T:A junction", TA_JUNCTION.adapter_overhang, bottom=TA_JUNCTION.insert_overhang,
        inferred=True),
    *CUT_TARGET.segments,
    seg("right A:T junction", TA_JUNCTION.insert_overhang, bottom=TA_JUNCTION.adapter_overhang,
        inferred=True),
    seg("right AMX arm (inferred)", revcomp(AMX_TOP_ARM), "r2", inferred=True),
], name="nCATS target library")

def rows(con, label=""):
    unknown=tuple(s.name+"'" for s in con if s.is_role_token())
    return [*Scene.duplex(list(con),label=label,unpaired=unknown).rows(),*annotation_rows(con)]

def end_state_rows(con, label, mod5):
    top=list(con); bottom=complement_segments(top)
    sc=Scene(); sc.strand("top",top,label=label,mod5=mod5)
    sc.anneal("bottom",bottom,to="top",pair=(top[0].name+"'",top[0].name),
              label=label,mod5=mod5)
    return [*sc.rows(),*annotation_rows(con)]

def final_rows():
    """Both inferred AMX ends of one doubly adapted target molecule.

    Each strand carries the inferred AMX arm and dT ligated to the target dA.  The Dorado
    front template supplies the AATGT start of each top strand, drawn without a partner
    because ONT does not publish the partner strand beyond the arm.  The leader, spacers and
    motor stay a 5' label (class e).
    """
    body = list(FINAL_LIBRARY)
    left_lead = seg("left AMX AATGT start (inferred)", AMX_LEADER_BASES, "r2", inferred=True)
    right_lead = seg("right AMX AATGT start (inferred)", AMX_LEADER_BASES, "r2", inferred=True)
    label = "Doubly AMX-adapted nCATS target, inferred"
    sc = Scene()
    sc.strand("top", [left_lead, *body], label=label, mod5=AMX_UNDISCLOSED)
    sc.anneal("bottom", [right_lead, *complement_segments(body)], to="top",
              pair=(body[0].name + "'", body[0].name), label=label, mod5=AMX_UNDISCLOSED)
    sc.junction("top", "left T:A junction", CUT_TARGET.segments[0].name, "Inferred AMX ligation bond")
    sc.junction("top", CUT_TARGET.segments[-1].name, "right A:T junction", "Inferred AMX ligation bond")
    return [*sc.rows(), *annotation_rows(FINAL_LIBRARY)]

INITIAL_NAME = "High-molecular-weight genomic DNA"
INITIAL_ROWS = tuple(end_state_rows(GENOME,"gDNA","p"))

def workflow():
    wf=Workflow(MolecularState(INITIAL_NAME,INITIAL_ROWS))
    wf.react("Quick CIP dephosphorylation",end_state_rows(DEPHOSPHORYLATED,"old ends","OH"),
             note="Pre-existing DNA ends lose the 5-prime phosphate required for ligation.")
    wf.react("INFERRED — published guide spacer pairs at the human target",
             guide_target_region().rows(),
             note="Local GPX1 spacer contact from Supplementary Table 1. The opposite flank and complete occupied complex remain open.")
    wf.react("Cas9–guide RNP cleavage around the target",end_state_rows(SELECTIVE_ENDS.selected_fragment,"fresh cuts","p"),
             note="Fresh cuts retain ligatable 5-prime phosphates; the old ends remain blocked.")
    wf.react("Taq adds one 3′ dA to the fresh ends",dA_tailed_scene(DA_TARGET).rows(),
             note="A-tailing prepares the newly exposed target ends for ONT adapter ligation.")
    wf.react("INFERRED — AMX arms ligate to the Cas9-created dA ends",final_rows(),
             note="Adapters preferentially ligate at Cas9-created, phosphorylated ends; AMX arm bases are inferred from ONT Dorado SQK-LSK109 motifs.")
    return wf

def protocol_graph():
    source="Defining source: https://doi.org/10.1038/s41587-020-0407-5"
    graph=ProtocolGraph("nCATS",authority=source)
    genome=graph.input("genome","high-molecular-weight genomic DNA",MaterialKind.BIOLOGICAL,
                       state=GENOME,primary=True)
    cip=graph.input("cip","Quick CIP phosphatase (NEB M0508) in CutSmart",MaterialKind.CATALYST)
    blocked=graph.product("dephosphorylated_genome","genomic DNA with blocked pre-existing ends",
                          MaterialKind.MOLECULAR,state=DEPHOSPHORYLATED)
    cip_cond=graph.input("cip_condition","37 °C 10 min; 80 °C 2 min inactivation",MaterialKind.CONDITION)
    graph.react("dephosphorylate","Dephosphorylate all pre-existing DNA ends",
                StepKind.DEPHOSPHORYLATION,
                ((genome,InputRole.TEMPLATE),(cip,InputRole.CATALYST),(cip_cond,InputRole.CONDITION)),(blocked,))
    guides=graph.input("guides","pooled IDT crRNA:tracrRNA duplexes on complementary strands flanking the target (Supplementary Table 1)",
                       MaterialKind.OLIGO)
    cas9=graph.input("cas9","HiFi Cas9 Nuclease V3 (IDT) preassembled as RNP",MaterialKind.CATALYST)
    target=graph.product("cut_target","target fragment with fresh phosphorylated Cas9 ends",
                         MaterialKind.MOLECULAR,state=SELECTIVE_ENDS.selected_fragment)
    flanks=graph.product("blocked_flanks","off-target and old-ended genomic material",
                         MaterialKind.WASTE)
    graph.react("cas9_cut","Cut around the target with Cas9-guide RNPs",StepKind.DIGESTION,
                ((blocked,InputRole.TEMPLATE),(guides,InputRole.STRUCTURAL),
                 (cas9,InputRole.CATALYST)),(target,flanks))
    graph.discard(flanks,"old genomic ends remain dephosphorylated; at each cut Cas9 stays bound on the 5′ side of the gRNA, so ligation is preferential on the 3′ side (Results)")
    taq=graph.input("taq","Taq DNA polymerase (NEB M0267) with dATP, added with the RNP",MaterialKind.CATALYST)
    tailed=graph.product("a_tailed_target","dA-tailed Cas9 target fragment",MaterialKind.MOLECULAR,
                         state=dA_tailed_scene(DA_TARGET))
    tail_cond=graph.input("da_tail_condition","72 °C 5 min, same tube",MaterialKind.CONDITION)
    graph.react("da_tail","Add one 3-prime dA to newly cut target ends",StepKind.TAILING,
                ((target,InputRole.TEMPLATE),(taq,InputRole.CATALYST),(tail_cond,InputRole.CONDITION)),(tailed,))
    adapter=graph.input("ont_adapter","SQK-LSK109 Adapter Mix (AMX), arm inferred from ONT Dorado LSK109 motifs",
                        MaterialKind.ADAPTER,inferred=True,
                        source=source+"; arm bases: "+DORADO_LSK109_EXAMPLE+" (ONT does not publish the motor-bearing leader)")
    ligase=graph.input("ligase","Quick Ligase (NEB M2200) in LSK109 ligation buffer",MaterialKind.CATALYST)
    ligated=graph.product("ligated",FINAL_LIBRARY.name+" in ligation reaction",MaterialKind.MOLECULAR,inferred=True,
                          source=source+"; AMX arm inferred from "+DORADO_LSK109_EXAMPLE)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,inferred=True,
                          source=source+"; AMX arm inferred from "+DORADO_LSK109_EXAMPLE)
    geometry=reported_adapter_end(
        "SQK-LSK109 Adapter Mix (AMX)",kind="cohesive",polarity="3-prime",
        terminal_sequence=TA_JUNCTION.adapter_overhang,inferred=True,
        substrate_scenes=(dA_tailed_scene(DA_TARGET),),
        statement="The nCATS workflow dA-tails fresh Cas9 ends before LSK109 adapter ligation, establishing a 3'-dT/3'-dA junction.")
    graph.react("adapter_ligation","Ligate LSK109 adapters preferentially to fresh Cas9 ends",
                StepKind.LIGATION,
                ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(ligated,),geometry=geometry)
    beads=graph.input("ampure","0.3× AMPure XP with two LSK109 Long Fragment Buffer washes; Elution Buffer",
                      MaterialKind.SELECTION)
    bead_waste=graph.product("bead_supernatant","unbound adapters, short fragments and ligation reagents",
                             MaterialKind.WASTE)
    graph.react("bead_cleanup","Recover adapted DNA on 0.3× AMPure XP and elute",StepKind.CLEANUP,
                ((ligated,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(library,bead_waste))
    graph.discard(bead_waste,"is removed with the bead supernatant and LFB washes")
    graph.sequence(library,SequencingPlan(
        limitation="Nanopore sequencing is primer-free; the motor loaded on the 5′ AMX leader meters the strand through the pore. ONT does not publish the AMX leader 5′ of the Dorado AATGT bases, its spacers, motor protein or modifications.",
        acquired_roles=("Sequencing output",),
        read_uses={"Sequencing output":"include"}))
    graph.declare_reviewed_scope((
        "genome","cip","cip_condition","dephosphorylate","guides","cas9","cas9_cut","taq",
        "da_tail_condition","da_tail","ont_adapter","ligase","adapter_ligation","ampure","bead_cleanup",
        "library"),source)
    graph.annotate(SourceDiscrepancy(
        target="cas9_cut",title="Cas9 cleavage time differs between article and detailed protocol",
        claims=(
            SourceClaim("Published article Online Methods, Cas9 Cleavage and Library Prep (PMC7145730)",
                        "Incubated at 37 °C for 20 min for Cas9 cleavage, then 72 °C 5 min."),
            SourceClaim("Cited protocols.io dx.doi.org/10.17504/protocols.io.68ihhue V.2 (10 Sep 2019), step 9",
                        "+37 °C for 15 min (Cas9 cleavage), then +72 °C 5 min.")),
        model_choice="The graph draws the cleavage and A-tailing order only and does not fix a cleavage time.",
        evidence="Both are the authors' own documents; the protocol revision predates the published article.",
        uncertainty="Neither source says which time was used for each reported experiment.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    return graph.require_publishable()
