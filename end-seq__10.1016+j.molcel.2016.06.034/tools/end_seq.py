"""Canela et al. END-seq model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature
from end_capture import UserHairpin
from protocol_model import molecule, role
import illumina as il
from pcr import PCRGeometry
from protocol_graph import (Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from topology import HairpinTopology
import seqprimers as sp

TITLE = "END-seq — direct capture of DNA double-strand-break ends"
NOTES = "01_end-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1016/j.molcel.2016.06.034">Canela et al., <i>Molecular Cell</i> (2016)</a>.'
SUMMARY = ("The single read starts at the processed break-derived genomic end. The "
           "published runs use 50 or 75 bases, with index acquisition unassigned. The "
           "opening captured DNA already carries the first hairpin attached in agarose. "
           "That attachment and subsequent biotin capture are in the full preparation. "
           "The compatible Read 1 site lies in the retained arm after USER opening.")
PCR_CYCLES = 16
SHOW_READ_CONTENT = False
READ_SPECS = (
    sp.read_spec("Read 1", "50 (HiSeq 2500) or 75 (NextSeq 500)", "The first retained base is at the processed break end. Strand is assigned by alignment of the single-end read.", "include"),
    sp.read_spec("Index 1 (i7)", "unassigned", "Acquisition unassigned", "undetermined"),
    sp.read_spec("Index 2 (i5)", "unassigned", "Acquisition unassigned", "undetermined"),
    sp.ReadContent("Read 2", "—", "not acquired", "No — not sequenced"),
)
CAVEAT = "The paired USER-opened paths are inferred from the source hairpins and dA junctions. Actual outer PCR ends and index members/widths are unassigned; the source specifies single-end sequencing, not acquired dual-index or paired-end reads. Blunting deliberately erases the original overhang chemistry. Read 1 starts at the first base retained at the processed break end."
A1 = UserHairpin("ENDseq adaptor 1", "GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGUUTUTUUACACTCTTTCCCTACACGACGCTCTTCCGATCT", (33,35))
A2 = UserHairpin("ENDseq adaptor 2", "GATCGGAAGAGCACACGTCUUUUUUUUAGACGTGTGCTCTTCCGATCT")
A1_STEM_NT, A1_LOOP_NT = 31, 8
A2_STEM_NT, A2_LOOP_NT = 19, 9
A1_TOPOLOGY = HairpinTopology(A1.name, A1.sequence, 0,
                              A1_STEM_NT + A1_LOOP_NT, A1_STEM_NT,
                              colour="var(--c-r1)")
A2_TOPOLOGY = HairpinTopology(A2.name, A2.sequence, 0,
                              A2_STEM_NT + A2_LOOP_NT, A2_STEM_NT,
                              colour="var(--c-r2)")
# The retained A1 arm is exactly the source-compatible Read1 priming site.
# Other PCR-added ends/index architecture remain unassigned, not a generic shell.
A1_RETAINED = A1.sequence.rsplit("U", 1)[1]
A2_RETAINED = A2.sequence.split("U", 1)[0]
A1_OPPOSITE = A1.sequence.split("U", 1)[0]
A2_OPPOSITE = A2.sequence.rsplit("U", 1)[1]
if A1_RETAINED != il.TRUSEQ_READ1:
    raise ValueError("source A1 retained arm does not match the declared Read1 reference")
FINAL_LIBRARY = Construct([
    role("PCR-added P5-side outer end; physical primer unassigned"),
    Segment("source USER-retained adaptor1 Read1 arm", A1_RETAINED, "r1"),
    role("processed-break-to-sonication genomic insert; variable length"),
    Segment("distal dA junction", "A"),
    Segment("source USER-retained adaptor2 arm", A2_RETAINED, "r2"),
    role("index-bearing PCR end; architecture/member/width unassigned", tag="cbc",
         molecular_feature=feature("sample_index", "sample_index", "unknown")),
], name="END-seq source-retained-arm endpoint; outer PCR ends unassigned")
SEQ_PRIMERS = (sp.TRUSEQ["R1"],)
if sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=("Read 1",)):
    raise ValueError("source-retained END-seq Read1 site does not land")
FINAL_CAPTION = "Source-retained USER arms flank the processed DSB-to-sonication insert. PCR-added outer ends and index architecture remain unassigned; no canonical dual-index shell is supplied."
SEQUENCING_INTRO = (
    "The source reports 50-base HiSeq 2500 or 75-base NextSeq 500 single-end runs. "
    "A compatible Read 1 reference lands in the source-retained adaptor 1 arm. "
    "The END-seq reads are aligned directly. The proximal-adapter barcode filter described "
    "in the analysis belongs to the BLESS comparator. The mapped strand reports the "
    "processed break end after blunting. Exact loaded sequencing reagent and index cycles remain unassigned."
)
SEQUENCING_ENDING = ""
SEQUENCING_UNAVAILABLE = "Index architecture/width and acquired index cycles remain unassigned; alternative biological read lengths are source-reported, not merged into one run."


def retained_state(label, *names):
    return molecule(label, tuple(role(n) for n in names))


def hairpin_state(adapter):
    scene = Scene()
    scene.strand("hairpin", [Segment(adapter.name, adapter.sequence[:-1], "r1",
                 note="U is deoxyuridine; biotin-dT and terminal phosphorothioate are source-written modifications"),
                 Segment("source 3′ dT", adapter.sequence[-1], "r1")],
                 label=adapter.name + " (one folded oligo)", mod5="P")
    scene.overhang("hairpin", "source 3′ dT", polarity="3-prime", text="source 3′ dT")
    scene.note("hairpin", "Source terminal C*T phosphorothioate; " +
               ("two internal biotin-dT residues at source loop positions" if adapter.biotin_dt else "no biotin-dT assigned"))
    return scene


def opened_template():
    scene = Scene()
    scene.strand("break-to-shear", [
        Segment("retained adaptor 1", A1_RETAINED, "r1"),
        Segment("genomic insert", "X" * 36, placeholder=True),
        Segment("distal dA", "A", inferred=True),
        Segment("retained adaptor 2", A2_RETAINED, "r2"),
    ], label="INFERRED — USER-opened break-to-shear strand")
    scene.anneal("shear-to-break", [
        Segment("opposite adaptor 2", A2_OPPOSITE, "r2", inferred=True),
        Segment("genomic complement", "x" * 36, placeholder=True),
        Segment("break-side dA", "A", inferred=True),
        Segment("opposite adaptor 1", A1_OPPOSITE, "r1", inferred=True),
    ], to="break-to-shear", pair=("genomic complement", "genomic insert"),
       label="INFERRED — USER-opened shear-to-break strand")
    scene.junction("break-to-shear", "retained adaptor 1", "genomic insert")
    scene.junction("break-to-shear", "distal dA", "retained adaptor 2")
    scene.junction("shear-to-break", "opposite adaptor 2", "genomic complement")
    scene.junction("shear-to-break", "break-side dA", "opposite adaptor 1")
    return scene


def oligos():
    """Source-written phosphate, biotin-dT, U and terminal phosphorothioate retained."""
    rows=[]
    for adapter in (A1,A2):
        written="".join("[Biotin-dT]" if i in adapter.biotin_dt else b
                        for i,b in enumerate(adapter.sequence))
        written=written[:-1]+"*"+written[-1]
        rows.append(adapter.name+" — 5′-Phos-"+written+"-3′; U denotes USER-sensitive deoxyuridine")
    return tuple(rows)

def prepared_end_state(label, region, *, tailed=False):
    """Regional duplex at the prepared end, with variable genomic bases."""
    scene = Scene()
    top = Segment(region, "X" * 16, placeholder=True)
    bottom = Segment("Opposing genomic strand", "x" * 16, placeholder=True)
    parts = [top]
    if tailed:
        parts.append(Segment("Terminal dA", "A"))
    scene.strand("molecule", parts, label=label)
    scene.anneal("opposing", [bottom], to="molecule", pair=(bottom.name, top.name))
    if tailed:
        scene.overhang("molecule", "Terminal dA", polarity="3-prime", owner="substrate",
                       text="3′ dA overhang at the prepared end")
    else:
        scene.ligation_end("molecule", top.name, kind="blunt", polarity="3-prime", owner="substrate",
                           text="Blunted end")
    return scene


def hairpin_ligation_geometry(substrate_state, adapter_state):
    return AdapterLigationGeometry.known("cohesive", substrate_state, adapter_state,
        statement="The source-printed adapter3′T pairs with the actual source-described dA-prepared duplex end; the opposite end is outside this regional view.")


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("genomic_dna","agarose-embedded genomic DNA with native DSBs",
                    MaterialKind.MOLECULAR,primary=True)
    deproteinize=graph.input("deproteinization_condition","ProteinaseK in agarose,50°C1h then37°C7h;wash,RNaseA,wash",
                             MaterialKind.CONDITION)
    clean=graph.product("clean","deproteinized genomic DNA",MaterialKind.MOLECULAR)
    graph.react("deproteinize","Deproteinize genomic DNA in agarose",
                StepKind.DEPROTEINIZATION,
                ((dna,InputRole.TEMPLATE),(deproteinize,InputRole.CONDITION)),(clean,))
    repair=graph.input("repair_enzymes","Original in-plug DSB blunting reagents, individual enzymes unassigned",MaterialKind.CATALYST)
    blunt=graph.product("blunted","blunted native DSB ends",MaterialKind.MOLECULAR,
                        state=prepared_end_state("Blunted native break", "Break-side genomic duplex"))
    graph.react("blunt","Blunt native DSB ends",StepKind.END_REPAIR,
                ((clean,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),(blunt,))
    tailing=graph.input("tailing_polymerase","Original in-plug dA-tailing polymerase, identity unassigned",MaterialKind.CATALYST)
    tailed1=graph.product("tailed1","dA-tailed captured DSB ends",MaterialKind.MOLECULAR, state=prepared_end_state("dA-tailed native break", "Break-side genomic duplex", tailed=True))
    graph.react("tail_break","Add 3-prime dA at processed break ends",StepKind.TAILING,
                ((blunt,InputRole.TEMPLATE),(tailing,InputRole.CATALYST)),(tailed1,))
    a1=graph.input("a1","biotinylated P5 USER hairpin adaptor 1",MaterialKind.ADAPTER, state=hairpin_state(A1), chemical_state=A1_TOPOLOGY)
    ligase1=graph.input("ligase1","P5 hairpin ligase",MaterialKind.CATALYST)
    tagged=graph.product("tagged","P5-hairpin-tagged DSB ends",MaterialKind.MOLECULAR,
                         state=retained_state("adaptor1-capped processed genomic break", "source adaptor1 hairpin cap", "break-adjacent genomic DNA"))
    graph.react("ligate_a1","Ligate biotinylated P5 hairpin adaptor 1",
                StepKind.LIGATION,
                ((tailed1,InputRole.TEMPLATE),(a1,InputRole.STRUCTURAL),
                 (ligase1,InputRole.CATALYST)),(tagged,),geometry=hairpin_ligation_geometry(tailed1.state,a1.state))
    gelase=graph.input("gelase","GELase for agarose digestion",MaterialKind.CATALYST)
    melting=graph.input("agarose_melting","agarose melting condition",MaterialKind.CONDITION)
    recovered=graph.product("recovered","DNA recovered from the agarose plug",MaterialKind.MOLECULAR)
    graph.react("recover_plug","Melt and digest agarose to recover tagged DNA",StepKind.EXTRACTION,
                ((tagged,InputRole.TEMPLATE),(gelase,InputRole.CATALYST),(melting,InputRole.CONDITION)),(recovered,))
    shear=graph.input("shear_condition","Covaris sonication to150–200bp",MaterialKind.CONDITION)
    fragments=graph.product("fragments","sheared P5-hairpin-tagged fragments",
                            MaterialKind.MOLECULAR)
    graph.react("shear","Shear distal genomic DNA",StepKind.FRAGMENTATION,
                ((recovered,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(fragments,))
    streptavidin=graph.input("streptavidin","MyOneC1 streptavidin beads (Invitrogen)",
                            MaterialKind.SELECTION)
    captured=graph.product("captured","captured P5-hairpin DSB fragments",
                           MaterialKind.MOLECULAR)
    untagged=graph.product("untagged","fragments lacking the biotinylated break end",
                           MaterialKind.WASTE)
    graph.react("capture","Enrich biotinylated break-end fragments",
                StepKind.AFFINITY_CAPTURE,
                ((fragments,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),
                (captured,untagged))
    graph.discard(untagged,"fragments lacking adaptor 1 are washed away")
    distal_repair=graph.input("distal_repair_enzymes","T4DNApolymerase15U,Klenow5U,T4PNK15U",MaterialKind.CATALYST)
    repaired2=graph.product("repaired2","distal-end-repaired captured fragments",
                            MaterialKind.MOLECULAR,
                            state=prepared_end_state("Repaired sonication end", "Distal genomic duplex"))
    graph.react("repair_distal","Repair the sonicated distal ends",StepKind.END_REPAIR,
                ((captured,InputRole.TEMPLATE),(distal_repair,InputRole.CATALYST)),(repaired2,))
    distal_tail=graph.input("distal_tailing_enzyme","Klenow exo-minus fragment15U",MaterialKind.CATALYST)
    tailed2=graph.product("tailed2","distal-dA-tailed captured fragments",
                          MaterialKind.MOLECULAR, state=prepared_end_state("Distal dA-tailed captured DNA", "Distal genomic duplex", tailed=True))
    graph.react("tail_distal","Add 3-prime dA at distal fragment ends",StepKind.TAILING,
                ((repaired2,InputRole.TEMPLATE),(distal_tail,InputRole.CATALYST)),(tailed2,))
    a2=graph.input("a2","P7 USER hairpin adaptor 2",MaterialKind.ADAPTER, state=hairpin_state(A2), chemical_state=A2_TOPOLOGY)
    ligase2=graph.input("ligase2","NEB Quick Ligation kit for adaptor2",MaterialKind.CATALYST)
    double_hairpin=graph.product("double_hairpin","two-hairpin captured fragment",
                                 MaterialKind.MOLECULAR, state=retained_state("two un-opened hairpin caps", "adaptor1 hairpin", "processed-break-to-sonication DNA", "adaptor2 hairpin"))
    graph.react("ligate_a2","Ligate P7 hairpin adaptor 2",StepKind.LIGATION,
                ((tailed2,InputRole.TEMPLATE),(a2,InputRole.STRUCTURAL),
                 (ligase2,InputRole.CATALYST)),(double_hairpin,),geometry=hairpin_ligation_geometry(tailed2.state,a2.state))
    user=graph.input("user","USER enzyme",MaterialKind.CATALYST)
    opened = graph.product("opened", "USER-treated mixture carrying the opened library precursor",
                           MaterialKind.MOLECULAR, state=opened_template())
    graph.react("open_hairpins", "INFERRED — retained strand paths after opening both uracil-containing hairpins",
                StepKind.DIGESTION,
                ((double_hairpin, InputRole.TEMPLATE), (user, InputRole.CATALYST)), (opened,))
    graph.annotate(Highlight(
        "open_hairpins", "Cleaved products can accompany the opened molecules",
        "Published Methods describe PCR after USER digestion. The diagram shows the retained "
        "PCR-addressable strands. A separate recovery or disposal of cleavage products before "
        "PCR is unassigned."))
    forward=graph.input("pcr_forward","TruSeq PCR forward primer",MaterialKind.OLIGO)
    reverse=graph.input("pcr_reverse","indexed TruSeq PCR reverse primer",MaterialKind.OLIGO)
    polymerase=graph.input("pcr_polymerase","library PCR polymerase",MaterialKind.CATALYST)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
    graph.react("index_pcr",f"Amplify the opened END-seq library for {PCR_CYCLES} source cycles",StepKind.PCR,
                ((opened,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (library,),geometry=PCRGeometry.unavailable(
                    opened.state,reason="The selected DNA enters PCR after USER opens the two hairpins at native break-derived fragments. The source-retained Read 1 arm supports the sequencing reference. It does not locate either founding PCR primer on the recovered molecules."))
    graph.sequence(library,SequencingPlan(library=FINAL_LIBRARY,
                                          primers=tuple(SEQ_PRIMERS), acquired_roles=("Read 1",),
                                          read_uses={"Read 1": "include"},
                                          unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"), limitation="The original reports alternative50-base HiSeq2500 and75-base NextSeq500 single-end runs; exact index-cycle recipe is unassigned. Reference primer geometry does not assign actual loaded oligos."))
    graph.declare_reviewed_scope((
        "genomic_dna","deproteinization_condition","deproteinize","repair_enzymes",
        "blunt","tailing_polymerase","tail_break","a1","ligase1","ligate_a1",
        "gelase","agarose_melting","recover_plug","shear_condition","shear","streptavidin","capture","repair_distal",
        "distal_repair_enzymes","distal_tailing_enzyme","tail_distal","a2","ligase2","ligate_a2","user","open_hairpins",
        "pcr_forward","pcr_reverse","pcr_polymerase","index_pcr","library"),SOURCE)
    return graph.require_publishable()

# The bundle scraper splits this bracketed base modification into separate hits.
# selftest.py checks the complete source-written modified oligo and its biotin sites.
SOURCE_OLIGO_EXCEPTIONS = {
    "a1": "Parser limitation: published PMC6299834 Experimental Procedures line159 embeds two [Biotin-dT] bases in one hairpin; scraper splits the whole oligo at these brackets. tools/selftest.py directly parses the complete original modified sequence and checks all bases plus biotin-dT positions."
}
