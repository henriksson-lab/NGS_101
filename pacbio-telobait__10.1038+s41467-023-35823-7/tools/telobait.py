"""Telobait enrichment for PacBio HiFi (Tham et al. 2023)."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell,smrtbell_circuit,smrtbell_sequencing_plan
import pacbio
from endprep import dA_tailed_scene,repair_and_dA_tail
from protocol_graph import (AnnotationSlot,Disposition,Highlight,InputRole,MaterialKind,ProtocolGraph,
                            SourceClaim,SourceDiscrepancy,StepKind,Terminal)
from telomere import AffinityCapture,TelomereEnd
from restriction import RSAI,HINFI,ECORI

END=TelomereEnd(); F01="ATCGACGGTTCAAGATGCCAGATGCACGGAGCAGAATTCTTTTAC"
R_PHASES=("CCCTAA","ACCCTA","AACCCT","TAACCC","CTAACC","CCTAAC")
SAMPLE_INDEX=feature("telobait_sample_index", "sample_index", "whitelist",
                     whitelist="Tham et al. Supplementary Data 1 telobait barcodes")
F01_PARTS=(Segment("telobait prefix",F01[:5],"r3"),
           Segment("8-nt telobait barcode",F01[5:13],"cbc",feature=SAMPLE_INDEX),
           Segment("telobait capture / EcoRI region",F01[13:],"r3"))
# Supplementary Data 2 (Set 1-12, F01/R01-1..6) and Supplementary Fig. S2a: the
# telobait is a duplex.  F (/5Phos/ ... /3Bio/) continues the native G-rich strand;
# each R partner is revcomp(F) plus a 3-prime six-base C-rich phase arm that anneals to
# the terminal bases of the G-rich 3-prime overhang.  T4 ligase joins the G-rich 3-prime
# end to the F 5-prime phosphate (Methods, "Telomere enrichment using telobaits").
R01=tuple(revcomp(F01)+arm for arm in R_PHASES)   # R01-1..R01-6 as printed

def telobait_scene(end:TelomereEnd=END)->Scene:
    """F01/R01-1 annealed to the native overhang that ends in 5'-TTAGGG-3'."""
    arm=R_PHASES[0]
    top=[Segment("subtelomere","X"*end.subtelomere_bases,placeholder=True),
         Segment("duplex telomere",end.duplex,"r1"),
         Segment("G-rich overhang",end.overhang,"r2")]
    sc=Scene(); sc.strand("G-rich strand",top,label="chromosome")
    sc.anneal("C-rich strand",complement_segments(top[:2]),to="G-rich strand",
              pair=("duplex telomere'","duplex telomere"),label="chromosome")
    r_strand=[*complement_segments(F01_PARTS),Segment("C-rich phase arm",arm,"r2")]
    sc.anneal("telobait R01-1",r_strand,to="G-rich strand",
              pair=("C-rich phase arm","G-rich overhang"),
              shift=len(end.overhang)-len(arm),label="telobait R")
    sc.anneal("telobait F01",list(F01_PARTS),to="telobait R01-1",
              pair=(F01_PARTS[0].name,F01_PARTS[0].name+"'"),above=True,
              label="telobait F",mod5="p",mod3="Bio")
    sc.ligation_end("telobait R01-1","C-rich phase arm",kind="cohesive",
                    polarity="3-prime",owner="adapter",
                    text="R 3′ phase arm pairs with the G-rich overhang")
    sc.footer("** T4 ligase joins the native G-rich 3′ end to the F01 5′ phosphate; "
              "the R 3′ end is later extended by T4 polymerase across the gap",
              "telobait F01",F01_PARTS[0].name)
    return sc

def telobait_reagent_scene()->Scene:
    """The free F01/R01-1 duplex before it meets a chromosome end."""
    r_strand=[*complement_segments(F01_PARTS),Segment("C-rich phase arm",R_PHASES[0],"r2")]
    sc=Scene(); sc.strand("telobait F01",list(F01_PARTS),label="telobait F",mod5="p",mod3="Bio")
    sc.anneal("telobait R01-1",r_strand,to="telobait F01",
              pair=(F01_PARTS[0].name+"'",F01_PARTS[0].name),label="telobait R")
    sc.ligation_end("telobait R01-1","C-rich phase arm",kind="cohesive",
                    polarity="3-prime",owner="adapter",
                    text="3′ phase arm (R01-1..R01-6 vary only here)")
    return sc

# Fig. 1a illustrates the blunt RsaI-style AC/TG end on the subtelomeric side.
RSAI_BOUNDARY = Segment("Illustrated RsaI boundary", RSAI.site[RSAI.top_cut:], "r1")


def ligated_scene(end:TelomereEnd=END,filled:bool=False)->Scene:
    """After ligation: G-rich strand continues into F01; a gap remains on the R side."""
    arm=R_PHASES[0]
    top=[RSAI_BOUNDARY, Segment("subtelomere","X"*end.subtelomere_bases,placeholder=True),
         Segment("duplex telomere",end.duplex,"r1"),
         Segment("G-rich overhang",end.overhang,"r2"),*F01_PARTS]
    sc=Scene(); sc.strand("G-rich strand",top,label="chromosome + F01",mod3="Bio")
    sc.anneal("C-rich strand",complement_segments(top[:3]),to="G-rich strand",
              pair=("duplex telomere'","duplex telomere"),label="chromosome")
    gap=end.overhang[:len(end.overhang)-len(arm)]
    fill=[Segment("T4 polymerase fill-in",revcomp(gap),"r2")] if filled and gap else []
    r_strand=[*complement_segments(F01_PARTS),Segment("C-rich phase arm",arm,"r2"),*fill]
    sc.anneal("telobait R01-1",r_strand,to="G-rich strand",
              pair=("C-rich phase arm","G-rich overhang"),
              shift=len(end.overhang)-len(arm),label="telobait R")
    sc.junction("G-rich strand","G-rich overhang",F01_PARTS[0].name,text="ligated")
    if fill:
        sc.mark("telobait R01-1","T4 polymerase fill-in","fill-in; nick to the C-rich 5′ end")
    return sc

TELOBAIT_SCENE=telobait_scene()
TELOBAIT_LIGATED=ligated_scene()
TELOBAIT_FILLED=ligated_scene(filled=True)
TELOBAIT_REAGENT=telobait_reagent_scene()
CAPTURE=AffinityCapture("3′ biotin",ECORI.name)
# EcoRI (G^AATTC) cuts inside F01, so the released G-rich strand ends at the G and
# the R strand keeps a 5'-AATT overhang; biotin stays on the beads.
_CUT=F01.index(ECORI.site)+ECORI.top_cut
_TELOMERE=Segment("telomere",END.duplex + END.overhang,"r1")
_SUBTEL=Segment("subtelomere","X"*END.subtelomere_bases,placeholder=True)
RELEASED_PARTS=(F01_PARTS[0],F01_PARTS[1],
                Segment("telobait arm to EcoRI cut",F01[13:_CUT],"r3"))
RELEASED_INSERT = Construct([RSAI_BOUNDARY, _SUBTEL, _TELOMERE, *RELEASED_PARTS],
                            name="telomere fragment released by EcoRI")
RELEASED=Scene.duplex(list(RELEASED_INSERT.segments), on=RELEASED_PARTS[-1].name,
                      bottom=[Segment("EcoRI 5′ overhang",ECORI.overhang,"r3"),
                              *complement_segments(RELEASED_INSERT.segments)])
RELEASED.junction("top", _TELOMERE.name, RELEASED_PARTS[0].name,
                  "Retained telomere–F01 bond")

# Fig. 1a depicts the paired boundary. Fig. S3 shows its retained AATT in a
# HiFi consensus. Copying the released R overhang is the inferred physical step.
ECORI_FILL = Segment("Paired EcoRI boundary", revcomp(ECORI.overhang), "r3", inferred=True)
INSERT = Construct([*RELEASED_INSERT.segments, ECORI_FILL],
                   name="Fig. 1a telomere insert with paired AATT")
PAIRED_ECORI = Scene.duplex(INSERT.segments, on=ECORI_FILL.name)
PAIRED_ECORI.mark("top", ECORI_FILL.name, "inferred addition to F")
END_PRODUCT = repair_and_dA_tail(INSERT, inferred=True)
# The paper builds the library with SMRTbell Express Template Prep Kit 2.0 "as per
# manufacturer's recommendation" and prints no hairpin. Under the 2026-12-20 standard-chemistry
# rule both caps are drawn as the standard SMRTbell overhang hairpin (lib/pacbio.py; 8-base
# TCTCTCTC stem and the 27-base loop), marked inferred. Each cap's 3' dT pairs with an insert
# dA; both sealed dA/dT pairs belong to the extended duplex, as in the Express 2.0 page.
ADAPTER_DT = Segment("Adapter dT", "T", inferred=True)
INSERT_DA = Segment("Insert dA", END_PRODUCT.three_prime_overhang, inferred=True)
SEALED_INSERT = Construct([ADAPTER_DT, *END_PRODUCT.insert, INSERT_DA],
                          name="TeloBait insert with the paired dA/dT cap contacts")
HAIRPIN = pacbio.SMRTBELL_OVERHANG_BODY
HAIRPIN_STEM = pacbio.SMRTBELL_STEM - 1
SMRTBELL = Dumbbell(SEALED_INSERT, HAIRPIN, HAIRPIN,
                   name="INFERRED — TeloBait SMRTbell with standard overhang hairpins",
                   insert_overhang="", adapter_overhang="",
                   left_stem_length=HAIRPIN_STEM, right_stem_length=HAIRPIN_STEM)
HAIRPIN_STATEMENT = ("PacBio 101-742-500 v01 slides 7 and 9 show a T overhang on the unbarcoded "
                     "Express 2.0 adapter and an A/T pair at each junction. The hairpin body is the "
                     "standard SMRTbell overhang hairpin, inferred; the study does not print its caps.")
def hairpin_reagent_scene() -> Scene:
    """One unligated cap, written 5'->3' with its inferred body and 3' dT."""
    body = Segment("standard SMRTbell hairpin body", HAIRPIN, "r3", inferred=True)
    end = Segment("hairpin 3′ dT", "T", inferred=True)
    sc = Scene()
    sc.strand("adapter", [body, end], label="INFERRED — standard overhang hairpin, drawn unfolded")
    sc.ligation_end("adapter", end.name, kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


HAIRPIN_END = AdapterLigationGeometry.known("cohesive", hairpin_reagent_scene(),
                                            statement=HAIRPIN_STATEMENT)
KIT_GUIDE="https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-HiFi-SMRTbell-Libraries-using-SMRTbell-Express-Template-Prep-Kit-2.0.pdf"
LOW_INPUT_GUIDE = (
    "https://web.archive.org/web/20211026171805id_/https://www.pacb.com/wp-content/"
    "uploads/Procedure-Checklist-Preparing-HiFi-Libraries-from-Low-DNA-Input-"
    "Using-SMRTbell-Express-Template-Prep-Kit-2.0.pdf"
)
V4_SOURCE = (
    "https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/"
    "uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-"
    "Customer-Training.pdf"
)
LARGE_INSERT_GUIDE = (
    "https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-"
    "Large-Insert-gDNA-Library-Prep-Customer-Training.pdf"
)
V4_SEQUENCE = "AACGGAGGAGGAGGA"  # PacBio 101-742-600 v04, slide 14
SOURCE='Tham et al., Nature Communications (2023), doi:10.1038/s41467-023-35823-7'
FIGURE_SOURCE = SOURCE + ", Fig. 1a, p. 3"
SUPPLEMENT_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41467-023-35823-7/MediaObjects/41467_2023_35823_MOESM3_ESM.pdf#page=4"
)
FIGURE_S3_TAIL = "ATCGACGGTTCAAGATGCCAGATGCACGGAGCAGAATT"
ECORI_PAIR_SOURCE = FIGURE_SOURCE + " and Supplementary Fig. S3, p. 4, HiFi consensus example"
WI38_EXPERIMENTS = (
    ('ERX8661858', 'ERR9118765', 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=25752688&rettype=full&retmode=xml', 2057),
    ('ERX8661859', 'ERR9118766', 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=25752689&rettype=full&retmode=xml', 3229),
)
SEQUENCING_LIMIT = ("The closed template and the paired distal AATT are shown in Fig. 1a. "
                    "Both caps are drawn as the standard SMRTbell overhang hairpin (inferred; "
                    "the study names Express Template Prep Kit 2.0 but prints no cap). The "
                    "sequencing primer is inferred as PacBio Sequencing Primer V4, which the June 2020 "
                    "Express 2.0 guide specifies for the original Sequel named in the WI38 archive "
                    "records; the study does not name its primer, and PacBio's later Sequel II "
                    "checklist uses Primer v5.")



def telomap_orientation() -> Scene:
    """The selected example's internal interval, in Telomap orientation."""
    view = Scene()
    strand = view.strand("oriented insert", [_SUBTEL, _TELOMERE, *RELEASED_PARTS],
                         label="oriented insert window", mod5="…", mod3="…")
    view.mark(strand, _TELOMERE.name, "first tandem repeat to bait")
    view.mark(strand, F01_PARTS[1].name, "F01 barcode")
    return view


def v4_primer_reference() -> Scene:
    """Only the calculated contact of the same-kit Sequel candidate."""
    primer = Segment("Sequencing Primer V4", V4_SEQUENCE, "r2")
    site = Segment("complementary window", revcomp(primer.top), "r3", inferred=True)
    view = Scene()
    view.strand("candidate hairpin window", [site], mod5="…", mod3="…")
    view.anneal("candidate primer", [primer], to="candidate hairpin window",
                pair=(primer.name, site.name), label=primer.name)
    view.mark("candidate primer", primer.name, "3′ extension ←")
    return view

def protocol_graph():
    graph=ProtocolGraph("PacBio telobait HiFi sequencing",authority=SOURCE)
    dna=graph.input("genomic_dna","genomic DNA with native telomere overhangs",
                    MaterialKind.BIOLOGICAL,state=END.scene(),primary=True)
    quant_source = SOURCE + ", Methods, Telomere enrichment using telobaits"
    dna_sample = graph.product("genomic_dna_qc_sample", "Genomic DNA sample for input quantification",
                               MaterialKind.QC, state=dna.state)
    dna_stock = graph.product("genomic_dna_stock", "Genomic DNA retained for telomere enrichment",
                              MaterialKind.MOLECULAR, state=dna.state)
    graph.react("allocate_input_qc", "Reserve a genomic DNA sample for concentration measurement",
                StepKind.SPLIT, ((dna, InputRole.TEMPLATE),), (dna_sample, dna_stock),
                changes_molecule=False, source=quant_source)
    assay = graph.input("genomic_dna_qubit", "Qubit dsDNA BR assay", MaterialKind.CONDITION,
                        source=quant_source)
    assayed = graph.product("genomic_dna_qc_assayed", "Assayed genomic DNA sample", MaterialKind.QC)
    dna_concentration = graph.product("genomic_dna_concentration", "Measured genomic DNA concentration",
                                      MaterialKind.CONDITION)
    graph.react("measure_input_qc", "Measure genomic DNA concentration with Qubit dsDNA BR",
                StepKind.GENERIC, ((dna_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                (assayed, dna_concentration), changes_molecule=False, source=quant_source)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Separate analytical aliquot."))
    selected_dna = graph.product("telobait_input_dna", "Approximately 20 µg genomic DNA for TeloBait tagging",
                                 MaterialKind.MOLECULAR, state=dna_stock.state)
    remainder_dna = graph.product("genomic_dna_remainder", "Any genomic DNA outside the 20 µg aliquot",
                                  MaterialKind.MOLECULAR, state=dna_stock.state)
    graph.react("select_telobait_input", "Use the measured concentration to select the TeloBait input",
                StepKind.SAMPLING, ((dna_stock, InputRole.TEMPLATE), (dna_concentration, InputRole.CONDITION)),
                (selected_dna, remainder_dna), changes_molecule=False, source=quant_source)
    graph.mark_terminal(Terminal(remainder_dna.id, Disposition.UNRESOLVED,
                                 "The source describes the selected portion and leaves any remaining stock unassigned."))
    graph.declare_reviewed_scope((dna_sample.id, dna_stock.id, assay.id, assayed.id, dna_concentration.id,
                                  selected_dna.id, "allocate_input_qc", "measure_input_qc", "select_telobait_input"),
                                 quant_source)
    rsa_i=graph.input("rsa_i","FastDigest RsaI (2 µL)",MaterialKind.CATALYST)
    hinf_i=graph.input("hinf_i","FastDigest HinfI (2 µL)",MaterialKind.CATALYST)
    digest_buffer=graph.input("digest_buffer","1× FastDigest buffer with 0.5 mM ATP",
                              MaterialKind.CONDITION)
    bait=graph.input("telobait","F01 annealed 1:6 with R01-1..R01-6 (95 °C 10 min, slow cool); 5 µl of 10 µM",
                     MaterialKind.ADAPTER,state=TELOBAIT_REAGENT)
    ligase=graph.input("terminal_ligase","T4 DNA ligase (2 µl, 30 U/µl)",MaterialKind.CATALYST)
    tagged=graph.product("tagged_telomeres","Coincubated mixture containing telobait-tagged and untagged restriction fragments",
                         MaterialKind.MOLECULAR,state=TELOBAIT_LIGATED)
    terminal_geometry=AdapterLigationGeometry.known(
        "cohesive", selected_dna.state, bait.state,
        statement=("Supplementary Data 2 and Fig. S2a: the R oligo's 3-prime C-rich phase "
                   "arm anneals to the G-rich overhang, and ligase joins the G-rich 3-prime "
                   "end to the 5-prime phosphate of F01. RsaI/HinfI digestion shortens DNA "
                   "elsewhere in the same incubation."))
    graph.react("ligate_telobait","RsaI/HinfI shorten the genomic flank while the phased TeloBait tags the native 3′ end",
                StepKind.LIGATION,
                ((selected_dna,InputRole.TEMPLATE),(bait,InputRole.STRUCTURAL),
                 (rsa_i,InputRole.CATALYST),(hinf_i,InputRole.CATALYST),
                 (ligase,InputRole.CATALYST),(digest_buffer,InputRole.CONDITION)),
                (tagged,),geometry=terminal_geometry)
    streptavidin=graph.input("streptavidin","Dynabeads MyOne Streptavidin T1 (150 µL), room temperature for 2 h",
                            MaterialKind.SELECTION)
    captured=graph.product("captured","streptavidin-captured telobait molecules",
                           MaterialKind.MOLECULAR,state=tagged.state)
    uncaptured=graph.product("uncaptured","Unbound material from streptavidin capture",MaterialKind.WASTE)
    graph.react("capture","Select the biotin-tagged telomeres on streptavidin beads",StepKind.AFFINITY_CAPTURE,
                ((tagged,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),
                (captured,uncaptured))
    graph.discard(uncaptured,"Excluded during bead capture. Recovery of each DNA class is unassigned.")
    prewash = graph.input("pre_fill_wash", "Three 1× binding and wash rinses, then 1× FastDigest buffer",
                          MaterialKind.CONDITION)
    equilibrated = graph.product("equilibrated_capture", "Tagged telomeres on washed beads in FastDigest buffer",
                                 MaterialKind.MOLECULAR, state=captured.state)
    prewash_waste = graph.product("pre_fill_waste", "Removed capture buffer and bead washes", MaterialKind.WASTE)
    graph.react("wash_capture", "Wash captured telomeres and equilibrate the beads for gap filling",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (prewash, InputRole.CONDITION)),
                (equilibrated, prewash_waste), changes_molecule=False)
    graph.discard(prewash_waste, "The retained beads proceed to the gap-fill reaction.")
    polymerase = graph.input("fill_polymerase", "T4 DNA polymerase (5 U)", MaterialKind.CATALYST)
    fill_dntp = graph.input("fill_dntp", "1 mM dNTP", MaterialKind.MOLECULAR)
    fill_condition = graph.input("fill_condition", "1× FastDigest buffer, 37 °C for 30 min",
                                 MaterialKind.CONDITION)
    filled=graph.product("gap_filled","gap-filled captured telobait molecules",
                         MaterialKind.MOLECULAR,state=TELOBAIT_FILLED)
    graph.react("gap_fill","Extend the captured R strand to the remaining chromosomal 5′ end",StepKind.EXTENSION,
                ((equilibrated, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
                 (fill_dntp, InputRole.NUCLEOTIDES), (fill_condition, InputRole.CONDITION)), (filled,))
    wash = graph.input("post_fill_wash", "Three 1× binding and wash rinses, then FastDigest buffer",
                       MaterialKind.CONDITION)
    washed = graph.product("washed_gap_fill", "Gap-filled chromosome ends retained on washed beads",
                           MaterialKind.MOLECULAR, state=filled.state)
    wash_waste = graph.product("post_fill_waste", "Removed gap-fill solution and bead washes",
                               MaterialKind.WASTE)
    graph.react("wash_gap_fill", "Retain the tagged telomeres on beads while replacing the gap-fill buffer",
                StepKind.CLEANUP, ((filled, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (washed, wash_waste), changes_molecule=False)
    graph.discard(wash_waste, "The Methods wash the retained beads and re-equilibrate them before EcoRI.")
    ecori=graph.input("ecori","EcoRI",MaterialKind.CATALYST)
    released=graph.product("released","EcoRI-released enriched telomere fragments",
                           MaterialKind.MOLECULAR,state=RELEASED)
    bead_stub=graph.product("bead_stub","biotinylated EcoRI-distal telobait stub",
                            MaterialKind.WASTE)
    graph.react("release","EcoRI releases the tagged telomere with a 5′ AATT extension",StepKind.DIGESTION,
                ((washed,InputRole.TEMPLATE),(ecori,InputRole.CATALYST)),(released,bead_stub))
    graph.discard(bead_stub,"remains bound to the streptavidin beads after EcoRI cleavage")
    ampure=graph.input("ampure_pb","0.45× AMPure PB beads",MaterialKind.SELECTION)
    purified=graph.product("purified","AMPure PB-purified released fragments",
                           MaterialKind.MOLECULAR,state=RELEASED)
    ampure_waste=graph.product("ampure_waste","AMPure PB supernatant and washes",
                               MaterialKind.WASTE)
    graph.react("ampure_cleanup","Recover the released telomere fragments with AMPure PB",
                StepKind.CLEANUP,((released,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),
                (purified,ampure_waste))
    graph.discard(ampure_waste,"short material and buffer not retained by 0.45× beads")
    end_filling = graph.input("end_filling", "Unassigned end processing",
                              MaterialKind.CATALYST, inferred=True, source=ECORI_PAIR_SOURCE)
    filled_end = graph.product("paired_ecori_end", "Telomere insert with paired AATT at the tag end",
                               MaterialKind.MOLECULAR, state=PAIRED_ECORI, inferred=True, source=ECORI_PAIR_SOURCE)
    graph.react("pair_ecori_end", "Inferred fill of the EcoRI stagger to yield the depicted AATT pair",
                StepKind.END_REPAIR,
                ((purified, InputRole.TEMPLATE), (end_filling, InputRole.CATALYST)),
                (filled_end,), source=ECORI_PAIR_SOURCE)
    end_mix = graph.input("end_mix", "Express 2.0 End Prep Mix", MaterialKind.CATALYST,
                          inferred=True, source=LOW_INPUT_GUIDE)
    tailed = graph.product("tailed", "TeloBait insert with inferred 3′ dA ligation ends",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(END_PRODUCT),
                           chemical_state=END_PRODUCT, inferred=True, source=LOW_INPUT_GUIDE)
    graph.react("end_prep", "INFERRED — The kit reference supports 3′ dA addition",
                StepKind.END_REPAIR,
                ((filled_end, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (tailed,), source=LOW_INPUT_GUIDE)
    hairpin_view, = HAIRPIN_END.scenes
    donor_end, = hairpin_view.overhangs
    contact_pairs = tuple((donor_end, end) for end in tailed.state.overhangs)
    hairpins=graph.input("hairpins","Express 2.0 T-overhang SMRTbell hairpins (standard sequence inferred)",
                         MaterialKind.ADAPTER,state=hairpin_view,inferred=True,
                         source=LARGE_INSERT_GUIDE + "#page=7")
    smrt_ligase=graph.input("smrt_ligase","SMRTbell ligase",MaterialKind.CATALYST)
    circuit = smrtbell_circuit(SMRTBELL)
    closed = graph.product("closed_library", "Two hairpins enclose the retained TeloBait insert",
                           MaterialKind.LIBRARY, state=tuple(SMRTBELL.rows()),
                           chemical_state=SMRTBELL, inferred=True, source=FIGURE_SOURCE)
    graph.react("ligate_hairpins", "INFERRED — Standard hairpins enclose the two insert strands in one circuit",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
                 (smrt_ligase, InputRole.CATALYST)), (closed,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, hairpin_view, contact_pairs=contact_pairs,
                    statement="The kit-reference dT end pairs with the inferred dA at each insert end. "
                              "The hairpin body is the standard SMRTbell overhang hairpin, inferred."))
    # Fig. 1a draws a sequencing primer without naming it.  The June 2020 Express 2.0
    # low-input guide specifies Sequencing Primer V4 for the original Sequel, matching the
    # ENA "Sequel" label of both WI38 runs; slide 14 of PacBio 101-742-600 v04 prints its
    # order.  Standard PacBio chemistry (2026-12-20 rule), inferred.
    primer = graph.input("sequencing_primer",
                         "PacBio Sequencing Primer V4 (inferred standard primer; Fig. 1a names none)",
                         MaterialKind.OLIGO, inferred=True,
                         state=Construct([Segment("Sequencing Primer V4", V4_SEQUENCE, "r2", inferred=True)],
                                         name="PacBio Sequencing Primer V4"),
                         source=FIGURE_SOURCE + "; order: " + V4_SOURCE + "; Sequel scope: " + LOW_INPUT_GUIDE)
    annealed = graph.product("primer_annealed", "Closed TeloBait template with a sequencing primer",
                             MaterialKind.LIBRARY, state=closed.state,
                             chemical_state=SMRTBELL, source=FIGURE_SOURCE)
    graph.react("anneal_sequencing_primer", "INFERRED — Sequencing Primer V4 anneals in a hairpin loop",
                StepKind.HYBRIDIZATION,
                ((closed, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL)),
                (annealed,), source=FIGURE_SOURCE)
    polymerase = graph.input("sequencing_polymerase", "PacBio sequencing polymerase",
                             MaterialKind.MOLECULAR, source=FIGURE_SOURCE)
    bound = graph.product("bound_library", "Closed template with bound sequencing polymerase",
                            MaterialKind.LIBRARY, state=annealed.state, chemical_state=SMRTBELL,
                            source=FIGURE_SOURCE)
    graph.react("bind_sequencing_polymerase", "Polymerase binds the primer-annealed template",
                StepKind.BINDING,
                ((annealed, InputRole.TEMPLATE), (polymerase, InputRole.STRUCTURAL)),
                (bound,), source=FIGURE_SOURCE)
    loading_source = "Tham et al. Figure 1a and matched WI38 PacBio archive records ERR9118765 and ERR9118766"
    instrument = graph.input("smrt_instrument", "PacBio sequencer (Sequel archive label)",
                             MaterialKind.CONDITION, source=loading_source)
    library = graph.product("library", "Closed TeloBait template presented for SMRT sequencing",
                            MaterialKind.LIBRARY, state=bound.state, chemical_state=SMRTBELL, source=loading_source)
    graph.react("load_smrt_template", "Present the bound TeloBait template for SMRT sequencing",
                StepKind.GENERIC, ((bound, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=loading_source,
                reason="The archive identifies the sequenced libraries. Binding stock, loading mode and SMRT Cell configuration remain open.")
    graph.declare_reviewed_scope((instrument.id, "load_smrt_template", library.id), loading_source)
    graph.sequence(library,smrtbell_sequencing_plan(
        SMRTBELL,circuit,limitation=SEQUENCING_LIMIT))
    graph.annotate(Highlight(
        library.id, "Telobait anchors the telomere interval in a HiFi read",
        "Telomap searches for the capture oligo near the 3′ end in either read orientation. "
        "In the resulting telomere orientation, the measured interval starts at the first "
        "tandem telomeric repeat and ends before the capture oligo. Chromosome-end assignment "
        "uses mapped subtelomeric consensus from groups of HiFi reads.",
        AnnotationSlot.SEQUENCING,
    ))
    graph.annotate(SourceDiscrepancy(
        "gap_fill","Published order of gap filling and streptavidin capture differs",
        (SourceClaim("Results, Telomere enrichment using telobaits (PMC9845338 JATS line 128)",
                     "after ligation T4 DNA polymerase fills the gap; fragments are subsequently purified on MyOne T1 beads"),
         SourceClaim("Methods, Telomere enrichment using telobaits (PMC9845338 JATS line 224)",
                     "beads are added to the ligation mix, washed, and T4 DNA polymerase gap filling is done on the beads")),
        "The model follows the Methods order: capture, then on-bead gap fill, then EcoRI release.",
        "Methods give volumes, buffers and washes for each on-bead step; Results is a summary.",
        "Whether the Results sentence describes order or only the set of operations is not stated."))
    graph.annotate(SourceDiscrepancy(
        "pair_ecori_end","Retained EcoRI AATT conflicts with the cited kit's overhang removal",
        (SourceClaim("Fig. 1a, p. 3, and Supplementary Fig. S3, p. 4 (HiFi consensus example)",
                     "the closed library carries a paired AATT at the tag end; the example consensus ends …GCAGAATT"),
         SourceClaim("Methods (PMC9845338 JATS line 224) with PacBio 101-730-400 v06 (June 2020) p. 2",
                     "the library is made with Express Template Prep Kit 2.0 as per the manufacturer, whose "
                     "first step removes single-strand overhangs before damage repair and end repair/A-tailing")),
        "The model follows Fig. 1a and the published consensus: the EcoRI stagger is shown paired, "
        "through an unassigned inferred end-processing step.",
        "The figure and the consensus read are direct molecular evidence for the retained AATT; the "
        "Methods give only a kit name for the end processing.",
        "Whether the study omitted or altered the overhang-removal step, or a later step restored the "
        "boundary, is not stated; the WI38 origin of the consensus example is unassigned."))
    graph.declare_reviewed_scope((
        "genomic_dna","rsa_i","hinf_i","digest_buffer","telobait","terminal_ligase",
        "ligate_telobait", "fill_polymerase", fill_dntp.id, fill_condition.id, "gap_fill",
        "streptavidin", "capture", prewash.id, "wash_capture",
        wash.id,"wash_gap_fill",
        "ecori","release","ampure_pb","ampure_cleanup","end_filling","pair_ecori_end",
        "end_mix","end_prep","smrt_ligase","ligate_hairpins",
        "sequencing_primer","anneal_sequencing_primer","sequencing_polymerase",
        "bind_sequencing_polymerase",bound.id),SOURCE)
    graph.declare_reviewed_scope((hairpins.id,), LARGE_INSERT_GUIDE + "#page=7")
    return graph.require_publishable()
