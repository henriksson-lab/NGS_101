"""Slide-DNA-seq molecular model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct,Row,Scene,Segment,feature,oligo,revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind)

# Supplementary Table 1 (Supplementary Information file 3, sheet 1), verbatim.
BEAD_OLIGO_5="GCCGCTACACGACGCTCTTCCGATCT"   # after 5'-TTTT-PCT-
BEAD_LINKER="TCTTCAGCGTTCCCGAGA"
BEAD_OLIGO_3="GCTCGGACACATGGGCG"
BRIDGE="CGTTAGCAAAGCTCCGCCCATGTGTC"
MOSAIC_BOTTOM="CTGTCTCTTATACA"               # 5'-Phos … -ddC-3'
PCR_FWD_BULK="AATGATACGGCGACCACCGAGATCTACAC"+"GACACATGGGCGGAGCTTTGCTAACGGTCGAG"
PCR_FWD_SLIDE_TAIL=il.P5
PCR_FWD_SLIDE_ARM=il.TRUSEQ_READ1               # printed with a *T before the terminal base
PCR_REV_TAIL="CAAGCAGAAGACGGCATACGAGAT"
PCR_REV_ARM="GTTGGCACCAGGCTTACGGATGTTGCACCAGC"
READ1="GCTTTGCTAACGGTCGAGAGATGTGTATAAGAGACAG"
READ2="CGGATGTTGCACCAGCAGATGTGTATAAGAGACAG"
INDEX1_SEQ="GCTGGTGCAACATCCGTAAGCCTGGTGCCAAC"
INDEX2_SEQ="CTCGACCGTTAGCAAAGCTCCGCCCATGTGTC"
SOURCE_OLIGO_EXCEPTIONS={
 "p5_primer":"Supplementary Table 1 prints this primer as three parts around a bracketed '[i5 barcode]' placeholder, so no whole strand occurs verbatim; the flanks are checked by eye against that row.",
 "p7_primer":"Supplementary Table 1 prints this primer as three parts around a bracketed '[i7 barcode]' placeholder, so no whole strand occurs verbatim; the flanks are checked by eye against that row.",
}
T5="GAGCTTTGCTAACGGTCGAG"+nx.ME
T7="CTTACGGATGTTGCACCAGC"+nx.ME

# The amplified strand is assembled from those printed oligos, not retyped: the P5 end
# from the slide-DNA-seq PCR forward primer, the barcode block from the bead oligo, the
# genomic flanks from the two Tn5 adapters, and the P7 end from the PCR reverse primer
# (its 3' 32 bases prime on the Tn5 adapter 2 arm, so only the 12-base remainder is new).
_REV_NEW=revcomp(PCR_REV_ARM[:len(PCR_REV_ARM)-len("CTTACGGATGTTGCACCAGC")])
BEAD_BARCODE_PARTS = (
 Segment("bead spatial barcode A","A"*7,"cbc",placeholder=True,feature=feature("slide_spatial_a","spatial_barcode","combinatorial",group="slide_bead",part="block 1",whitelist="sequenced bead array")),
 Segment("bead linker",BEAD_LINKER),
 Segment("bead spatial barcode B","B"*7,"cbc",placeholder=True,feature=feature("slide_spatial_b","spatial_barcode","combinatorial",group="slide_bead",part="block 2",whitelist="sequenced bead array")),
)
FINAL_LIBRARY=Construct([
 Segment("P5",il.P5,"p5"),
 Segment("i5","J"*8,"cbc",placeholder=True,feature=feature("slide_sample_i5","sample_index","unknown")),
 Segment("TruSeq Read 1 arm",PCR_FWD_SLIDE_ARM,"r1"),
 *BEAD_BARCODE_PARTS,
 Segment("bead 3′ ligation handle",BEAD_OLIGO_3),
 Segment("Tn5 adapter 1 handle + ME",T5,"me"),
 Segment("genomic fragment","X"*42,placeholder=True),
 Segment("Tn5 adapter 2 handle + ME, reverse complement",revcomp(T7),"me"),
 Segment("PCR reverse primer arm",_REV_NEW,"r2"),
 Segment("i7 reverse complement","I"*8,"cbc",placeholder=True,feature=feature("slide_sample_i7","sample_index","unknown")),
 Segment("P7 reverse complement",il.P7_RC,"p7")],name="slide-DNA-seq library")
SEQ_PRIMERS=(
 sp.custom("Read 1","slide-DNA Read 1",READ1,"Supplementary Table 1"),
 sp.custom("Index 1 (i7)","slide-DNA index 1 (sample index)",INDEX1_SEQ,"Supplementary Table 1"),
 sp.custom("Index 2 (i5)","slide-DNA index 2 (spatial barcode read)",INDEX2_SEQ,"Supplementary Table 1",
           "Reads the bead barcode, not an i5 sample index: it primes on the bead 3′ handle/Tn5 adapter 1 junction and runs back across barcode block B, the bead linker and block A."),
 sp.custom("Read 2","slide-DNA Read 2",READ2,"Supplementary Table 1"))
_e=sp.verify(FINAL_LIBRARY,SEQ_PRIMERS,required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _e: raise ValueError("slide-DNA library: "+"; ".join(_e))
TITLE="slide-DNA-seq — spatial capture of tissue genomic DNA"
NOTES="01_slide-dna-seq.html"
SOURCE='<a href="https://doi.org/10.1038/s41586-021-04217-4">Zhao et al., <i>Nature</i> (2022)</a>.'
SUMMARY=("The walkthrough starts with histone-depleted tissue DNA after custom Tn5 tagging "
         "on the bead array. Photocleavage releases bead oligos, and ligation adds the "
         "spatial barcode to nearby genomic fragments. In the reported 57/8/44/57 run, "
         "both mates start in genomic DNA. Index 2 reads both spatial barcode blocks.")
CAVEAT=("All four custom sequencing primers, the bead-oligo architecture and both PCR primers "
        "are source-printed. The spatial junction is inferred from exact pairing of the printed "
        "bridge to both ligating ends. Genomic sequence, opposite-strand completion and "
        "sample-index members remain open.")
FINAL_CAPTION="Representative captured genomic fragment with the two-block bead barcode and custom paired-end sequencing sites."
READ_LENGTHS={"Read 1":57,"Read 2":57,"Index 1 (i7)":8,"Index 2 (i5)":44}
SPATIAL_BARCODE_CYCLES = ", ".join(
    f"{span.cycle_start}–{span.cycle_end}"
    for span in sp.feature_spans(FINAL_LIBRARY, SEQ_PRIMERS, READ_LENGTHS)
    if span.read == "Index 2 (i5)" and span.feature.role == "spatial_barcode"
)
_INDEX2_PREFIX = sp.locate(FINAL_LIBRARY, SEQ_PRIMERS[2], n=5).reads
SPATIAL_PROCESSING = (
    "The publication-era analysis archive names its demultiplexed inputs R1 (first genomic mate), "
    "R2 (spatial barcode), and R3 (second genomic mate). It extracts two seven-base barcode blocks "
    "relative to the ACGCTGAAGA motif. The paired outputs are named R1 and R2 again, with the original "
    "R3 sequence now in the processed R2 and the barcode in both genomic-read headers. "
    "The spatial barcode is copied into a BAM UM tag after alignment."
)
SEQUENCING_INTRO = (
    "All four custom sequencing primers are printed in Supplementary Table 1. Read 1 and Read 2 "
    "enter genomic DNA from opposite custom Tn5 ends. Index 1 acquires the i7 sample index. "
    f"Index 2 begins with the fixed <code>{_INDEX2_PREFIX}</code> from the bead handle "
    "before the first spatial barcode block. "
    "Supplementary Methods §1.5 specifies 57, 57, 8 and 44 cycles for Read 1, Read 2, Index 1 and "
    f"Index 2 respectively. In the represented molecule, the spatial blocks occupy Index 2 cycles "
    f"{SPATIAL_BARCODE_CYCLES}. {SPATIAL_PROCESSING} "
    "The bulk WGS control uses a separate 40/40/8/8 recipe and PCR forward primer."
)
SEQUENCING_UNAVAILABLE=""
def oligos():
 yield oligo("Tn5 adapter 1",[Segment("custom handle + ME",T5,"me")],mods="5′ phosphate")
 yield oligo("Tn5 adapter 2",[Segment("custom handle + ME",T7,"me")])
 yield oligo("bead oligo",[Segment("5′ spacer + handle",BEAD_OLIGO_5),Segment("spatial barcode block 1","[7-nt split-pool barcode]",placeholder=True),Segment("bead linker",BEAD_LINKER),Segment("spatial barcode block 2","[7-nt split-pool barcode]",placeholder=True),Segment("3′ ligation handle",BEAD_OLIGO_3)],mods="5′ TTTT-PCT photocleavable linker")
 yield oligo("bridge oligo",[Segment("bead-to-Tn5 bridge","CGTTAGCAAAGCTCCGCCCATGTGTC")])
 yield oligo("Tn5 mosaic bottom",[Segment("mosaic bottom before dideoxy block","CTGTCTCTTATACA")],mods="5′ phosphate",three="-ddC-3′")
 yield oligo("slide-DNA PCR forward",[Segment("P5 and i5 flank","AATGATACGGCGACCACCGAGATCTACAC"),Segment("i5 index","[i5 barcode]",placeholder=True),Segment("TruSeq R1 site","ACACTCTTTCCCTACACGACGCTCTTCCGATC"),Segment("protected terminal T","*T",placeholder=True)])
 yield oligo("PCR reverse",[Segment("P7 and i7 flank","CAAGCAGAAGACGGCATACGAGAT"),Segment("i7 index","[i7 barcode]",placeholder=True),Segment("custom genomic-side arm","GTTGGCACCAGGCTTACGGATGTTGCACCAGC")])
 yield oligo("sequencing primer Read 1",[Segment("primer",READ1,"r1")])
 yield oligo("sequencing primer Read 2",[Segment("primer",READ2,"r2")])
 yield oligo("sequencing primer index 1",[Segment("primer",INDEX1_SEQ,"r2")])
 yield oligo("sequencing primer index 2 (spatial barcode read)",[Segment("primer",INDEX2_SEQ,"cbc")])
def sections(): return [
 ("Place tissue on a sequenced bead array",[Row(chunks=[("10-µm tissue section over beads with known spatial barcodes",None,False)])],"Each bead's barcode has already been assigned a coordinate by sequencing-by-ligation."),
 ("Remove histones and tagment DNA",[Row(chunks=[("custom Tn5 end ** genomic fragment ** custom Tn5 end", "me",False)])],"HCl exposes DNA and custom-loaded Tn5 fragments it in situ."),
 ("Photocleave and ligate bead barcodes",spatial_splice("sealed").rows(),"The inferred seal follows the bridge-aligned ends."),
 ("PCR-complete the library",[Row(chunks=[("P5/i5 — bead barcode — genomic insert — i7/P7",None,False)])],"Custom paired-end primers read the genomic insert."),]

def bridge_partition():
    """Find the unique published bridge split consistent with a ligatable nick."""
    split, = [
        k for k in range(1, len(BRIDGE))
        if T5.startswith(revcomp(BRIDGE[:k]))
        and BEAD_OLIGO_3.endswith(revcomp(BRIDGE[k:]))
    ]
    return BRIDGE[:split], BRIDGE[split:]


def bead_parts(*, sealed=False):
    _, bead_arm = bridge_partition()
    return [
        Segment("photoreleased bead 5′ region", BEAD_OLIGO_5),
        *BEAD_BARCODE_PARTS,
        Segment("bead handle upstream of bridge", BEAD_OLIGO_3[:-len(bead_arm)]),
        Segment("bead 3′ pairing site", revcomp(bead_arm), inferred=sealed),
    ]


def adapter1_parts(*, sealed=False):
    tn5_arm, _ = bridge_partition()
    return [
        Segment("Tn5 adapter 1 5′ pairing site", revcomp(tn5_arm), inferred=sealed),
        Segment("rest of Tn5 adapter 1", T5[len(tn5_arm):]),
        Segment("unresolved genomic fragment", "X" * 24, placeholder=True),
    ]


def spatial_splice(stage, retained=None):
    """Show the source-qualified first strand at the spatial junction."""
    tn5_arm, bead_arm = bridge_partition()
    bridge = [Segment("bridge 5′ Tn5-binding arm", tn5_arm),
              Segment("bridge 3′ bead-binding arm", bead_arm)]
    sc = Scene()
    if stage == "ready":
        sc.strand("bridge", bridge, rev=True, label="one continuous noncovalent bridge")
        sc.anneal("bead", bead_parts(), to="bridge",
                  pair=("bead 3′ pairing site", bridge[1].name), above=True)
        sc.anneal("genomic", adapter1_parts(), to="bridge",
                  pair=("Tn5 adapter 1 5′ pairing site", bridge[0].name),
                  above=True, mod5="p")
        sc.ligation_end("bead", "bead 3′ pairing site", kind="splinted", polarity="3-prime")
        sc.ligation_end("genomic", "Tn5 adapter 1 5′ pairing site", kind="splinted",
                        polarity="5-prime", owner="substrate")
        return sc
    joined = ([*bead_parts(sealed=True), *adapter1_parts(sealed=True)]
              if retained is None else retained.strands["joined"].segs)
    sc.strand("joined", joined,
              label="representative bead–Tn5–genomic strand")
    if stage == "sealed":
        sc.anneal("bridge", bridge, to="joined",
                  pair=(bridge[1].name, "bead 3′ pairing site"),
                  label="noncovalent bridge aligned across the seal")
    sc.junction("joined", "bead 3′ pairing site", "Tn5 adapter 1 5′ pairing site",
                "inferred bead 3′ OH–Tn5 5′ phosphate seal")
    sc.note("joined", "Local strand shown. The distal Tn5 end, opposite strand "
                      "and bridge occupancy after cleanup remain open.")
    return sc


def protocol_graph():
 source="Defining source: https://doi.org/10.1038/s41586-021-04217-4"
 graph=ProtocolGraph("slide-DNA-seq",authority=source)
 tissue=graph.input("tissue","10-µm tissue section",MaterialKind.BIOLOGICAL,primary=True)
 array=graph.input("bead_array","sequenced spatial barcode bead array",MaterialKind.SELECTION)
 placed=graph.product("placed_tissue","tissue registered to the spatial bead array",
                      MaterialKind.BIOLOGICAL)
 outside=graph.product("outside_array","tissue material outside usable bead positions",
                       MaterialKind.BIOLOGICAL)
 graph.react("array_registration","Place the tissue on the sequenced bead array",
             StepKind.BINDING,
             ((tissue,InputRole.TEMPLATE),(array,InputRole.SELECTION)),(placed,outside),
             changes_molecule=False)
 graph.mark_terminal(Terminal(
     outside.id, Disposition.UNRESOLVED,
     "Registration fixes which positions have usable spatial barcodes. Physical "
     "removal of tissue outside those positions remains unassigned."))
 acid=graph.input("histone_removal","0.1 N HCl, 5 min (after 0.5% Triton-X permeabilization)",MaterialKind.CONDITION)
 exposed=graph.product("exposed_dna","histone-depleted tissue DNA",MaterialKind.MOLECULAR)
 graph.react("deproteinize","Remove histones to expose tissue DNA",StepKind.DEPROTEINIZATION,
             ((placed,InputRole.TEMPLATE),(acid,InputRole.CONDITION)),(exposed,))
 transposome=graph.input("custom_transposome","Tn5 adapter 1 / adapter 2 with the blocked mosaic bottom strand",
                         MaterialKind.ADAPTER,
                         state=(T5,T7,MOSAIC_BOTTOM))
 tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
 tagged=graph.product("tagged_dna","custom-end-tagmented spatial tissue DNA",
                      MaterialKind.MOLECULAR)
 other_tags=graph.product("other_tagmentation_products","Other possible initial tagmentation products",
                          MaterialKind.MOLECULAR)
 graph.react("tagmentation","Install the custom tagmentation arms on tissue DNA",StepKind.TAGMENTATION,
             ((exposed,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
              (tn5,InputRole.CATALYST)),(tagged,other_tags))
 graph.mark_terminal(Terminal(
     other_tags.id, Disposition.UNRESOLVED,
     "The illustrated paired custom ends support the spatial library. Later "
     "physical recovery of fragments without those ends is unassigned."))
 bead_barcode=graph.input("bead_barcode","photocleaved two-block spatial bead oligo (365 nm, 3 min)",
                          MaterialKind.ADAPTER,
                          state=BEAD_OLIGO_5+"N"*7+BEAD_LINKER+"N"*7+BEAD_OLIGO_3)
 bridge=graph.input("bridge","bridge oligo, 10 µM, hybridized 37 °C 2 h in 4× SSC",
                    MaterialKind.OLIGO,state=BRIDGE)
 ligase=graph.input("ligase","T4 DNA ligase, 12 U/µL, 1 h at room temperature",MaterialKind.CATALYST)
 spatial=graph.product("spatial_dna","spatial-barcode-ligated genomic fragments",
                       MaterialKind.MOLECULAR,state=spatial_splice("sealed"),inferred=True)
 graph.react("spatial_ligation", "INFERRED splice — ligate the photocleaved bead barcode to Tn5 adapter 1",
             StepKind.LIGATION,
             ((tagged,InputRole.TEMPLATE),(bead_barcode,InputRole.STRUCTURAL),
              (bridge,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(spatial,),
             geometry=AdapterLigationGeometry.known(
                 "splinted", spatial_splice("ready"),
                 statement="Supplementary Table 1 gives a contiguous 14-base Tn5-binding "
                           "arm and 12-base bead-binding arm on the 26-base bridge. "
                           "Supplementary Methods §1.5 specifies photocleavage and T4 ligation."))
 digestion_source = "Published Slide-DNA-seq Supplementary Methods §1.5, post-ligation deproteinization"
 proteinase = graph.input("post_ligation_pk", "Proteinase K", MaterialKind.CATALYST)
 digestion_buffer = graph.input("post_ligation_buffer", "Tris/NaCl/SDS protein digestion buffer",
                               MaterialKind.CONDITION)
 digested = graph.product("post_ligation_digest", "Deproteinized spatially tagged DNA in digest",
                          MaterialKind.MOLECULAR, state=spatial.state, inferred=True)
 graph.react("post_ligation_deproteinize", "Digest protein at 55 °C overnight after spatial ligation",
             StepKind.DEPROTEINIZATION, ((spatial, InputRole.TEMPLATE),
                                        (proteinase, InputRole.CATALYST),
                                        (digestion_buffer, InputRole.CONDITION)), (digested,),
             source=digestion_source)
 graph.declare_reviewed_scope((digestion_buffer.id,), digestion_source)
 column = graph.input("post_ligation_column", "NucleoSpin Gel and PCR Clean-up",
                      MaterialKind.SELECTION)
 precursor = graph.product("spatial_pcr_input", "column-recovered spatially joined DNA",
                           MaterialKind.MOLECULAR, state=spatial_splice("recovered", digested.state), inferred=True)
 flowthrough = graph.product("post_ligation_waste", "column flow-through and washes",
                             MaterialKind.WASTE)
 graph.react("post_ligation_cleanup", "Purify ligated DNA before PCR", StepKind.CLEANUP,
             ((digested, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
             (precursor, flowthrough))
 graph.discard(flowthrough, "physical fractions removed during column purification")
 p5=graph.input("p5_primer","slide-DNA-seq indexed P5 PCR forward primer",MaterialKind.OLIGO,
                state=PCR_FWD_SLIDE_TAIL+"N"*8+PCR_FWD_SLIDE_ARM)
 p7=graph.input("p7_primer","indexed P7 PCR reverse primer",MaterialKind.OLIGO,
                state=PCR_REV_TAIL+"N"*8+PCR_REV_ARM)
 pcr_source = "Slide-DNA-seq Supplementary Methods §1.5; Buenrostro et al. 2015, PCR Amplification"
 mix=graph.input("polymerase","NEBNext High-Fidelity 2× PCR Master Mix in the cited method",
                 MaterialKind.MOLECULAR,source=pcr_source,inferred=True)
 polymerase=graph.product("library_pcr_enzyme","Polymerase in the PCR master mix",
                          MaterialKind.CATALYST,inferred=True)
 components=graph.product("library_pcr_components","Other contributions in the same PCR master mix",
                           MaterialKind.MOLECULAR,inferred=True)
 graph.react("library_mix_inventory","INFERRED — identify PCR master mix contributions",
             StepKind.GENERIC,((mix,InputRole.TEMPLATE),),(polymerase,components),
             changes_molecule=False,source=pcr_source)
 water=graph.input("library_pcr_water","Separately added PCR water in the cited ATAC-seq setup",
                   MaterialKind.CONDITION,source=pcr_source,inferred=True)
 extended=graph.product("spatial_pcr_extended","Recovered spatial DNA after the initial extension",
                        MaterialKind.MOLECULAR,state=precursor.state,inferred=True)
 carried_p5=graph.product("library_p5_carried","Indexed P5 primer carried in the same reaction",
                           MaterialKind.OLIGO,state=p5.state)
 carried_p7=graph.product("library_p7_carried","Indexed P7 primer carried in the same reaction",
                           MaterialKind.OLIGO,state=p7.state)
 carried_enzyme=graph.product("library_polymerase_carried","Polymerase carried in the same reaction",
                               MaterialKind.CATALYST)
 carried_components=graph.product("library_mix_carried","Master mix components carried in the same reaction",
                                  MaterialKind.MOLECULAR,inferred=True)
 carried_water=graph.product("library_water_carried","PCR water carried in the same reaction",
                             MaterialKind.CONDITION,inferred=True)
 graph.react("library_initial_extension","INFERRED — extend the recovered spatial DNA before cycling",
             StepKind.EXTENSION,((precursor,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                                (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
                                (components,InputRole.STRUCTURAL),(water,InputRole.CONDITION)),
             (extended,carried_p5,carried_p7,carried_enzyme,carried_components,carried_water),source=pcr_source)
 cycling=graph.input("library_pcr_cycling","Slide-DNA-seq PCR changes the annealing temperature to 65 °C",
                     MaterialKind.CONDITION,source=pcr_source)
 graph.declare_reviewed_scope((water.id, "library_mix_inventory", "library_initial_extension",cycling.id),pcr_source)
 library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 graph.react("library_pcr","PCR-complete the spatial library in the same reaction",
             StepKind.PCR,
             ((extended,InputRole.TEMPLATE),(carried_p5,InputRole.STRUCTURAL),
              (carried_p7,InputRole.STRUCTURAL),(carried_enzyme,InputRole.CATALYST),
              (carried_components,InputRole.STRUCTURAL),(carried_water,InputRole.CONDITION),
              (cycling,InputRole.CONDITION)),(library,),
             geometry=PCRGeometry.unavailable(
                 extended.state,reason="Both primer sites on the partially copied custom transposition product remain unverified."))
 finishing_source = source + " Supplementary Methods, final library cleanup and loading."
 beads=graph.input("final_ampure","0.9× AMPure XP",MaterialKind.SELECTION)
 eluate=graph.product("final_bead_eluate","Purified Slide-DNA-seq library",MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 removed=graph.product("final_bead_waste","Removed bead supernatant and washes",MaterialKind.WASTE)
 graph.react("final_bead_cleanup","Purify the amplified library with AMPure XP",StepKind.CLEANUP,
             ((library,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(eluate,removed),
             changes_molecule=False,source=finishing_source)
 graph.discard(removed,"Excluded from the recovered library.")
 quant=graph.product("kapa_qc_aliquot","Sample for KAPA Library Quantification Kit KK4824",
                     MaterialKind.MOLECULAR,state=eluate.state)
 retained=graph.product("sequencing_stock","Purified library retained after quantification",
                        MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 graph.react("allocate_final_qc","Reserve a KAPA quantification sample",StepKind.SPLIT,
             ((eluate,InputRole.TEMPLATE),),(quant,retained),changes_molecule=False,
             source=finishing_source)
 kapa_source = "KAPA KR0405 v11.20 (November 2020), pp. 1–2, kit KK4824."
 kapa_p5, kapa_p7 = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
 premix = graph.input("kapa_primer_premix", "KK4824 Library Quantification Primer Premix",
                      MaterialKind.MOLECULAR, source=kapa_source)
 forward = graph.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                         state=Construct([Segment("KAPA Primer 1", kapa_p5)]), source=kapa_source)
 reverse = graph.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                         state=Construct([Segment("KAPA Primer 2", kapa_p7)]), source=kapa_source)
 graph.react("describe_kapa_premix", "Identify the two oligos in the supplied primer premix",
             StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (forward, reverse),
             changes_molecule=False, source=kapa_source)
 qmix = graph.input("kapa_qpcr_master_mix", "KK4824 Universal SYBR FAST qPCR Master Mix",
                    MaterialKind.CATALYST, source=kapa_source)
 assayed = graph.product("kapa_qpcr_product", "Amplified analytical aliquot",
                         MaterialKind.QC, state=quant.state)
 assay_source = finishing_source
 graph.react("measure_kapa_qpcr", "Amplify the separate library aliquot for KAPA quantification",
             StepKind.PCR, ((quant, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                            (reverse, InputRole.STRUCTURAL), (qmix, InputRole.CATALYST)),
             (assayed,), source=assay_source,
             geometry=PCRGeometry.exact(
                 quant.state, PCRPrimer("KAPA Primer 1", kapa_p5), PCRPrimer("KAPA Primer 2", kapa_p7),
                 statement="The published KK4824 primer pair binds the terminal P5 and P7 ends. "
                           "The calibration standards are run separately."),
             relations=(MolecularRelation.PCR_PRODUCT,))
 standards = graph.input("kapa_standards", "KK4824 library calibration standards", MaterialKind.MOLECULAR,
                         source=kapa_source)
 standard_curve = graph.product("kapa_standard_curve", "Calibration curve from independent standards",
                                MaterialKind.CONDITION)
 reference_wells = graph.product("kapa_assayed_standards", "Assayed KAPA reference wells", MaterialKind.QC)
 graph.react("calibrate_kapa_qpcr", "Obtain the standard curve from the separate reference wells",
             StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, reference_wells),
             changes_molecule=False, source=kapa_source)
 graph.mark_terminal(Terminal(reference_wells.id, Disposition.QC, "Independent reference wells."))
 measured = graph.product("kapa_measured_sample", "Analytical sample after concentration estimation",
                          MaterialKind.QC)
 graph.react("estimate_library_concentration", "Estimate library concentration against the standard curve",
             StepKind.GENERIC, ((assayed, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION)),
             (measured,), changes_molecule=False, source=assay_source)
 graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical reactions."))
 graph.declare_reviewed_scope((premix.id, forward.id, reverse.id, qmix.id, "describe_kapa_premix",
                               standards.id, "calibrate_kapa_qpcr"), kapa_source)
 graph.declare_reviewed_scope(("measure_kapa_qpcr", "estimate_library_concentration"), assay_source)
 graph.declare_reviewed_scope((beads.id,"final_bead_cleanup","allocate_final_qc",retained.id),finishing_source)
 run_source = "Published Slide-DNA-seq Supplementary Notes §1.5, lines 114–117"
 sequencer = graph.input("spatial_dna_sequencer", "Illumina NextSeq or NovaSeq",
                         MaterialKind.CONDITION, source=run_source)
 loaded = graph.product("loaded_spatial_dna_library", "Retained spatial DNA stock supplied to sequencing",
                        MaterialKind.LIBRARY,state=retained.state)
 graph.react("load_spatial_dna_library", "Load retained library for spatial DNA sequencing",
             StepKind.GENERIC, ((retained,InputRole.TEMPLATE),(sequencer,InputRole.CONDITION)),
             (loaded,), changes_molecule=False, source=run_source)
 graph.declare_reviewed_scope((sequencer.id, "load_spatial_dna_library", loaded.id), run_source)
 graph.sequence(loaded,SequencingPlan(
     library=FINAL_LIBRARY,primers=SEQ_PRIMERS,
     acquired_roles=("Read 1","Index 1 (i7)","Index 2 (i5)","Read 2"),
     limitation="Published Supplementary Table 2 and the study portal identify the spatial DNA sample "
                "series separately from slide-RNA-seq, snRNA-seq and scWGS. This acquisition applies to "
                "the spatial DNA series. Sample metadata identify the series; primer geometry remains inferred. "
                + SPATIAL_PROCESSING,
     read_lengths=READ_LENGTHS,
     read_uses={"Read 1":"include","Read 2":"include",
                "Index 1 (i7)":"demultiplex","Index 2 (i5)":"extract"}))
 graph.declare_reviewed_scope((
     "tissue","bead_array","array_registration","histone_removal","deproteinize",
     "custom_transposome","tn5","tagmentation","bead_barcode","bridge","ligase",
     "spatial_ligation","post_ligation_pk","post_ligation_deproteinize","post_ligation_column",
     "post_ligation_cleanup","p5_primer","p7_primer","polymerase","library_pcr","library"),source)
 return graph.require_publishable()
