"""TEA-seq molecular model."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, oligo, revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from tagmentation import compact_gapped_duplex
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role
CELL=feature("tea_cell","cell_barcode","whitelist",whitelist="10x Multiome bead barcode")
RNA_I5=feature("tea_rna_i5","sample_index","unknown")
RNA_I7=feature("tea_rna_i7","sample_index","unknown")
ATAC_I7=feature("tea_atac_i7","sample_index","unknown")
ADT_I7=feature("tea_adt_i7","sample_index","unknown")
RNA_UMI=feature("tea_rna_umi","umi","random")
ADT_UMI=feature("tea_adt_umi","umi","random")
ANTIBODY=feature("tea_antibody","feature_barcode","whitelist",whitelist="TotalSeq-A antibody-tag panel")
PARTIAL_R1=il.TRUSEQ_READ1[11:]
ATAC_SPACER="CGCGTCTG"
# CG000338 Rev A §5.1 names PN-2000128. CG000168 Rev A appendix
# prints the same part's bases in its Single Cell ATAC workflow.
ATAC_PRIMER_B = il.P5[:22]
# Table 5 supplies this complete 3-prime arm, including terminal phosphorothioate A.
ADT_I7_ARM="GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
ADT_CAPTURE=ADT_I7_ARM[12:]
ADT_P5_PRIMER=il.NEBNEXT_UNIVERSAL_PRIMER[:49]


def rna_bead_primer():
    return Construct([Segment("partial TruSeq Read 1",PARTIAL_R1,"r1"),
        Segment("cell barcode","N"*16,"cbc",placeholder=True,feature=CELL),
        Segment("RNA UMI","N"*12,"umi",placeholder=True,feature=RNA_UMI),
        Segment("poly(dT)","T"*30),Segment("VN anchor","VN",placeholder=True,bottom="BN",length_bp=2)])


def cell_contents(*components):
    scene = Scene()
    for component in components:
        scene.strand(component, [role(component)])
    return scene


def tagmented_contents():
    # Nextera-type transposase ends (INFERRED): 10x names ATAC Enzyme B (PN-2000265) without
    # printing its loaded oligos; the Multiome ATAC library carries the standard Nextera
    # Read 1 / Read 2 arms, so one tagmented fragment is drawn with s5-ME and s7-ME ends
    # and the canonical nine-base gaps (Tn5 geometry, scm-t-seq model).
    gap = nx.TAGMENTATION_GAP
    core = Segment("accessible genomic DNA", "X" * 24, placeholder=True)
    s5, s7 = Segment("s5", nx.S5, "s5", inferred=True), Segment("s7", nx.S7, "s7", inferred=True)
    me = Segment("Mosaic end", nx.ME, "me", inferred=True)
    sc = Scene()
    sc.strand("top", [s5, me, Segment("left stagger", "X" * gap, placeholder=True), core],
              label="INFERRED tagmented accessible DNA with Nextera-type ends")
    sc.anneal("bottom", [s7, me, Segment("right stagger", "X" * gap, placeholder=True),
                         *complement_segments([core])], to="top", pair=(core.name + "'", core.name))
    for name, partner in (("left short adapter", "top"), ("right short adapter", "bottom")):
        sc.anneal(name, complement_segments([me], suffix=""), to=partner,
                  pair=(me.name, me.name), above=partner == "bottom")
    sc = compact_gapped_duplex(sc, top="top", bottom="bottom", left_short="left short adapter",
                               right_short="right short adapter", gap_nt=gap)
    for component in ("poly(A) RNA", "cell-associated antibody tags"):
        sc.strand(component, [role(component)])
    return sc


def rna_library():
    # CG000338 Rev A p80 prints the complete dual-index GEX product.
    return Construct([Segment("P5 flank",il.P5[:-4],"p5"),
        Segment("i5 sample index","N"*10,"cbc",placeholder=True,feature=RNA_I5),
        Segment("TruSeq Read 1",il.TRUSEQ_READ1,"r1"),
        *rna_bead_primer().segments[1:],
        Segment("cDNA insert","X"*40,placeholder=True),
        Segment("dA junction","A"),Segment("TruSeq Read 2 arm",il.INDEX1_PRIMER,"r2"),
        Segment("i7 reverse complement","N"*10,"cbc",placeholder=True,feature=RNA_I7),
        Segment("P7 reverse complement",il.P7_RC,"p7")],name="TEA-seq dual-index gene-expression library")


def atac_library():
    # The cell barcode is at the P5 end and is acquired in forward-workflow I2.
    return Construct([Segment("P5",il.P5,"p5"),
        Segment("shared cell barcode","N"*16,"cbc",placeholder=True,feature=CELL),
        Segment("ATAC spacer",ATAC_SPACER),Segment("Nextera Read 1",nx.READ1_PRIMER,"r1"),
        Segment("accessible genomic DNA","X"*42,placeholder=True),
        Segment("Nextera Read 2 arm",nx.INDEX1_PRIMER,"r2"),
        Segment("i7 reverse complement","N"*8,"cbc",placeholder=True,feature=ATAC_I7),
        Segment("P7 reverse complement",il.P7_RC,"p7")],name="TEA-seq Multiome ATAC library")


def adt_library():
    # Derived from the Multiome bead and Table 5 SI-PCR-Oligo/ADT-i7 pair.
    return Construct([Segment("P5 flank",il.P5[:-4],"p5"),
        Segment("TruSeq Read 1",il.TRUSEQ_READ1,"r1"),
        Segment("shared cell barcode","N"*16,"cbc",placeholder=True,feature=CELL),
        Segment("ADT UMI","N"*12,"umi",placeholder=True,feature=ADT_UMI),
        Segment("poly(dT)","T"*30),Segment("VN anchor","VN",placeholder=True,length_bp=2),
        Segment("antibody barcode reverse complement","N"*15,"cbc",placeholder=True,feature=ANTIBODY),
        Segment("small-RNA Read 2 arm",revcomp(ADT_I7_ARM),"r2"),
        Segment("i7 reverse complement","N"*8,"cbc",placeholder=True,feature=ADT_I7),
        Segment("P7 reverse complement",il.P7_RC,"p7")],name="TEA-seq antibody-tag PCR endpoint")


RNA=rna_library()
ATAC=atac_library()
ADT=adt_library()
FORWARD_INDEX_SOURCE="10x CG000373 Rev A pp2–3; author TEA bench protocol step80 (forward indexing)"
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],
    sp.custom("Index 2 (i5)","P5-facing GEX forward-index priming span",il.P5[:-4],FORWARD_INDEX_SOURCE,
        "The printed P5-side binding span locates the forward-workflow index entry; no added custom sequencing oligo is asserted."),
    sp.TRUSEQ["R2"])
ATAC_P=(sp.NEXTERA["R1"],sp.NEXTERA["I1"],
    sp.custom("Index 2 (i5)","P5-facing ATAC forward-index priming span",il.P5,FORWARD_INDEX_SOURCE,
        "Forward I2 enters the cell barcode from P5; it does not traverse the eight-base spacer."),
    sp.NEXTERA["R2"])
ADT_P=()
for _library,_primers in ((RNA,SEQ_PRIMERS),(ATAC,ATAC_P)):
    _problems=sp.verify(_library,_primers,required_roles=tuple(p.role for p in _primers))
    if _problems:raise ValueError("; ".join(_problems))
if sp.verify(ADT,(sp.TRUSEQ["R1"],),required_roles=("Read 1",)):
    raise ValueError("TEA-seq ADT must retain the Table 5 TruSeq Read 1 site")
TITLE="TEA-seq — transcripts, epitopes and accessibility"
NOTES="01_tea-seq.html"
SOURCE='<a href="https://doi.org/10.7554/eLife.63632">Swanson et al., <i>eLife</i> (2021)</a>.'
MULTIOME_GUIDE='<a href="https://assets.ctfassets.net/an68im79xiti/5tnYerYC4FdDwYK0hlcfWj/cc46120ef02327249b5c42f24f44d699/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf">10x CG000338 Rev A, Sequences appendix, p. 80</a>'
SUMMARY="Oligo-tagged antibodies are combined with a 10x Single Cell Multiome workflow so RNA, surface epitopes and accessible chromatin share one cell identity but become three sequencing libraries."
LIBRARY_EVIDENCE = (
    "The gene-expression and ATAC endpoint structures come from " + MULTIOME_GUIDE +
    ". CG000317 Rev B p. 70 gives the GEX ligation and TT contact geometry for the catalog-linked stock. "
    "The bench protocol step 80 and CG000373 Rev A describe forward indexing. "
    "Supplementary file 5 gives the ADT PCR primers. Individual bead barcodes and antibody tags remain unassigned."
)
GEX_PREFIX_NOTE = (
    "CG000338 Rev A p. 80 gives a 25-base P5-side flank before i5. "
    "CG000317 Rev E p. 72 gives a 29-base flank with four extra bases (ACAC) for the same TT kit "
    "(PN-1000215, plate PN-3000431). The RNA panel uses the cited Rev A layout. "
    "The flank in the study library remains unverified."
)
PREAMP_AND_CLEANUP_NOTE = (
    "The article gives 5 µL of Pre-Amp Primers per 100 µL reaction and describes the final ADT cleanup "
    "as dual-sided at 1.6×. The authors’ TEA-seq V.2 bench protocol gives 4 µL in step 46 and one 1.6× "
    "cleanup in step 64. The workflow shows the bench protocol’s ADT cleanup. Preamplification volume "
    "does not enter the molecular model."
)

FINAL_LIBRARIES=(("RNA library",RNA,SEQ_PRIMERS,"Poly(A) RNA captured by the Multiome bead.","Read 1 carries cell barcode and UMI; Read 2 reports cDNA."),("ATAC library",ATAC,ATAC_P,"Tagmented accessible chromatin carrying the same cell identity.","Paired genomic reads use Nextera sites."),("Antibody-tag library",ADT,ADT_P,"INFERRED — antibody-tag endpoint reconstructed from the printed PCR primers and bead scaffold.","Barcode and UMI identify the epitope observation."))
# Swanson et al., published v2 Methods, Sequencing: all three libraries
# share these instrument reads. The datatype-specific masks are applied later.
RUN_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 10, "Index 2 (i5)": 16, "Read 2": 90}
RUN_USES = {
    "rna": {"Read 1": "extract", "Index 1 (i7)": "demultiplex",
            "Index 2 (i5)": "demultiplex", "Read 2": "include"},
    "atac": {"Read 1": "include", "Index 1 (i7)": "demultiplex",
             "Index 2 (i5)": "extract", "Read 2": "include"},
    "adt": {"Read 1": "extract", "Index 1 (i7)": "demultiplex",
            "Index 2 (i5)": "technical", "Read 2": "extract"},
}
RETAINED_CYCLES = {
    "RNA library": dict(zip(RUN_LENGTHS, (28, 10, 10, 90))),
    "ATAC library": dict(zip(RUN_LENGTHS, (50, 8, 16, 50))),
    "Antibody-tag library": dict(zip(RUN_LENGTHS, (28, 8, 0, 90))),
}


def _run_note(heading):
    acquired = "/".join(str(length) for length in RUN_LENGTHS.values())
    retained = "/".join(str(length) for length in RETAINED_CYCLES[heading].values())
    return f"The NovaSeq acquires {acquired} cycles. The {heading} mask retains {retained}."


ADT_LIMITATION = (_run_note("Antibody-tag library") +
                  " Table 5 establishes the PCR-derived small-RNA read arm. The loaded ADT "
                  "Read 2 and Index 1 primers and their exact contacts remain unresolved.")
ADT_READ_CONTENT = {
    "Read 1": "Cell barcode and UMI in the 28 retained cycles",
    "Index 1 (i7)": "ADT sample index in the 8 retained cycles",
    "Index 2 (i5)": "Acquired by the instrument and fully masked for ADT processing",
    "Read 2": "Antibody-tag read; exact entry site unresolved",
}
READ_SPECS = {"Antibody-tag library": tuple(
    sp.read_spec(role, length, ADT_READ_CONTENT[role], RUN_USES["adt"][role])
    for role, length in RUN_LENGTHS.items())}
SEQUENCING_UNAVAILABLE={"Antibody-tag library":ADT_LIMITATION}
def oligos():
    """Author Table 5 primers and the cited 10x Rev A gel-bead scaffolds."""
    yield oligo("SI-PCR-Oligo for ADT", [Segment("P5 ADT primer", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC")])
    yield oligo("ADT i7 primer", [Segment("P7 and index flank", "CAAGCAGAAGACGGCATACGAGAT"), Segment("8-base i7 index", "NNNNNNNN", placeholder=True), Segment("ADT-binding arm", "GTGACTGGAGTTCCTTGGCACCCGAGAATTCC"), Segment("terminal phosphorothioate A", "*A", placeholder=True)])
    yield oligo("10x Multiome RNA gel-bead primer (CG000338 Rev A)", [Segment("Read 1 arm", "CTACACGACGCTCTTCCGATCT"), Segment("cell barcode", "N"*16, placeholder=True), Segment("UMI", "N"*12, placeholder=True), Segment("oligo(dT) capture", "T"*30+"VN", placeholder=True)])
    yield oligo("10x Multiome ATAC gel-bead primer (same guide)", [Segment("P5 and index flank", "AATGATACGGCGACCACCGAGATCTACAC"), Segment("cell barcode", "N"*16, placeholder=True), Segment("ATAC spacer", "CGCGTCTG")])
def sections():return [("Stain permeabilized cells",[Row(chunks=[("epitope — antibody — feature barcode — poly(A)","cbc",False)])],"TotalSeq-A oligos encode surface epitopes."),("Tagment and partition",[Row(chunks=[("accessible DNA + poly(A) RNA + antibody tags → one barcoded GEM","me",False)])],"The Multiome workflow associates all three analytes with the same cell."),("Split by analyte",[Row(chunks=[("shared product ├─ RNA\n               ├─ ATAC\n               └─ antibody tags",None,False)])],"Modality-specific PCRs create three libraries.")]


def adt_precursor():
    return Construct([Segment("partial Read 1",PARTIAL_R1,"r1"),
        *ADT.segments[2:7],Segment("copied ADT capture handle",revcomp(ADT_CAPTURE),"r2")],
        name="TEA-seq pre-index ADT cDNA")


# CG000317 Rev B p. 70 prints these same catalogue parts. The TEA-seq article
# names the parts, and CG000338 Rev A p. 80 corroborates the resulting layout.
GEX_ADAPTER_GUIDE = "10x CG000317 Rev B Appendix p. 70"
GEX_TT_FORWARD_ARM = il.TRUSEQ_READ1[:24]
GEX_TT_REVERSE_ARM = il.TRUSEQ_READ2[:21]


def gex_adapter_stock():
    long = Segment("PN-2000094 long Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True)
    stem = Segment("PN-2000094 short stem", il.STEM_COMPLEMENT, "r2", inferred=True)
    tip = Segment("adapter dT", "T", inferred=True)
    stock = Scene()
    stock.strand("long", [long], label="INFERRED PN-2000094 long strand")
    stock.anneal("short", [stem, tip], to="long", pair=(stem.name, long.name),
                 label="INFERRED PN-2000094 short strand")
    stock.ligation_end("short", tip.name, kind="cohesive", polarity="3-prime")
    return stock


def gex_ligation(substrate, stock):
    donor = stock.strands["long"].segs[0]
    stem, tip = stock.strands["short"].segs
    top = substrate.strands["top"]
    bottom = substrate.strands["bottom"]
    flank, da = top.segs[-2:]
    ready = deepcopy(stock)
    ready.anneal("recipient", [flank, da], to="short",
                 pair=(da.name, tip.name), above=True, label="Local prepared GEX 3′ end")
    donor_end, = ready.overhangs
    recipient = next(end for end in substrate.overhangs if end.strand == "top")
    reference = Construct([*top.segs, donor],
                          name="TEA-seq representative adaptor-ligated GEX precursor")
    sealed = Scene()
    sealed.strand("top", reference.segments, label=reference.name, mod5=top.mod5)
    sealed.anneal("bottom", [stem, tip, *bottom.segs], to="top",
                  pair=(stem.name, donor.name), label="short adapter on complementary strand")
    sealed.junction("top", da.name, donor.name)
    sealed.junction("bottom", tip.name, bottom.segs[0].name)
    sealed.overhang("bottom", bottom.segs[-1].name, polarity="3-prime", owner="substrate",
                    text="Opposite 3′ dA in this one-junction view")
    return AdapterLigationGeometry.known(
        "cohesive", substrate, ready, contact_pairs=((donor_end, recipient),),
        statement=GEX_ADAPTER_GUIDE +
        " illustrates the article's PN-2000094 and compatible dA/dT junction. "
        "CG000338 Rev A p. 80 corroborates the resulting GEX layout."), sealed, reference


def gex_index_geometry(reference):
    forward_site = PARTIAL_R1[:13]
    if not GEX_TT_FORWARD_ARM.endswith(forward_site):
        raise ValueError("TT forward footprint must be at the source primer's 3′ end")
    return PCRGeometry.exact(
        reference,
        PCRPrimer("TT forward binding footprint", forward_site, len(forward_site), inferred=True),
        PCRPrimer("TT reverse binding footprint", GEX_TT_REVERSE_ARM,
                  len(GEX_TT_REVERSE_ARM), inferred=True),
        statement=GEX_ADAPTER_GUIDE + " gives the TT Set A 3′ arms. "
        "Both binding footprints face inward on this representative GEX precursor. "
        "The selected index pair and disputed P5 prefix remain unassigned to the physical primers.")



def _index_library(g,prefix,template,final,primers,reviewed,*,geometry,
                   forward_state=None,reverse_state=None,limitation="",conditions="",cleanup="",relations=()):
    """Declare this protocol's indexing step with explicit endpoint and geometry."""
    forward=g.input(prefix+"_forward",prefix+" indexing forward primer",MaterialKind.OLIGO,
                    state=forward_state,inferred=forward_state is None)
    reverse=g.input(prefix+"_reverse",prefix+" indexing reverse primer",MaterialKind.OLIGO,
                    state=reverse_state,inferred=reverse_state is None)
    polymerase=g.input(prefix+"_polymerase",prefix+" indexing polymerase",MaterialKind.CATALYST)
    amplified = g.product(prefix + "_indexed_products", "Indexed " + prefix + " PCR products",
                          MaterialKind.MOLECULAR, state=final)
    program=g.input(prefix+"_pcr_program",conditions,MaterialKind.CONDITION,
                    source="Swanson et al., published TEA-seq library preparation and sequencing Methods") if conditions else None
    g.react(prefix+"_pcr","Index and amplify the "+prefix+" library",StepKind.PCR,
        ((template,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
         (reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST))+(((program,InputRole.CONDITION),) if program else ()),(amplified,),geometry=geometry,relations=relations)
    cleanup_source = "Swanson et al., published TEA-seq library preparation and sequencing Methods"
    beads = g.input(prefix + "_final_spri", cleanup, MaterialKind.SELECTION, source=cleanup_source)
    purified = g.product(prefix + "_purified_library", "Cleaned indexed " + prefix + " library",
                         MaterialKind.MOLECULAR, state=final)
    waste = g.product(prefix + "_final_spri_waste", "Unretained SPRIselect fractions", MaterialKind.WASTE)
    cleanup_step = prefix + "_clean_indexed_library"
    g.react(cleanup_step, "Recover the indexed library by SPRIselect", StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (purified, waste),
            changes_molecule=False, source=cleanup_source)
    g.discard(waste, "Outside the retained library fraction.")
    final_material = g.product(prefix + "_library", final.name, MaterialKind.LIBRARY, state=final)
    quant = g.product(prefix + "_quant_sample", "Aliquot for KAPA KK4844 qPCR", MaterialKind.QC,
                      state=final)
    sizing = g.product(prefix + "_sizing_sample", "Aliquot for Bioanalyzer High Sensitivity DNA",
                        MaterialKind.QC, state=final)
    allocate = prefix + "_allocate_final_qc"
    g.react(allocate, "Allocate concentration and sizing samples and retain the sequencing library",
            StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (quant, sizing, final_material),
            changes_molecule=False, source=cleanup_source)
    g.mark_terminal(Terminal(quant.id, Disposition.QC, "Independent analytical qPCR sample."))
    g.mark_terminal(Terminal(sizing.id, Disposition.QC, "Independent analytical sizing sample."))
    g.declare_reviewed_scope((beads.id, cleanup_step, allocate), cleanup_source)
    g.sequence(final_material,SequencingPlan(library=final,primers=tuple(primers),
        acquired_roles=tuple(RUN_LENGTHS),read_lengths=RUN_LENGTHS,
        read_uses=RUN_USES[prefix],limitation=limitation))
    reviewed.extend((forward.id,reverse.id,polymerase.id,prefix+"_pcr",final_material.id)+((program.id,) if program else ()))


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cells=g.input("cells","permeabilized cells containing RNA, chromatin and surface epitopes",MaterialKind.BIOLOGICAL,state=cell_contents("poly(A) RNA","accessible chromatin","surface epitopes"),primary=True)
 antibodies=g.input("antibodies","poly(A)-tailed TotalSeq-A antibodies",MaterialKind.SELECTION,inferred=True,source=SOURCE+" (selected antibody-tag member sequences unverified)")
 stained=g.product("stained","cells retaining epitope-specific antibody tags",MaterialKind.MOLECULAR,state=cell_contents("poly(A) RNA","accessible chromatin","cell-associated antibody tags"))
 unbound=g.product("unbound","unbound antibody tags",MaterialKind.WASTE)
 g.react("stain","Stain permeabilized cells with oligo-tagged antibodies",StepKind.BINDING,((cells,InputRole.TEMPLATE),(antibodies,InputRole.SELECTION)),(stained,unbound)); g.discard(unbound,"does not report a cell-associated epitope")
 transposome=g.input("transposome","ATAC Enzyme B PN-2000265 loaded transposome",MaterialKind.ADAPTER,inferred=True,source=SOURCE+" (source names the Multiome reagent; its loaded-end molecular state is undeclared in this model)")
 tn5=g.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
 tagged=g.product("tagged","stained cells retaining tagmented chromatin and RNA",MaterialKind.MOLECULAR,
                  state=tagmented_contents())
 other_atac=g.product("tn5_waste","Other tagmentation product classes",MaterialKind.MOLECULAR)
 g.react("tagment","Tagment accessible chromatin",StepKind.TAGMENTATION,((stained,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,other_atac))
 g.mark_terminal(Terminal(other_atac.id, Disposition.UNRESOLVED,
                         "Recovery and amplification by tagmentation product class are unassigned."))
 droplets=g.input("droplets","10x Multiome GEM partitioning condition",MaterialKind.CONDITION)
 occupied=g.product("occupied","shared GEM contents before RT and barcoding",MaterialKind.MOLECULAR,state=tagged.state)
 failed=g.product("failed","empty or unresolved GEM products",MaterialKind.WASTE)
 g.react("partition","Partition cells with barcoded gel beads",StepKind.PARTITION,((tagged,InputRole.TEMPLATE),(droplets,InputRole.CONDITION)),(occupied,failed),changes_molecule=False); g.discard(failed,"does not retain a resolvable cell barcode")
 bead=g.input("bead_primer","cell-barcode/UMI oligo(dT) bead primer",MaterialKind.OLIGO,state=rna_bead_primer(),source=MULTIOME_GUIDE)
 rt=g.input("rt","reverse transcriptase",MaterialKind.CATALYST)
 tso=g.input("tso","Template Switch Oligo PN-3000228",MaterialKind.OLIGO,inferred=True,
     source=SOURCE+" (named reagent; exact TSO state undeclared in this graph)")
 atac_bead=g.input("atac_bead_primer","Multiome P5/cell-barcode ATAC bead primer",MaterialKind.OLIGO,
     state=Construct([Segment("P5",il.P5),Segment("cell barcode","N"*16,placeholder=True,feature=CELL),Segment("ATAC spacer",ATAC_SPACER)]),source=MULTIOME_GUIDE)
 barcoding=g.input("barcoding_enzyme","Multiome Barcoding Enzyme Mix PN-2000266",MaterialKind.CATALYST)
 gex_interval = [*bead.state, role("transcript cDNA; distal end unresolved")]
 atac_interval = tuple(atac_bead.state)
 barcoded_state = Scene()
 barcoded_state.strand("transcript cDNA", gex_interval)
 barcoded_state.strand("ATAC DNA", [*atac_interval, role("transposed DNA; local join and distal end unassigned")],
                       label="Bead-derived barcode region on the selected ATAC class")
 barcoded_state.strand("ADT cDNA", list(adt_precursor()),
                        label="Representative cell-barcoded ADT cDNA strand")
 pool_state = deepcopy(barcoded_state)
 atac_copy = [replace(seg, inferred=True) for seg in complement_segments(atac_interval)]
 pool_state.anneal("ATAC P5-side copy", atac_copy, to="ATAC DNA",
                   pair=(atac_copy[-1].name, atac_interval[0].name), mod5="…",
                   label="INFERRED — local preamplified P5 and barcode complement")
 barcoded=g.product("barcoded_pool","barcoded GEX, ATAC and ADT molecules in one pool",MaterialKind.MOLECULAR,state=barcoded_state)
 g.react("reverse_transcribe","Gel-bead primers install the shared cell barcode during the GEM reaction",StepKind.REVERSE_TRANSCRIPTION,
     ((occupied,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(atac_bead,InputRole.STRUCTURAL),
      (tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),(barcoding,InputRole.CATALYST)),(barcoded,))
 quench = g.input("gem_quench_agent", "5 µL Quenching Agent PN-2000269", MaterialKind.CONDITION)
 stopped = g.product("quenched_gem_pool", "Quenched GEM mixture before phase separation",
                     MaterialKind.MOLECULAR, state=barcoded_state)
 g.react("quench_gems", "Quench the GEM incubation", StepKind.QUENCHING,
     ((barcoded, InputRole.TEMPLATE), (quench, InputRole.CONDITION)), (stopped,), changes_molecule=False)
 recovery = g.input("gem_recovery_agent", "Recovery Agent PN-220016", MaterialKind.CONDITION)
 aqueous = g.product("gem_aqueous", "Retained aqueous phase containing barcoded molecules",
                     MaterialKind.MOLECULAR, state=barcoded_state)
 separated = g.product("gem_nonretained_phase", "Nonretained fraction from phase separation", MaterialKind.WASTE)
 g.react("recover_aqueous", "Separate the phases and retain the aqueous fraction", StepKind.EXTRACTION,
     ((stopped, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
     (aqueous, separated), changes_molecule=False)
 g.discard(separated, "Excluded during the phase separation.")
 cleanup_source = SOURCE + " Materials and methods, TEA-seq GEM cleanup and preamplification"
 silane = g.input("silane", "Dynabeads MyOne SILANE", MaterialKind.SELECTION,
                  source=cleanup_source)
 silane_retained = g.product("silane_recovered", "SILANE-recovered barcoded TEA-seq molecules",
                             MaterialKind.MOLECULAR, state=aqueous.state)
 silane_waste = g.product("silane_waste", "SILANE cleanup excluded fractions", MaterialKind.WASTE)
 g.react("recover_silane", "Recover the barcoded molecules using SILANE beads", StepKind.CLEANUP,
     ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION)), (silane_retained, silane_waste),
     changes_molecule=False, source=cleanup_source)
 g.discard(silane_waste, "Excluded by the first cleanup.")
 cleanup=g.input("gem_cleanup","2.0× SPRIselect cleanup",MaterialKind.SELECTION,source=cleanup_source)
 recovered=g.product("recovered_pool","recovered barcoded TEA-seq molecules",MaterialKind.MOLECULAR,
                     state=silane_retained.state)
 spent=g.product("gem_cleanup_waste","removed barcoding reagents and unretained molecules",MaterialKind.WASTE)
 g.react("recover","Clean the SILANE-recovered molecules using SPRIselect",StepKind.CLEANUP,
     ((silane_retained,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),(recovered,spent),
     changes_molecule=False,source=cleanup_source)
 g.discard(spent,"Does not enter the retained preamplification mixture.")
 g.declare_reviewed_scope((silane.id, "recover_silane"), cleanup_source)
 preamp=g.input("preamp_primers","Pre-Amp Primers PN-2000271",MaterialKind.OLIGO,inferred=True,
     source=SOURCE+" (named reagent; exact primer states undeclared in this model)")
 adt_source = SOURCE + " Methods, preamplification and cDNA amplification; Supplementary file 5"
 adt_amp=g.input("adt_rev_amp","ADT-Rev-AMP premix aliquot, 0.2 µM",MaterialKind.OLIGO,
     state=Construct([Segment("ADT-Rev-AMP",ADT_CAPTURE[:-1])]),source=adt_source)
 preamp_pol=g.input("preamp_polymerase","Pre-Amp Mix PN-2000270",MaterialKind.CATALYST)
 amplified=g.product("preamp_products","preamplified ATAC, GEX and ADT mixture before cleanup",MaterialKind.MOLECULAR,state=pool_state)
 g.react("preamp","Preamplify the shared molecules with added ADT-Rev-AMP (7 cycles)",StepKind.PCR,
     ((recovered,InputRole.TEMPLATE),(preamp,InputRole.STRUCTURAL),(adt_amp,InputRole.STRUCTURAL),
      (preamp_pol,InputRole.CATALYST)),(amplified,),
     geometry=StrandPCRGeometry(
         recovered.state,
         (PCRStrandContact("ADT cDNA", adt_amp.id, adt_amp.state, len(adt_amp.state)),),
         "The printed ADT-Rev-AMP contacts the copied capture handle on a selected recovered "
         "ADT strand. Commercial primer identities and contacts on the other precursor "
         "classes remain unresolved."))
 preamp_spri=g.input("preamp_spri","2.0× SPRIselect cleanup",MaterialKind.SELECTION)
 preamplified=g.product("preamplified_pool","purified preamplified ATAC, GEX and ADT mixture",MaterialKind.MOLECULAR,state=pool_state)
 preamp_waste=g.product("preamp_spri_waste","unbound primers and reagents",MaterialKind.WASTE)
 g.react("preamp_cleanup","Purify the preamplified mixture (2.0× SPRIselect)",StepKind.CLEANUP,
     ((amplified,InputRole.TEMPLATE),(preamp_spri,InputRole.SELECTION)),(preamplified,preamp_waste),changes_molecule=False)
 g.discard(preamp_waste,"removed in the 2.0× SPRIselect supernatant")
 atac=g.product("atac_branch","aliquot for ATAC sample-index PCR",MaterialKind.MOLECULAR,state=pool_state)
 cdna_aliquot=g.product("cdna_aliquot","aliquot for cDNA and ADT amplification",MaterialKind.MOLECULAR,state=pool_state)
 g.react("allocate","Allocate preamplified material to ATAC and cDNA workflows",StepKind.SPLIT,
     ((preamplified,InputRole.TEMPLATE),),(atac,cdna_aliquot),changes_molecule=False)
 cdna_primers=g.input("cdna_primers","cDNA Primers PN-2000089",MaterialKind.OLIGO,inferred=True,
     source=SOURCE+" (exact primer pair undeclared in this model)")
 cdna_mix_source = "Published TEA-seq Methods PMC8034981 line 755, cDNA amplification"
 cdna_mix=g.input("cdna_polymerase","50 µL Amp Mix (10x PN 2000047)",MaterialKind.MOLECULAR)
 cdna_pol=g.product("cdna_amp_enzyme","Polymerase contribution in that Amp Mix",MaterialKind.CATALYST)
 cdna_other=g.product("cdna_amp_components","Other co-present Amp Mix components",MaterialKind.MOLECULAR)
 g.react("cdna_amp_inventory","Identify co-present Amp Mix contributions",StepKind.GENERIC,
     ((cdna_mix,InputRole.TEMPLATE),),(cdna_pol,cdna_other),changes_molecule=False,
     source=cdna_mix_source)
 g.declare_reviewed_scope(("cdna_amp_inventory",),cdna_mix_source)
 cdna_adt_amp=g.input("cdna_adt_rev_amp","Separate ADT-Rev-AMP addition, 2 µM",MaterialKind.OLIGO,
                     state=adt_amp.state,source=adt_source)
 g.declare_reviewed_scope((cdna_adt_amp.id,),adt_source)
 expanded_state=Scene()
 expanded_state.strand("transcript cDNA", cdna_aliquot.state.strands["transcript cDNA"].segs,
                       label="Retained bead-derived GEX interval in the amplified mixture")
 expanded_state.strand("ADT cDNA", cdna_aliquot.state.strands["ADT cDNA"].segs,
                       label="Tracked ADT region in the amplified mixture; native complementary ends open")
 expanded=g.product("expanded_cdna_pool","amplified transcript and ADT cDNA",MaterialKind.MOLECULAR,
     state=expanded_state)
 g.react("amplify_cdna","Amplify cDNA and ADTs with added ADT-Rev-AMP",StepKind.PCR,
     ((cdna_aliquot,InputRole.TEMPLATE),(cdna_primers,InputRole.STRUCTURAL),
      (cdna_adt_amp,InputRole.STRUCTURAL),(cdna_pol,InputRole.CATALYST),
      (cdna_other,InputRole.STRUCTURAL)),(expanded,),
     geometry=StrandPCRGeometry(
         cdna_aliquot.state,
         (PCRStrandContact("ADT cDNA", cdna_adt_amp.id, cdna_adt_amp.state, len(cdna_adt_amp.state)),),
         "The selected ADT strand survives into the aliquot and has the source ADT-Rev-AMP "
         "contact. Opposing primer and transcript-specific contacts remain open."))
 selection=g.input("cdna_size_selection","0.6x followed by 2.0x SPRI size separation",MaterialKind.SELECTION)
 cdna=g.product("cdna","large transcript-cDNA fraction",MaterialKind.MOLECULAR,
     state=Construct(expanded.state.strands["transcript cDNA"].segs,
                     name="Selected GEX cDNA bead-derived interval"))
 copied=g.product("copied_tags","small ADT-cDNA fraction",MaterialKind.MOLECULAR,state=Construct(expanded.state.strands["ADT cDNA"].segs, name="Selected ADT cDNA reference"))
 g.react("separate_cdna","Separate large cDNA and small ADT products by size",StepKind.SELECTION,
     ((expanded,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(cdna,copied),changes_molecule=False)
 reviewed=["cells","antibodies","stain","transposome","tn5","tagment","droplets","partition",
     "bead_primer","rt","tso","atac_bead_primer","barcoding_enzyme","reverse_transcribe","gem_cleanup","recover",
     "preamp_primers","adt_rev_amp","preamp_polymerase","preamp","preamp_spri","preamp_cleanup","allocate","cdna_primers",
     "cdna_polymerase","amplify_cdna","cdna_size_selection","separate_cdna"]
 prep_source = "TEA-seq published Methods, cDNA Fragmentation, End-Repair, and A-tailing"
 gex_aliquot = g.product("rna_preparation_aliquot", "25% of amplified transcript cDNA",
                         MaterialKind.MOLECULAR, state=cdna.state)
 gex_reserve = g.product("rna_preparation_remainder", "Remaining amplified transcript cDNA",
                         MaterialKind.MOLECULAR, state=cdna.state)
 g.react("allocate_gex_preparation", "Transfer the source cDNA aliquot into GEX library preparation",
         StepKind.SPLIT, ((cdna, InputRole.TEMPLATE),), (gex_aliquot, gex_reserve),
         changes_molecule=False, source=prep_source)
 g.mark_terminal(Terminal(gex_reserve.id, Disposition.UNRESOLVED,
                          "The source does not assign a downstream use to this remainder."))
 fragmentation = g.input("rna_fragmentation_enzyme", "Fragmentation Enzyme (PN 2000090)",
                         MaterialKind.CATALYST, source=prep_source)
 prep_buffer = g.input("rna_fragmentation_buffer", "Fragmentation Buffer (PN 2000091)",
                       MaterialKind.CONDITION, source=prep_source)
 dilution = g.input("rna_fragmentation_diluent", "Buffer EB for cDNA dilution",
                    MaterialKind.CONDITION, source=prep_source)
 prepared = repair_and_dA_tail(Construct(
     [*rna_bead_primer(), Segment("cDNA insert", "X" * 40, placeholder=True)],
     name="Representative selected GEX fragment"), inferred=True)
 tailed = g.product("rna_tailed", "A-tailed GEX fragments", MaterialKind.MOLECULAR,
                    state=dA_tailed_scene(prepared), chemical_state=prepared, inferred=True)
 g.react("rna_fragment", "The joint reaction fragments cDNA, repairs the ends and adds 3′ A",
         StepKind.FRAGMENTATION, ((gex_aliquot, InputRole.TEMPLATE), (dilution, InputRole.CONDITION),
                                  (fragmentation, InputRole.CATALYST), (prep_buffer, InputRole.CONDITION)),
         (tailed,), source=prep_source)
 g.declare_reviewed_scope(("allocate_gex_preparation", dilution.id, prep_buffer.id), prep_source)
 selected = g.product("rna_ligation_input", "Selected A-tailed GEX fragments", MaterialKind.MOLECULAR,
                      state=tailed.state, chemical_state=prepared, inferred=True)
 prespri = g.input("rna_preligation_spri", "0.6×/0.8× SPRIselect", MaterialKind.CONDITION)
 prewaste = g.product("rna_preligation_waste", "Unretained SPRI material", MaterialKind.WASTE)
 g.react("rna_prepare_ligation", "Select A-tailed GEX fragments before ligation", StepKind.CLEANUP,
         ((tailed, InputRole.TEMPLATE), (prespri, InputRole.CONDITION)), (selected, prewaste),
         changes_molecule=False)
 g.discard(prewaste, "Unretained material from pre-ligation SPRI selection.")
 adapter = g.input("rna_adapter", "GEX Adapter Oligos PN-2000094", MaterialKind.ADAPTER,
                   state=gex_adapter_stock(), source=GEX_ADAPTER_GUIDE, inferred=True)
 ligase=g.input("rna_ligase","GEX DNA ligase",MaterialKind.CATALYST)
 geometry, sealed, reference = gex_ligation(selected.state, adapter.state)
 adapted=g.product("rna_adapted","INFERRED adapter-ligated GEX fragments",MaterialKind.MOLECULAR,
                   state=sealed, chemical_state=reference, inferred=True)
 g.react("rna_ligate","The GEX sequencing adapter joins the A-tailed cDNA",StepKind.LIGATION,
         ((selected,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
         (adapted,), geometry=geometry)
 gex_input = g.product("rna_index_input", "Cleaned adaptor-ligated GEX fragments",
                       MaterialKind.MOLECULAR, state=sealed, chemical_state=reference, inferred=True)
 postspri = g.input("rna_postligation_spri", "0.8× SPRIselect", MaterialKind.CONDITION)
 postwaste = g.product("rna_postligation_waste", "Unretained SPRI material", MaterialKind.WASTE)
 g.react("rna_clean_ligated", "Clean adaptor-ligated fragments before indexing", StepKind.CLEANUP,
         ((adapted, InputRole.TEMPLATE), (postspri, InputRole.CONDITION)), (gex_input, postwaste),
         changes_molecule=False)
 g.discard(postwaste, "Unretained material from post-ligation SPRI cleanup.")
 reviewed.extend(("rna_fragmentation_enzyme","rna_fragment","rna_preligation_spri","rna_prepare_ligation",
                  "rna_adapter","rna_ligase","rna_ligate","rna_postligation_spri","rna_clean_ligated"))
 gex_geometry = gex_index_geometry(gex_input.chemical_state)
 g.annotate(DetailView(gex_input.id, "INFERRED — paired GEX index-PCR footprints",
                       gex_geometry.statement, state=gex_geometry.rows()))
 _index_library(g,"rna",gex_input,RNA,SEQ_PRIMERS,reviewed,
     limitation=_run_note("RNA library"),
     conditions="Dual Index TT Set A, 14 cycles", cleanup="0.6×/0.8× SPRIselect",
     geometry=gex_geometry)
 atac_forward = Construct([Segment("SI-PCR Primer B", ATAC_PRIMER_B, inferred=True)],
                           name="SI-PCR Primer B PN-2000128")
 _index_library(g,"atac",atac,ATAC,ATAC_P,reviewed,
     limitation=_run_note("ATAC library"),
     conditions="SI-PCR Primer B + Sample Index Plate N Set A, 9 cycles", cleanup="0.6×/1.6× SPRIselect",
     forward_state=atac_forward,
     reverse_state=Construct([Segment("P7",il.P7,"p7",inferred=True),
                              Segment("i7 index","N"*8,"cbc",placeholder=True,feature=ATAC_I7),
                              Segment("Nextera Read 2 arm",nx.READ2_PRIMER,"r2",inferred=True)],
                             name="INFERRED Sample Index Plate N Set A i7 primer family"),
     geometry=StrandPCRGeometry(
         atac.state,
         (PCRStrandContact("ATAC P5-side copy", "atac_forward", atac_forward, len(atac_forward)),),
         "CG000338 Rev A places a copy of the barcode region in the preamplification product. "
         "The 22-base Primer B printed under the same part number in CG000168 Rev A pairs to its P5 region. "
         "The original distal end, the selected index primer and the complete native product relation remain open."))
 adt_forward=PCRPrimer("SI-PCR-Oligo",ADT_P5_PRIMER,anneal_nt=13)
 adt_reverse=PCRPrimer("ADT-i7 primer",il.P7+"N"*8+ADT_I7_ARM,anneal_nt=len(ADT_CAPTURE))
 _index_library(g,"adt",copied,ADT,ADT_P,reviewed,
     conditions="KAPA HiFi, 15 cycles", cleanup="1.6× SPRIselect",
     forward_state=Construct([Segment(adt_forward.name,adt_forward.sequence)]),
     reverse_state=Construct([Segment("P7",il.P7),Segment("i7 index","N"*8,placeholder=True,feature=ADT_I7),Segment("ADT binding arm",ADT_I7_ARM)]),
     geometry=PCRGeometry.exact(copied.state,adt_forward,adt_reverse,
         statement="TEA-seq Supplementary file 5 prints SI-PCR-Oligo and ADT-i7 primer; the precursor uses the printed Multiome bead scaffold."),
     limitation=ADT_LIMITATION,relations=(MolecularRelation.PCR_PRODUCT,))
 g.declare_reviewed_scope(reviewed,SOURCE)
 g.declare_reviewed_scope(("gem_quench_agent", "quench_gems", "gem_recovery_agent", "recover_aqueous"), SOURCE)
 return g.require_publishable()
