"""GenIE-ATAC single-adapter targeted accessibility readout."""
import illumina as il
import nextera as nx
import seqprimers as sp
from copy import deepcopy
from batch_ngs import seg
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature)
from tagmentation import loaded_tn5_adapter
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from assembly_geometry import pcr_product
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)


TITLE = "GenIE-ATAC — targeted allelic chromatin accessibility"
NOTES = "01_genie-atac.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1093/nar/gkad332">'
          'Cooper et al., <i>Nucleic Acids Research</i> (2023)</a>.')
SUMMARY = ("The paired MiSeq reads report alleles in the accessible chromatin library "
           "from a selected locus. The study compares their representation with the "
           "matched genomic DNA library to infer allele-associated differences in "
           "accessibility. The ATAC library uses one universal transposon-primer end "
           "and a locus-specific enrichment.")
CAVEAT = ("MEDS-A/MEDS-REV, the Tn5A primer and the rs12269414 example primers are "
          "source-exact. Locus primers are experiment-specific. The nested forward oligo's "
          "printed 5′ tail is the Illumina paired-end/Genome-Analyzer adaptor arm, not the "
          "current TruSeq Read 2 arm. Only the outer flow-cell and index shell is inferred: "
          "the paper refers to a published MiSeq barcoding PCR without printing its primers "
          "or which amplicon end receives P5.")

MEDS_HANDLE = nx.S5
MEDS_ME = nx.ME
MEDS_A = MEDS_HANDLE + MEDS_ME
MEDS_REV = nx.ME_RC
MEDS_REV_WRITTEN = "p" + MEDS_REV + "/intT"
TN5A_PRIMER = "TCGTCGGCAGCGTCAG"

# A representative target from Supplementary Table 2. Every genomic part is a parameter
# in a real experiment; retaining one complete example makes the molecular path concrete.
TARGET = "rs12269414"
BIOTIN_LINEAR = "CCAGGAGTTGGAACCTGC"
# Supplementary Tables 1-2 print this tail on every nested forward oligo. It is the
# Illumina paired-end / Genome-Analyzer-era adaptor arm used by the cited 96-plex
# barcoding method (ref 31), NOT the current TruSeq Read 2 arm
# (illumina.TRUSEQ_READ2); the second GenIE-ATAC amplicon end carries no adaptor tail
# at all because it is the tagmentation-installed MEDS-A handle.
NESTED_TAIL = il.PE_READ2_ARM
assert NESTED_TAIL not in (il.TRUSEQ_READ1, il.TRUSEQ_READ2)
NESTED_LOCUS = "CCTCTTGCCTTGGCTGTG"
NESTED_FORWARD = NESTED_TAIL + NESTED_LOCUS
# Supplementary Table 1/2 reverse (gDNA-amplicon) oligos instead carry the TruSeq Read 1
# tail; that primer belongs to the matched gDNA branch, not to the ATAC amplicon.
GDNA_REVERSE_TAIL = il.TRUSEQ_READ1

_UNPRINTED = ("the second PCR adds the barcodes of ref 31 (Kozarewa & Turner 2011); "
              "the defining paper prints neither those primers nor which amplicon end "
              "receives P5")
FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5", inferred=True),
    seg("i5", "J" * 8, "cbc", placeholder=True, inferred=True,
        feature=feature("sample_index_i5", "sample_index", "unknown")),
    seg("nested-forward adaptor tail (Illumina PE arm)", NESTED_TAIL, "r1"),
    seg("nested rs12269414 locus primer", NESTED_LOCUS),
    seg("targeted accessible-DNA amplicon", "X" * 80, placeholder=True),
    seg("MEDS mosaic end reverse complement", nx.ME_RC, "me"),
    seg("MEDS-A primer-entry complement", nx.S5_RC, "s5"),
    seg("i7 reverse complement", "I" * 8, "cbc", placeholder=True, inferred=True,
        feature=feature("sample_index_i7", "sample_index", "unknown")),
    seg("P7 reverse complement", il.P7_RC, "p7", inferred=True),
], name="GenIE-ATAC targeted accessibility amplicon")
SEQ_PRIMERS = (
    sp.custom("Read 1", "nested-forward adaptor tail primer (Illumina PE arm)",
              NESTED_TAIL,
              "Cooper et al. 2023 Supplementary Tables S1-S2 nested forward oligos",
              note="Printed as the 5′ tail of every nested forward oligo; the matching "
                   "sequencing primer itself is delegated to ref 31."),
    sp.custom("Read 2", "MEDS-A handle primer (Tn5A side)", MEDS_HANDLE + MEDS_ME,
              "Cooper et al. 2023 Methods 'Tn5 production' (MEDS-A) and 'ATAC assay, "
              "linear PCR and nested PCR' (Tn5A primer)",
              note="The tagmentation-installed MEDS-A handle is the only adaptor at this "
                   "end; the paper does not print the primer loaded for this read."),
)
FINAL_CAPTION = ("Representative rs12269414 amplicon. One boundary is fixed by the nested "
                 "locus primer and its source-exact Illumina PE adaptor tail, the other by "
                 "a nearby MEDS-A insertion. The flow-cell/index shell is inferred: " +
                 _UNPRINTED + ".")
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
SHOW_READ_CONTENT = True
SEQUENCING_INTRO = ("The reported 2 × 150-base MiSeq reads approach the locus-defined "
                    "amplicon from both ends and were merged when their inserts overlapped.")


def oligos():
    return (
        f"<b>MEDS-A top</b> — 5′-{MEDS_A}-3′",
        f"<b>MEDS-REV bottom</b> — 5′-{MEDS_REV_WRITTEN}-3′",
        f"<b>Tn5A PCR primer</b> — 5′-{TN5A_PRIMER}-3′",
        f"<b>{TARGET} biotinylated linear-PCR primer</b> — 5′-/5Biosg/{BIOTIN_LINEAR}-3′",
        f"<b>{TARGET} nested forward oligo</b> — 5′-{NESTED_FORWARD}-3′",
        f"<b>{TARGET} reverse oligo (matched gDNA amplicon branch)</b> — 5′-{GDNA_REVERSE_TAIL}GCAGACATCCAAATTGCTGC-3′",
    )


def transposome_scene() -> Scene:
    return loaded_tn5_adapter(
        [Segment("MEDS-A primer-entry handle", MEDS_HANDLE, "s5"),
         Segment("MEDS-A mosaic end", MEDS_ME, "me")],
        mosaic_end="MEDS-A mosaic end", label="MEDS-A",
        bottom_name="MEDS-REV mosaic-end bottom", bottom_label="MEDS-REV",
        bottom_sequence=MEDS_REV, mod5="p", mod3="/intT/")


def _transferred_scene(*, gap_filled: bool) -> Scene:
    parts = [Segment("left MEDS-A handle", MEDS_HANDLE, "s5"),
             Segment("left mosaic end", MEDS_ME, "me"),
             Segment("accessible genomic fragment", "X" * 46, placeholder=True),
             Segment("right mosaic-end complement", nx.ME_RC, "me"),
             Segment("right MEDS-A handle complement", nx.S5_RC, "s5")]
    sc = Scene.duplex(parts, label=("gap-filled symmetric MEDS-A fragment"
                                    if gap_filled else "newly transferred MEDS-A fragment"))
    sc.junction("top", "left mosaic end", "accessible genomic fragment",
                "Tn5 transfer")
    sc.junction("top", "accessible genomic fragment", "right mosaic-end complement",
                "Tn5 transfer")
    if gap_filled:
        sc.mark("top", "accessible genomic fragment", "9-base stagger copied on both strands")
    else:
        sc.note("top", "Tn5 leaves the characteristic 9-base staggered single-strand gaps; the next state fills them before amplification.")
    sc.labels("top")
    return sc


def _linear_product_reference():
    return Construct([
        Segment("Linear locus primer", BIOTIN_LINEAR),
        Segment("Outer locus interval", "[outer interval]", placeholder=True),
        Segment("Nested locus site", NESTED_LOCUS),
        Segment("Accessible DNA interval", "[accessible interval]", placeholder=True),
        Segment("Copied mosaic-end complement", nx.ME_RC, "me"),
        Segment("Copied MEDS-A handle complement", nx.S5_RC, "s5"),
    ], name=f"{TARGET} captured linear extension product")


def _linear_product_scene(reference=None, *, template_state=None) -> Scene:
    reference = _linear_product_reference() if reference is None else reference
    sc = Scene() if template_state is None else deepcopy(template_state)
    sc.strand("linear product", list(reference), label=reference.name, mod5="biotin")
    sc.arrow("linear product", "extension from locus to a MEDS-A insertion")
    sc.labels("linear product")
    return sc


def _nested_scene() -> Scene:
    sc = Scene.duplex([
        Segment("nested-forward adaptor tail (Illumina PE arm)", NESTED_TAIL, "r1"),
        Segment("nested locus primer", NESTED_LOCUS),
        Segment("targeted accessible-DNA interval", "X" * 54, placeholder=True),
        Segment("MEDS mosaic end reverse complement", nx.ME_RC, "me"),
        Segment("Tn5A primer-entry complement", nx.S5_RC, "s5"),
    ], label=f"semi-nested {TARGET} amplicon")
    sc.mark("top", "nested locus primer", "locus-specific boundary")
    sc.mark("top", "Tn5A primer-entry complement", "tagmentation boundary")
    sc.labels("top")
    return sc


def workflow() -> Workflow:
    w = Workflow(MolecularState("Exact single-adapter Tn5 complex",
                                tuple(transposome_scene().rows())))
    w.react("Tagment accessible chromatin with MEDS-A-only Tn5",
            _transferred_scene(gap_filled=False).rows(),
            name="Gapped symmetric MEDS-A-tagged fragments",
            note="Both transferred ends use the same MEDS-A sequence; there is no MEDS-B end in GenIE-ATAC.")
    w.react("Fill the 9-base Tn5 gaps",
            _transferred_scene(gap_filled=True).rows(),
            name="Amplifiable MEDS-A-tagged fragments",
            note="The filled duplex makes the common Tn5A primer site available at either insertion boundary.")
    w.react(f"Linearly extend from the biotinylated {TARGET} primer",
            _linear_product_scene().rows(), name="Biotinylated locus-to-MEDS-A products",
            note="Repeated single-primer cycles copy only molecules that span the chosen locus and a nearby open-chromatin insertion.")
    w.react("Capture biotinylated strands on streptavidin beads",
            _linear_product_scene().rows(), name="Enriched targeted strands",
            note="Unrelated genomic MEDS-A fragments lack the locus-primer-derived biotin and wash away.")
    w.react("Amplify with the nested locus primer and common Tn5A primer",
            _nested_scene().rows(), name="Semi-nested targeted amplicon",
            note="The genomic primer fixes one boundary; MEDS-A fixes the accessibility-dependent boundary.")
    final = Scene.duplex(list(FINAL_LIBRARY), label="indexed MiSeq amplicon",
                         unpaired=tuple(s.name + "'" for s in FINAL_LIBRARY if s.inferred))
    w.react("Add MiSeq barcodes by a second PCR",
            final.rows(), name="Indexed GenIE-ATAC library",
            note="The barcoding primers are delegated to ref 31, so the flow-cell and index shell is visibly inferred while the nested adaptor tail and MEDS-A end are source-exact.")
    return w


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1093/nar/gkad332"
    inferred_source=source+" (selected MiSeq index-primer pair is not printed)"
    graph=ProtocolGraph("GenIE-ATAC",authority=source)
    chromatin=graph.input("chromatin","genomic chromatin",MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("meds_a_transposome","MEDS-A-only loaded Tn5 complex",
                            MaterialKind.ADAPTER,state=transposome_scene())
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagged_fragments","symmetric MEDS-A-tagged accessible fragments",
                         MaterialKind.MOLECULAR,state=_transferred_scene(gap_filled=False))
    companions=graph.product("tagmentation_companions","Other material in the tagmentation reaction",
                            MaterialKind.MOLECULAR)
    graph.react("tagment","Tagment accessible chromatin with MEDS-A-only Tn5",
                StepKind.TAGMENTATION,
                ((chromatin,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,companions))
    column = graph.input("tagmentation_column", "Qiagen MinElute PCR cleanup column",
                         MaterialKind.SELECTION)
    eluate = graph.product("purified_tagged_fragments", "MinElute-purified tagmented DNA",
                           MaterialKind.MOLECULAR, state=tagged.state)
    removed = graph.product("tagmentation_column_waste", "Removed MinElute fractions",
                            MaterialKind.WASTE)
    graph.react("purify_tagmented_dna", "Purify tagmented DNA before linear amplification",
                StepKind.CLEANUP, ((tagged, InputRole.TEMPLATE), (companions, InputRole.TEMPLATE),
                                   (column, InputRole.SELECTION)),
                (eluate, removed), changes_molecule=False)
    graph.discard(removed, "Excluded during column recovery; fragment-class recovery is unassigned.")
    linear_source = "Published Methods, ATAC assay, linear PCR and nested PCR"
    polymerase = graph.input("polymerase", "KAPA HotStart ReadyMix",
                             MaterialKind.CATALYST, source=linear_source)
    linear_primer = graph.input("biotin_linear_primer", f"biotinylated {TARGET} linear-extension primer",
                                MaterialKind.OLIGO, state=BIOTIN_LINEAR)
    filled = graph.product("gap_filled", "gap-filled MEDS-A-tagged fragments", MaterialKind.MOLECULAR,
                           state=_transferred_scene(gap_filled=True))
    graph.react("gap_fill", "Fill the Tn5 gaps during linear PCR", StepKind.EXTENSION,
                ((eluate, InputRole.TEMPLATE), (linear_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (filled,))
    native_linear = _linear_product_reference()
    initial_linear = graph.product("initial_linear_products", "Linear PCR reaction with retained DNA templates and first-round products",
                                   MaterialKind.MOLECULAR,
                                   state=_linear_product_scene(native_linear, template_state=filled.state),
                                   chemical_state=native_linear)
    graph.react("linear_extension", f"Run the first 50 cycles with the biotinylated {TARGET} primer",
                StepKind.EXTENSION,
                ((filled, InputRole.TEMPLATE), (linear_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (initial_linear,))
    kapa_spike = graph.input("kapa_spike", "Non-HotStart KAPA added to the existing reaction",
                             MaterialKind.CATALYST, source=linear_source)
    linear = graph.product("linear_products", "Completed linear PCR mixture containing biotinylated products",
                           MaterialKind.MOLECULAR, state=initial_linear.state,
                           chemical_state=initial_linear.chemical_state)
    graph.react("continue_linear_extension", "Continue linear PCR for 50 cycles after the KAPA addition",
                StepKind.EXTENSION,
                ((initial_linear, InputRole.TEMPLATE),
                 (linear_primer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (kapa_spike, InputRole.CATALYST)), (linear,))
    beads=graph.input("streptavidin_beads","streptavidin capture beads",MaterialKind.SELECTION)
    captured=graph.product("captured_products","captured locus-to-MEDS-A products",
                           MaterialKind.MOLECULAR, state=_linear_product_scene(linear.chemical_state),
                           chemical_state=linear.chemical_state)
    uncaptured=graph.product("uncaptured_products","Supernatant, including unretained original MEDS-A fragments", MaterialKind.WASTE)
    graph.react("capture","Capture biotinylated targeted extension products",StepKind.AFFINITY_CAPTURE,
                ((linear,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(captured,uncaptured))
    graph.discard(uncaptured,"Supernatant removed after magnetic capture")
    wash = graph.input("capture_wash", "Water wash followed by resuspension in EB",
                       MaterialKind.SELECTION)
    washed = graph.product("washed_capture", "Washed bead-bound DNA resuspended in EB",
                            MaterialKind.MOLECULAR, state=captured.state,
                            chemical_state=captured.chemical_state)
    wash_waste = graph.product("capture_waste", "Removed water wash", MaterialKind.WASTE)
    graph.react("wash_capture", "Wash captured DNA and resuspend the beads", StepKind.CLEANUP,
                ((captured, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (washed, wash_waste), changes_molecule=False)
    graph.discard(wash_waste, "Removed before resuspending the bead template")
    nested_body=Construct([Segment("Nested 5′ tail",NESTED_TAIL),
                           Segment("Nested locus primer",NESTED_LOCUS)],name="Nested forward primer")
    tn5a_body=Construct([Segment("Common Tn5A primer",TN5A_PRIMER)],name="Common Tn5A primer")
    nested=graph.input("nested_locus_primer",f"nested {TARGET} forward oligo",
                       MaterialKind.OLIGO,state=nested_body)
    tn5a=graph.input("tn5a_primer","common Tn5A PCR primer stock",MaterialKind.OLIGO,state=tn5a_body)
    nested_polymerase=graph.input("nested_polymerase","PowerUp SYBR Green nested PCR master mix",
                                  MaterialKind.CATALYST)
    extension=PrimerExtension(native_linear,tn5a_body,len(TN5A_PRIMER),
        "The common Tn5A primer first copies the captured single strand from its terminal MEDS-A site.")
    copied_reference=extension.product("First complementary strand in the nested PCR")
    paired_scene=Scene()
    paired_scene.strand("Captured original",list(native_linear),label=native_linear.name,mod5="biotin")
    anchor="Copied MEDS-A handle complement"
    anchor_start,_=native_linear.span(anchor)
    paired_scene.anneal("First copy",list(copied_reference),to="Captured original",
        pair=(copied_reference.segments[0].name,anchor),
        shift=extension.site()[0]-anchor_start,
        unpaired=tuple(part.name for part in copied_reference if part.is_role_token()))
    paired=graph.product("paired_nested_input","Representative paired nested precursor",
                         MaterialKind.MOLECULAR,state=paired_scene,chemical_state=copied_reference)
    graph.react("nested_first_copy","Copy the captured strand within the nested PCR",
        StepKind.EXTENSION, ((washed, InputRole.TEMPLATE), (tn5a, InputRole.STRUCTURAL),
        (nested, InputRole.STRUCTURAL), (nested_polymerase, InputRole.CATALYST)),(paired,),geometry=extension)
    geometry=PCRGeometry.exact(native_linear,
        PCRPrimer("Nested locus primer",NESTED_FORWARD,anneal_nt=len(NESTED_LOCUS)),
        PCRPrimer("Tn5A",TN5A_PRIMER,anneal_nt=len(TN5A_PRIMER)),
        statement="The nested locus and Tn5A primers bind opposite strands after the first copy. "
                  "Target-specific interior bases and precise genomic fragment lengths are unassigned.",
        amplicon_id="target_amplicon")
    nested_product=pcr_product(geometry,nested_body,tn5a_body,
        name="Semi-nested targeted accessibility amplicon",whole_placeholders=True)
    amplicon=graph.product("target_amplicon","semi-nested targeted accessibility amplicon",
                           MaterialKind.MOLECULAR,state=nested_product)
    graph.react("nested_pcr","Amplify the paired product within the source nested PCR",
                StepKind.PCR,
                ((paired,InputRole.TEMPLATE),(nested,InputRole.STRUCTURAL),
                 (tn5a,InputRole.STRUCTURAL),(nested_polymerase,InputRole.CATALYST)),
                (amplicon,),geometry=geometry)
    i5=graph.input("miseq_i5","MiSeq i5 barcoding primer",MaterialKind.OLIGO,
                   inferred=True,source=inferred_source)
    i7=graph.input("miseq_i7","MiSeq i7 barcoding primer",MaterialKind.OLIGO,
                   inferred=True,source=inferred_source)
    index_mix=graph.input("index_pcr_mix","PowerUp SYBR Green indexing PCR master mix",
                          MaterialKind.CATALYST,source="Published Methods, Barcoding and sequencing")
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY,
                          inferred=True,source=inferred_source)
    pcr1_aliquot=graph.product("barcoding_template","1 µL of retained ATAC PCR1 product",
                               MaterialKind.MOLECULAR,state=amplicon.state)
    pcr1_remainder=graph.product("barcoding_template_remainder","Untransferred ATAC PCR1 product",
                                 MaterialKind.MOLECULAR,state=amplicon.state)
    graph.react("allocate_barcoding_template","Transfer 1 µL of PCR1 for barcoding",StepKind.SPLIT,
                ((amplicon,InputRole.TEMPLATE),),(pcr1_aliquot,pcr1_remainder),
                changes_molecule=False,source="Published Methods, Barcoding and sequencing")
    graph.mark_terminal(Terminal(pcr1_remainder.id,Disposition.UNRESOLVED,
                                 "Untransferred PCR1 material has unassigned fate."))
    graph.react("barcoding_pcr","Add MiSeq barcodes in a second PCR",StepKind.PCR,
                ((pcr1_aliquot,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),
                 (i7,InputRole.STRUCTURAL),(index_mix,InputRole.CATALYST)),(library,),
                geometry=PCRGeometry.unavailable(pcr1_aliquot.state,
                    reason="The paper cites a barcoding PCR (ref 31) but prints neither its primers nor which amplicon end receives P5."))
    graph.sequence(library,SequencingPlan(
        library=FINAL_LIBRARY,primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS),read_lengths=READ_LENGTHS,
        read_uses={"Read 1":"include","Read 2":"include"},
        limitation=("The terminal MiSeq index shell is inferred: "+_UNPRINTED+
                    ". Index cycles are therefore not represented as acquired reads.")))
    graph.declare_reviewed_scope((
        "chromatin","meds_a_transposome","tn5","tagment","tagmentation_column","purify_tagmented_dna","polymerase","gap_fill",
        "biotin_linear_primer","linear_extension","kapa_spike","continue_linear_extension","streptavidin_beads","capture","capture_wash","wash_capture",
        "nested_locus_primer","tn5a_primer","nested_polymerase","nested_first_copy","nested_pcr","miseq_i5","miseq_i7",
        "index_pcr_mix","allocate_barcoding_template","barcoding_pcr","library"),source)
    return graph.require_publishable()
