"""Native linear GoT with a selected Chromium 3′ v2 cDNA input."""
from protocol_handoff import declare_input_origin
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, DepositedReadLayout, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
import seqprimers as sp
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,symmetric=False,geometry=None,*,program=None):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 if program is not None:inputs.append((program,I.CONDITION))
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry or PCRGeometry.unavailable(template.state,reason='Actual incoming native precursor is shown; first-cycle/end geometry remains unvalidated. Completed library is a separate output.',symmetric_species=symmetric))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product


from chemdraw import oligo
def population(*rows):
 sc=Scene()
 for key,parts,label in rows:sc.strand(key,tuple(parts),label=label)
 return sc
def mol(label,*parts):return population(('molecule',parts,label))
def manual_scope(g):
 # This protocol-owned graph explicitly enumerates the inspected native stages.
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
import illumina
SOURCE_OLIGO_EXCEPTIONS = {
    "locus_primer": "Supplementary Table 5 gives the zero-stagger handle and CALR target in separate rows.",
}
TITLE='GoT — native linear targeted transcript genotyping'
NOTES='01_got.html'
SOURCE='Nam et al. Nature2019 doi:10.1038/s41586-019-1367-0; associated author manuscript PMC6782071 Methods GoT/CircularizationGoT; originalSupplementTable5.'
SUMMARY = ("The view starts after native 10x 3′ v2 cDNA amplification and physical allocation "
           "of separate genotype and expression aliquots. Earlier bead-primed reverse "
           "transcription supplies the cell barcode and UMI retained in the amplified cDNA. "
           "Target enrichment and index PCR preserve those identifiers in the genotype library.")
CAVEAT = (
    "Circularization and Gibson GoT are separate experiments. The author manuscript "
    "assigns the PCR2 forward and reverse U handles AGGUCAGTCU and AGACUGACCU. "
    "Table 5 reverses their names. Table 5 also lists a terminal phosphorothioate "
    "for the PCR1 reverse primer. The diagrams show the linear CALR preparation."
)
CELL = feature("cell_barcode", "cell_barcode", "whitelist",
               whitelist="native 10x 3′ v2")
UMI = feature("umi", "umi", "random")
INDEX = feature("library_index", "sample_index", "unknown")
P5 = illumina.P5
R1_PART = "CTACACGACGCTCTTCCGATCT"
TSO_COPY = "CCCATGTACTCTGCGTTGATACCACTGCTT"
SI_PCR = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"
EXPRESSION_RPI = "GTGACTGGAGTTCAGACGTGT"
RPI = "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
STAGGER = "CACCCGAGAATTCCA"
CALR = "GCAGCAGAGAAACAAATGAAGGAC"

SI_SOURCE = (
    "Nam et al. GoT and Circularization GoT Methods, Supplementary Table 5 "
    "Universal_CircGoT_PCR3, and 10x CG000108 Rev A Fig. 4, PN-220111."
)
INDEX_READ = "Index 1 (i7)"
TARGET_READ2 = sp.custom(
    "Read 2", "Compatible RPI-arm Read 2 contact", RPI,
    "Nam et al. Supplementary Table 5 and ET01 CALR SRR7613782",
    "The observed start supports the 3′ register before the stagger. "
    "Full loaded primer length and stock remain unassigned.",
)

def identifier_regions():
    return (
        Segment("cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL),
        Segment("UMI", "N" * 10, "umi", placeholder=True, feature=UMI),
        Segment("poly(dT)", "T" * 30),
        Segment("VN anchor", "VN", placeholder=True),
    )


def native_state(stage, first_strand=False):
    parts = [Segment("partial Read 1", R1_PART, "r1"), *identifier_regions(),
             Segment("native target-bearing cDNA", "N" * 24, placeholder=True), Segment("TSO copy", TSO_COPY)]
    state = population(
        ("cDNA", parts, stage),
        ("residual", [role("original RNA, original ssDNA, primers and other carried products")],
         "independent molecular populations, recovery unassigned"),
    )
    if not first_strand:
        state.anneal("cDNA complement", complement_segments(parts), to="cDNA",
                     pair=("partial Read 1'", "partial Read 1"))
    return state


def selected_calr_duplex():
    return Construct([
        Segment("partial Read 1", R1_PART, "r1"),
        *identifier_regions(),
        Segment("CALR variant interval", "N" * 24, placeholder=True),
        Segment("CALR primer-derived interval", revcomp(CALR)),
        Segment("flanking native cDNA", "N" * 12, placeholder=True),
        Segment("TSO copy", TSO_COPY),
    ], name="Representative selected CALR-containing cDNA")


def target_product(template):
    # The SI-PCR 3′ end matches the prefix of the native Read 1 arm.
    return Construct([
        Segment("SI-PCR-derived 5′ end", SI_PCR, "p5", inferred=True),
        Segment("copied remainder of partial Read 1", R1_PART[13:], "r1"),
        *template.segments[1:-3],
        Segment("copied CALR primer", revcomp(CALR)),
        Segment("copied zero-stagger handle", revcomp(STAGGER), "r2"),
    ], name="INFERRED selected targeted PCR duplex")


def indexed_target_reference(precursor):
    return Construct([
        Segment("P5generic", P5, "p5"),
        Segment("remaining Read 1 arm", precursor.segments[0].top[len(P5):] +
                precursor.segments[1].top, "r1", inferred=True),
        *precursor.segments[2:-1],
        Segment("RPI-derived arm", revcomp(RPI), "r2"),
        Segment("sample index", "N" * 8, "cbc", placeholder=True, feature=INDEX),
        Segment("P7 reverse complement", revcomp(illumina.P7), "p7"),
    ], name="INFERRED indexed CALR library, zero-stagger example")


def target_index_geometry(template):
    return PCRGeometry.exact(
        template, PCRPrimer("P5generic", P5, len(P5)),
        PCRPrimer("RPI-X", illumina.P7 + "N" * 8 + RPI, len(STAGGER)),
        statement="P5generic binds the SI-PCR 5′ arm. RPI-X binds the copied zero-stagger handle.",
    )


def oligos():
    yield oligo("P5generic", [Segment("P5generic", P5)])
    yield oligo("SI-PCR (PN-220111)", [Segment("SI-PCR", SI_PCR, inferred=True)])
    yield oligo("RPI-X", [
        Segment("P7", illumina.P7), Segment("sample index", "N" * 8, placeholder=True),
        Segment("RPI 3′ arm", RPI),
    ])
    yield oligo("selected zero-stagger CALR reverse", [
        Segment("handle", STAGGER), Segment("CALR", CALR),
    ])


def expression_fragment_parts():
    return [Segment("partial Read 1", R1_PART, "r1"), *identifier_regions(),
            Segment("expression cDNA fragment", "N" * 24, placeholder=True)]


def expression_finished_library(precursor):
    return Construct([
        Segment("P5", P5, "p5", inferred=True),
        Segment("Read 1 arm", SI_PCR[len(P5):] + R1_PART[13:], "r1", inferred=True),
        *precursor.segments[1:],
        Segment("sample index", "N" * 8, "cbc", placeholder=True, feature=INDEX),
        Segment("P7 reverse complement", illumina.P7_RC, "p7", inferred=True),
    ], name="INFERRED barcode-bearing Chromium 3′ v2 expression library")


def native_expression_library(g, expression):
    source = ("Nam et al. Methods, PMC6782071 JATS line 196; 10x CG00052 Rev D §§3.1–3.6 "
              "and CG000108 Rev A Fig. 4, conditional Chromium 3′ v2 reference")
    mix = g.input("expression_frag_mix", "Reference v2 fragmentation and end preparation mix",
                  M.CATALYST, inferred=True, source=source)
    fragment_parts = expression_fragment_parts()
    opposite_parts = complement_segments(fragment_parts)
    tail = Segment("3′ dA tail", "A", inferred=True)
    prepared = Scene()
    prepared.strand("fragment", [*fragment_parts, tail])
    prepared.anneal("opposite fragment", [*opposite_parts, tail], to="fragment",
                    pair=("partial Read 1'", "partial Read 1"))
    for strand in ("fragment", "opposite fragment"):
        prepared.overhang(strand, tail.name, polarity="3-prime", owner="substrate")
    ends = g.product("expression_prepared_ends", "Representative A-tailed cDNA fragments",
                     M.MOLECULAR, state=prepared, inferred=True)
    g.react("expression_fragment_and_prepare", "INFERRED — fragment, repair and A-tail expression cDNA",
            K.FRAGMENTATION, ((expression, I.TEMPLATE), (mix, I.CATALYST)), (ends,), source=source)
    selected = recover(g, "expression_fragment_selection", ends,
                       "Reference double-sided SPRIselect size selection")
    arm = illumina.INDEX1_PRIMER
    paired = Segment("Reference adapter paired arm", arm[:12], inferred=True)
    distal = Segment("Reference unpaired Read 2 arm", arm[12:], inferred=True)
    opposite = Segment("Reference opposite arm", revcomp(paired.top), inferred=True)
    d_t = Segment("Reference 3′ dT", "T", inferred=True)
    adapter_view = Scene()
    adapter_view.strand("adapter", [paired, distal])
    adapter_view.anneal("opposite adapter", [opposite, d_t], to="adapter",
                        pair=(opposite.name, paired.name), unpaired=(d_t.name,))
    adapter_view.overhang("opposite adapter", d_t.name, polarity="3-prime", owner="adapter")
    joined = Scene()
    joined.strand("joined fragment", [*fragment_parts, tail, paired, distal])
    joined.anneal("joined opposite", [opposite, d_t, *opposite_parts], to="joined fragment",
                  pair=("partial Read 1'", "partial Read 1"))
    joined.junction("joined fragment", tail.name, paired.name)
    joined.junction("joined opposite", d_t.name, opposite_parts[0].name)
    adapter = g.input("expression_adapter", "Reference Chromium v2 adaptor PN-220026",
                      M.ADAPTER, state=adapter_view, inferred=True, source=source)
    ligase = g.input("expression_ligase", "Reference Chromium v2 DNA ligase",
                     M.CATALYST, inferred=True, source=source)
    ligated = g.product("expression_ligated", "Representative v2 cDNA–adapter junction",
                        M.MOLECULAR, state=joined, inferred=True)
    g.react("expression_ligate", "INFERRED — ligate the reference v2 adapter",
            K.LIGATION, ((selected, I.TEMPLATE), (adapter, I.STRUCTURAL), (ligase, I.CATALYST)),
            (ligated,), source=source, geometry=AdapterLigationGeometry.known(
                "cohesive", prepared, adapter_view,
                statement="Figure 4 shows a local cDNA 3′ dA and adapter 3′ dT junction. "
                          "The view shows one end; native fragment boundaries remain unassigned."))
    purified = recover(g, "expression_ligation_cleanup", ligated,
                       "Reference post-ligation SPRIselect recovery")
    # The reference figure follows ligated strands into a fully copied PCR daughter.
    precursor = Construct(joined.strands["joined fragment"].segs,
                          name="Adapter-bearing expression cDNA reference strand")
    forward = g.input("expression_index_forward", "Reference SI-PCR Primer PN-220111",
                      M.OLIGO, state=SI_PCR, inferred=True, source=source)
    expression_reverse = illumina.P7 + "N" * 8 + EXPRESSION_RPI
    reverse = g.input("expression_index_reverse",
                      "Reference Chromium i7 sample-index primer (the study does not report its well)",
                      M.OLIGO, state=expression_reverse, inferred=True, source=source)
    pol = g.input("expression_index_mix", "Reference v2 sample-index PCR master mix",
                  M.CATALYST, inferred=True, source=source)
    indexed = pcr(g, "expression_index", purified, expression_finished_library(precursor),
                  "INFERRED — sample-index PCR completes the ends of the expression library",
                  forward, reverse, pol,
                  geometry=PCRGeometry.exact(
                      precursor,
                      PCRPrimer("SI-PCR Primer PN-220111", SI_PCR, 13, inferred=True),
                      PCRPrimer("i7 sample-index primer", expression_reverse,
                                len(EXPRESSION_RPI), inferred=True),
                      statement="CG000108 Rev A Fig. 4 prints both primer orders. SI-PCR overlaps "
                                "13 bases of the bead partial Read 1; the i7 primer arm is "
                                "complementary to the ligated Read 2 adapter arm. The 8-base "
                                "i7 window is a per-sample well choice the study does not report.",
                  ))
    retained = recover(g, "expression_index_cleanup", indexed,
                       "Reference post-index double-sided SPRIselect size selection", kind=M.LIBRARY)
    g.declare_reviewed_scope((
        mix.id, "expression_fragment_and_prepare", "expression_fragment_selection_selection",
        "expression_fragment_selection", adapter.id, ligase.id, "expression_ligate",
        "expression_ligation_cleanup_selection", "expression_ligation_cleanup",
        forward.id, reverse.id, pol.id, "expression_index",
        "expression_index_cleanup_selection", "expression_index_cleanup", retained.id,
    ), source)
    g.sequence(retained, SequencingPlan(
        library=retained.state, primers=tuple(sp.TRUSEQ[key] for key in ("R1", "I1", "R2")),
        acquisition="unspecified", read_uses={"Read 1": "extract", INDEX_READ: "demultiplex",
                                               "Read 2": "include"},
        limitation="CG00052 Rev D recommends 26 Read 1, 8 i7 and 98 Read 2 cycles. "
                   "Separate executed settings for this expression aliquot are unassigned.",
    ))


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 first=g.input('first_cdna','Recovered Chromium 3′ v2 first-strand cDNA entering the initial PCR',
               M.MOLECULAR,state=native_state('recovered first-strand cDNA', first_strand=True),primary=True,
               source='Nam et al. GoT Methods and Fig. 1a; CG00052 Rev D Steps 2.1–2.2 stage reference; CG000108 Rev A Fig. 4 architecture')
 vendor = "10x CG00052 Rev D §2.2 and CG000108 Rev A Fig. 4"
 kit = g.input("native_amp_kit", "Historical 10x 3′ v2 cDNA Primer Mix",
               M.MOLECULAR, source=vendor)
 forward = g.product("native_forward", "Reference v2 cDNA forward primer",
                     M.OLIGO, state=R1_PART, source=vendor)
 reverse = g.product("native_reverse", "Reference v2 cDNA reverse primer",
                     M.OLIGO, state="AAGCAGTGGTATCAACGCAGAGTACAT", source=vendor)
 g.react("native_amp_components", "Track the two primer species in the v2 mix",
         K.GENERIC, ((kit, I.TEMPLATE),), (forward, reverse), changes_molecule=False)
 master_mix = g.input("native_amp_master_mix", "Reference v2 cDNA amplification master mix",
                      M.CATALYST, source=vendor)
 additive = g.input("native_amp_additive", "Reference v2 cDNA additive and water",
                    M.CONDITION, source=vendor)
 amp = g.product("native_amplified", "Native amplified 10x cDNA mixture",
                 M.MOLECULAR, state=native_state("amplified double-strand copies"))
 g.react("native_amp_boundary", "Amplify native 3′ v2 cDNA with one additional cycle",
         K.PCR, ((first, I.TEMPLATE), (forward, I.STRUCTURAL), (reverse, I.STRUCTURAL),
                 (master_mix, I.CATALYST), (additive, I.CONDITION)), (amp,),
         geometry=PCRGeometry.unavailable(first.state, reason="The recovered study mixture "
                                          "does not establish the template geometry for each primer."))
 g.declare_reviewed_scope(("native_amp_components", forward.id, reverse.id,
                           master_mix.id, additive.id), vendor)
 g.annotate(SourceDiscrepancy(
     "native_amp_boundary", "Reference v2 cDNA Primer Mix part number",
     (SourceClaim("CG000108 Rev A Fig. 4", "PN-22016"),
      SourceClaim("CG00052 Rev D §2.2", "PN-220106")),
     model_choice="The component view uses the two sequences printed in Fig. 4.",
     evidence="Both originals identify the cDNA amplification primer mix in step 2.2.",
     uncertainty="The part-number discrepancy and the study stock lot remain unresolved."))
 cleanup_source = SOURCE + " and 10x CG00052 Rev D §2.3, same-chemistry procedure reference"
 bound = recover(g, 'native_cleanup_binding', amp,
                 'INFERRED — retain amplified cDNA on SPRIselect beads')
 washed = recover(g, 'native_cleanup_wash', bound,
                  'INFERRED — wash the retained cDNA on beads with ethanol')
 amp = recover(g, 'native_cleanup', washed,
               'INFERRED — recover the cDNA eluate before taking the study’s 3 µL aliquot')
 g.declare_reviewed_scope(('native_cleanup_binding_selection', 'native_cleanup_binding',
                           'native_cleanup_wash_selection', 'native_cleanup_wash'), cleanup_source)
 genotype=g.product('genotype_aliquot','3µl native3′v2 cDNA genotyping aliquot',M.MOLECULAR,state=amp.state)
 expression=g.product('expression_remainder','independent remaining native10x cDNA expression allocation',M.MOLECULAR,state=amp.state)
 g.react('allocate','Physically allocate genotyping aliquot and transcriptome remainder',K.SPLIT,((amp,I.TEMPLATE),),(genotype,expression))
 native_expression_library(g, expression)
 reamp=g.product('reamplified','3′v2 extra3–4cycle copies plusoriginals',M.MOLECULAR,state=native_state('extra amplified copies'))
 reamp_source = SOURCE + " 3′ v2 GoT aliquot reamplification"
 kapa = g.input("kapa", "KAPA HiFi HotStart ReadyMix for the genotyping aliquot",
                M.MOLECULAR, source=reamp_source)
 reamp_pol = g.product("reamp_kapa_polymerase", "Polymerase activity in the ReadyMix", M.CATALYST)
 reamp_components = g.product("reamp_kapa_components", "Other components of the same ReadyMix", M.MOLECULAR)
 g.react("reamp_kapa_inventory", "Identify the components supplied by one ReadyMix",
         K.GENERIC, ((kapa, I.TEMPLATE),), (reamp_pol, reamp_components),
         changes_molecule=False, source=reamp_source)
 g.declare_reviewed_scope((kapa.id, "reamp_kapa_inventory"), reamp_source)
 reamp_cycles=g.input("reamp_cycles","3–4 cycles on the 3′ v2 genotyping aliquot",M.CONDITION,source=reamp_source)
 g.declare_reviewed_scope((reamp_cycles.id,),reamp_source)
 g.react("reamp", "Amplify the 3′ v2 genotyping aliquot for 3–4 additional cycles",
         K.PCR, ((genotype, I.TEMPLATE), (forward, I.STRUCTURAL),
                 (reverse, I.STRUCTURAL), (reamp_pol, I.CATALYST),
                 (reamp_components, I.STRUCTURAL),(reamp_cycles,I.CONDITION)), (reamp,),
         geometry=PCRGeometry.unavailable(genotype.state, reason="The study reuses the 10x "
                                          "primer mix. Native duplex species and first-cycle geometry remain unassigned."))
 x = recover(g, "reamp_cleanup", reamp, "Recover the reamplified genotyping aliquot",
             state=selected_calr_duplex())
 f = g.input("si_pcr", "INFERRED — 10x SI-PCR forward, PN-220111", M.OLIGO,
             state=SI_PCR, inferred=True, source=SI_SOURCE)
 v = g.input("locus_primer", "Selected zero-stagger CALR reverse", M.OLIGO,
             state=STAGGER + CALR)
 pol = g.input("target_pol", "Native target PCR catalyst", M.CATALYST)
 target_source = SOURCE + " Genotyping of Transcriptomes Methods, PMC6782071 JATS line 196"
 target_cycles = g.input("target_cycles", "10 cycles reported for CALR", M.CONDITION,
                         source=target_source)
 g.declare_reviewed_scope((target_cycles.id,), target_source)
 x = pcr(g, "target_pcr", x, target_product(x.state),
         "Target PCR links the CALR interval to the cell barcode and UMI", f, v, pol,
         geometry=PCRGeometry.exact(
             x.state, PCRPrimer("SI-PCR", SI_PCR, 13, inferred=True),
             PCRPrimer("Selected CALR reverse", STAGGER + CALR, len(CALR)),
             statement="The inferred SI-PCR order binds partial Read 1. "
                       "The CALR primer targets the region shown in Extended Data Fig. 1c.",
         ), program=target_cycles)
 x = recover(g, "target_cleanup", x, "SPRI recovery retains the targeted amplicon")
 fp = g.input("p5", "P5generic", M.OLIGO, state=P5)
 rp = g.input("rpi", "RPI-X with an eight-base sample index", M.OLIGO,
              state=mol("RPI-X", Segment("P7", illumina.P7),
                        Segment("index", "N" * 8, placeholder=True, feature=INDEX),
                        Segment("RPI arm", RPI)))
 x = pcr(g, "index_pcr", x, indexed_target_reference(x.state),
         "Index PCR supplies the sample index and full P7-side arm",
         fp, rp, pol, geometry=target_index_geometry(x.state))
 library = g.product("genotype_library", "Selected linear GoT genotyping library", M.LIBRARY,
                     state=x.state)
 g.react("genotype_library_retain", "Retain the indexed genotype library", K.GENERIC,
         ((x, I.TEMPLATE),), (library,), changes_molecule=False)
 g.sequence(library, SequencingPlan(
     library=library.state, primers=(sp.TRUSEQ["R1"], TARGET_READ2),
     acquired_roles=("Read 1", INDEX_READ, "Read 2"),
     read_lengths={"Read 1": 26},
     read_uses={"Read 1": "extract", "Read 2": "include"},
     unplaced_reads=(sp.read_spec(INDEX_READ, 8, "Sample index in the RPI-X end",
                                  "demultiplex"),),
     deposited_reads=(
         DepositedReadLayout("SRR7613781", (("Read 1", 26),),
                             "https://www.ebi.ac.uk/ena/browser/view/SRR7613781"),
         DepositedReadLayout("SRR7613782", (("Read 2", 98),),
                             "https://www.ebi.ac.uk/ena/browser/view/SRR7613782"),
     ),
     limitation="The study reports 98 or 130 Read 2 cycles. Read 2 starts at the source-listed stagger or directly at CALR in sampled ET01 "
                "reads. The diagram shows a compatible RPI-arm contact at that register. "
                "The full loaded Read 2 oligo, occupied index-primer site and sample index "
                "member remain open.",
 ))
 declare_input_origin(
     g, 'first_cdna', protocol='10x-chromium-single-cell-3-ge-v2', page='10x-3prime-v2.html',
     version='3′ v2 chemistry; study guide revision unassigned',
     stage='Recovered first-strand cDNA after emulsion breakage and post-GEM-RT recovery, before Step 2.2 bulk amplification',
     source='Nam et al. 2019, PMC6782071 GoT Methods and Fig. 1a step 1; CG00052 Rev D §§2.1–2.3 and CG000108 Rev A Fig. 4 as v2 references.',
     limitation=('The selected v2 native study adds one amplification cycle after this handoff. Its '
                 '3 µL genotyping aliquot is taken later, after amplification and cleanup. The '
                 'selected guide revision and complete incoming first-strand geometry remain unassigned.'))
 return manual_scope(g)
REVIEWED=('first_cdna','native_amp_kit','native_amp_boundary','native_cleanup_selection','native_cleanup','allocate','reamp','reamp_cleanup_selection','reamp_cleanup','si_pcr','locus_primer','target_pol','target_pcr','target_cleanup_selection','target_cleanup','p5','rpi','index_pcr','genotype_library_retain','genotype_library')
