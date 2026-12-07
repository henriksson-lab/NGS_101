"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from dataclasses import replace
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp
from circular import CircularizationGeometry
import illumina as il
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Disposition, Terminal
from protocol_model import molecule, role
import seqprimers as sp


HRF_RT_RANDOM = "AGACGTGTGCTCTTCCGATCT" + "N" * 8 + "S"

HRF_RT_CASSETTE = "AGACGTGTGCTCTTCCGATCTGAACCGGACCGAAGCCCG"

HRF_LIGATION_ADAPTER = "N" * 7 + "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

HRF_PCR_FORWARD = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCT"

HRF_INDEXES = ("GGAACT", "GGACGG", "CGTACG", "GCTACC")

def _hrf_reverse(index: str) -> str:
    return il.P7 + index + il.TRUSEQ_READ2


BARCODE_FEATURE=feature("hrf_molecular_barcode","umi","random")

def rt_product_scene():
    sc=Scene();sc.strand("cDNA",[
        Segment("RT handle",HRF_RT_RANDOM[:-9]),
        Segment("random priming coordinate","N"*8+"S",placeholder=True,length_bp=9),
        Segment("break-terminated cDNA","X"*42,placeholder=True)],
        label="ribosome route: tracked single-strand cDNA target component",mod3="OH")
    sc.ligation_end("cDNA","break-terminated cDNA",kind="single-strand",polarity="3-prime",owner="substrate",text="cDNA3′OH")
    return sc

def ligation_adapter_scene():
    sc=Scene();sc.strand("adapter",[
        Segment("7-nt molecular barcode","N"*7,placeholder=True,length_bp=7,feature=BARCODE_FEATURE),
        Segment("ligation adapter arm",HRF_LIGATION_ADAPTER[7:])],label="LIGATION_ADAPTER_RB",mod5="P",mod3="3NHC3")
    sc.ligation_end("adapter","7-nt molecular barcode",kind="single-strand",polarity="5-prime",owner="adapter",text="source5′phosphate")
    sc.note("adapter","3′aminomodifier is a nonnucleotide terminal block, not a copied cDNA base")
    return sc

def ligated_cdna_scene(substrate, adapter):
    acceptor = substrate.strands["cDNA"]
    donor = adapter.strands["adapter"]
    sc=Scene();sc.strand("ligated cDNA",[*acceptor.segs, *donor.segs],
                         label="actual single-stranded cDNA–adapter precursor",mod3=donor.mod3)
    sc.junction("ligated cDNA","break-terminated cDNA","7-nt molecular barcode","cDNA3′OH–adapter5′P ligation")
    return sc

HRF_PCR_TEMPLATE=ligated_cdna_scene(rt_product_scene(), ligation_adapter_scene())
HRF_SINGLE_STRAND = Construct(HRF_PCR_TEMPLATE.strands["ligated cDNA"].segs,
                              "3′-blocked single-strand cDNA")
FORWARD_PRIMER = Construct([Segment("PCR_forward", HRF_PCR_FORWARD, "p5")], "PCR_forward")
INDEX_FEATURE = feature("hrf_sample_index", "sample_index", "whitelist",
                        whitelist="Kielpinski and Vinther Supplementary Table 1")
REVERSE_PRIMER = Construct([
    Segment("P7", il.P7, "p7"),
    Segment("sample index", HRF_INDEXES[0], "cbc", feature=INDEX_FEATURE),
    Segment("Read 2 arm", il.TRUSEQ_READ2, "r2"),
], "PCR_REVERSE_INDEX, AGTTCC member")
FIRST_COPY = PrimerExtension(HRF_SINGLE_STRAND, FORWARD_PRIMER, 23,
                             "Table S1 gives the 23-base 3′ match to the ligation-adapter arm.",
                             template_mod3="3NHC3")
FORWARD_COPY = FIRST_COPY.product("Forward copy with a reverse-primer site")
SECOND_COPY = PrimerExtension(FORWARD_COPY, REVERSE_PRIMER, len(HRF_RT_RANDOM[:-9]),
                              "The reverse primer pairs to the copied RT handle; its index is in the 5′ tail.")
REVERSE_COPY = SECOND_COPY.product("Indexed reverse strand")
COMPLETE_COPY = PrimerExtension(REVERSE_COPY, FORWARD_PRIMER, len(FORWARD_PRIMER),
                                "The full forward site is present in the indexed reverse strand.")



def single_strand(reference):
    scene = Scene()
    scene.strand("copy", list(reference), label=reference.name)
    return scene


HRF_FINAL_LIBRARY = Construct((
    Segment("P5 / partial Read 1 PCR primer", HRF_PCR_FORWARD, "p5"),
    Segment("remaining Read 1 site", il.TRUSEQ_READ1[-10:], "r1"),
    Segment("7-nt molecular barcode", "N" * 7, "umi", placeholder=True,
            feature=BARCODE_FEATURE),
    Segment("accessibility-defined cDNA", "X" * 42, placeholder=True),
    Segment("random-primer coordinate reverse complement", "S" + "N" * 8, placeholder=True,length_bp=9),
    Segment("Index 1 primer site", revcomp(il.TRUSEQ_READ2), "r2"),
    Segment("sample index", revcomp(HRF_INDEXES[0]), "cbc",
            feature=INDEX_FEATURE),
    Segment("P7 reverse complement", il.P7_RC, "p7"),
), name="HRF-Seq representative indexed library")

if HRF_FINAL_LIBRARY.top() != COMPLETE_COPY.product().top():
    raise ValueError("HRF library drawing differs from the two source-primer extension products")

HRF_SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])


TITLE = 'HRF-Seq — hydroxyl-radical RNA accessibility'
NOTES = '01_hrf_seq.html'
SOURCE = 'Kielpinski and Vinther, Nucleic Acids Research (2014), <a href="https://doi.org/10.1093/nar/gku167">doi:10.1093/nar/gku167</a>.'
SUMMARY = ("The starting cDNA carries the random-primer and hydroxyl radical cleavage "
           "coordinates from reverse transcription. Adapter ligation adds the seven-base "
           "molecular barcode at the break-reporting end.")
CAVEAT = 'The selected ribosome/random-RT route probes solvent-exposed ribose. RNaseP/cassette-specific RT is a distinct source variant. The local PCR copying order is derived from Table S1 on the single-stranded, 3′-aminoblocked ligation product. The copying panels share the same 4+20-cycle PCR program and reagent stock. The probed cDNA body remains symbolic.'
FINAL_LIBRARY = HRF_FINAL_LIBRARY
FINAL_CAPTION = 'Representative indexed member of the published four-primer family. Read 1 begins with the seven-base molecular barcode; Read 2 reports the random-priming end.'
SEQ_PRIMERS = HRF_SEQ_PRIMERS
ACQUIRED_ROLES = ('Read 1', 'Read 2')
READ_LENGTHS = {'Read 1': 100, 'Read 2': 100}
READ_USES = {'Read 1': 'extract_then_include', 'Index 1 (i7)': 'demultiplex', 'Read 2': 'include'}
SHOW_READ_CONTENT = False
READ_SPECS = (
    sp.read_spec('Read 1', 100, 'Seven-base molecular barcode followed by accessibility-defined cDNA', 'extract_then_include'),
    sp.read_spec('Index 1 (i7)', 'unassigned', 'Physical six-base sample index; acquisition and cycle count unassigned', 'undetermined'),
    sp.read_spec('Index 2 (i5)', 'unassigned', 'Acquisition is not stated', 'undetermined'),
    sp.read_spec('Read 2', 100, 'Random-primer coordinate followed by cDNA', 'include'),
)
READ_SPECS_NOTE = 'Methods establish paired100. A compatible index-primer site and a physical sample index do not establish whether an index read was acquired.'
SEQUENCING_INTRO = 'The source uses standard paired-end Illumina primers. Their sites, the first-read molecular barcode, sample index and second-read random-primer coordinate are derived from the published oligos.'
SEQUENCING_ENDING = ''
SEQUENCING_UNAVAILABLE = ''

def oligos():
    return ('RT_random_primer — 5′-AGACGTGTGCTCTTCCGATCTNNNNNNNNS-3′', 'RT_structure_cassette — 5′-AGACGTGTGCTCTTCCGATCTGAACCGGACCGAAGCCCG-3′', 'LIGATION_ADAPTER_RB — 5′-PHO-NNNNNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT-3NHC3-3′', 'PCR_forward — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCT-3′', *tuple((f'PCR reverse {index} — 5′-{_hrf_reverse(index)}-3′' for index in HRF_INDEXES)))

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    start=g.input("input","folded E.coli ribosomes; random-RT route selected",MaterialKind.BIOLOGICAL,state=molecule("ribosomal RNA",(role("folded ribosomal RNA"),)),primary=True)
    treated=g.product("treated","hydroxyl-radical probing aliquot",MaterialKind.MOLECULAR,state=start.state)
    control=g.product("control","parallel water-control aliquot",MaterialKind.MOLECULAR,state=start.state)
    g.react("split","Prepare probing and untreated water-control samples",StepKind.SPLIT,((start,InputRole.TEMPLATE),),(treated,control),changes_molecule=False)
    g.mark_terminal(Terminal(control.id,Disposition.UNRESOLVED,"Parallel6µLwater control follows the same library route; repeated physical library graph is not drawn, not a discard."))
    radicals=g.input("fenton","peroxidative Fenton reagents; three2µLdroplets:5mM ferrous ammonium sulfate–EDTA,50mM ascorbate,1.5%H2O2",MaterialKind.CONDITION)
    cut=g.product("cleaved","backbone-cleaved RNA population",MaterialKind.MOLECULAR,state=molecule("hydroxyl-radical RNA products",(role("cleaved RNA; chemical end classes unresolved"),)))
    g.react("cleave","Mix Fenton reagents for60s to probe solvent-exposed ribose",StepKind.FRAGMENTATION,((treated,InputRole.TEMPLATE),(radicals,InputRole.CONDITION)),(cut,))
    precip=g.input("ethanol","318µLice-cold ethanol+10µg glycogen;−80°C30min,centrifuge,resuspend12.5µLwater",MaterialKind.SELECTION)
    probed=g.product("probed","ethanol-recovered probed RNA",MaterialKind.MOLECULAR,state=cut.state)
    supernatant=g.product("probing_supernatant","ethanol precipitation supernatant",MaterialKind.WASTE)
    g.react("recover_probed","Stop probing and recover RNA by ethanol precipitation",StepKind.CLEANUP,((cut,InputRole.TEMPLATE),(precip,InputRole.SELECTION)),(probed,supernatant),changes_molecule=False)
    g.discard(supernatant,"physically excluded after centrifugation; exact small-product recovery unassigned")
    primer=g.input("rt_primer","RT_random_primer; ribosome branch",MaterialKind.OLIGO,state=Construct(list(rt_product_scene().strands["cDNA"].segs)[:2]),source="SupplementaryTableS1")
    rt=g.input("rt_enzyme","PrimeScript;30s25°C,30min42°C,10min each50/56/60°C",MaterialKind.CATALYST)
    cdna=g.product("cdna","break-terminated first-strand cDNA",MaterialKind.MOLECULAR,state=rt_product_scene())
    residual_rna=g.product("rt_template_rna","RNA template population remaining after RT; downstream recovery unassigned",MaterialKind.MOLECULAR,state=probed.state)
    g.react("rt","Random-prime and copy probed ribosomal RNA",StepKind.REVERSE_TRANSCRIPTION,((probed,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,residual_rna))
    g.mark_terminal(Terminal(residual_rna.id,Disposition.UNRESOLVED,"RT copies RNA without physically removing it. The graph follows the cDNA target component through RNAClean; RNA recovery/degradation through that delegated purification and later reactions is unassigned, not an asserted RNA-free tube."))
    beads=g.input("rt_cleanup","RNAClean XP recovery and sodium citrate resuspension",MaterialKind.SELECTION)
    recovered=g.product("rt_clean","Recovered single-strand cDNA in sodium citrate",MaterialKind.MOLECULAR,state=cdna.state)
    rt_waste=g.product("rt_cleanup_waste","RNAClean supernatant/washes",MaterialKind.WASTE)
    g.react("rt_recovery","Recover ribosome-route cDNA before dilution",StepKind.CLEANUP,((cdna,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(recovered,rt_waste),changes_molecule=False)
    g.discard(rt_waste,"excluded by source bead purification; exact molecular partition not reconstructed")
    recovery_source = "Kielpinski and Vinther, published Methods, sequencing library preparation, line 40"
    water = g.input("rt_dilution_water", "Water for the 200-fold cDNA dilution",
                    MaterialKind.CONDITION, source=recovery_source)
    diluted = g.product("rt_diluted", "Diluted single-strand cDNA", MaterialKind.MOLECULAR,
                        state=recovered.state)
    g.react("dilute_rt", "Dilute the recovered cDNA before ligation", StepKind.GENERIC,
            ((recovered, InputRole.TEMPLATE), (water, InputRole.CONDITION)), (diluted,),
            changes_molecule=False, source=recovery_source)
    ligation_input = g.product("ligation_cdna_aliquot", "3 µL diluted cDNA for ligation",
                               MaterialKind.MOLECULAR, state=diluted.state)
    remaining = g.product("diluted_cdna_remainder", "Remaining diluted cDNA",
                          MaterialKind.MOLECULAR, state=diluted.state)
    g.react("take_ligation_cdna", "Transfer the source cDNA aliquot into ligation", StepKind.SPLIT,
            ((diluted, InputRole.TEMPLATE),), (ligation_input, remaining),
            changes_molecule=False, source=recovery_source)
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED, "Remainder handling is unassigned."))
    g.declare_reviewed_scope((water.id, "dilute_rt", "take_ligation_cdna"), recovery_source)
    adapter=g.input("adapter","5′PHO-LIGATION_ADAPTER_RB-3′NHC3",MaterialKind.ADAPTER,state=ligation_adapter_scene(),source="SupplementaryTableS1")
    ligase=g.input("ligase","CircLigase withATP,MnCl2,PEG6000,betaine;2h60°C,1h68°C,10min80°C",MaterialKind.CATALYST)
    joined = ligated_cdna_scene(ligation_input.state, adapter.state)
    joined_strand = Construct(joined.strands["ligated cDNA"].segs, HRF_SINGLE_STRAND.name)
    ligated=g.product("ligated","3′adapter-ligated cDNA",MaterialKind.MOLECULAR,state=joined,
                      chemical_state=joined_strand)
    g.react("ligate","Ligate the5′phosphorylated barcode adapter to cDNA3′OH",StepKind.LIGATION,((ligation_input,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(ligated,),geometry=AdapterLigationGeometry.known("single-strand",ligation_input.state,adapter.state,statement="Methods CircLigase and TableS1 identify5′PHO adapter/3′NHC3 block; native cDNA3′OH joins adapter5′P. The nonnucleotide3′block remains terminal."))
    ampure=g.input("ligation_beads","AMPureXP cleanup;16µLwater elution",MaterialKind.SELECTION)
    clean=g.product("pcr_template","purified ligated single-strand cDNA",MaterialKind.MOLECULAR,state=ligated.state, chemical_state=ligated.chemical_state)
    lig_waste=g.product("ligation_waste","AMPure supernatant/washes",MaterialKind.WASTE)
    g.react("ligation_cleanup","Purify ligated cDNA",StepKind.CLEANUP,((ligated,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),(clean,lig_waste),changes_molecule=False)
    g.discard(lig_waste,"physically excluded in bead purification")
    f=g.input("library_forward","PCR_forward",MaterialKind.OLIGO,state=FORWARD_PRIMER,source="SupplementaryTableS1")
    r=g.input("library_reverse","PCR_REVERSE_INDEX.14_AGTTCC representative",MaterialKind.OLIGO,state=REVERSE_PRIMER,source="SupplementaryTableS1")
    pol=g.input("library_polymerase","Phusion;4cycles98/64/72°C then20cycles98/72°C;5min72°C",MaterialKind.CATALYST)
    first = g.product("forward_copy", "PCR forward-strand copy", MaterialKind.MOLECULAR,
                      state=single_strand(FORWARD_COPY), chemical_state=FORWARD_COPY)
    g.react("pcr_first_copy", "Extend PCR_forward on the ligated cDNA in the published PCR program",
            StepKind.EXTENSION, ((clean, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                                 (pol, InputRole.CATALYST)), (first,),
            geometry=replace(FIRST_COPY, template=clean.chemical_state))
    indexed = g.product("indexed_seed", "Indexed reverse-strand copy", MaterialKind.MOLECULAR,
                        state=single_strand(REVERSE_COPY), chemical_state=REVERSE_COPY)
    g.react("pcr_reverse_copy", "Use the newly copied RT handle to prime the indexed strand",
            StepKind.EXTENSION, ((first, InputRole.TEMPLATE), (r, InputRole.STRUCTURAL),
                                 (pol, InputRole.CATALYST)), (indexed,), geometry=SECOND_COPY)
    complete = g.product("indexed_duplex", "Representative indexed duplex",
                         MaterialKind.MOLECULAR, state=FINAL_LIBRARY, chemical_state=COMPLETE_COPY.product())
    g.react("pcr_complete_duplex", "Copy the indexed strand to complete the duplex",
            StepKind.EXTENSION, ((indexed, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                                 (pol, InputRole.CATALYST)), (complete,), geometry=COMPLETE_COPY)
    amp = g.product("amplified", "Indexed duplex product class after repeated PCR copying",
                    MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    g.react("library_pcr", "Accumulate indexed duplexes in the same source PCR program",
            StepKind.PCR, ((complete, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                           (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)), (amp,),
            geometry=PCRGeometry.exact(
                FINAL_LIBRARY, PCRPrimer("PCR_forward", FORWARD_PRIMER.top()),
                PCRPrimer("PCR_REVERSE_INDEX", REVERSE_PRIMER.top()),
                statement="Both full sites in the derived mature duplex support repeated copying."))
    finishing_source = "Kielpinski and Vinther 2014, Sequencing library preparation, PMC4005689 JATS line 40"
    beads=g.input("post_pcr_beads","Post-PCR AMPure XP purification",MaterialKind.SELECTION,
                  source=finishing_source)
    recovered=g.product("purified_pcr","Recovered indexed PCR library contribution",
                        MaterialKind.MOLECULAR,state=amp.state)
    pcr_waste=g.product("post_pcr_waste","Removed post-PCR workup fractions",MaterialKind.WASTE)
    g.react("purify_pcr","Purify the PCR library before pooling",StepKind.CLEANUP,
            ((amp,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(recovered,pcr_waste),
            changes_molecule=False,source=finishing_source)
    g.discard(pcr_waste,"Outside the recovered library contribution.")
    other=g.input("other_pcr_libraries","Other independently prepared PCR libraries",
                  MaterialKind.MOLECULAR,source=finishing_source)
    pooled=g.product("library_pool","Physical pool of prepared PCR libraries",MaterialKind.MOLECULAR,
                     state=recovered.state)
    g.react("pool_libraries","Pool the purified PCR preparations",StepKind.POOL,
            ((recovered,InputRole.TEMPLATE),(other,InputRole.TEMPLATE)),(pooled,),
            changes_molecule=False,source=finishing_source)
    size=g.input("library_size_selection","2% SizeSelect E-gel, Qiagen PCR column and final AMPure XP",
                 MaterialKind.SELECTION)
    library=g.product("library_library","Purified HRF sequencing library pool",MaterialKind.LIBRARY,
                       state=pooled.state)
    waste=g.product("library_cleanup_waste","Gel material and purification flowthrough/supernatants",
                     MaterialKind.WASTE)
    g.react("library_cleanup","Select 200–600 bp DNA and purify the recovered pool",StepKind.CLEANUP,
            ((pooled,InputRole.TEMPLATE),(size,InputRole.SELECTION)),(library,waste),
            changes_molecule=False,source=finishing_source)
    g.discard(waste,"Physically excluded by source gel, column and bead transfers.")
    platform=g.input("hiseq","Illumina HiSeq",MaterialKind.CONDITION,source=finishing_source)
    loaded=g.product("loaded_library","Selected HRF library pool presented for paired-end acquisition",
                      MaterialKind.LIBRARY,state=library.state)
    g.react("load_library","Present the purified pool for paired-end sequencing",StepKind.GENERIC,
            ((library,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),(loaded,),
            changes_molecule=False,source=finishing_source)
    g.declare_reviewed_scope((beads.id,"purify_pcr",other.id,"pool_libraries",platform.id,
                              "load_library",loaded.id),finishing_source)
    g.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,primers=SEQ_PRIMERS,acquired_roles=ACQUIRED_ROLES,read_lengths=READ_LENGTHS,read_uses=READ_USES,
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="Methods specify an Illumina HiSeq 2 × 100 paired-end run. The seven-base "
                   "trimmed Read 1 header is part of the paired read processing. Table S1 "
                   "supplies the separate six-base PCR sample index. The paper links the "
                   "author HRF-Seq archive; a run-level descriptor could not be verified "
                   "there. Physical acquisition of the index and its cycle count remain open."))
    g.declare_reviewed_scope(("input","split","fenton","cleave","ethanol","recover_probed","rt_primer","rt_enzyme","rt","rt_cleanup","rt_recovery","adapter","ligase","ligate","ligation_beads","ligation_cleanup","library_forward","library_reverse","library_polymerase","pcr_first_copy","pcr_reverse_copy","pcr_complete_duplex","library_pcr","library_size_selection","library_cleanup","library_library"),SOURCE)
    return g.require_publishable()
