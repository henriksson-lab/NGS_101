"""Wang2019/Cheng2018 selected single-transposon3′branch stLFR native graph."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, circle_rows, complement_segments, revcomp
from protocol_model import Drawing, role
from circular import CircularizationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind
import seqprimers as sp
import stlfr_chem as S
if not S.BEAD_COMMON_T.endswith(S.PCR1):raise ValueError('workbook PCR1 doesnot land at common-primer boundary')
if revcomp(S.BRANCH_T)!=S.PCR2:raise ValueError('workbook PCR2/BranchT orientation mismatch')
if revcomp(S.BRANCH_T[:12])!=S.BRANCH_B+'G':raise ValueError('physical BranchB3′ddG doesnot pair at blunt5′BranchT end')
TITLE='stLFR — single-tube long-fragment reads'
NOTES='01_stlfr.html'
SOURCE='Wang2019 GenomeResearch doi:10.1101/gr.245126.118 Methods; Cheng2018 original detailedprotocol doi:10.1038/protex.2018.116 steps61–81 and original orderedworkbook.'
SOURCE_LIMITATION = (
    "Wang et al. report two 100-base genomic reads and 254 total cycles for stLFR-1–4. "
    "The 42-position co-barcode field carries three bead codes. The selected native closure, "
    "Read 1 register and exact allocation of the remaining cycles are open."
)
READ_SPECS = (
    sp.read_spec("Read 1", "Unassigned", "100 reported genomic bases toward the transferred transposon arm. "
                 "Short inserts expose the reverse complement of that arm.", "include"),
    sp.read_spec("Read 2", "Unassigned", "100 reported genomic bases in the opposite direction. "
                 "Short inserts expose 22 technical bases and then the bead-side common arm.", "include"),
)
ENA_XML_ENDPOINT = "https://www.ebi.ac.uk/ena/browser/api/xml/"
ARCHIVE_RUNS = (("stLFR-1", "ERR2755195"), ("stLFR-3", "ERR2755200"))
STLFR3_EXPERIMENT = "ERX2768246"
CNSA_PROJECT = "https://db.genomics.cn/cnsa/ajax/project/public_view/?q=CNP0000066"
CNSA_EXPERIMENT_TABLE = (
    "https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0000066/"
    "metadata_CNP0000066_experiment.tsv"
)
CNSA_RUNS = {"ERR2755195": "CNR0006054", "ERR2755200": "CNR0006059"}
oligos = S.oligos


def regional_library_core(amplicon):
    """Split the copied material at source-defined anchor intervals."""
    parts = amplicon.segments
    barcode_arm = parts[0].top + parts[1].top
    assert len(barcode_arm) == 23 and S.BGI_BARCODE.endswith(barcode_arm)
    transposon = parts[-3].top
    assert transposon.endswith(S.BGI_R2)
    return [
        Segment("co-barcode anchor interval", barcode_arm, "cbc"),
        *parts[2:-3],
        Segment("retained capture tag", transposon[:-len(S.BGI_R2)]),
        Segment("Read 2 anchor interval", S.BGI_R2, "r2"),
        parts[-2],
        Segment("PCR2-derived branch arm", parts[-1].top, "r1"),
    ]


def regional_circle(amplicon):
    return Construct([
        Segment("unresolved circular junction", "[CIRCLE JUNCTION]", placeholder=True),
        *regional_library_core(amplicon),
    ], name="Candidate ssDNA circle core")


def dnb_reference(amplicon, show_contacts=False):
    """Show the complementary copy of the workbook-derived core, leaving the seam open."""
    repeated_core = complement_segments(regional_library_core(amplicon), suffix=" copy")
    scene = Scene()
    seam = Segment("unassigned repeat junction", "[REPEAT JUNCTION]", placeholder=True,
                   note="The circle seam and any finishing bases remain unassigned.")
    scene.strand("repeat", [seam, *repeated_core, seam],
                 label="Candidate DNB repeat — junction and occupied polarity open",
                 repeat_template=True)
    if show_contacts:
        barcode_footprint = 23
        barcode_tail = Segment("unplaced co-barcode primer 5′ end", S.BGI_BARCODE[:-barcode_footprint],
                               inferred=True)
        barcode = Segment("matched co-barcode primer", S.BGI_BARCODE[-barcode_footprint:], "cbc")
        read2 = Segment("BGI Read 2 primer", S.BGI_R2, "r2")
        scene.anneal("read 2", [read2], to="repeat", pair=(read2.name, "Read 2 anchor interval copy"),
                     label="Compatible workbook Read 2")
        scene.anneal("co-barcode primer", [barcode_tail, barcode], to="repeat",
                     pair=(barcode.name, "co-barcode anchor interval copy"),
                     unpaired=(barcode_tail.name,),
                     label="Co-barcode primer, 3′ contact only")
        scene.arrow("read 2", "Toward genomic sequence")
        scene.arrow("co-barcode primer", "Toward the three bead codes")
    scene.note("repeat", "Compatible core derived from the PCR daughter. The branch-specific "
               "Read 1 primer has no full match on this direct-closure model.")
    return scene


def gap_read1_matches_direct_closure(amplicon):
    sequence = "".join(part.top if not part.placeholder else "N" * len(part)
                       for part in amplicon.segments)
    return any(S.R1_GAP in strand + strand for strand in (sequence, revcomp(sequence)))


def transposome_scene():
 sc=Scene()
 sc.strand('top',[Segment('capture donor prefix',S.TRANSPOSON_1_T[:-19]),Segment('donor ME',S.TRANSPOSON_1_T[-19:])],label='Transposon1T',mod5='p')
 sc.anneal('bottom',[Segment('uracil-bearing DNA strand',S.TRANSPOSON_B,note='Source U residues are DNA deoxyuridines; UDG substrate, not RNA')],'top',pair=('uracil-bearing DNA strand','donor ME'),label='TransposonB DNA/dU',mod5='p')
 return sc


def barcode_capture_scene():
    """Derive the local two-sided nick from the three printed oligos."""
    bead = S.assembled_bead_oligo().segments
    flank = bead[-1]
    transposon_arm_length = len(S.BRIDGE_RNA) - len(flank)
    if not 0 < transposon_arm_length <= len(S.TRANSPOSON_1_T):
        raise ValueError("the stLFR bridge must span both sides of the captured nick")

    splint_transposon = Segment("RNA bridge opposite Transposon1T",
                                S.BRIDGE_RNA[:transposon_arm_length])
    splint_bead = Segment("RNA bridge opposite bead flank",
                          S.BRIDGE_RNA[transposon_arm_length:])
    transposon_arm = Segment("5′ Transposon1T splint contact",
                             S.TRANSPOSON_1_T[:transposon_arm_length])
    transposon_rest = Segment("remaining Transposon1T",
                              S.TRANSPOSON_1_T[transposon_arm_length:])
    scene = Scene()
    scene.strand("bead", bead, label="Bead co-barcode adapter", mod5="dual-biotin")
    scene.anneal("bridge", [splint_transposon, splint_bead], to="bead",
                 pair=(splint_bead.name, flank.name), label="RNA bridge")
    scene.anneal("genomic", [transposon_arm, transposon_rest,
                            role("linked genomic DNA; opposite strand outside view")],
                 to="bridge", pair=(transposon_arm.name, splint_transposon.name),
                 label="Transposon1T linked to genomic DNA", mod5="p", above=True)
    if scene.strands["bead"].end() != scene.strands["genomic"].col:
        raise ValueError("the stLFR bridge must place the ligating ends at one nick")
    scene.ligation_end("bead", flank.name, kind="splinted", polarity="3-prime",
                       owner="adapter", text="Bead adapter 3′ hydroxyl")
    scene.ligation_end("genomic", transposon_arm.name, kind="splinted", polarity="5-prime",
                       owner="substrate", text="Transposon1T 5′ phosphate")
    return scene


def sealed_capture_scene(capture):
    bead = capture.strands["bead"]
    genomic = capture.strands["genomic"]
    splint = capture.strands["bridge"]
    scene = Scene()
    scene.strand("barcoded", [*bead.segs, *genomic.segs],
                 label="Bead co-barcode and genomic lineage joined", mod5=bead.mod5)
    scene.anneal("bridge", splint.segs, to="barcoded",
                 pair=(splint.segs[-1].name, bead.segs[-1].name), label="RNA bridge")
    scene.junction("barcoded", bead.segs[-1].name, genomic.segs[0].name,
                   "Bead adapter 3′ hydroxyl–Transposon1T 5′ phosphate seal")
    return scene


def native_state(stage):
 sc=Scene()
 if stage=='tagged':
  sc.strand('genomic',[Segment('transferred Transposon1T',S.TRANSPOSON_1_T),role('long genomic DNA; native insertion/break geometry unassigned')],label='representative tagged genomic lineage; multiple long molecules may share barcode',mod5='p')
  sc.strand('bottom',[Segment('TransposonB dU-bearing DNA',S.TRANSPOSON_B,note='DNA deoxyuridines; post-digestion survival unassigned')],label='independent nontransferred donor-strand population')
  return sc
 parts=[*S.assembled_bead_oligo().segments,Segment('ligated Transposon1T',S.TRANSPOSON_1_T),role('genomic subfragment; native extent/ends unassigned')]
 if stage=='branch':parts += [Segment('BranchT paired region',S.BRANCH_T[:12]),Segment('BranchT3′tail',S.BRANCH_T[12:])]
 sc.strand('barcoded',parts,label='Barcoded DNA',mod5='dual-biotin')
 last_bead_segment = S.assembled_bead_oligo().segments[-1].name
 sc.junction('barcoded', last_bead_segment, 'ligated Transposon1T', 'Bead–Transposon1T bond')
 if stage=='branch':
  sc.junction('barcoded', 'genomic subfragment; native extent/ends unassigned',
              'BranchT paired region', 'INFERRED selected genomic DNA–BranchT bond')
  sc.anneal('BranchB',[Segment('BranchB DNA',S.BRANCH_B),Segment('terminal3′ddG','G',note='Source /3′dd/G is a physical terminal dideoxyG; not copied as an added internalG')],'barcoded',pair=('terminal3′ddG','BranchT paired region'),label='source blocked opposite adapter strand',mod3='ddG')
  sc.mark('barcoded','BranchT paired region','PCR2 target after denaturation',through='BranchT3′tail')
  sc.note('barcoded','The bead-side PCR1 sequence is on this strand. PCR1 can bind a complementary copy.')
 else:sc.strand('other',[role('native opposite donor/DNA/RNA-splint populations; post-digestion/wash survival unassigned')],label='independent molecular classes')
 return sc

def branch_scene():
 sc=Scene();sc.strand('BranchT',[Segment('BranchT paired region',S.BRANCH_T[:12]),Segment('BranchT3′tail',S.BRANCH_T[12:])],label='source BranchT',mod5='p')
 sc.anneal('BranchB',[Segment('BranchB DNA',S.BRANCH_B),Segment('terminal3′ddG','G',note='Physical dideoxyG terminal residue')],'BranchT',pair=('terminal3′ddG','BranchT paired region'),label='source BranchB',mod3='ddG')
 return sc

def selected_amplified_copy(native, pcr1, pcr2):
 # One viable strand lineage. It establishes orientation and copy boundaries,
 # while the original preparation's first-cycle order and yield remain open.
 template=Construct(native.strands['barcoded'].segs,name='Native branch-ligated strand')
 branch_copy=PrimerExtension(
     template,pcr2,len(S.PCR2),'PCR2 pairs to the full covalent BranchT sequence after denaturation.'
 ).product('Selected complementary strand copied from PCR2')
 following_copy = PrimerExtension(
     branch_copy,pcr1,len(S.PCR1),'PCR1 pairs to the copied workbook common-primer region.'
 ).product('stLFR amplified lineage reference')
 return branch_copy, following_copy

def wash(g,key,template,label):
 reagent=g.input(key+'_condition',label,MaterialKind.SELECTION)
 kept=g.product(key+'_retained','source washed bead-associated DNA',MaterialKind.MOLECULAR,state=template.state)
 waste=g.product(key+'_waste','physically removed supernatant/washes',MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Source magnetic/bead wash fractions; no barcode-collision selection or complete molecular-class depletion inferred.')
 return kept

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    dna=g.input('dna','GM12878 long genomic DNA',MaterialKind.BIOLOGICAL,state=Construct([role('long genomic DNA; native extent unassigned')],name='long DNA'),primary=True)
    transposome=g.input('transposome','singleTransposon1T +5′P DNA/dUTransposonB',MaterialKind.ADAPTER,state=transposome_scene())
    tn5=g.input('tn5','Tn5 insertion, source55°C10min',MaterialKind.CATALYST)
    tagged=g.product('tagged','capture-tagged long genomic DNA',MaterialKind.MOLECULAR,state=native_state('tagged'))
    g.react('tagment','Insert selected singlecapture transposon',StepKind.TAGMENTATION,((dna,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,))
    bead_sc=Scene();bead_sc.strand('bead',S.assembled_bead_oligo().segments,label='orderedworkbook bead variant',mod5='dual-biotin')
    bead=g.input('barcoded_bead','preassembled3setN10barcoded beads; statistical occupancy',MaterialKind.SELECTION,state=bead_sc)
    bridge=g.input('bridge','source RNA capture bridge',MaterialKind.OLIGO,state=Construct([Segment('RNA bridge',S.BRIDGE_RNA,note='RNA')],name='RNA bridge'))
    captured=g.product('captured','bead-associated tagged long DNA; multiple occupancy allowed',
                       MaterialKind.MOLECULAR,state=barcode_capture_scene(),inferred=True)
    g.react('capture','INFERRED — the RNA bridge aligns the bead adapter and tagged DNA',
            StepKind.HYBRIDIZATION,
            ((tagged,InputRole.TEMPLATE),(bead,InputRole.SELECTION),(bridge,InputRole.STRUCTURAL)),(captured,))
    ligase=g.input('ligase','sourceT4DNA ligase',MaterialKind.CATALYST)
    barcoded=g.product('barcoded','bead-barcode ligated DNA native reference',
                      MaterialKind.MOLECULAR,state=sealed_capture_scene(captured.state))
    # One captured complex supplies both sides of the preassembled nick.
    g.react('ligate_barcode','The bead barcode joins the tagged DNA at the splinted nick',
            StepKind.LIGATION,((captured,InputRole.TEMPLATE),(captured,InputRole.STRUCTURAL),
                               (ligase,InputRole.CATALYST)),(barcoded,),
            geometry=AdapterLigationGeometry.known(
                "splinted",captured.state,
                statement="The ordered workbook’s RNA bridge pairs across both printed ends. "
                          "The bead adapter 3′ hydroxyl and Transposon1T 5′ phosphate meet at one nick. "
                          "This checks the local modeled contact; the genomic break geometry is outside it."))
    current=wash(g,'wash_capture',barcoded,'Afterbarcode ligation:magnet/supernatant removal/low-saltwash')
    exo1=g.input('exo1','90UExonucleaseI',MaterialKind.CATALYST)
    exo3=g.input('exo3','100UExonucleaseIII;37°C10min',MaterialKind.CATALYST)
    digested=g.product('adapter_digested','adapter-digested native bead-associated DNA',MaterialKind.MOLECULAR,state=native_state('processed'))
    debris=g.product('adapter_hydrolysate','enzyme-hydrolysed excess adapter products',MaterialKind.MOLECULAR)
    g.react('digest_adapters','Digest adapter oligos while Tn5 remains bound',StepKind.DIGESTION,((current,InputRole.TEMPLATE),(exo1,InputRole.CATALYST),(exo3,InputRole.CATALYST)),(digested,debris))
    g.mark_terminal(Terminal(debris.id,Disposition.UNRESOLVED,'Hydrolysis is chemical, not physical removal; survival/recovery through source washes unassigned.'))
    sds=g.input('sds','11µl1%SDS;RT10min',MaterialKind.CONDITION)
    deprot=g.product('deproteinized','native bead DNA after Tn5 dissociation',MaterialKind.MOLECULAR,state=digested.state)
    g.react('remove_tn5','Dissociate Tn5 from the DNA',StepKind.DEPROTEINIZATION,((digested,InputRole.TEMPLATE),(sds,InputRole.CONDITION)),(deprot,))
    current=wash(g,'wash_sds',deprot,'Magnet;low-saltwash thenNEB2wash')
    udg=g.input('udg','10UUDG',MaterialKind.CATALYST)
    ape1=g.input('ape1','30UAPE1;37°C30min',MaterialKind.CATALYST)
    processed = g.product('capture_digested', 'Bead-associated DNA and capture-oligo digestion products',
                          MaterialKind.MOLECULAR, state=native_state('processed'))
    g.react('digest_capture', 'Digest excess capture oligos with UDG and APE1',
            StepKind.DIGESTION, ((current, InputRole.TEMPLATE), (udg, InputRole.CATALYST),
                                 (ape1, InputRole.CATALYST)), (processed,))
    current = wash(g, 'udg_magnetic_recovery', processed,
                   'Collect beads magnetically and remove the digestion supernatant')
    current = wash(g, 'udg_high_salt', current, 'Wash the recovered beads with high-salt buffer')
    current = wash(g, 'wash_udg', current, 'Wash the recovered beads with low-salt buffer')
    ssb=g.input('ssb','ETSSB;37°C30min',MaterialKind.MOLECULAR)
    bound=g.product('ssb_bound','SSB-associated native DNA; protein not a DNA strand segment',MaterialKind.MOLECULAR,state=current.state)
    g.react('bind_ssb','Bind single-stranded DNA with ET SSB',StepKind.BINDING,((current,InputRole.TEMPLATE),(ssb,InputRole.STRUCTURAL)),(bound,))
    branch=g.input('branch_adapter','source5′PBranchT / BranchB withphysical3′ddG',MaterialKind.ADAPTER,state=branch_scene())
    joined=g.product('branch_ligated','native3′branch ligation precursor',MaterialKind.MOLECULAR,state=native_state('branch'))
    branch_incubation = g.input('branch_incubation', '2 h at room temperature', MaterialKind.CONDITION)
    g.react('branch_ligation', 'Join the branch adapter to the recessed genomic 3′ end',
            StepKind.LIGATION, ((bound, InputRole.TEMPLATE), (branch, InputRole.STRUCTURAL),
                                (ligase, InputRole.CATALYST), (branch_incubation, InputRole.CONDITION)),
            (joined,), geometry=S.branch_adapter_geometry())
    current = wash(g, 'branch_magnetic_recovery', joined,
                   'Collect beads magnetically and remove the branch ligation supernatant')
    current = wash(g, 'branch_high_salt', current, 'Wash the recovered beads with high-salt buffer')
    current = wash(g, 'wash_branch', current, 'Wash the recovered beads with PCR buffer')
    p1=g.input('pcr1','sourceworkbook PCR1',MaterialKind.OLIGO,state=Construct([Segment('PCR1',S.PCR1)],name='PCR1'))
    p2=g.input('pcr2','sourcebranch PCR2',MaterialKind.OLIGO,state=Construct([Segment('PCR2',S.PCR2)],name='PCR2'))
    pol=g.input('polymerase','sourcePfuCx; programme variants disclosed separately',MaterialKind.CATALYST)
    first_copy, amplicon=selected_amplified_copy(current.state,p1.state,p2.state)
    amplified=g.product('amplified','source co-barcoded PCR products',MaterialKind.MOLECULAR,state=amplicon)
    originals=g.product('originals','bead-tethered originals/RNAbridge/blockedBranchB and other unassigned polymers',MaterialKind.MOLECULAR,state=current.state)
    g.react('pcr', 'Amplify the retained branch-ligated DNA with PCR1 and PCR2',
            StepKind.PCR, ((current, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                           (p2, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)),
            (amplified, originals), geometry=StrandPCRGeometry(
                current.state, (PCRStrandContact('barcoded', p2.id, p2.state, len(S.PCR2)),),
                'PCR2 can pair to BranchT on the covalent barcoded strand after denaturation. '
                'PCR1 pairs on a complementary daughter. Native gaps, the complete first-cycle '
                'order and occupied product geometry remain unresolved.',
            ))
    g.annotate(DetailView('pcr', 'INFERRED — PCR2 daughter before the PCR1 contact',
                          'The workbook PCR2 copies the bead-side primer region. That copied strand supports the '
                          'computed PCR1 contact. Its abundance and actual first-cycle order remain open.',
                          state=first_copy))
    g.mark_terminal(Terminal(originals.id,Disposition.UNRESOLVED,'PCRcopies do not establish disposal ofbiotin-tethered originals orblocked/ribose strands; physical recovery unassigned.'))
    qc_source = "Cheng et al. (2018), original Protocol Exchange manuscript, step 81 referring to steps 59–60."
    gel_sample = g.product('pcr_gel_sample', '20 ng PCR product for agarose-gel quality control',
                            MaterialKind.QC, state=amplified.state)
    cleanup_input = g.product('pcr_for_cleanup', 'Remaining co-barcoded PCR products for purification',
                              MaterialKind.MOLECULAR, state=amplified.state)
    g.react('pcr_gel_allocation', 'Take a PCR-product aliquot for gel quality control',
            StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (gel_sample, cleanup_input),
            changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope(('pcr_gel_allocation',), qc_source)
    g.mark_terminal(Terminal(gel_sample.id, Disposition.QC, 'Independent analytical gel sample.'))
    amplified=wash(g,'pcr_cleanup',cleanup_input,'Recover the amplified library by bead cleanup before circularization')
    circle_core = regional_circle(amplicon)
    circle = g.product("native_circle", "BGISEQ-500 ssDNA circle, closure unassigned",
                       MaterialKind.MOLECULAR,
                       state=Drawing(tuple(circle_rows(circle_core, "Closed ssDNA; junction unresolved"))),
                       chemical_state=circle_core, inferred=True,
                       source=SOURCE + " (workbook-derived compatibility; exact seam remains open)")
    circle_source = "Wang et al. (2019), Results, stLFR library process, PMC6499310 line 138"
    closure = g.input('circle_ligase', 'Closure catalyst; exact identity unassigned',
                      MaterialKind.CATALYST, source=circle_source, inferred=True)
    g.react('circle', 'Circularize the amplified BGISEQ-500 library fraction',
            StepKind.CIRCULARIZATION, ((amplified, InputRole.TEMPLATE), (closure, InputRole.CATALYST)),
            (circle,), source=circle_source, geometry=CircularizationGeometry.unavailable(
                'The source identifies single-stranded circles before DNB production. '
                'Drmanac 2010 supporting methods §1 describe separate strand selection and circle purification in the predecessor library. '
                'The selected stLFR strand, closure reagents, and occupied ends remain unassigned.'))
    g.declare_reviewed_scope((closure.id,), circle_source)
    priming=g.input('dnb_primers','nativeDNB priming reagents; selectedbranch-compatible species unassigned',MaterialKind.OLIGO)
    dnb_enzyme=g.input('dnb_enzyme','reportedDNB amplification enzyme; identity unassigned',MaterialKind.CATALYST)
    dnb_source = "Wang et al. (2019), Results, stLFR library process; Drmanac et al. (2010), p. 80"
    dnbs = g.product('dnbs', 'Solution-phase DNA nanoballs', MaterialKind.MOLECULAR,
                     state=dnb_reference(amplicon), inferred=True,
                     source=SOURCE + " (candidate complementary repeat; exact native orientation open)")
    g.react('dnb', 'Generate DNA nanoballs by rolling-circle replication', StepKind.EXTENSION,
            ((circle, InputRole.TEMPLATE), (priming, InputRole.STRUCTURAL), (dnb_enzyme, InputRole.CATALYST)),
            (dnbs,), source=dnb_source)
    array = g.input('patterned_array', 'BGISEQ-500 patterned nanoarray', MaterialKind.MOLECULAR, source=dnb_source)
    library = g.product('library', 'DNA nanoballs loaded on the reported patterned nanoarray',
                        MaterialKind.LIBRARY, state=dnbs.state)
    g.react('load_array', 'Load the DNA nanoballs onto the patterned nanoarray', StepKind.BINDING,
            ((dnbs, InputRole.TEMPLATE), (array, InputRole.STRUCTURAL)),
            (library,), source=dnb_source)
    g.declare_reviewed_scope((array.id, 'load_array'), dnb_source)
    g.sequence(library, SequencingPlan(acquired_roles=("Read 1", "Read 2"),
                                       read_uses={"Read 1": "include", "Read 2": "include"},
                                       limitation=SOURCE_LIMITATION))
    g.annotate(DetailView(
        "library", "Compatible PCR-derived contacts on a DNB repeat",
        "The workbook Read 2 primer matches the transferred arm. The co-barcode primer "
        "matches the next 23 bases on the common end; its 5′ continuation is unassigned. "
        "The printed branch-specific Read 1 Gap oligo does not match the direct seam.",
        state=dnb_reference(amplicon, show_contacts=True),
    ))
    g.declare_reviewed_scope(REVIEWED, SOURCE)
    g.declare_reviewed_scope((branch_incubation.id,), SOURCE)
    g.declare_reviewed_scope((
        'udg_magnetic_recovery', 'udg_magnetic_recovery_condition', 'udg_high_salt',
        'udg_high_salt_condition', 'branch_magnetic_recovery', 'branch_magnetic_recovery_condition',
        'branch_high_salt', 'branch_high_salt_condition',
    ), "Original Protocol Exchange, selected branch route steps 71–76")
    g.annotate(SourceDiscrepancy("barcoded_bead", "Published common-adapter variants",
        (SourceClaim("Original Protocol Exchange Supplementary Figure 1",
                     "/52-Bio/AAAAAAAACCCGTAGCCATGTCGTTCTG; 8A linker and a different common-primer region."),
         SourceClaim("Original Supplement_0.xlsx, Common adapter sequences, BeadCommonT/PCR1",
                     "/52-Bio/AAAAAAAAAATGTGAGCCAAGGAGTTG; 10A linker, with matching PCR1 TGTGAGCCAAGGAGTTG.")),
        "The model uses the ordered workbook variant and its matching PCR1.",
        "The workbook supplies explicit oligo order sequences and a self-consistent primer pair; the protocol also allows changing the common-primer sequence for different sequencing technologies.",
        "The figure and workbook do not explain which physical preparations used each variant. This is an unresolved source variant, not a demonstrated author error."))
    g.annotate(SourceDiscrepancy("pcr", "Published branch-route PCR programme",
        (SourceClaim("Wang2019 Methods, 'stLFR with 3′ branched adapter ligation' (JATS line 212) referring to the two-transposon PCR (line 208)",
                     "Refers to the two-transposon PCR with 10 min at 72°C followed by 12 cycles."),
         SourceClaim("Cheng2018 original manuscript step 80 (p. 9), single-transposon 3′ branch route",
                     "Initial denaturation at 95°C for 3 min followed by 10–12 cycles. "
                     "The initial 72°C step appears in the two-transposon step 58.")),
        "The model shows the source PCR1/PCR2 contacts. The PCR programme remains unassigned.",
        "Both are authoritative originals for the selected route; the primers, enzyme scale and annealing/extension cycle agree, while the initial step and cycle count differ.",
        "The sources do not state which programme was used for libraries stLFR-1–3 or whether a 72°C extension before denaturation is needed after 3′ branch ligation."))
    return g.require_publishable()

REVIEWED=('dna','transposome','tn5','tagment','barcoded_bead','bridge','capture','ligase','ligate_barcode','wash_capture_condition','wash_capture','exo1','exo3','digest_adapters','sds','remove_tn5','wash_sds_condition','wash_sds','udg','ape1','digest_capture','wash_udg_condition','wash_udg','ssb','bind_ssb','branch_adapter','branch_ligation','wash_branch_condition','wash_branch','pcr1','pcr2','polymerase','pcr','pcr_cleanup_condition','pcr_cleanup','circle','dnb_primers','dnb_enzyme','dnb','library')
