"""TAmC-Seq: protocol-owned graph of the genomic 5mC capture route with standard Illumina genomic DNA ends."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition,DetailView,SourceClaim,SourceDiscrepancy
from adapter_ligation import AdapterLigationGeometry
from illumina import TRUSEQ_READ1
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,extra_inputs=()):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION))+tuple(extra_inputs),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out




def qc(g,key,x,label):
    keep=g.product(key+'_retained','Sourceproductionremainder; analyticalaliquotamountnotinvented',K.MOLECULAR,state=x.state);test=g.product(key+'_assay','Separateanalyticalaliquotforthe sourceassay',K.QC)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(keep,test));g.mark_terminal(Terminal(test.id,Disposition.QC,'Analyticalmaterialdoesnotbecomethepreparativesequencingtemplate.'));return keep

def genomic_parts(cytosine):
    return [Segment('Unresolved genomic flank', 'N'*14, placeholder=True),
            Segment(cytosine, 'C', inferred=True),
            Segment('Unresolved reciprocal genomic flank', 'N'*15, placeholder=True)]


def chip_library_fragment(*, tailed=False, label='Selected genomic duplex',
                          cytosine='5mC-derived cytosine with thiol-linker remnant'):
    sc = Scene()
    top = genomic_parts(cytosine)
    bottom = complement_segments(top)
    if tailed:
        top.append(Segment('top 3′ dA', 'A'))
        bottom.append(Segment('bottom 3′ dA', 'A'))
    sc.strand('fragment', top, label=label)
    sc.anneal('complement', bottom, to='fragment',
              pair=("Unresolved genomic flank'", 'Unresolved genomic flank'))
    if tailed:
        sc.overhang('fragment', 'top 3′ dA', polarity='3-prime')
        sc.overhang('complement', 'bottom 3′ dA', polarity='3-prime')
    return sc

LEGACY_ADAPTER_SOURCE = (
    "Illumina Preparing Samples for ChIP Sequencing of DNA, 11257047 Rev. A, adenylation and ligation sections; "
    "Illumina Oligonucleotide Sequences for Genomic DNA, document 1000000002694 v22."
)


LEGACY_ADAPTER_PARTNER = 'GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG'
LEGACY_PCR_FORWARD = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
LEGACY_PCR_REVERSE = 'CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT'


def legacy_adapter_contact():
    # The vendor's legacy listing shares this strand with the canonical Read 1 arm.
    stem = TRUSEQ_READ1[-13:-1]
    adapter = Scene()
    adapter.strand("reference oligo", [
        Segment("Read 1 arm", TRUSEQ_READ1[:-13], inferred=True),
        Segment("paired stem", stem, inferred=True),
        Segment("3′ dT", TRUSEQ_READ1[-1], inferred=True),
    ], label="INFERRED legacy Genomic DNA adapter strand")
    adapter.anneal("reference stem partner", [
        Segment("stem partner", LEGACY_ADAPTER_PARTNER[:len(stem)], inferred=True),
        Segment("partner flap", LEGACY_ADAPTER_PARTNER[len(stem):], inferred=True),
    ], to="reference oligo", pair=("stem partner", "paired stem"),
        label="Phosphorylated partner in the legacy reference",
        unpaired=("partner flap",), mod5="p")
    adapter.ligation_end("reference oligo", "3′ dT", kind="cohesive",
                         polarity="3-prime", owner="adapter", text="3′ dT")
    return adapter


def legacy_pcr(graph, template):
    forward, reverse = (
        graph.input(key, name, K.OLIGO,
                    state=Construct([Segment(name, sequence, inferred=True)], name=name),
                    inferred=True, source=LEGACY_ADAPTER_SOURCE)
        for key, name, sequence in (
            ('pcr_f', 'Legacy PCR Primer 1.1 reference', LEGACY_PCR_FORWARD),
            ('pcr_r', 'Legacy PCR Primer 2.1 reference', LEGACY_PCR_REVERSE),
        )
    )
    polymerase = graph.input('pcr_enzyme', 'Source historical Illumina library PCR polymerase',
                             K.CATALYST)
    ligated_strand = Construct(template.state.strands['selected ligation strand'].segs,
                               name='INFERRED — adapter-ligated captured strand')
    geometry = PCRGeometry.exact(
        ligated_strand, PCRPrimer('Genomic DNA PCR Primer 1.1', LEGACY_PCR_FORWARD,
                                  len(TRUSEQ_READ1), inferred=True),
        PCRPrimer('Genomic DNA PCR Primer 2.1', LEGACY_PCR_REVERSE, len(LEGACY_PCR_REVERSE),
                  inferred=True),
        statement='INFERRED — the study names the Illumina Genomic DNA adapter mix and the '
                  'standard Illumina ChIP-Seq protocol. Primer 1.1 pairs with the 33-base Read 1 '
                  'arm; the whole of Primer 2.1 pairs with the phosphorylated adapter strand and '
                  'the adjacent dA (Illumina document 1000000002694 v22).')
    contact = StrandPCRGeometry(
        template.state, (PCRStrandContact('selected ligation strand', reverse.id,
                                          reverse.state, len(reverse.state)),),
        'Primer 2.1 pairs to the right adapter and the adjacent dA.',
    )
    binding, = contact.bindings()
    second = PrimerExtension(binding.product('Conditional Primer 2.1 daughter'),
                             forward.state, len(TRUSEQ_READ1),
                             'A complete 3′ contact for Primer 1.1 appears on the daughter.')
    copied = [replace(part, name='Copied genomic cytosine', inferred=True)
              if 'thiol-linker' in part.name else replace(part, inferred=True)
              for part in second.product().segments]
    product = Scene.duplex(copied, label='INFERRED — legacy adapter-bearing PCR product')
    product.note('top', 'The copied DNA carries ordinary C at the selected genomic position.')
    output = graph.product('pcr_product', 'Amplified DNA and unresolved reaction companions',
                           K.MOLECULAR, state=product, inferred=True)
    cycles = graph.input('pcr_cycles', '18 PCR cycles', K.CONDITION, source=SOURCE)
    graph.react('pcr', 'Amplify the gel-selected library', S.PCR,
                ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST), (cycles, R.CONDITION)), (output,), geometry=geometry)
    graph.annotate(DetailView('pcr', 'INFERRED — Primer 1.1 contact on the Primer 2.1 daughter',
                              second.statement, state=second.rows()))
    return output


SOURCE='AssociatedPMC3679896 Methods136–156/Fig1 andpublishedSI MOESM327S14lines481–493; DOI10.1038/ncomms2527. SourcegenomicTAmCcaptureandHiScanSE51route.'
@dataclass(frozen=True)
class SelectedLabelMap:
    dna:str
    marks:tuple
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or len(dict(self.marks))!=len(self.marks) or any(type(i)is not int or not 0<=i<len(self.dna) or self.dna[i]!='C' or m not in {'5mC','5hmC','5gmC','N3-5gmC','SSbiotin-label','thiol-remnant'} for i,m in self.marks):raise ValueError('explicitselectedcytosinesandcovalentclassesrequired')
    def block_existing_hmc(self):return replace(self,marks=tuple((i,'5gmC' if m=='5hmC' else m) for i,m in self.marks))
    def oxidize_and_trap_selected(self):
        if any(m=='5hmC' for _,m in self.marks):raise ValueError('selectedoriginal5hmCmustbeblockedbefore5mCselectivelabeling')
        return replace(self,marks=tuple((i,'N3-5gmC' if m=='5mC' else m) for i,m in self.marks))
    def click_selected(self):return replace(self,marks=tuple((i,'SSbiotin-label' if m=='N3-5gmC' else m) for i,m in self.marks))
    def reduce_selected(self):
        if not any(m=='SSbiotin-label' for _,m in self.marks):raise ValueError('disulfidebiotinsubstraterequired')
        return replace(self,marks=tuple((i,'thiol-remnant' if m=='SSbiotin-label' else m) for i,m in self.marks))

def model_duplex(short, long):
    """The separately published Figure 2a validation duplex, in source orientation."""
    short_mark = short.marks[0][1]
    long_mark = long.marks[0][1]
    sc = Scene()
    sc.strand('short', [
        Segment('short left',short.dna[:5]),
        Segment('short modified C','C',note=short_mark),
        Segment('short right',short.dna[6:]),
    ],label='Figure 2a validation 12mer')
    sc.anneal('long', [
        Segment('long 5′ extension',long.dna[:2]),
        Segment('long paired 5′ interval',long.dna[2:7]),
        Segment('long modified C','C',note=long_mark),
        Segment('long paired 3′ interval',long.dna[8:-2]),
        Segment('long 3′ extension',long.dna[-2:]),
    ], to='short',pair=('long modified C','short right'),
       label='Figure 2a validation 16mer')
    sc.mark('short','short modified C',short_mark)
    sc.mark('long','long modified C',long_mark)
    return sc


def protocol_graph():
    g=ProtocolGraph('TAmC-Seq',authority=SOURCE,representation='published_instance')
    native = chip_library_fragment(label='Selected sonicated mouse ESC DNA',
                                   cytosine='Representative original 5mC')
    x=g.input('genomic','SourcesonicatedmESCgenomicDNA; original5mC/5hmCsitesandoccupancyunassigned',K.MOLECULAR,primary=True,state=native)
    gt=g.input('block_gt','Actual source betaGT40pmol preblock contribution',K.CATALYST)
    glucose=g.input('block_glucose','Actual source ordinaryUDPglucose300uM preblock contribution',K.MOLECULAR)
    x=op(g,'block',x,'Source3µgDNA/betaGT40pmol/UDPglucose300µM37°C1h',S.CHEMICAL_CONVERSION,reagent='SourceHEPES/MgCl2 and37C1h preblock programme',product='Selectedpreexisting5hmC→ordinaryglucosyl5hmC, original5mC/otherDNA/reagentmaterialretained',state=native,extra_inputs=((gt,R.CATALYST),(glucose,R.STRUCTURAL)))
    x=cleanup(g,'block_clean',x,'SourceQiagenDNApurification')
    used=g.product('trap_input','Source2µgtreatedDNAallocatedforcoupledtrap',K.MOLECULAR,state=x.state);rest=g.product('protected_remainder','Unallocatedprotectedpreparation; exactmassafterpurification/recoveryunassigned',K.MOLECULAR);g.react('allocate','Source2µgprotectedDNAreactioninput',S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Notassumedexactly1µg: recoveryisnot100%guaranteed.'))
    tet=g.input('trap_tet','Actual source mTet1 160pmol contribution to coupled reaction',K.CATALYST)
    gttrap=g.input('trap_gt','Actual source betaGT80pmol contribution to same coupled reaction',K.CATALYST)
    sugar=g.input('trap_sugar','Actual source UDP6N3glucose150uM contribution',K.MOLECULAR)
    trapped = chip_library_fragment(label='Selected azidoglucosylated genomic duplex',
                                    cytosine='5mC-derived azidoglucosylated cytosine')
    x=op(g,'oxidize_trap',used,'Source160pmolmTet1/80pmolbetaGT/150µMUDP6N3glucose37°C1h',S.CHEMICAL_CONVERSION,reagent='SourceHEPES/FeII/ascorbate/alphaKG/MgCl2/DTT mixture',product='Selectedoriginal5mC→new5hmCsimultaneouslytrappedasN3-5gmC; preexisting5gmC/otherDNA/offproductsandenzymereagentsremain. NosequentialTET-onlybranchsubstitution',state=trapped,extra_inputs=((tet,R.CATALYST),(gttrap,R.CATALYST),(sugar,R.STRUCTURAL)))
    short = SelectedLabelMap('GCGCACGCAGGC',((5,'5hmC'),))
    long = SelectedLabelMap('ATGCCTGCGTGCGCTA',((7,'5mC'),))
    blocked = short.block_existing_hmc()
    g.annotate(SourceDiscrepancy(
        'block','Modified-strand assignments in the Figure 2a validation duplex',(
            SourceClaim('Results, model dsDNA paragraph','The 12mer bears 5mC and the 16mer bears 5hmC.'),
            SourceClaim('Figure 2a, top panel','The 12mer bears 5hmC and the 16mer bears 5mC.'),
        ),'The example follows the Figure 2a strand orders and assignments.',
        'Figure 2a also tracks ordinary glucosylation on the 12mer and azidoglucosylation on the 16mer.',
        'The source does not reconcile the Results assignments with the figure. The validation duplex does not identify a genomic site.',
    ))
    g.annotate(DetailView('block','Figure 2a validation duplex after ordinary glucosylation',
        'The source short strand carries 5gmC, and the long strand still carries 5mC.',
        state=model_duplex(blocked,long)))
    g.annotate(DetailView('oxidize_trap','Figure 2a validation duplex after coupled oxidation and trapping',
        'The short strand still carries 5gmC, and the long strand carries N3-5gmC.',
        state=model_duplex(blocked,long.oxidize_and_trap_selected())))
    x=cleanup(g,'trap_clean',x,'SourceDNApurificationbeforeclick')
    linker=g.input('click_linker','Actual source DBCOdisulfidebiotin150uM contribution in40ul click reaction',K.MOLECULAR)
    tagged = chip_library_fragment(label='Selected DNA bearing cleavable biotin',
                                   cytosine='5mC-derived cytosine with disulfide-linked biotin')
    x=op(g,'click',x,'Source150µMdisulfideDBCO-biotin37°C2h40µl',S.CHEMICAL_CONVERSION,reagent='Source37C2h click programme',product='SelectedSSbiotinN3-5gmCDNAplusunreactedDNA/freeprobeandreagents',state=tagged,extra_inputs=((linker,R.STRUCTURAL),))
    x=cleanup(g,'click_clean',x,'SourceQiagennucleotideremovalkit/H2O50µl')
    beads=g.input('beads','SourceMyOneStreptavidinC1captureperhistoricalmanual',K.SELECTION);bound=g.product('bound','SourcebeadDNAcomplexpluspossiblenonspecificmaterial',K.MOLECULAR,state=x.state);other=g.product('flowthrough','Actualcapture/washfraction; exactcomposition/fateunreviewed',K.MOLECULAR);g.react('capture','SourcebiotinDNApulldown',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Captureseparationestablished; completewash/recoveryinventoryunreviewed.'))
    dtt=g.input('dtt_reductant','Actual local source DTT100mM contribution in50ul release solution',K.MOLECULAR)
    capture_guide = ('Invitrogen Dynabeads MyOne Streptavidin C1 Rev. 007 (2010), '
                     '§2.2.1, historical revision comparator')
    wash_buffer = g.input('capture_wash_buffer', 'Binding and wash buffer from the C1 guide',
                          K.CONDITION, source=capture_guide, inferred=True)
    washed = g.product('washed_capture', 'Magnet-retained beads with captured DNA',
                       K.MOLECULAR, state=bound.state, inferred=True)
    wash_liquid = g.product('capture_wash_liquid', 'Separated wash liquid', K.WASTE,
                            inferred=True)
    g.react('wash_capture', 'INFERRED — wash the retained C1 bead fraction',
            S.CLEANUP, ((bound, R.TEMPLATE), (wash_buffer, R.CONDITION)),
            (washed, wash_liquid), changes_molecule=False, source=capture_guide)
    g.discard(wash_liquid, 'Separated wash in the historical capture-guide interpretation.')
    g.declare_reviewed_scope((wash_buffer.id, 'wash_capture', washed.id), capture_guide)
    released_view = chip_library_fragment(label='Released duplex retaining the thiol-linker remnant')
    x=op(g,'dtt',washed,'Source100mMDTT50µlRT2h',S.CHEMICAL_CONVERSION,reagent='Source roomtemperature2h release programme',product='SelectedreleasedDNAwithcovalentthiollinkerremnantplusbead/biotinDTTproducts; noprematurephysicaldiscard',state=released_view,extra_inputs=((dtt,R.STRUCTURAL),))
    cond=g.input('separate','Sourcesupernatantcollectionafterbeadrelease; exactseparatorunreviewed',K.CONDITION);released=g.product('released','SourcecollectedDNAsupernatant; original5mC-derivedtagremnantretained',K.MOLECULAR,state=x.state);beadrest=g.product('retained_beads','Physicallyseparatedbeads/linkerproducts; retainedDNAfractionunquantified',K.MOLECULAR);g.react('collect','SourcecollectreleasedDNAsupernatant',S.CLEANUP,((x,R.TEMPLATE),(cond,R.CONDITION)),(released,beadrest));g.mark_terminal(Terminal(beadrest.id,Disposition.UNRESOLVED,'Actualsupernatantseparation; nofurtherbeadfateassigned.'));x=released
    x=cleanup(g,'desalt',x,'SourceMicroBioSpin6DTTremoval')
    x=cleanup(g,'minelute',x,'SourceQiagenMinElutePCRpurification/EB')
    selected=g.product('library_input','Source selected25ng enrichedDNA contribution',K.MOLECULAR,state=x.state)
    remainder=g.product('library_input_remainder','Untransferred capturedDNA stock; amount unassigned',K.MOLECULAR)
    g.react('library_allocate','Allocate actual25ng to library, not whole captured stock',S.SPLIT,((x,R.TEMPLATE),),(selected,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Untransferred captured stock; recovery not normalized.'));x=selected
    x=op(g,'library_endrepair',x,'Source25ngenrichedDNAhistoricalIlluminagenomicChIPlibraryendprep',S.END_REPAIR,reagent='SourcehistoricalIlluminaendprepenzymesunreviewed',catalyst=True,
         state=chip_library_fragment(label='Representative repaired duplex'))
    x=op(g,'atail',x,'Sourceadenylation',S.TAILING,reagent='SourcehistoricalIlluminaadenylationenzymesunreviewed',catalyst=True,
         state=chip_library_fragment(tailed=True,label='Selected dA-tailed genomic duplex'))
    adapter_state = legacy_adapter_contact()
    end_reference = AdapterLigationGeometry.known(
        "cohesive", adapter_state, x.state,
        statement="The defining article names the Illumina Genomic DNA adapter mix. "
                  "The vendor's legacy listing supplies the strand and local partner interval. "
                  "The historical study stock assignment and native seals remain inferred.",
    )
    adapter = g.input('adapter', 'Legacy Illumina Genomic DNA adapter reference', K.ADAPTER,
                      state=adapter_state, inferred=True, source=LEGACY_ADAPTER_SOURCE)
    ligase = g.input('ligase','Source historical Illumina ligase',K.CATALYST)
    fixed_arm = Segment('Legacy Read 1 adapter arm', ''.join(
        part.top for part in adapter_state.strands['reference oligo'].segs), inferred=True)
    ligated_view = Scene()
    ligated_view.strand('selected ligation strand', [fixed_arm, *genomic_parts(
        '5mC-derived cytosine with thiol-linker remnant'), Segment('Genomic right 3′ dA', 'A', inferred=True),
        Segment('Legacy opposite adapter', LEGACY_ADAPTER_PARTNER, inferred=True)],
        label='INFERRED — one adapter-bearing strand of the captured fragment')
    ligated_view.note('selected ligation strand', 'The legacy reference supplies both arms. '
                     'The exact native junctions and reciprocal strand remain open.')
    ligated = g.product('ligated','Adapter-ligated enriched DNA with remaining ligation components',
                       K.MOLECULAR,state=ligated_view,inferred=True)
    g.react('ligate','INFERRED — ligate the legacy genomic adapter to the adenylated DNA',S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
            geometry=end_reference)
    x=cleanup(g,'size',ligated,'Select ~200–350 bp adapter-ligated DNA on a 2% agarose gel')
    gel_source = 'Associated PMC3679896 Methods, TAmC-Seq library generation, line 152'
    recovered = g.product('gel_recovered', 'DNA recovered from the selected gel interval',
                          K.MOLECULAR, state=x.state, source=gel_source)
    g.react('recover_selected_dna', 'Recover gel-selected DNA for PCR', S.GENERIC,
            ((x, R.TEMPLATE),), (recovered,), changes_molecule=False, source=gel_source)
    x = recovered
    x=legacy_pcr(g, x)
    x=qc(g,'bioanalyzer',x,'SourceBioanalyzerDNA1000quality/quantificationaliquot')
    load=g.product('load_selected','Selected production library contribution for actual loading; volume unassigned',K.MOLECULAR,state=x.state)
    rest=g.product('load_remainder','Untransferred production stock; volume unassigned',K.MOLECULAR)
    g.react('load_allocate','Select loading contribution after actualanalyticalQC',S.SPLIT,((x,R.TEMPLATE),),(load,rest),changes_molecule=False)
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred production stock; no whole-stock loading assumption.'))
    phix=g.input('phix_spike','Actual source1percent PhiX loadingcontrol library contribution; full control polymer and stock preparation unreviewed',K.LIBRARY)
    pooled=g.product('loading_pool','Actual genomic library/PhiX loading mixture; no covalent fusion or genomic barcode assignment',K.MOLECULAR,state=load.state)
    g.react('phix_pool','Actual1percentPhiX spike in samplelane; dedicatedPhiX lane remains a distinct source control outside selected lane',S.POOL,((load,R.TEMPLATE),(phix,R.TEMPLATE)),(pooled,))
    run_source = 'Song et al., published TAmC-Seq library sequencing and read processing'
    cluster_kit = g.input('cluster_kit', 'Illumina TruSeq cluster kit v2-cBot-HS',
                          K.CONDITION, source=run_source)
    clustered = g.product('clustered_library', 'Flow cell with separate genomic and PhiX clusters',
                          K.LIBRARY, state=pooled.state, inferred=True)
    g.react('cluster', 'Generate clusters from the sample-lane loading mixture', S.GENERIC,
            ((pooled,R.TEMPLATE), (cluster_kit,R.CONDITION)), (clustered,),
            changes_molecule=False,
            reason='Standard Illumina cluster generation with the study-named kit; the drawing '
                   'tracks the library molecule that seeds each genomic cluster.',
            source=run_source)
    g.declare_reviewed_scope((cluster_kit.id, 'cluster'), run_source)
    instrument = g.input('hiscan', 'Illumina HiScan with TruSeq SBS kit v3-HS',
                         K.CONDITION, source=run_source)
    submitted = g.product('hiscan_library', 'Sample flow cell submitted to the HiScan',
                          K.LIBRARY, state=clustered.state)
    g.react('submit_hiscan', 'Submit the sample flow cell for sequence acquisition',
            S.GENERIC, ((clustered, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_hiscan', submitted.id), run_source)
    library = Construct(g.materials['pcr_product'].state.strands['top'].segs,
                        name='INFERRED — TAmC-Seq library with Illumina Genomic DNA ends')
    g.sequence(submitted, SequencingPlan(
        library=library, primers=(sp.custom(
            'Read 1', 'Genomic DNA Sequencing Primer', TRUSEQ_READ1, LEGACY_ADAPTER_SOURCE,
            'Standard Illumina genomic DNA chemistry named by the study.'),),
        acquired_roles=('Read 1',), read_lengths={'Read 1': 51},
        read_uses={'Read 1': 'include'},
        limitation='The published Methods specify single-end HiScan acquisition with TruSeq '
                   'cluster kit v2-cBot-HS and SBS kit v3-HS. The three capture libraries and '
                   'unenriched input remain independent. The analysis retains unique nonduplicate '
                   'matches to mm9 and computationally extends the 51-base tags to 200 bases for '
                   'bin counts. Adapter, PCR and sequencing primers are the standard Illumina '
                   'Genomic DNA orders (inferred).'))
    g.declare_reviewed_scope((
        'genomic', 'block', 'block_gt', 'block_glucose', 'block_stock', 'block_clean',
        'block_clean_condition', 'allocate', 'oxidize_trap', 'oxidize_trap_stock',
        'trap_tet', 'trap_gt', 'trap_sugar', 'trap_clean', 'trap_clean_condition',
        'click', 'click_linker', 'click_stock', 'click_clean', 'click_clean_condition',
        'beads', 'capture', 'dtt', 'dtt_reductant', 'dtt_stock', 'separate', 'collect',
        'desalt', 'desalt_condition', 'minelute', 'minelute_condition',
    ), 'Associated PMC3679896 Methods, TAmC-Seq genomic labeling and release. '
       'The kit-specific bead binding and wash geometry remains open.')
    g.declare_reviewed_scope((
        'library_allocate', 'library_endrepair', 'atail', 'ligate', 'size',
        'size_condition', 'recover_selected_dna', 'pcr', 'pcr_cycles', 'bioanalyzer',
    ), 'Associated PMC3679896 Methods, TAmC-Seq library generation, line 152. '
       'Exact historical kit stocks and occupied positions remain open.')
    g.declare_reviewed_scope(('library_endrepair_stock', 'atail_stock', 'ligase',
                              'pcr_enzyme', 'pcr_f', 'pcr_r'),
                             'Illumina ChIP Sample Preparation Guide 11257047, end repair, '
                             'adenylation, adapter ligation and PCR sections. These are '
                             'reference reagent roles for the study-named workflow. '
                             'The obsolete Genomic DNA oligo listing supplies the conditional primer orders.')
    g.declare_reviewed_scope(('adapter',),
                             'Source names Illumina Genomic DNA adapter mix. Illumina '
                             'Genomic DNA oligo listing supplies the conditional strand reference.')
    g.declare_reviewed_scope(('load_allocate', 'phix_spike', 'phix_pool'),
                             'Associated PMC3679896 Methods, acquisition and PhiX controls, line 156.')
    g.add_source_item(SourceItem(
        'pending', 'Study-specific C1 revision and Illumina library contacts',
        'The C1 guide comparator informs binding and washing. The defining Methods specify '
        'DTT release by linker cleavage. The applied C1 guide revision, wash parameters, '
        'native Illumina junctions and occupied primer sites remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'hiscan_library',
        'Reviewed 2026-12-20: Methods line 152 and SI S14 name the Illumina Genomic DNA adapter '
        'oligo mix, the standard Illumina ChIP-Seq protocol and Dynabeads MyOne Streptavidin C1 '
        'immobilization per the manufacturer. Under the 2026-12-20 standard-vendor rule the '
        'Illumina Genomic DNA adapter, PCR Primers 1.1/2.1 and sequencing primer are drawn '
        'inferred from document 1000000002694 v22 and the C1 bind/wash from the Rev. 007 guide '
        'without an exact revision. Delegated reference 26 (hMe-Seal, Song et al. 2011) was '
        'checked through its own review: it uses monomeric avidin, so the explicit TAmC C1 and '
        'DTT steps govern.'))
    return g

PAGE_FILE = 'tamc-seq.html'


def render_page():
    from chemdraw import protocol_graph_panels
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    title = 'TAmC-Seq genomic library preparation'
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return assemble_page(graph, (
        head(title), f'<main class="wrap"{complete}><h1>{title}</h1>',
        '<p><a href="01_tamc_seq.html">Research notes</a></p>',
        info('TAmC-Seq (Zhang et al. 2013) maps mouse ESC genomic regions that originally carried '
             '5mC. Pre-existing 5hmC is first blocked with ordinary glucose. mTet1 then oxidizes '
             '5mC while β-GT traps each new 5hmC with an azido-glucose, which is clicked to a '
             'disulfide biotin. Streptavidin C1 beads capture the tagged fragments and DTT '
             'releases them. The full labelling and capture route is in the closed workflow.'),
        info('INFERRED — the study names the Illumina Genomic DNA adapter mix and the standard '
             'ChIP-Seq protocol. Adapter, PCR primer and sequencing primer sequences are the '
             'standard Illumina Genomic DNA orders (document 1000000002694 v22).'),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the captured 5mC-bearing fragment to the library</h2>',
        protocol_graph_panels(graph, private_preview=not graph.publishable,
                              first_view=(('hiscan_library', 'atail_product'),),
                              collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            'hiscan_library',
            note='INFERRED — captured-fraction library with standard Illumina Genomic DNA ends. '
                 'Read 1 starts in the genomic insert next to the Read 1 adapter arm.',
            caption='INFERRED — TAmC-Seq library and Genomic DNA sequencing primer',
            reads=(SourceRead('Read 1', 51,
                              'Genomic tag from the 5mC-enriched fraction; unique nonduplicate '
                              'mm9 matches are extended to 200 bases and counted in bins against '
                              'the independent input library.', 'include'),)),
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();original=SelectedLabelMap('ACCGC',((1,'5mC'),(2,'5hmC')));blocked=original.block_existing_hmc();tag=blocked.oxidize_and_trap_selected().click_selected();released=tag.reduce_selected()
    c('preexisting5hmCstaysordinaryglucoseblocked',dict(tag.marks)[2],'5gmC')
    c('affinitytagreportsoriginal5mCclass',dict(tag.marks)[1],'SSbiotin-label')
    c('labelingdoesnotchangecytosinenucleotideinventory',released.dna,original.dna)
    c('DTTretainsoriginal5mC-derivedthiolremnant',dict(released.marks)[1],'thiol-remnant')
    try:original.oxidize_and_trap_selected();bad=False
    except ValueError:bad=True
    c('preexistinghmcnotassumedselectivelyexcludedwithoutblock',bad,True)
    g=protocol_graph();c('physicalsupernatantcollectionfollowsDTT',g.steps['collect'].inputs[0].material,'dtt_product')
    c('analyticalBioanalyzermaterialnotsequenced',g.steps['load_allocate'].inputs[0].material,'bioanalyzer_retained')
    c('Library receives actual selected capturedDNA mass',g.steps['library_endrepair'].inputs[0].material,'library_input')
    c('Coupled trap includes both source enzyme contributions',tuple(i.material for i in g.steps['oxidize_trap'].inputs[2:4]),('trap_tet','trap_gt'))
    c('Source PhiX is a physical loading control, not a covalent genomic extension',g.steps['phix_pool'].kind,S.POOL)
    c('Reviewed standard Illumina and C1 chemistry covers the source hold','pending' in g.source_coverage,True)
    c('Graph is publishable after the review', g.publication_problems(), [])
    selected = g.materials['library_input'].state.strands['fragment'].segs
    c('Library input retains the original thiol-linker marker',
      [part.top for part in selected if 'thiol-linker' in part.name], ['C'])
    amp = g.materials['pcr_product'].state.strands['top'].segs
    mate = g.materials['hiscan_library'].state.strands['top'].segs
    c('Selected cluster interval preserves the amplicon sequence and conditional adapter arm',
      (tuple(mate) == tuple(amp), [part.top for part in amp if part.name == 'Copied genomic cytosine'],
       [part.name for part in amp if 'thiol-linker' in part.name]),
      (True, ['C'], []))
    vendor = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'illumina_OligoSeqsgDNA.htm.txt',
                    'Illumina Genomic DNA oligos, document 1000000002694 v22')
    if have(c, vendor):
        listed = vendor.path.read_text().split('5′ P-', 1)[1]
        phosphorylated = listed.splitlines()[0].strip()
        adapter_strand = listed.split('5′ ', 1)[1].splitlines()[0].strip()
        state = g.materials['adapter'].state
        c('Legacy reference strand matches the listed adapter',
          ''.join(part.top for part in state.strands['reference oligo'].segs), adapter_strand)
        partner = ''.join(part.top for part in state.strands['reference stem partner'].segs)
        c('Full reference partner matches the vendor phosphorylated order', partner, phosphorylated)
        c('Both conditional PCR primer orders occur in the legacy genomic DNA listing',
          all(order in listed for order in (LEGACY_PCR_FORWARD, LEGACY_PCR_REVERSE)), True)
    c.report()
if __name__=='__main__':selftest()
