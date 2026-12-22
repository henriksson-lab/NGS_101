"""Original GBS: unphosphorylated adapters and nicked precursor cohorts."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Scene, Segment, Construct, complement_segments, duplex_rows, revcomp, feature, MolecularState, panel, Workflow, workflow_from_protocol_graph, workflow_panel
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, Terminal, Disposition
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_views import render_annotations, SequencingReadout, SourceRead
from page import head, info
PAGE_FILE = 'gbs.html'
SOURCE = 'Elshire et al.2011 DOI10.1371/journal.pone.0019379;published PMC3087801 Methods83/96–109 and Discussion195–203;published TextS1/TableS1.'
PE1_REFERENCE = sp.custom(
    'Read 1', 'Historical PE1 sequencing primer', il.TRUSEQ_READ1,
    'Elshire et al. Fig. 1b and Discussion, PE1; Illumina Adapter Sequences, obsolete Paired End DNA oligos',
    min_anneal=len(il.TRUSEQ_READ1),
)
BARCODE = 'CTCC'  # Published TableS1 first member;no experimental sample/well assignment.
COMMON = 'C' + il.PE_READ2_ARM
FWD = il.NEBNEXT_UNIVERSAL_PRIMER
REV = il.P7 + 'CGGT' + COMMON
INDEX = feature('gbs.sample', 'sample_index', 'fixed', note='Published TableS1 CTCC selected as a component example;no study well assignment.')
_BARCODE_SOURCE_EQUATION = 'Published main83 defines canonical Read1 body+barcode and CWG+reverse-complement barcode+reverse-complement body;TableS1 explicitly contains selected CTCC member. Full assembled example is an equation across originals,not a contiguous source oligo;generic strict matcher does not instantiate lowercase xxxx/yyyy. Canonical body/complement,4nt selected code and5primeOH remain explicit. Local original-dependent checks and independent whole-component/equation review completed;no synthetic source twin or absence claim.'
SOURCE_OLIGO_EXCEPTIONS = {'barcode_top': _BARCODE_SOURCE_EQUATION, 'barcode_bottom': _BARCODE_SOURCE_EQUATION, 'common_top': 'Published main83 prints CWG+the complete fixed common-adapter body. The drawn CAG strand is one explicitly labelled member of source W=A/T,not a literal fully resolved source string or unique study molecule. Strict sourceguard correctly does not infer that resolution;component equation/allowed member independently checked against the originals. Common bottom and both PCRprimers remain directly checked;no inferred ratio,synthetic source text or absence claim.'}

@dataclass(frozen=True)
class NickedFragment:
    """Source-selected ligation class,not a prediction of all molecules or yield."""
    ends: tuple[str,str]
    def __post_init__(self):
        if len(self.ends)!=2 or any(x not in {'barcode','common'} for x in self.ends):
            raise ValueError('Two source adapter identities must be explicit')
    @property
    def unsealed_adapter_5oh_junctions(self):return tuple(range(2))
    def selected_copy(self):return CopiedFragment(self.ends,self)

@dataclass(frozen=True)
class CopiedFragment:
    """Selected new continuous PCR descendant;original nicked template persists."""
    ends: tuple[str,str]
    parent: NickedFragment
    def __post_init__(self):
        if self.ends!=self.parent.ends:raise ValueError('Copying cannot replace source adapter identities')
    @property
    def source_readout_class(self):
        return 'heterotypic source sequencing class' if self.ends[0]!=self.ends[1] else 'homotypic source limited-readout class'

def cohort_classes():
    return tuple(NickedFragment(x) for x in (('barcode','common'),('common','barcode'),('barcode','barcode'),('common','common')))

def barcode_adapter(overhang='CAG'):
    if overhang not in {'CAG','CTG'}:raise ValueError('Choose an explicit member of source CWG mixture')
    sc=Scene();sc.strand('top',[Segment('source Read1 body',il.TRUSEQ_READ1),Segment('source TableS1 sample index',BARCODE,feature=INDEX)],mod5='OH',label='Barcode adapter;unmodified5primeOH')
    sc.anneal('bottom',[Segment('ApeKI5prime cohesive end',overhang),Segment('source barcode complement',revcomp(BARCODE),feature=INDEX),Segment('Read1 complementary body',revcomp(il.TRUSEQ_READ1))],to='top',pair=('Read1 complementary body','source Read1 body'),mod5='OH',label='Unmodified bottom;selected '+overhang+' member of source CWG mixture')
    sc.ligation_end('bottom','ApeKI5prime cohesive end',kind='cohesive',polarity='5-prime',owner='adapter');return sc

def common_adapter(overhang='CAG'):
    if overhang not in {'CAG','CTG'}:raise ValueError('Choose an explicit member of source CWG mixture')
    sc=Scene();sc.strand('top',[Segment('ApeKI5prime cohesive end',overhang),Segment('common adapter complementary body',revcomp(COMMON))],mod5='OH',label='Common adapter;unmodified5primeOH')
    sc.anneal('bottom',[Segment('source common adapter body',COMMON)],to='top',pair=('source common adapter body','common adapter complementary body'),mod5='OH',label='Unmodified complementary strand')
    sc.ligation_end('top','ApeKI5prime cohesive end',kind='cohesive',polarity='5-prime',owner='adapter');return sc

def nicked_adapter_junction(adapter_kind, overhang='CAG'):
    """One local ligated junction for a selected source adapter member."""
    adapter_factories = {'barcode': barcode_adapter, 'common': common_adapter}
    stock = adapter_factories[adapter_kind](overhang)
    continuous_name, nicked_name = ('top', 'bottom') if adapter_kind == 'barcode' else ('bottom', 'top')
    continuous = stock.strands[continuous_name]
    nicked = stock.strands[nicked_name]
    core = Segment("genomic interior", "X" * 24, placeholder=True)
    overhang = nicked.segs[0]
    cohesive = Segment("genomic cohesive end", revcomp(overhang.top), inferred=True)
    boundary = Segment("adjacent ApeKI site base", "C", inferred=True)

    scene = Scene()
    scene.strand("continuous", [*continuous.segs, cohesive, boundary, core],
                 label=adapter_kind.capitalize() + " strand ligated to genomic 5′ P", mod5="OH")
    scene.anneal("adapter", nicked.segs, to="continuous",
                 pair=(overhang.name, cohesive.name), label="Unsealed adapter 5′ OH", mod5="OH")
    scene.anneal("genomic", [core, Segment("genomic 3′ terminal base", revcomp(boundary.top), inferred=True)],
                 to="continuous", pair=(core.name, core.name), label="Separate genomic strand", mod3="OH")
    scene.junction("continuous", continuous.segs[-1].name, cohesive.name, "Sealed junction")
    scene.note("adapter", "The adjacent genomic 3′ OH and adapter 5′ OH remain unsealed.")
    return scene


def heterotypic_copy_geometry(forward, reverse, *, barcode_overhang='CAG'):
    """Regional evidence on a selected continuous copy after initial end filling."""
    barcode_end = nicked_adapter_junction('barcode', barcode_overhang).strands['continuous'].segs[:-1]
    common_end = nicked_adapter_junction('common').strands['continuous'].segs[:-1]
    template = Construct([
        *barcode_end,
        role('ApeKI fragment with unresolved genomic interior', inferred=True),
        *complement_segments(list(common_end)),
    ], name='Conditional filled heterotypic GBS duplex')
    return PCRGeometry.exact(
        template, PCRPrimer('Published PCRA', forward.top(), len(il.TRUSEQ_READ1)),
        PCRPrimer('Published PCRB', reverse.top(), len(COMMON)),
        statement='Both printed 3′ primer arms bind inward on the selected continuous copy. '
        'This local pairing view leaves the genomic boundaries and distribution of '
        'copied and original templates unresolved.')



def ordering(parts):
    sc=Scene();sc.strand('oligo',parts,mod5='OH',label='Source unmodified ordering oligo');return sc

def protocol_graph():
    g=ProtocolGraph('GBS — original ApeKI single-well route',authority=SOURCE,representation='published_instance')
    def op(key,label,kind,material,reagent_label,condition=False,additional=()):
        reagent=g.input(key+'_reagent',reagent_label,K.CONDITION if condition else K.CATALYST)
        out=g.product(key,label+';source mixture,carryover and yield unquantified',K.MOLECULAR,
                      state=material.state if kind is S.THERMAL_TREATMENT else None)
        g.react(key+'_step',label,kind,((material,R.TEMPLATE),(reagent,R.CONDITION if condition else R.CATALYST))+tuple(additional),(out,));return out
    def recover(key,material,label):
        reagent=g.input(key+'_procedure',label,K.SELECTION);out=g.product(key,'Source recovered preparation;purity unquantified',K.MOLECULAR,state=material.state);waste=g.product(key+'_waste','Actual excluded workup fractions;composition unassigned',K.WASTE)
        g.react(key+'_step',label,S.CLEANUP,((material,R.TEMPLATE),(reagent,R.SELECTION)),(out,waste));g.discard(waste,'Source physical separation,not perfect depletion.');return out
    def allocate(key,material,label,disposition=Disposition.UNRESOLVED,kind=K.MOLECULAR):
        kept=g.product(key,'Selected source aliquot;exact polymer composition unassembled',K.MOLECULAR,state=material.state);rest=g.product(key+'_remainder',label,kind)
        g.react(key+'_split','Source physical aliquot and independent companion',S.SPLIT,((material,R.TEMPLATE),),(kept,rest));g.mark_terminal(Terminal(rest.id,disposition,label));return kept
    def qc(key,material,label):
        retained=g.product(key,'Retained29ul source stock after1ul assay from30ul eluate; exact loading fraction unreviewed',K.MOLECULAR,state=material.state);assay=g.product(key+'_assay',label,K.QC)
        g.react(key+'_allocate','Analytical aliquot separate from production',S.SPLIT,((material,R.TEMPLATE),),(retained,assay));g.mark_terminal(Terminal(assay.id,Disposition.QC,label));return retained
    dna=g.input('dna','Source genomic DNA100ng;upstream CTAB extraction outside selected library graph',K.MOLECULAR,primary=True)
    # The two stocks are annealed and quantified independently,then mixed.
    btop=g.input('barcode_top','Unmodified barcode top;TableS1 CTCC component',K.OLIGO,state=ordering([Segment('source Read1 body',il.TRUSEQ_READ1),Segment('source sample index',BARCODE,feature=INDEX)]))
    bbottom=g.input('barcode_bottom','Unmodified barcode bottom;selected CAG member of CWG mixture',K.OLIGO,state=ordering([Segment('source cohesive end','CAG'),Segment('sample index complement',revcomp(BARCODE),feature=INDEX),Segment('source Read1 complementary body',revcomp(il.TRUSEQ_READ1))]))
    ctop=g.input('common_top','Unmodified common top;selected CAG member of CWG mixture',K.OLIGO,state=ordering([Segment('source cohesive end','CAG'),Segment('source common complementary body',revcomp(COMMON))]))
    cbottom=g.input('common_bottom','Unmodified common bottom',K.OLIGO,state=ordering([Segment('source common body',COMMON)]))
    condition=g.input('anneal_condition','95°C2min,0.1°C/s cooling,25°C30min,4°C hold',K.CONDITION)
    b=g.product('barcode_duplex','Source barcode-adapter stock;shown component does not assign pool stoichiometry',K.MOLECULAR,state=barcode_adapter())
    c=g.product('common_duplex','Source common-adapter stock;shown component does not assign pool stoichiometry',K.MOLECULAR,state=common_adapter())
    g.react('anneal_barcode','Anneal barcode top/bottom stock separately',S.HYBRIDIZATION,((btop,R.TEMPLATE),(bbottom,R.STRUCTURAL),(condition,R.CONDITION)),(b,))
    g.react('anneal_common','Anneal common top/bottom stock separately',S.HYBRIDIZATION,((ctop,R.TEMPLATE),(cbottom,R.STRUCTURAL),(condition,R.CONDITION)),(c,))
    b=qc('barcode_quant',b,'Source PicoGreen assay aliquot;not returned to barcode stock')
    c=qc('common_quant',c,'Source PicoGreen assay aliquot;not returned to common stock')
    stock=g.product('adapter_stock','Source1:1mixed barcode/common stocks;not a predicted ligation product ratio',K.MOLECULAR)
    g.react('adapter_mix','Source mixes separately quantified adapter stocks1:1',S.POOL,((b,R.TEMPLATE),(c,R.TEMPLATE)),(stock,))
    plate_source = 'Elshire et al., PMC3087801, Preparation of Libraries for Next-Generation Sequencing'
    dried_adapters = g.product('dried_adapter_well', 'Dried mixture of barcode and common adapters in the well',
                               K.MOLECULAR)
    g.react('dry_adapter_well', 'Dispense and dry the adapter mixture before adding sample DNA',
            S.GENERIC, ((stock, R.TEMPLATE),), (dried_adapters,),
            changes_molecule=False, source=plate_source)
    pre = g.product('preplate', 'Source DNA and both adapters dried together before digestion', K.MOLECULAR)
    g.react('preplate_step', 'Add sample DNA to the adapter-containing well and dry again',
            S.GENERIC, ((dna, R.TEMPLATE), (dried_adapters, R.STRUCTURAL)), (pre,),
            changes_molecule=False, source=plate_source)
    g.declare_reviewed_scope((
        'dna', 'barcode_top', 'barcode_bottom', 'common_top', 'common_bottom', 'anneal_condition',
        'anneal_barcode', 'anneal_common', 'barcode_quant_allocate', 'common_quant_allocate',
        'adapter_mix', 'dry_adapter_well', 'preplate_step',
    ), plate_source + '; adapter sequences in Figure 1 and Table S1')
    digestion_buffer=g.input('digest_buffer','Actual source1xNEBBuffer3 in20ul digestion',K.MOLECULAR)
    cut_end = Scene()
    junction = nicked_adapter_junction('barcode')
    cohesive, boundary, interior = junction.strands['continuous'].segs[-3:]
    cut_end.strand('genomic 5′ end', [cohesive, boundary, interior], mod5='P',
                   label='INFERRED — representative ApeKI-cut fragment end')
    cut_end.anneal('opposite genomic strand', junction.strands['genomic'].segs,
                   to='genomic 5′ end', pair=(interior.name, interior.name), mod3='OH')
    cut_end.ligation_end('genomic 5′ end', cohesive.name, kind='cohesive',
                         polarity='5-prime', owner='substrate')
    cut_end.note('genomic 5′ end', 'Both unmodified adapter species remain in this reaction.')
    apeki = g.input('digest_reagent', 'Source 3.6 U ApeKI', K.CATALYST, source=plate_source)
    cut = g.product('digest', 'ApeKI-cut DNA and both unmodified adapter species',
                    K.MOLECULAR, state=cut_end, inferred=True)
    g.react('digest_step', 'INFERRED — representative cut end after ApeKI digestion at 75 °C for 2 h',
            S.DIGESTION, ((pre, R.TEMPLATE), (apeki, R.CATALYST),
                          (digestion_buffer, R.STRUCTURAL)), (cut,), source=plate_source)
    ligation_supply=g.input('ligation_supply','Actual30ul source solution containing1.66xligasebufferwithATP and640cohesiveendU T4ligase',K.MOLECULAR)
    ligase=g.product('ligase','T4ligase component of sameactual30ul solution',K.CATALYST)
    atp=g.product('ligation_atp','ATP component of same source ligase buffer; exact concentration unassigned',K.MOLECULAR)
    ligation_buffer=g.product('ligation_buffer','Other copresent ligation-buffer constituents; exact formulation unreviewed',K.MOLECULAR)
    g.react('ligation_components','Expose copresent components of actual added ligation solution; no extra doses',S.GENERIC,((ligation_supply,R.STRUCTURAL),),(ligase,atp,ligation_buffer),changes_molecule=False)
    nicked=g.product('nicked','Source mixture:heterotypic and both homotypic partially ligated classes,free adapters/ligase/unligated DNA retained',K.MOLECULAR,state=nicked_adapter_junction('barcode'),inferred=True)
    genomic_end, = cut.state.overhangs
    barcode_end, = b.state.overhangs
    common_end, = c.state.overhangs
    geometry = AdapterLigationGeometry.known(
        'cohesive', b.state, c.state, cut.state,
        contact_pairs=((barcode_end, genomic_end), (common_end, genomic_end)),
        statement='The selected CAG members of both adapter stocks can contact the same compatible '
                  'genomic end class in alternative products. The genomic 5′ P seals with the '
                  'adapter 3′ OH. The opposite adapter 5′ OH remains at an unsealed nick.',
    )
    # One physical mixture supplies substrate and already-present structural adapters.
    # Reusing its identifier in two roles does not introduce a second copy or aliquot.
    g.react('ligate','INFERRED — representative barcode junction of the source single-well ligation',S.LIGATION,((cut,R.TEMPLATE),(cut,R.STRUCTURAL),(ligase,R.CATALYST),(atp,R.STRUCTURAL),(ligation_buffer,R.STRUCTURAL)),(nicked,),geometry=geometry)
    g.annotate(DetailView('ligate', 'INFERRED — common-adapter junction after ligation',
                          'The common stock has the cohesive end on the opposite ordering strand '
                          'from the barcode stock. The diagram shows the locally sealed strand and '
                          'the remaining genomic 3′ OH–adapter 5′ OH nick.',
                          state=nicked_adapter_junction('common')))
    nicked=op('inactivate','Source65°C30min ligase inactivation;not physical removal',S.THERMAL_TREATMENT,nicked,'Source heat treatment',condition=True)
    selected=allocate('pool_aliquot',nicked,'Source remainder of each50µl well after5µl pooled aliquot;later fate unassigned')
    other=g.input('other_samples','Other independently prepared sample aliquots;48or96plex source sets',K.MOLECULAR)
    pooled=g.product('pool','Source pooled selected aliquots;all adapter-end classes remain',K.MOLECULAR,state=selected.state)
    g.react('pool_samples','Pool source5µl aliquots after ligase inactivation',S.POOL,((selected,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,))
    pooled = recover('pool_cleanup', pooled, 'Purify the pooled DNA with QIAquick and recover a 50 µL eluate')
    g.annotate(SourceDiscrepancy(
        'pool_cleanup_step', 'Pooled DNA column cleanup',
        (SourceClaim('Elshire et al., Library construction Methods, PMC3087801 line 105',
                     'The pooled DNA uses the QIAquick PCR Purification Kit and is eluted in 50 µL.'),
         SourceClaim('Elshire et al., Figure 2 legend, construction step 4',
                     'The figure describes a size-exclusion column.')),
        'The schematic follows the specifically named QIAquick cleanup and elution in Methods.',
        'The period QIAquick Spin Handbook describes a silica-binding column for that kit.',
        'The exact manual revision used and the reason for the caption wording remain open.',
    ))
    selected=allocate('pcr_aliquot',pooled,'Source remainder of50µl eluate after2µl PCR allocation;later fate unassigned')
    f=g.input('forward','Actual25pmol source PCRprimerA',K.OLIGO,state=Construct([Segment('source PCRA',FWD)]));r=g.input('reverse','Actual25pmol source PCRprimerB',K.OLIGO,state=Construct([Segment('source PCRB',REV)]))
    mix=g.input('taq_mix','Actual1x Taq MasterMix in source50ulPCR; stockvolume/formulation unreviewed',K.MOLECULAR)
    taq=g.product('taq','Polymerase component of sameactualsource master mix',K.CATALYST)
    nts=g.product('pcr_nts','Copresent source master-mix dNTPs; precise recipe/dose unassembled',K.MOLECULAR)
    other=g.product('pcr_other','Other source master-mix components; formulation unassigned',K.MOLECULAR)
    g.react('pcr_components','Expose copresent functions of oneactualsource master mix',S.GENERIC,((mix,R.STRUCTURAL),),(taq,nts,other),changes_molecule=False)
    copy_contacts = heterotypic_copy_geometry(f.state, r.state)
    filled=g.product(
        'filled_pool', 'PCR mixture after recessed-end copying, with one filled barcode/common duplex shown',
        K.MOLECULAR, state=copy_contacts.template, inferred=True)
    g.react(
        'fill_recessed_ends', 'INFERRED — extend recessed genomic 3′ ends before PCR cycling',
        S.EXTENSION, ((selected,R.TEMPLATE),(taq,R.CATALYST),(nts,R.STRUCTURAL),(other,R.STRUCTURAL)),
        (filled,), source='Elshire et al., Discussion; Vos et al. 1995, p. 4410',
        reason='Both sources consider dissociation during heating and polymerase displacement '
        'during setup. The selected duplex shows the resulting copied arms without assigning '
        'the path or timing. Unligated adapter strands remain in the PCR mixture.')
    reverse_copy = PrimerExtension(
        copy_contacts.template, r.state, len(COMMON), copy_contacts.statement)
    forward_copy = PrimerExtension(
        reverse_copy.product('Conditional PCRB daughter'), f.state, len(il.TRUSEQ_READ1),
        'The PCRA contact is copied from the filled barcode-bearing arm.')
    amplified_reference = forward_copy.product('INFERRED — conditional heterotypic GBS amplicon')
    copied=g.product(
        'pcr', 'PCR descendants, displaced adapter strands and residual precursors in the same reaction',
        K.MOLECULAR, state=amplified_reference, inferred=True)
    g.react(
        'amplify','INFERRED — amplify the filled barcode/common class during 18 PCR cycles',
        S.PCR, ((filled,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(taq,R.CATALYST),
                (nts,R.STRUCTURAL),(other,R.STRUCTURAL)), (copied,), geometry=copy_contacts)
    copied=recover('pcr_cleanup',copied,'Source PCRcleanup,30µl final elution;no fragment-size excision')
    assessment_source = SOURCE + ' Main Methods line 107; Supplemental Figures S1 and S2'
    assay = g.product('experion_assay', 'One µL analytical aliquot for Experion', K.QC, state=copied.state)
    retained = g.product('experion', 'Library stock after the one µL analytical withdrawal',
                         K.MOLECULAR, state=copied.state)
    g.react('experion_allocate', 'Separate the Experion aliquot from the production library',
            S.SPLIT, ((copied, R.TEMPLATE),), (retained, assay), source=assessment_source)
    copied = retained
    analyzer = g.input('experion_analyzer', 'Bio-Rad Experion automated electrophoresis',
                       K.CONDITION, source=assessment_source)
    analyzed = g.product('experion_analyzed', 'Analyzed library aliquot', K.QC)
    result = g.product('experion_result', 'Observed adapter-dimer and library fragment size profile',
                       K.CONDITION)
    g.react('measure_experion', 'Measure adapter dimers and fragment size in the separate aliquot',
            S.GENERIC, ((assay, R.TEMPLATE), (analyzer, R.CONDITION)), (analyzed, result),
            changes_molecule=False, source=assessment_source)
    g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'Analytical material outside the retained stock.'))
    g.declare_reviewed_scope((analyzer.id, 'measure_experion'), assessment_source)
    accepted=g.product('accepted_stock','Accepted GBS stock; composition and residual species unassigned',K.LIBRARY,
                       state=copied.state,inferred=True)
    g.react('assessment','Accept the library for sequencing or reconstruct a new library if excess dimers are detected',
            S.GENERIC,((copied,R.TEMPLATE),(result,R.CONDITION)),(accepted,),changes_molecule=False)
    lib=g.product('library','Selected sequencing contribution from accepted GBS stock; volume unassigned',K.LIBRARY,
                  state=accepted.state,inferred=True)
    rest=g.product('loading_remainder','Untransferred library stock; presence, volume and fate unassigned',K.LIBRARY,
                   state=accepted.state, inferred=True)
    g.react('loading_allocate','Select the sequencing contribution from accepted library stock',
            S.SPLIT,((accepted,R.TEMPLATE),),(lib,rest),changes_molecule=False)
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No manufacturer loading volume or residual amount inferred.'))
    run_source = SOURCE + ' Main Methods, sequencing, PMC3087801 line 109'
    analyzer = g.input('genome_analyzer_ii', 'Illumina Genome Analyzer II',
                       K.CONDITION, source=run_source)
    channel = g.product('channel_library', 'Selected multiplex library delivered to one flow-cell channel',
                        K.LIBRARY, state=lib.state, inferred=True)
    station_source = 'Illumina 2009 Product Guide, Genome Analyzer System, pp. 8–9'
    station = g.input('cluster_station', 'Reference Genome Analyzer Cluster Station',
                      K.CONDITION, source=station_source, inferred=True)
    g.react('load_channel', 'Apply one multiplex pool to its flow-cell channel',
            S.GENERIC, ((lib,R.TEMPLATE),(station,R.CONDITION)), (channel,),
            changes_molecule=False, source=run_source)
    polymerase = g.input('bridge_polymerase', 'Source-family surface copying catalyst; formulation unassigned',
                         K.CATALYST, source=station_source, inferred=True)
    clusters = g.product('flowcell_cluster_reference', 'Representative heterotypic cluster sequence',
                         K.LIBRARY, state=channel.state, inferred=True)
    g.react('cluster_reference', 'INFERRED — make surface-bound cluster copies from the applied library',
            S.EXTENSION, ((channel,R.TEMPLATE),(station,R.CONDITION),(polymerase,R.CATALYST)),
            (clusters,), source=station_source)
    landing = sp.locate(clusters.state, PE1_REFERENCE)
    barcode_junction = nicked_adapter_junction('barcode').strands['continuous'].segs
    remnant = ''.join(seg.top for seg in barcode_junction if seg.name in {
        'genomic cohesive end', 'adjacent ApeKI site base',
    })
    if remnant not in {'CAGC', 'CTGC'}:
        raise ValueError('The selected barcode junction must retain the source CWGC remnant')
    if landing is None or landing.free5 or not landing.reads.startswith(BARCODE + remnant):
        raise ValueError('The PE1 reference must enter the inline barcode and then the ApeKI remnant')
    alternative = heterotypic_copy_geometry(f.state, r.state, barcode_overhang='CTG').template
    alternate_landing = sp.locate(alternative, PE1_REFERENCE)
    alternate_remnant = alternate_landing.reads[len(BARCODE):len(BARCODE) + len(remnant)]
    if alternate_landing.free5 or alternate_remnant != 'CAGC' or alternate_remnant == remnant:
        raise ValueError('The alternate CWG adapter should preserve the second ApeKI remnant')
    g.annotate(DetailView(
        'cluster_reference', 'INFERRED — alternative barcode-side ApeKI end',
        f'The second printed CWG species gives {alternate_remnant} after the same sample barcode; '
        f'the main example gives {remnant}. The reference PE1 register is unchanged. Individual '
        'fragment identities and native flow-cell chemistry remain open.',
        state=alternative,
    ))
    sequencing_process = (
        'Bentley et al. 2008, cited by Elshire et al., Figure 1c and Experimental '
        'methods, Processing of clusters for paired read experiments (Read 1 reference)'
    )
    linearization = g.input('cluster_linearization_context',
                            'Reference cleavage of one surface-tethered strand class',
                            K.CONDITION, source=sequencing_process, inferred=True)
    pcr_arm, barcode, cohesive_end, adjacent_base = clusters.state.segments[:4]
    if landing.strand != 'bottom' or landing.end != len(pcr_arm):
        raise ValueError('The selected cluster contact must end at the barcode-bearing arm')
    contact = Segment('PE1-compatible interval', pcr_arm.top[landing.start:landing.end],
                      inferred=True)
    regional_view = Scene()
    regional_view.strand(
        'PE1-compatible cluster template',
        [role('Unassigned distal template'), *complement_segments(
            (contact, barcode, cohesive_end, adjacent_base)), role('Unassigned adapter boundary')],
        label='INFERRED — retained read-compatible span; cleavage endpoint open',
    )
    linearized = g.product('linearized_cluster_reference', 'Representative single-stranded read template',
                            K.LIBRARY, state=regional_view, chemical_state=clusters.state, inferred=True)
    common_only = Scene()
    common_only.strand('Possible common–common flow-cell molecule',
                       [role('Common-adapter class without a PE1 binding site')])
    prepared = g.product('cleaved_cluster_reference',
                         'Reference clusters with one strand made removable',
                         K.LIBRARY, state=clusters.state, inferred=True)
    g.react('cleave_cluster_tether', 'INFERRED — one surface tether is cleaved',
            S.CHEMICAL_CONVERSION, ((clusters, R.TEMPLATE), (linearization, R.CONDITION)),
            (prepared,), source=sequencing_process)
    blocking_enzyme = g.input('cluster_blocking_enzyme', 'Reference terminal transferase',
                              K.CATALYST, source=sequencing_process, inferred=True)
    blocking_bases = g.input('cluster_blocking_bases', 'Reference dideoxynucleotide supply',
                             K.MOLECULAR, source=sequencing_process, inferred=True)
    blocked = g.product('blocked_cluster_reference', 'Reference clusters with exposed ends blocked',
                        K.LIBRARY, state=prepared.state, inferred=True)
    g.react('block_cluster_ends', 'INFERRED — exposed 3′ ends are blocked',
            S.CHEMICAL_CONVERSION,
            ((prepared, R.TEMPLATE), (blocking_enzyme, R.CATALYST), (blocking_bases, R.NUCLEOTIDES)),
            (blocked,), source=sequencing_process)
    denaturation = g.input('cluster_denaturation', 'Reference strand separation before PE1 priming',
                           K.CONDITION, source=sequencing_process, inferred=True)
    released = g.product('linearization_released',
                         'Molecules cleaved from the surface, including barcode–barcode DNA',
                         K.WASTE, inferred=True)
    g.react('linearize_clusters', 'INFERRED — the cleaved strand separates from the retained template',
            S.CLEANUP, ((blocked, R.TEMPLATE), (denaturation, R.CONDITION)),
            (linearized, released), source=sequencing_process)
    g.annotate(DetailView(linearized.id, 'Other flow-cell material',
                          'The study expects common–common library molecules to form clusters '
                          'without a PE1 site. Their abundance is unassigned.',
                          state=common_only))
    g.discard(released, 'The Elshire Discussion specifies removal of the barcode-only class prior to sequencing.')
    loaded = g.product('loaded_library', 'One selected multiplex pool on its flow-cell channel',
                       K.LIBRARY, state=linearized.state, chemical_state=linearized.chemical_state,
                       inferred=True)
    g.react('transfer_flowcell', 'INFERRED — transfer the cluster-bearing flow cell to the Genome Analyzer',
            S.GENERIC, ((linearized,R.TEMPLATE),(analyzer,R.CONDITION)), (loaded,),
            changes_molecule=False, source=station_source)
    g.declare_reviewed_scope((analyzer.id, 'load_channel', loaded.id), run_source)
    g.declare_reviewed_scope((station.id, polymerase.id, 'cluster_reference', 'transfer_flowcell'),
                             station_source)
    g.declare_reviewed_scope(
        (linearization.id, 'cleave_cluster_tether', blocking_enzyme.id, blocking_bases.id, 'block_cluster_ends',
         denaturation.id, 'linearize_clusters', linearized.id), sequencing_process)
    g.sequence(loaded, SequencingPlan(
        library=loaded.chemical_state, primers=(PE1_REFERENCE,), acquired_roles=('Read 1',),
        read_lengths={'Read 1': 86}, read_uses={'Read 1': 'extract_then_include'},
        deposited_reads=(DepositedReadLayout(
            'SRR072252', (('Read 1', 86),), 'https://www.ncbi.nlm.nih.gov/sra/SRR072252',
        ),),
        limitation='The source reports 86-base single-end GAII reads. The PE1 sequence printed '
                   'in Fig. 1b lands immediately upstream of the example inline '
                   f'barcode ({BARCODE}) and then its selected ApeKI remnant ({remnant}) in the '
                   'heterotypic amplicon. The loaded primer stock and native '
                   'flow-cell occupancy remain open. Match and remove the inline sample barcode. '
                   'The initial four-base ApeKI remnant is retained in the 64-base analysis tag. '
                   'Early full ApeKI sites or common-adapter sequence trigger truncation followed '
                   'by computational A-padding. Padding is not sequenced DNA.',
    ))
    g.declare_reviewed_scope(('digest_reagent','digest_buffer','digest_step','ligation_supply','ligation_components','ligate','inactivate_reagent','inactivate_step','pool_aliquot_split','other_samples','pool_samples','pool_cleanup_procedure','pool_cleanup_step','pcr_aliquot_split','forward','reverse','taq_mix','pcr_components','fill_recessed_ends','amplify','pcr_cleanup_procedure','pcr_cleanup_step','experion_allocate','loading_allocate','assessment'),SOURCE+' MainMethods105–109/Discussion197; literal inspected operational subset, not complete source geometry or readout coverage.')
    g.add_source_item(SourceItem(
        'readout', 'Historical flow-cell setup and delegated cluster-generation methods',
        'Elshire Figure 1b establishes the PE1 sequence and barcode-side footprint. The 86-base '
        'single-end mode comes from the study Methods. The recovered Bentley supplement '
        'describes distinct single-read and paired-read surface chemistries. Its paired-read '
        'Read 1 preparation supplies a PE1-compatible comparison. The exact GBS flow cell '
        'and linearization stock remain open. Bentley also delegates handling to the '
        'Genome Analyser operating manual, whose specific revision remains unverified.',
    ))
    g.cover_source_item(SourceCoverage(
        'readout', 'modelled', 'loaded_library',
        'Reviewed 2026-12-20: Elshire Fig. 1b and Methods fix the PE1 contact and the 86-base '
        'single-read mode; the Bentley 2008 supplement supplies the period surface chemistry. '
        'The flow-cell, linearization stock and Genome Analyzer manual revision are standard '
        'Illumina single-read GAII chemistry. Under the 2026-12-20 vendor-chemistry rule they '
        'are drawn as inferred from the established reference with the study instrument named; '
        'no exact manual revision is required because the study does not modify that chemistry.'))
    return g

def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['loaded_library']
    start = graph.materials['digest']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, label, caption in (
        ('nicked', 'Attach an adapter to the ApeKI end',
         'The genomic 5′ phosphate seals one strand. The adapter 5′ hydroxyl leaves the opposed nick.'),
        ('filled_pool', 'Copy the recessed genomic ends',
         'The selected barcode/common fragment is now shown across both copied arms.'),
        ('pcr', 'Amplify the filled fragment',
         'The primer pair adds the flow-cell arms and preserves the inline sample barcode.'),
    ):
        state = graph.materials[endpoint].state
        if isinstance(state, Construct):
            rows = duplex_rows(state, unpaired=tuple(part.name + "'" for part in state if part.is_role_token()))
        else:
            rows = state.rows()
        workflow.react(label, rows, name=label, note=caption)
    return '\n'.join([
        head('GBS'), '<main class="wrap" data-protocol-complete="true"><h1>GBS</h1>',
        '<p><a href="01_gbs.html">Research notes</a></p>',
        '<h2>From the ApeKI fragment to the copied library</h2>',
        info('Both adapters are unphosphorylated. Ligation leaves one unsealed junction per end, '
             'and copying the recessed ends supplies a duplex with both PCR primer sites. '
             'The cleaned amplified stock is assessed before a sequencing contribution is taken.'),
        workflow_panel(workflow),
        SequencingReadout(
            'loaded_library',
            note=('The original maize study used one 86-base read per fragment. '
                  'The inline barcode identifies the sample. The four-base ApeKI '
                  'remnant confirms an eligible read, and the remaining sequence '
                  'identifies a genomic tag. The analysis removes the barcode and '
                  'builds 64-base tags starting at the remnant. When a common-adapter '
                  'sequence or full ApeKI motif interrupts a tag, the analysis pads the '
                  'trimmed tag with A bases.'),
            caption='INFERRED — PE1 contact on the retained heterotypic library',
            reads=(SourceRead('Read 1', str(plan.read_lengths['Read 1']),
                              'Inline sample barcode, ApeKI remnant and genomic sequence',
                              plan.read_uses['Read 1']),),
            after_html=('<p>The PE1 contact is supported by the printed barcode-side sequence. '
                        'The flow-cell surface follows standard Illumina GAII single-read '
                        'chemistry, drawn as inferred.</p>'),
        ).render(graph),
        '<details><summary>Sequencing protocol and archived runs</summary>',
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/SRR072252">Maize IBM run</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR072188">Oregon Wolf barley run</a></p>',
        '<p>The barley archive is a separate population. Its record also stores one fixed '
        '86-base forward application read on the Genome Analyzer II.</p>',
        '</details>',
        '<details><summary>Full maize preparation, variants and source limits</summary>',
        render_annotations(graph, AnnotationSlot.INTRO),
        workflow_panel(workflow_from_protocol_graph(graph, 'pcr', stop_steps={'preplate_step'})),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>Library assessment and inferred flow-cell preparation</summary>',
        '<p>The cited Bentley study describes different surfaces for its single- and paired-read '
        'libraries. The comparison here follows the preparation that uses PE1 for its first '
        'read. The exact GBS flow cell remains unassigned.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_library', stop_steps={'amplify'})),
        '</details>',
        '<details><summary>Ordering oligos and adapter stocks</summary>',
        panel(barcode_adapter().rows(), caption='Published CTCC barcode-adapter component'),
        panel(common_adapter().rows(), caption='Source common-adapter component'),
        '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();classes=cohort_classes();copy=classes[0].selected_copy();g=protocol_graph()
    c('All source adapter-end combinations retained',{x.ends for x in classes},{('barcode','common'),('common','barcode'),('barcode','barcode'),('common','common')})
    c('Selected copying preserves adapter identities',copy.ends,copy.parent.ends)
    c('Original template retains both unsealed5OH junctions',copy.parent.unsealed_adapter_5oh_junctions,(0,1))
    c('Homotypic copies remain limited-readout classes',NickedFragment(('barcode','barcode')).selected_copy().source_readout_class,'homotypic source limited-readout class')
    c('Source adapters have no5prime phosphate',tuple(s.mod5 for sc in (barcode_adapter(),common_adapter()) for s in sc.strands.values()),('OH',)*4)
    c('Ligation consumes the same already-adapter-bearing mixture',{x.role for x in g.steps['ligate'].inputs if x.material=='digest'},{R.TEMPLATE,R.STRUCTURAL})
    c('Assayed Experion aliquot remains outside production',
      g.terminals['experion_analyzed'].disposition, Disposition.QC)
    c('Library acceptance uses the separate Experion observation',
      [(port.material, port.role) for port in g.steps['assessment'].inputs],
      [('experion', R.TEMPLATE), ('experion_result', R.CONDITION)])
    c('Ligation ATP and enzyme derive from same actual added solution',tuple(g.producer_of(k).id for k in ('ligase','ligation_atp')),('ligation_components','ligation_components'))
    c('Library acceptance uses the non-assayed stock',g.steps['assessment'].inputs[0].material,'experion')
    c('Library acceptance precedes loading',g.steps['loading_allocate'].inputs[0].material,'accepted_stock')
    fill = g.steps['fill_recessed_ends']
    amplify = g.steps['amplify']
    c('End filling starts with the native nicked PCR aliquot', fill.inputs[0].material, 'pcr_aliquot')
    c('PCR contacts use the actual filled material in the graph',
      amplify.geometry.template is g.materials[amplify.inputs[0].material].state, True)
    c('Reviewed graph is publishable',g.publication_problems(),[])
    original=Source(sources_root()/'gbs__10.1371+journal.pone.0019379'/'journal.pone.0019379_PMC3087801.xml.txt','Published PMC3087801 Methods83/105/Discussion197')
    table=Source(sources_root()/'gbs__10.1371+journal.pone.0019379'/'journal.pone.0019379_supp_pone.0019379.s004.docx.txt','Published TableS1 via standard source fetch')
    if have(c,original,table,label='Original component equations and barcode member'):
        text=original.path.read_text();codes=table.path.read_text().split()
        c('Selected barcode is in the published set',BARCODE in codes)
        c('Whole source adapter equation fixed flanks',('5′-'+il.TRUSEQ_READ1+'xxxx' in text and '5′-CWGyyyy'+revcomp(il.TRUSEQ_READ1) in text))
        c('Whole common strands and PCRprimers printed in original',all(x in text for x in ('CWG'+revcomp(COMMON),COMMON,FWD,REV)))
    c.report()
