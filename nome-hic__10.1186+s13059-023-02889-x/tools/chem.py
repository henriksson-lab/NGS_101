"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
import seqprimers as sp
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,DepositedReadLayout,Terminal,Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from protocol_model import role
from restriction import DPNII, Digest

PAGE_FILE = 'nome-hic.html'
DNA_IMR90_DEPOSIT = DepositedReadLayout(
    'SRR16978250', (('Read 1', 150), ('Read 2', 150)),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR16978250&rettype=full&retmode=xml',
)
RNA_IMR90_DEPOSIT = DepositedReadLayout(
    'SRR16978255', (('Read 1', 150), ('Read 2', 150)),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR16978255&rettype=full&retmode=xml',
)
MAGMAX_REFERENCE = (
    'Thermo Fisher MagMAX FFPE DNA/RNA Ultra Kit A31881, MAN0015877 Rev. D.0, '
    'manual RNA isolation and Tables 1, 7–9'
)

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None,kind=K.MOLECULAR):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',kind,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,molecular=False,additional=(),product=None,state=None,chemical_state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    if kind==S.PROXIMITY_LIGATION:
        kwargs['geometry']=AdapterLigationGeometry.unavailable(
            'The filled DpnII preparation enters blunt-end contact ligation. '
            'The actual partners and occupied seals remain open.', x.state)
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION)]+list(additional)
    if molecular and kind in {S.CROSS_LINKING,S.QUENCHING}:
        condition=g.input(key+'_conditions',label+'; source exposure, not an extra reagent dose',K.CONDITION);inputs.append((condition,R.CONDITION))
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',x.kind,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Fu et al.2023 DOI10.1186/s13059-023-02889-x publishedPMC10018866 mainMethods153/analysis155–163; publishedAdditionalfile1 SupplementaryMethodspp2–6, p3 allocationoriginalrendered.'
ALLOCATION='PublishedSIp3 specifies300ulRNA/1200ulDNA; main153 saysone-thirdofnucleiRNA. Different allocation statements retained, volume homogeneity/nuclei-number relation unverified; selectedgraphusesSI volumes.'
SMARTER_GUIDE = ('Takara SMARTer Stranded Total RNA-Seq v2 Pico Input Mammalian user manual '
                 '040822, kit 634413, Fig. 2 and sections V.A–F.')


def smarter_rna_library(g, rna):
    """Follow the named kit's library production with its exact oligo sites open."""
    primer = g.input('rna_random_primer', 'SMART Pico v2 random N6 priming mix',
                     K.OLIGO, source=SMARTER_GUIDE)
    rt = g.input('rna_smart_rt', 'SMARTScribe reverse transcriptase',
                 K.CATALYST, source=SMARTER_GUIDE)
    first = g.product('rna_first_cdna', 'RNA and first-strand cDNA, including rRNA-derived cDNA',
                      K.MOLECULAR)
    g.react('rna_library', 'Reverse-transcribe the RNA with random primers',
            S.REVERSE_TRANSCRIPTION, ((rna,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),
            (first,), source=SMARTER_GUIDE)
    tso = g.input('rna_smart_tso', 'Pico v2 SMART template-switching adapter',
                  K.OLIGO, source=SMARTER_GUIDE)
    switched_view = scene('SMART cDNA', '[random-primed cDNA and template-switch end]')
    switched = g.product('rna_switched_cdna', 'cDNA with a template-switch-derived end',
                         K.MOLECULAR, state=switched_view)
    g.react('rna_template_switch', 'Extend through the Pico v2 SMART template-switching adapter',
            S.TEMPLATE_SWITCHING, ((first,R.TEMPLATE),(tso,R.STRUCTURAL),(rt,R.CATALYST)),
            (switched,), source=SMARTER_GUIDE, reason='The reverse transcriptase is already present in the RT reaction.')

    def amplify(key, template, label, meaning, product_state):
        primers = tuple(g.input(key + '_' + end, meaning + ' ' + end + ' primer', K.OLIGO,
                                source=SMARTER_GUIDE) for end in ('forward','reverse'))
        enzyme = g.input(key + '_polymerase', 'SeqAmp DNA polymerase',
                         K.CATALYST, source=SMARTER_GUIDE)
        copied = g.product(key + '_product', label, K.MOLECULAR, state=product_state)
        g.react(key, label, S.PCR,
                ((template,R.TEMPLATE), *((primer,R.STRUCTURAL) for primer in primers),
                 (enzyme,R.CATALYST)), (copied,), source=SMARTER_GUIDE,
                geometry=PCRGeometry.unavailable(template.state, reason='The guide supplies PCR order and primer roles. '
                                                 'Study-specific primer orders and binding sites remain open.'))
        g.declare_reviewed_scope((key, *(primer.id for primer in primers), enzyme.id), SMARTER_GUIDE)
        return copied

    indexed_segments = [Segment('First indexing end', 'XXXX', placeholder=True),
                        Segment('Transcript-derived cDNA', 'XXXXXX', placeholder=True),
                        Segment('Opposite indexing end', 'XXXX', placeholder=True)]
    pcr1_view = Scene.duplex(indexed_segments, label='Representative indexed DNA duplex after PCR 1')
    indexed = amplify('rna_pcr1', switched, 'Install indexed Illumina ends in PCR 1', 'Indexing', pcr1_view)
    pcr1_eluate = clean(g, 'rna_pcr1_cleanup', indexed, 'Purify the PCR 1 products on AMPure beads and elute them',
                        state=indexed.state)
    cleaned = clean(g, 'rna_depletion_bead_cleanup', pcr1_eluate,
                    'Bind the recovered DNA to fresh AMPure beads and wash before depletion',
                    state=indexed.state)
    probes = g.input('rna_r_probes', 'Mammalian R-Probes v2', K.OLIGO, source=SMARTER_GUIDE)
    zapr = g.input('rna_zapr', 'ZapR v2 depletion nuclease', K.CATALYST, source=SMARTER_GUIDE)
    depleted_view = deepcopy(indexed.state)
    depleted_view.note('top', 'Selected intact indexed cDNA remains physically present.')
    depleted_view.strand('Cleaved material',
                         [role('Cleaved rRNA-derived DNA; cleavage positions unassigned')],
                         label='Separate molecules in the same depletion reaction')
    depleted = g.product('rna_zapr_treated', 'Uncut cDNA and cleaved rRNA-derived cDNA in the same reaction',
                         K.MOLECULAR, state=depleted_view)
    g.react('rna_deplete_cdna', 'Use R-Probes v2 and ZapR v2 to cleave rRNA-derived cDNA',
            S.DIGESTION, ((cleaned,R.TEMPLATE),(probes,R.STRUCTURAL),(zapr,R.CATALYST)),
            (depleted,), source=SMARTER_GUIDE, reason='Cleavage changes amplifiability. Physical removal is a separate workup.')
    pcr2_view = Scene.duplex(indexed_segments, label='Representative indexed DNA duplex after PCR 2')
    pcr2_view.note('top', 'Representative descendants of the intact indexed molecule after PCR 2.')
    amplified = amplify('rna_pcr2', depleted, 'Enrich intact indexed DNA in PCR 2',
                        'Final amplification', pcr2_view)
    library = clean(g, 'rna_library_cleanup', amplified, 'Recover the final RNA-derived DNA library using AMPure beads',
                    state=amplified.state, kind=K.LIBRARY)
    g.declare_reviewed_scope((
        'rna_random_primer','rna_smart_rt','rna_library','rna_smart_tso','rna_template_switch',
        'rna_pcr1_cleanup_condition','rna_pcr1_cleanup','rna_depletion_bead_cleanup_condition',
        'rna_depletion_bead_cleanup','rna_r_probes','rna_zapr','rna_deplete_cdna',
        'rna_library_cleanup_condition','rna_library_cleanup',library.id,
    ), SMARTER_GUIDE)
    return library

def dpnii_contact_scene():
    """Local reference for a selected fully filled and sealed contact."""
    filled = Digest(DPNII, 'X', 'X').fill_in(biotin_base='A')
    junction = filled.junction
    top_a, = filled.junction_biotin_top
    bottom_a, = filled.junction_biotin_bottom
    lo, hi = sorted((top_a, bottom_a))
    parts = [Segment('First chromatin fragment', 'N' * 8, placeholder=True)]
    names = {top_a: 'Top strand fill-derived dA', bottom_a: 'Opposite strand fill-derived dA'}
    if lo:
        parts.append(Segment('Junction prefix', junction[:lo], inferred=True))
    parts.append(Segment(names[lo], junction[lo], inferred=True))
    if hi > lo + 1:
        parts.append(Segment('Internal junction bases', junction[lo + 1:hi], inferred=True))
    parts.append(Segment(names[hi], junction[hi], inferred=True))
    if hi + 1 < len(junction):
        parts.append(Segment('Junction suffix', junction[hi + 1:], inferred=True))
    parts.append(Segment('Second chromatin fragment', 'N' * 8, placeholder=True))
    view = Scene.duplex(parts, label='Selected sealed contact with biotin from fill-in')
    view.mark('top', names[top_a], 'Fill-derived biotin-dA')
    view.mark('bottom', names[bottom_a] + "'", 'Fill-derived biotin-dA')
    return view

@dataclass(frozen=True)
class FootprintedDNA:
    sequence:str
    endogenous_c:tuple=()
    installed_gpc_c:tuple=()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('caller-supplied exact selectedDNA required')
        for positions in (self.endogenous_c,self.installed_gpc_c):
            if len(set(positions))!=len(positions) or any(type(i)!=int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' for i in positions):raise ValueError('covalent methylation positions must identifyC')
        if any(i==0 or self.sequence[i-1]!='G' for i in self.installed_gpc_c):raise ValueError('selected M.CviPI target C must followG')
    def footprint(self,positions):
        # Caller supplied reacted sites, never predicted accessibility or complete specificity.
        return FootprintedDNA(self.sequence,self.endogenous_c,tuple(sorted(set(self.installed_gpc_c)|set(positions))))
    def converted(self):
        marks=set(self.endogenous_c)|set(self.installed_gpc_c)
        return ''.join('U' if b=='C' and i not in marks else b for i,b in enumerate(self.sequence))
    def complementary_dna_copy(self):return revcomp(self.converted().replace('U','T'))
    def gch_positions(self):
        # Analysis-only context predicate. It never edits the physical molecule.
        return tuple(i for i in self.installed_gpc_c if i+1<len(self.sequence) and self.sequence[i+1]!='G')

def capture(g,key,x,label,reagent,*,retained_beads=False):
    beads=g.input(key+('_binding_conditions' if retained_beads else '_beads'),reagent,K.SELECTION);bound=g.product(key+'_bound','Source bead-associated selected preparation; no perfect specificity inferred',K.MOLECULAR);other=g.product(key+'_unbound','Physically separate flowthrough with unquantified exact composition/fate',K.MOLECULAR)
    g.react(key,label,S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Actual separated source companion fraction; no downstream fate or perfect partition inferred.'));return bound

def reserve_miseq_qc(graph, library, modality):
    source = 'Fu et al. published Methods, Quality controls (QC) for NOMe-HiC, JATS line 163'
    assay = graph.product(f'{modality}_miseq_qc_aliquot', 'Library aliquot for shallow MiSeq QC',
                          K.MOLECULAR, state=library.state)
    retained = graph.product(f'{modality}_deep_retained', 'Stock reserved for deep sequencing',
                             K.LIBRARY, state=library.state)
    allocation = f'{modality}_allocate_miseq_qc'
    graph.react(allocation, 'Reserve separate library material for the shallow MiSeq check',
                S.SPLIT, ((library, R.TEMPLATE),), (assay, retained), changes_molecule=False,
                source=source)
    instrument = graph.input(f'{modality}_miseq', 'Illumina MiSeq for shallow library QC',
                             K.CONDITION, source=source)
    result = graph.product(f'{modality}_miseq_result', 'Shallow sequencing QC of the library',
                           K.QC)
    step = f'{modality}_assess_miseq'
    graph.react(step, 'Check the library by shallow sequencing', S.GENERIC,
                ((assay, R.TEMPLATE), (instrument, R.CONDITION)), (result,),
                changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(result.id, Disposition.QC,
                                 'Actual aliquot volumes and QC thresholds remain unassigned.'))
    graph.declare_reviewed_scope((allocation, instrument.id, step, retained.id), source)
    return retained


def protocol_graph():
    g=ProtocolGraph('NOMe-HiC — DNA andRNA branches',authority=SOURCE,representation='published_instance')
    x=g.input('cells','SourceIMR90 orGM12878 cells withDNA/RNA/protein; separate cohorts, not an implied pool',K.BIOLOGICAL,primary=True)
    x=op(g,'crosslink',x,'Source1%formaldehyde10minRT crosslink',S.CROSS_LINKING,reagent='Actual source formaldehyde molecular contribution',molecular=True)
    x=op(g,'quench',x,'Source0.2Mglycine5minRT',S.QUENCHING,reagent='Actual source glycine molecular quencher',molecular=True)
    x=clean(g,'wash_cells',x,'SourceicecoldPBS wash/recovery')
    x=op(g,'isolate_nuclei',x,'SourceHiCnucleiisolation withRNaseinhibitors/DTT ice1h',S.EXTRACTION,reagent='SourceNP40/nucleiisolationbuffer andRNaseinhibitors')
    x = clean(g, 'pellet_nuclei', x, 'Pellet the isolated nuclei and remove the isolation supernatant')
    x = clean(g, 'wash_nuclei', x, 'Wash with nuclei isolation buffer and pellet again')
    x = op(g, 'permeabilize', x, 'Permeabilize the washed nuclei with SDS', S.PERMEABILIZATION,
           reagent='SDS at 62 °C for 10 min', product='Permeabilized nuclei in the SDS mixture')
    x = op(g, 'stop_permeabilization', x, 'Add Triton X-100 and water to stop SDS permeabilization',
           S.QUENCHING, reagent='Triton X-100 and water', molecular=True,
           product='Permeabilized nuclei in the quenched suspension for DpnII digestion')
    g.declare_reviewed_scope((
        'pellet_nuclei', 'pellet_nuclei_condition', 'wash_nuclei', 'wash_nuclei_condition',
        'permeabilize', 'permeabilize_reagent', 'stop_permeabilization',
        'stop_permeabilization_reagent', 'stop_permeabilization_conditions',
    ), 'Published Additional file 1, nuclei isolation and DpnII digestion, lines 51–63')
    x=op(g,'dpnii',x,'Source100UDpnII37Covernight withRNaseinhibitors',S.DIGESTION,reagent='SourceDpnII andbuffer3.1/RNaseinhibitors')
    x=op(g,'heat_inactivate',x,'Source65C10minDpnIIinactivation andcool',S.THERMAL_TREATMENT,reagent='Source65Cincubation thenRTcool10min')
    biotin=g.input('biotin_datp','SourceprintedBiotin-1,4-dATP (notation retained), together with dGTP/dCTP/dTTP; exact adductstructure unassembled',K.MOLECULAR)
    filled_ends = Scene.duplex(
        [Segment('Source DpnII fragment interior', 'XXXXXXXX', placeholder=True)],
        label='Selected blunt duplex from the filled DpnII preparation; end occupancy open',
    )
    enzyme=g.input('klenow','SourceKlenowM0210L',K.CATALYST);y=g.product('filled','KlenowfilledDNA ends containing sourcebiotin nucleotide, otherDNA andreactioncompanions retained; fullendgeometry unassembled',K.MOLECULAR,state=filled_ends)
    g.react('fill','Sourcebiotinfill37C90min withRNaseinhibitors',S.EXTENSION,((x,R.TEMPLATE),(biotin,R.STRUCTURAL),(enzyme,R.CATALYST)),(y,))
    x=op(g,'contact_ligation',y,'INFERRED — selected fully filled DpnII contact after T4 DNA ligation',
         S.PROXIMITY_LIGATION, reagent='Source T4 ligase M0202L with buffer, Triton and BSA',
         state=dpnii_contact_scene(),
         product='Crosslinked nuclei with ligated contact DNA, unligated ends, RNA, proteins and reaction companions')
    x=clean(g,'pellet_ligated',x,'Source2500g5min4C nuclei pellet/resuspendGpCbuffer')
    donor=g.input('sam','Actual initial1.5ul32mM SAM methyl-donor contribution, distinct fromDNA',K.MOLECULAR);enzyme=g.input('mcvi','Actual initial50ul4U/ul M.CviPIM0227L',K.CATALYST)
    condition=g.input('footprint_buffer','SourceGpCbuffer/sucrose/RNaseinhibitors',K.CONDITION)
    first=g.product('footprint_first_product','Nuclei after first source M.CviPI incubation; selected marks, RNA/protein, donor/enzyme remnants retained',K.MOLECULAR)
    g.react('footprint_first','Source initial200U M.CviPI/SAM7.5min37C',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(donor,R.STRUCTURAL),(enzyme,R.CATALYST),(condition,R.CONDITION)),(first,))
    second_donor=g.input('sam_second','Actual fresh second1.5ul32mM SAM contribution',K.MOLECULAR)
    second_enzyme=g.input('mcvi_second','Actual fresh second25ul4U/ul M.CviPI; first enzyme remains in preparation',K.CATALYST)
    second_condition=g.input('footprint_second_conditions','Source second7.5min37C incubation',K.CONDITION)
    y=g.product('footprinted','Nuclei with selectedGpC5mC andendogenousDNAmarks, contactDNA/RNA/protein and reaction companions retained until physical cleanup',K.MOLECULAR)
    g.react('footprint','Source additional100U M.CviPI and fresh SAM7.5min37C',S.CHEMICAL_CONVERSION,((first,R.TEMPLATE),(second_donor,R.STRUCTURAL),(second_enzyme,R.CATALYST),(second_condition,R.CONDITION)),(y,))
    x=op(g,'stop_footprint',y,'Source973.5ulicecoldPBS stop withRNaseinhibitors',S.QUENCHING,reagent='Actual source PBS/RNaseinhibitor/DTT molecular supplies',molecular=True)
    rna=g.product('rna_nuclei','SourceSI300ul nuclei-suspension RNA branch; containsDNA/protein too',K.MOLECULAR);dna=g.product('dna_nuclei','SourceSI1200ul nuclei-suspension DNA branch; containsRNA/protein too',K.MOLECULAR)
    g.react('split_branches',ALLOCATION,S.SPLIT,((x,R.TEMPLATE),),(rna,dna))
    digestion_buffer=g.input('rna_digestion_buffer','Actual300ul MagMAX protease digestion-buffer contribution',K.MOLECULAR)
    rna=op(g,'rna_decrosslink',rna,'SourceMagMAX protease55Covernight90C1h thenRT15min',S.DEPROTEINIZATION,reagent='Actual10ul MagMAXA31881 protease contribution',catalyst=True,additional=((digestion_buffer,R.STRUCTURAL),),product='RNAbranch nucleicacids plusproteolysis/crosslinkreactionproducts retained')
    rna=capture(g,'rna_capture',rna,'SourceMyOneSilane binding/isopropanolRT10min','SourceMyOneSilane37002D/bindingbuffer/isopropanol')
    rna=clean(g,'rna_wash',rna,'SourceRNAwashbuffer/washsolution magneticwash; retainedbead-associatedpreparation')
    rna=op(g,'rna_dnase',rna,'SourceDNaseRT20min onresuspendedbeads',S.DIGESTION,reagent='SourceDNase andbuffer',product='RNAplusdigestedDNAproducts/beads andotherremnants; DNAproducts not removed byreactionalone')
    rna=capture(g,'rna_recapture',rna,'Sourcebindingbuffer/isopropanolrecaptureRT10min','Source200ulbindingbuffer/250ulisopropanol added to retained originalSilane bead suspension; no freshbeads',retained_beads=True)
    rna = clean(g, 'rna_recapture_buffer_wash', rna,
                'Wash the recaptured RNA beads once with RNA Wash Buffer')
    rna = clean(g, 'rna_recapture_solution_washes', rna,
                'Wash the retained beads twice with Wash Solution')
    rna = clean(g, 'rna_elute', rna,
                'Air-dry the washed beads and recover RNA in the water eluate')
    g.declare_reviewed_scope(('rna_recapture_buffer_wash', 'rna_recapture_buffer_wash_condition',
                              'rna_recapture_solution_washes', 'rna_recapture_solution_washes_condition',
                              'rna_elute', 'rna_elute_condition'),
                             'Published Supplementary Information, RNA purification, lines 97–99')
    selected=g.product('rna_10ng','Actual10ng RNA library-input allocation from source30ul eluate',K.MOLECULAR)
    remaining=g.product('rna_stock','Untransferred RNA eluate; presence, mass, volume and later fate unassigned',K.MOLECULAR)
    g.react('rna_library_allocation','Source10ng RNA contribution to SMARTerv2 preparation',S.SPLIT,((rna,R.TEMPLATE),),(selected,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'No RNA concentration or leftover amount inferred from30ul elution.'))
    rna = smarter_rna_library(g, selected)
    rna = reserve_miseq_qc(g, rna, 'rna')
    g.sequence(rna,SequencingPlan(acquired_roles=('Read 1','Read 2'),
                                deposited_reads=(RNA_IMR90_DEPOSIT,),
                                limitation='The published RNA analysis uses paired-end reads. IMR90 replicate 1 '
                                           '(GSM5695532, SRR16978255) stores two fixed 150-base mates '
                                           'from a paired HiSeq X Ten run. '
                                           'RNA acquisition cycles, primer contacts and sample indexes remain open. '
                                           +ALLOCATION))
    dna=op(g,'dna_decrosslink',dna,'SourcePK/SDS55C30min thenNaCl68C4h',S.DEPROTEINIZATION,reagent='SourceproteinaseK/SDS/NaCl',product='DNAbranchDNA plusRNA/protein/crosslinkreactionproducts untilprecipitation')
    dna=clean(g,'dna_precipitate',dna,'SourceEtOH/NaAc minus20Covernight precipitation and80%EtOHwashes')
    dna=op(g,'sonicate',dna,'SourceCovarisM220 mean400bp sonication',S.FRAGMENTATION,reagent='SourceCovaris physicalsonication')
    dna=clean(g,'size_cleanup',dna,'Source1xAMPure sizeselection')
    endprep_source = 'Additional file 1, Supplementary Methods, pp. 4–5'
    raw_beads = g.input('biotin_capture_beads', 'Dynabeads MyOne T1 streptavidin',
                        K.MOLECULAR)
    tween = g.input('capture_tween', 'Tween wash buffer', K.CONDITION)
    binding = g.input('capture_binding_buffer', '2× binding buffer', K.CONDITION)
    prewashed = g.product('capture_prewash_kept', 'Tween-washed streptavidin beads', K.MOLECULAR)
    bead_rinse = g.product('capture_prewash_waste', 'Streptavidin bead prewash liquid', K.WASTE)
    g.react('capture_bead_prewash', 'Wash the streptavidin beads before DNA capture', S.CLEANUP,
            ((raw_beads, R.TEMPLATE), (tween, R.CONDITION)), (prewashed, bead_rinse),
            source=endprep_source)
    g.discard(bead_rinse, 'Discarded bead prewash liquid.')
    prepared_beads = g.product('capture_prepared_beads', 'Beads suspended in 2× binding buffer',
                               K.SELECTION)
    g.react('resuspend_capture_beads', 'Suspend washed beads in binding buffer', S.GENERIC,
            ((prewashed, R.TEMPLATE), (binding, R.CONDITION)), (prepared_beads,),
            source=endprep_source, changes_molecule=False)
    captured_contact = dpnii_contact_scene()
    bound = g.product('biotin_capture_bound', 'Beads carrying biotinylated DNA including selected contact fragments',
                      K.MOLECULAR, state=captured_contact, inferred=True)
    unbound = g.product('biotin_capture_unbound', 'Material outside the captured fraction',
                        K.MOLECULAR)
    g.react('biotin_capture', 'Capture biotinylated DNA on streptavidin beads', S.AFFINITY_CAPTURE,
            ((dna, R.TEMPLATE), (prepared_beads, R.SELECTION)), (bound, unbound),
            source=endprep_source)
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED,
                             'The separated unbound fraction has unassigned composition and fate.'))
    dna = bound
    for index in (1, 2):
        washed = g.product(f'capture_wash_{index}_kept', 'Washed bead-bound DNA',
                           K.MOLECULAR, state=dna.state, inferred=True)
        rinse = g.product(f'capture_wash_{index}_waste', 'Removed Tween wash liquid', K.WASTE)
        g.react(f'capture_wash_{index}', f'Wash captured DNA with Tween buffer at 55 °C, pass {index}',
                S.CLEANUP, ((dna, R.TEMPLATE), (tween, R.CONDITION)), (washed, rinse),
                source=endprep_source, changes_molecule=False)
        g.discard(rinse, 'Discarded wash liquid with unquantified carryover.')
        dna = washed
    g.declare_reviewed_scope((
        'biotin_capture_beads', 'capture_tween', 'capture_binding_buffer', 'capture_bead_prewash',
        'resuspend_capture_beads', 'biotin_capture', 'capture_wash_1', 'capture_wash_2',
    ), endprep_source)
    insert = Construct([Segment('Selected contact DNA', 'NNNNNNNN', placeholder=True,
                                note='Unknown insert sequence and length')])
    repaired = blunt_duplex_scene(insert, label='Selected end-repaired blunt DNA duplex',
                                  five_prime_phosphates=(True, True))
    dna = op(g, 'repair', dna, 'Repair the ends of DNA retained on the beads', S.END_REPAIR,
             reagent='T4 PNK, T4 DNA polymerase, Klenow and dNTPs', state=repaired,
             product='Bead-associated preparation after end repair; selected blunt duplex shown')
    dna = clean(g, 'repair_wash', dna, 'Wash the bead-associated, end-repaired DNA twice',
                state=repaired)
    tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=True),
                             label='Selected duplex with opposing 3′ dA overhangs')
    d_atp = g.input('tail_datp', 'dATP for the two 3′ additions', K.MOLECULAR)
    dna = op(g, 'a_tail', dna, 'Add 3′ dA overhangs to the bead-associated DNA', S.TAILING,
             reagent='Klenow exo-minus in NEBuffer 2', catalyst=True,
             additional=((d_atp, R.STRUCTURAL),), state=tailed,
             product='Bead-associated preparation after dA tailing; selected duplex shown')
    dna = clean(g, 'tail_wash', dna, 'Wash the bead-associated, dA-tailed DNA twice',
                state=tailed)
    adapter_geometry = reported_adapter_end(
        'Methylated Stubby adapter', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', substrate_scenes=(dna.state,), inferred=True,
        statement='The period xGen Stubby guide specifies TA ligation. This supports a '
                  'candidate terminal dT opposite the shown dA. Exact ordered strands '
                  'and seals on the study molecules remain open.')
    adapter = g.input('stubby_ligate_adapter',
                      'Truncated cytosine-methylated IDT X-gene Universal Stubby adapter',
                      K.ADAPTER, state=adapter_geometry.scenes[0])
    ligase = g.input('stubby_ligate_ligase', 'Quick Ligase', K.CATALYST)
    buffer = g.input('stubby_ligate_buffer', 'Quick Ligase buffer', K.CONDITION)
    known_core, top_tail = dna.state.strands['top'].segs
    opposite_core, opposite_tail = dna.state.strands['bottom'].segs
    stubby_arm = role('Methylated Stubby adapter arm; ordered sequence unassigned', inferred=True)
    adapted_state = Scene()
    adapted_state.strand('top', [known_core, top_tail, stubby_arm],
                         label='INFERRED — one adapter-bearing contact strand')
    adapted_state.anneal('opposite', [opposite_core, opposite_tail], to='top',
                          pair=(opposite_core.name, known_core.name),
                          unpaired=(opposite_tail.name,), label='Opposite genomic strand in the local view')
    adapted_state.junction('top', top_tail.name, stubby_arm.name,
                            'Conditional seal to the compatible Stubby adapter')
    adapted_state.note('opposite', 'Opposing adapter arm and actual seal occupancy are unassigned.')
    ligated = g.product('stubby_ligate_product', 'Stubby-ligated DNA and retained reaction companions',
                        K.MOLECULAR, state=adapted_state, inferred=True, source=endprep_source)
    g.react('stubby_ligate', 'INFERRED — ligate the methylated Stubby adapter to the prepared DNA',
            S.LIGATION, ((dna, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
                         (buffer, R.CONDITION)), (ligated,), geometry=adapter_geometry,
            source=endprep_source)
    dna = ligated
    g.declare_reviewed_scope(
        ('repair_reagent', 'repair_enzyme', 'repair', 'repair_wash_condition', 'repair_wash',
         'tail_datp', 'a_tail_reagent', 'a_tail', 'tail_wash_condition', 'tail_wash',
         'stubby_ligate_adapter', 'stubby_ligate_ligase', 'stubby_ligate_buffer', 'stubby_ligate'),
        endprep_source)
    for key, buffer in (('tween', 'Tween wash buffer at 55 °C'), ('tris', 'Tris–HCl')):
        for index in (1, 2):
            dna = clean(g, f'adapter_{key}_wash_{index}', dna,
                        f'Wash the adapter-ligated beads with {buffer}, pass {index}', state=dna.state)
    tris = g.input('adapter_resuspension_buffer', 'Tris–HCl resuspension buffer', K.CONDITION)
    suspension = g.product('adapter_bead_suspension', 'Resuspended adapter-ligated beads',
                           K.MOLECULAR, state=dna.state)
    g.react('resuspend_adapter_beads', 'Resuspend washed beads before adding lambda control',
            S.GENERIC, ((dna, R.TEMPLATE), (tris, R.CONDITION)), (suspension,), changes_molecule=False)
    dna = suspension
    g.declare_reviewed_scope((
        'adapter_tween_wash_1', 'adapter_tween_wash_1_condition',
        'adapter_tween_wash_2', 'adapter_tween_wash_2_condition',
        'adapter_tris_wash_1', 'adapter_tris_wash_1_condition',
        'adapter_tris_wash_2', 'adapter_tris_wash_2_condition',
        'adapter_resuspension_buffer', 'resuspend_adapter_beads',
    ), 'Published Additional file 1, DNA library preparation, lines 127–130')
    spike=g.input('lambda','SourceSI0.1%400bpstubby-ligatedunmethylatedlambda control; exact adaptergeometryunassembled',K.MOLECULAR);mix=g.product('spiked','BeadDNA andsourceadaptedlambda mixture',K.MOLECULAR);g.react('spike','Sourcecontrolspikebeforeconversion',S.POOL,((dna,R.TEMPLATE),(spike,R.TEMPLATE)),(mix,))
    opposite_end = role('methylated adapter-derived end; exact sequence unassigned')
    _, retained_da, retained_adapter = ligated.state.strands['top'].segs
    sulfonated = Scene()
    sulfonated.strand('parent', [
        opposite_end,
        role('treated contact DNA; sulfonated uracil at converted sites'),
        retained_da, retained_adapter,
    ], label='Representative strand before desulfonation')
    converted = Scene()
    converted.strand('parent', [
        opposite_end,
        role('converted contact DNA; U at converted cytosines, 5mC at retained sites'),
        retained_da, retained_adapter,
    ], label='Representative strand after column desulfonation')
    dna=op(g,'bisulfite',mix,'Source EZ DNA Methylation-Gold D5006 conversion',
           S.CHEMICAL_CONVERSION,reagent='Historical Zymo D5006',
           product='Converted DNA and reaction companions before separation from beads',state=sulfonated)
    dna = clean(g, 'converted_recover', dna,
                'Separate treated DNA from streptavidin beads after CT conversion',
                state=dna.state)
    zymo_reference = ('Zymo EZ DNA Methylation-Gold D5005/D5006 manual, '
                      'version 2.1.5, 2021-07-28, Sample Processing steps 3–9, conditional kit-family reference.')
    column = g.input('bisulfite_spin_column', 'Reference Zymo-Spin IC column and M-Binding Buffer',
                     K.SELECTION, inferred=True, source=zymo_reference)
    bound = g.product('bisulfite_column_bound', 'Treated DNA retained by the reference spin column',
                      K.MOLECULAR, state=dna.state, inferred=True)
    flow = g.product('bisulfite_column_flowthrough', 'Separated column flow-through',
                     K.WASTE, inferred=True)
    g.react('bisulfite_column_bind', 'INFERRED — bind treated DNA to the Zymo spin column',
            S.CLEANUP, ((dna, R.TEMPLATE), (column, R.SELECTION)), (bound, flow),
            source=zymo_reference)
    g.discard(flow, 'Excluded by the guide-reference spin-column operation.')
    desulphonation = g.input('desulphonation_buffer', 'Reference M-Wash and M-Desulphonation Buffer',
                             K.CONDITION, inferred=True, source=zymo_reference)
    desulphonated = g.product('desulphonated_column_template', 'Column-retained desulphonated DNA',
                              K.MOLECULAR, state=converted, inferred=True)
    g.react('desulphonate_template', 'INFERRED — wash and desulphonate column-bound DNA',
            S.CHEMICAL_CONVERSION, ((bound, R.TEMPLATE), (desulphonation, R.CONDITION)),
            (desulphonated,), source=zymo_reference)
    eluate = clean(g, 'bisulfite_column_elute', desulphonated,
                   'INFERRED — wash and elute the converted DNA', state=converted)
    physical_qc_source = ('Published Additional file 3, peer-review response, '
                          'DNA quantity and quality after bisulfite conversion')
    checked = g.product('checked_converted_dna', 'Converted DNA stock retained for library construction',
                        K.MOLECULAR, state=eluate.state)
    qc_aliquot = g.product('converted_dna_qc', 'Bioanalyzer aliquot of converted DNA',
                           K.QC, state=eluate.state)
    g.react('allocate_converted_dna_qc', 'Separate converted DNA for pre-library Bioanalyzer assessment',
            S.SPLIT, ((eluate, R.TEMPLATE),), (checked, qc_aliquot),
            changes_molecule=False, source=physical_qc_source)
    analyzer = g.input('converted_dna_analyzer', 'BioAnalyzer 2000',
                       K.CONDITION, source=physical_qc_source)
    converted_profile = g.product('converted_dna_profile', 'Measured converted DNA quantity and quality',
                                 K.QC)
    g.react('measure_converted_dna_qc', 'Measure the converted DNA on the analytical aliquot',
            S.GENERIC, ((qc_aliquot, R.TEMPLATE), (analyzer, R.CONDITION)),
            (converted_profile,), changes_molecule=False, source=physical_qc_source)
    g.mark_terminal(Terminal(converted_profile.id, Disposition.QC,
                             'Analytical result from a separate aliquot.'))
    g.declare_reviewed_scope(('allocate_converted_dna_qc', analyzer.id, 'measure_converted_dna_qc'),
                             physical_qc_source)
    selected = g.product('index_pcr_input', 'Reported 100 ng converted DNA allocated to PCR',
                         K.MOLECULAR, state=checked.state)
    reserve = g.product('index_pcr_input_remainder', 'Any recovered DNA outside the selected PCR aliquot',
                        K.MOLECULAR)
    pcr_source = 'Published Additional file 1, Library amplification and sequencing.'
    g.react('allocate_index_pcr', 'Allocate the reported 100 ng DNA input for indexing PCR',
            S.SPLIT, ((checked, R.TEMPLATE),), (selected, reserve),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, 'Amount and fate of the remainder are unassigned.'))
    g.declare_reviewed_scope(('bisulfite_spin_column', 'bisulfite_column_bind', 'desulphonation_buffer',
                              'desulphonate_template', 'bisulfite_column_elute_condition',
                              'bisulfite_column_elute'), zymo_reference)
    g.declare_reviewed_scope(('allocate_index_pcr',), pcr_source)
    dna = selected
    forward=g.input('index_pcr_primer_f','Truncated TruSeq-compatible primer family, first end',
                    K.OLIGO,state=scene('first family','[exact primer/index geometry unassigned]'))
    reverse=g.input('index_pcr_primer_r','Truncated TruSeq-compatible primer family, opposite end',
                    K.OLIGO,state=scene('opposite family','[exact primer/index geometry unassigned]'))
    primer_concentration = g.input(
        'index_pcr_primer_concentration',
        'Reported 0.5 µM truncated indexing primer; allocation between primer roles unassigned',
        K.CONDITION, source=pcr_source,
    )
    g.declare_reviewed_scope((primer_concentration.id,), pcr_source)
    kapa_source = 'Roche KAPA KR0413 v6.19, Product Description and Protocol, pp. 1–4'
    readymix = g.input('index_pcr_reagent', 'One KAPA HiFi Uracil+ ReadyMix KK2801 stock',
                       K.MOLECULAR, source=pcr_source)
    polymerase = g.product('index_pcr_polymerase', 'Uracil-tolerant polymerase in the ReadyMix',
                           K.CATALYST, inferred=True, source=kapa_source)
    nucleotides = g.product('index_pcr_nucleotides', 'dATP, dCTP, dGTP and dTTP in the ReadyMix',
                            K.MOLECULAR, inferred=True, source=kapa_source)
    buffer = g.product('index_pcr_buffer', 'ReadyMix buffer with magnesium', K.CONDITION,
                       inferred=True, source=kapa_source)
    g.react('index_pcr_components', 'Identify the co-present components of the same ReadyMix',
            S.GENERIC, ((readymix, R.TEMPLATE),), (polymerase, nucleotides, buffer),
            source=kapa_source, changes_molecule=False)
    magnesium=g.input('index_pcr_magnesium',
                      'Study reports 2.5 mM MgCl₂; independent supplement unassigned',
                      K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope(('index_pcr_components',), kapa_source)
    parent = dna.state.strands['parent']
    copied_tail = Segment('DNA copy of the retained dA junction base',
                           revcomp(parent.segs[-2].top), inferred=True)
    copied = Scene.duplex(
        [Segment('First primer-defined end', 'N' * 8, placeholder=True,
                 note='Representative width. Primer and index positions remain unassigned.'),
         Segment('Contact-derived DNA copy', 'N' * 24, placeholder=True,
                 note='The converted-parent signal is encoded in DNA. Native interval length is unassigned.'),
         copied_tail,
         Segment('Opposite primer-defined end', 'N' * 8, placeholder=True)],
        label='Representative amplified DNA duplex',
    )
    copied.strand('possible retained parent',list(parent.segs),
                  label='Possible co-carried converted template; recovery unassigned')
    amplified=g.product('index_pcr_product','DNA library and reaction companions, including possible converted parents',
                        K.LIBRARY,state=copied)
    program = g.input('index_pcr_program', '45 s at 98 °C, 10–15 cycles of 15 s at 98 °C, 30 s at 60 °C and 30 s at 72 °C, '
                      'then 1 min at 72 °C',
                      K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope((program.id,), pcr_source)
    g.react('index_pcr','Source 10–15-cycle truncated TruSeq-compatible indexing PCR',
            S.PCR,((dna,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                   (polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),
                   (buffer,R.CONDITION),(magnesium,R.CONDITION),
                   (primer_concentration,R.CONDITION),(program,R.CONDITION)),(amplified,),
            geometry=PCRGeometry.unavailable(
                dna.state, reason='The size-selected, stubby-ligated DNA remains the template after '
                                  'streptavidin recovery and bisulfite conversion. The study names the '
                                  'truncated TruSeq-compatible primer family. The actual methylated stubby '
                                  'strand orders and truncation boundaries are needed to check either 3′ footprint.'))
    qc_source = 'Fu et al. published main Methods, library preparation and quality determination'
    qpcr_aliquot = g.product('dna_qpcr_aliquot','DNA library qPCR aliquot',K.QC,state=amplified.state)
    analyzer_aliquot = g.product('dna_bioanalyzer_aliquot','DNA library BioAnalyzer aliquot',K.QC,state=amplified.state)
    dna = g.product('dna_qc_retained','DNA library retained for downstream pooling',K.LIBRARY,state=amplified.state)
    g.react('dna_qc','Reserve library material for the two quality measurements',S.SPLIT,
            ((amplified,R.TEMPLATE),),(qpcr_aliquot,analyzer_aliquot,dna),
            changes_molecule=False,source=qc_source)
    for key, aliquot, assay in (
        ('library_qpcr', qpcr_aliquot, 'qPCR'),
        ('library_bioanalyzer', analyzer_aliquot, 'BioAnalyzer 2000'),
    ):
        instrument = g.input(key+'_assay', assay, K.CONDITION, source=qc_source)
        result = g.product(key+'_result', f'{assay} library QC result', K.QC)
        g.react(key, f'Assess the library aliquot by {assay}', S.GENERIC,
                ((aliquot,R.TEMPLATE),(instrument,R.CONDITION)),(result,),
                changes_molecule=False,source=qc_source)
        g.mark_terminal(Terminal(result.id,Disposition.QC,'Source DNA library assessment.'))
        g.declare_reviewed_scope((key,instrument.id),qc_source)
    dna = reserve_miseq_qc(g, dna, 'dna')
    balancing_library = g.input(
        'balancing_library', 'Separately prepared RNA-seq or PhiX balancing library',
        K.LIBRARY,
    )
    pool = g.product('dna_balanced_pool', 'Multiplexed NOMe-HiC DNA pool before sequencing',
                     K.LIBRARY, state=dna.state)
    g.react('balance_dna_pool', 'Combine the DNA library and the selected balancing library',
            S.POOL, ((dna, R.TEMPLATE), (balancing_library, R.TEMPLATE)), (pool,))
    acquisition_source = 'Fu et al. published main Methods and Additional file 1, Library amplification and sequencing'
    instrument = g.input('dna_sequencing_platform', 'Illumina HiSeq X Ten or NovaSeq 6000',
                         K.CONDITION, source=acquisition_source)
    load = g.product('dna_sequencing_pool', 'Balanced NOMe-HiC DNA sequencing pool at acquisition',
                     K.LIBRARY, state=pool.state)
    g.react('submit_dna_pool', 'Submit the balanced DNA pool for paired-end acquisition',
            S.GENERIC, ((pool, R.TEMPLATE), (instrument, R.CONDITION)), (load,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'submit_dna_pool'), acquisition_source)
    g.sequence(load, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(DNA_IMR90_DEPOSIT,),
        limitation='HiSeq X Ten or NovaSeq S6000. The sample-specific balancing library choice, '
                   'index reads, and original primer and adapter contacts remain unassigned. IMR90 '
                   'replicate 1 (GSM5695527, SRR16978250) stores two fixed 150-base mates '
                   'from its own paired HiSeq X Ten run. '
                   + ALLOCATION,
    ))
    g.declare_reviewed_scope(('cells','crosslink_reagent','crosslink_conditions','crosslink','quench_reagent','quench_conditions','quench','sam','mcvi','footprint_buffer','footprint_first','sam_second','mcvi_second','footprint_second_conditions','footprint','stop_footprint_reagent','stop_footprint_conditions','stop_footprint','split_branches','rna_digestion_buffer','rna_decrosslink_reagent','rna_decrosslink','rna_library_allocation'),'Published main preparativeMethods and published SI text73–104. Literal inspected subset only; internal kit recipes, whole products and source allocation discrepancy remain unresolved.')
    g.declare_reviewed_scope(('balancing_library', 'balance_dna_pool', 'dna_sequencing_pool'),
                             'Published main Methods and Additional file 1, DNA library sequencing.')
    g.declare_reviewed_scope((
        'isolate_nuclei_reagent', 'isolate_nuclei', 'wash_cells_condition', 'wash_cells',
        'dpnii_enzyme', 'dpnii_reagent', 'dpnii', 'heat_inactivate_reagent', 'heat_inactivate',
        'biotin_datp', 'klenow', 'fill', 'contact_ligation_enzyme', 'contact_ligation_reagent',
        'contact_ligation', 'pellet_ligated_condition', 'pellet_ligated',
    ), 'Published Additional file 1, Nuclei isolation through M.CviPI treatment')
    g.declare_reviewed_scope((
        'rna_capture_beads', 'rna_capture', 'rna_wash_condition', 'rna_wash', 'rna_dnase_enzyme',
        'rna_dnase_reagent', 'rna_dnase', 'rna_recapture_binding_conditions', 'rna_recapture',
        'dna_decrosslink_reagent', 'dna_decrosslink', 'dna_precipitate_condition', 'dna_precipitate',
        'sonicate_reagent', 'sonicate', 'size_cleanup_condition', 'size_cleanup',
    ), 'Published Additional file 1, Nuclei RNA isolation and DNA recovery through sonication. '
       + MAGMAX_REFERENCE + ' corroborates the local RNA-binding, DNase and rebinding '
       'reagent roles. The study begins from crosslinked nuclei with its own extraction '
       'and Silane bead handling.')
    g.declare_reviewed_scope((
        'lambda', 'spike', 'bisulfite_reagent', 'bisulfite', 'converted_recover_condition',
        'converted_recover', 'index_pcr_primer_f', 'index_pcr_primer_r', 'index_pcr_reagent',
        'index_pcr_magnesium', 'index_pcr', 'dna_qc',
    ), 'Published Additional file 1, Bisulfite conversion, library amplification and sequencing')
    g.add_source_item(SourceItem(
        'pending', 'Outstanding DNA and RNA library assemblies and study stock assignments',
        'Additional file 1 supplies distinct DNA and RNA preparation routes. The reviewed IDT '
        'NGS-10178-QR 11/2019 supports the Stubby ligation family. Zymo D5006 v2.1.5 '
        'supports the conversion cleanup context, with bead release governed by the study. '
        'The exact methylated Stubby and truncated TruSeq-compatible primer orders, native '
        'DNA/RNA contacts and acquisition geometry remain open. The original MagMAX '
        'kit guide corroborates the component roles. The applied study revision remains open.'))
    return g

def render_page():
    graph = protocol_graph()
    dna = graph.sequencing['dna_sequencing_pool']
    rna_id = next(material_id for material_id in graph.sequencing
                  if material_id != 'dna_sequencing_pool')
    rna = graph.sequencing[rna_id]
    return "\n".join((
        head("NOMe-HiC"), '<main class="wrap"><h1>NOMe-HiC</h1>',
        '<p><a href="01_nome_hic.html">Research notes</a></p>',
        info('Private preview. NOMe-HiC pairs a bisulfite-treated DNA contact library with a '
             'separate RNA library from the same preparation.'),
        '<h2>Sequencing readout</h2>',
        '<h3>DNA library</h3>',
        sp.read_spec_table(
            (sp.read_spec(role, dna.read_lengths[role],
                          'One end of a bisulfite-treated contact fragment', 'include')
             for role in dna.acquired_roles), dna.limitation),
        info('Use the two mapped positions to infer chromatin contacts. Use the same library’s '
             'base calls to estimate HCG methylation and GCH accessibility. The analysis excludes '
             'GCG from these two assignments because either methylation source could contribute.'),
        panel(graph.materials['dna_sequencing_pool'].state.rows(),
              caption='INFERRED — selected DNA library. PCR encodes converted-parent sequence '
                      'and adds indexed ends whose occupied primer and index positions remain open.'),
        '<h3>RNA library</h3>',
        sp.read_spec_table(
            (sp.read_spec(role, f'{length} deposited',
                          'One end of a transcript-derived cDNA fragment', 'include')
             for role, length in RNA_IMR90_DEPOSIT.reads), rna.limitation),
        panel(graph.materials[rna_id].state.rows(),
              caption='INFERRED — separate RNA-derived library duplex. The read pair supports '
                      'transcript abundance estimates. Oligo sequences and exact contacts remain open.'),
        '<h2>Join biotin-filled DNA ends</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'contact_ligation_product',
                                                    stop_steps={'heat_inactivate'})),
        '<h2>Add the methylated adapter to captured DNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'stubby_ligate_product',
                                                    stop_steps={'repair_wash'})),
        '<h2>Convert the template and copy it by indexing PCR</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'bisulfite_product',
                                                    stop_steps={'resuspend_adapter_beads'})),
        workflow_panel(workflow_from_protocol_graph(graph, 'index_pcr_product',
                                                    stop_steps={'allocate_index_pcr'})),
        '<details><summary>Full DNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'dna_sequencing_pool')),
        '</details>',
        '<details><summary>Analytical check of the converted DNA</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'converted_dna_profile', stop_steps={'allocate_converted_dna_qc'}), reference=True),
        '</details>',
        '<details><summary>Separate RNA library preparation</summary>',
        info('The historical MagMAX guide corroborates RNA binding, DNase processing '
             'and rebinding reagent roles. The study applies these to its separately '
             'allocated nuclei and retains the same Silane beads for recapture. '
             '<a href="https://documents.thermofisher.com/TFS-Assets/LSG/manuals/'
             'MAN0015877_MagMAX_FFPE_DNA_RNA_Ultra_UG.pdf">MagMAX guide, Rev. D.0</a>.'),
        workflow_panel(workflow_from_protocol_graph(graph, rna_id, stop_steps={'split_branches'})),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();d=FootprintedDNA('AGCGCC',(2,)).footprint((2,4))
    c('footprinting retainsoriginalsequence',d.sequence,'AGCGCC')
    c('physicalconversion protectsselectedmarksbutnotunmarkedC',d.converted(),'AGCGCU')
    c('analysisGCHsubsetdoesnotdeleteGCGmarkedC',(d.gch_positions(),d.installed_gpc_c),((4,),(2,4)))
    try:d.footprint((5,));bad=False
    except ValueError:bad=True
    c('GpCconstructorrejectsunqualifiednonGpCsite',bad,True)
    g=protocol_graph();c('methylfootprinting followscontactligation',tuple(g.steps).index('footprint')>tuple(g.steps).index('contact_ligation'),True)
    c('DNA/RNAseparationisphysicalsplit',g.steps['split_branches'].outputs,('rna_nuclei','dna_nuclei'))
    c('RNArecaptureaddsconditionswithoutfreshSilane', 'rna_recapture_beads' not in g.materials and 'rna_recapture_binding_conditions' in g.materials,True)
    c('SAMdonornotinDNAsequenceobject',g.materials['sam'].kind,K.MOLECULAR)
    c('Second footprint phase consumes the first preparation',g.steps['footprint'].inputs[0].material,g.steps['footprint_first'].outputs[0])
    c('Second phase adds fresh SAM without a duplicate first-dose input',tuple(p.material for p in g.steps['footprint'].inputs if p.role is R.STRUCTURAL),('sam_second',))
    c('RNA kit receives the selected10ng stock contribution',g.steps['rna_library'].inputs[0].material,'rna_10ng')
    rna_id = next(material_id for material_id in g.sequencing
                  if material_id != 'dna_sequencing_pool')
    c('Both selected IMR90 deposits store fixed 150-base mates',
      (g.sequencing['dna_sequencing_pool'].deposited_reads[0].reads,
       g.sequencing[rna_id].deposited_reads[0].reads, g.sequencing[rna_id].read_lengths),
      ((('Read 1', 150), ('Read 2', 150)), (('Read 1', 150), ('Read 2', 150)), {}))
    p=Source(sources_root()/'nome-hic__10.1186+s13059-023-02889-x'/'s13059-023-02889-x_supp_13059_2023_2889_MOESM1_ESM.pdf.txt','get_sources --slugs nome-hic__10.1186+s13059-023-02889-x; originalSIp3rendered')
    if have(c,p,label='publishedallocation'):
        t=p.path.read_text();c('literalSIallocationretained','300µL for RNA-seq library preparation, 1200µL for whole-genome bisulfite' in t,True)
    c.report()
if __name__=='__main__':selftest()
