"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, protocol_graph_panels, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), conditions=(), geometry=None, state=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.LIGATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    inputs.extend((condition, R.CONDITION) for condition in conditions)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.LIGATION:
        if not structural:
            raise ValueError(f"{key} requires the source adapter input")
        kwargs['geometry'] = geometry or AdapterLigationGeometry.unavailable(
            'The selected RNA and separately declared historical RTA stock enter ligation. '
            'The RTA termini and occupied junction remain unresolved.',
            x.state, *(adapter.state for adapter in structural))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR, state=x.state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def check_rna_integrity(g, x):
    source = 'Published RNA preparation, PMC8599856 JATS 61 and Supplementary Figure S1a'
    kept = g.product('rna_integrity_kept', 'RNA reserved for library preparation',
                     K.MOLECULAR, state=x.state)
    aliquot = g.product('rna_integrity_aliquot', 'Separate RNA quality-control aliquot',
                        K.QC, state=x.state)
    g.react('rna_integrity', 'Allocate an aliquot for the RNA integrity assay',
            S.SPLIT, ((x, R.TEMPLATE),), (kept, aliquot), source=source)
    analyzer = g.input('rna_bioanalyzer', 'Agilent Bioanalyzer', K.CONDITION, source=source)
    result = g.product('rna_integrity_measured', 'Analytical total-RNA integrity trace', K.QC)
    assayed = g.product('rna_integrity_assayed', 'Assayed total-RNA aliquot', K.QC,
                        state=aliquot.state)
    g.react('assess_rna_integrity', 'Assess the aliquot on the Bioanalyzer',
            S.GENERIC, ((aliquot, R.TEMPLATE), (analyzer, R.CONDITION)), (result, assayed),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical RNA integrity trace.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Physical analytical material.'))
    g.declare_reviewed_scope((analyzer.id, 'assess_rna_integrity'), source)
    return kept

def quantify_library(g, library):
    retained = g.product('qubit_kept', 'Library retained for direct RNA sequencing',
                         K.MOLECULAR, state=library.state)
    aliquot = g.product('qubit_aliquot', '1 µL analytical library aliquot',
                        K.MOLECULAR, state=library.state)
    g.react('qubit', 'Reserve 1 µL of cleaned library for quantification',
            S.SPLIT, ((library, R.TEMPLATE),), (retained, aliquot))
    assay = g.input('qubit_dna_hs', 'Thermo Fisher Qubit DNA HS assay reagents', K.CONDITION)
    measured = g.product('qubit_measured', 'Library aliquot after the Qubit DNA HS measurement',
                         K.QC, state=aliquot.state)
    mass_estimate = g.product('library_mass_estimate', 'Qubit DNA HS result for the library preparation',
                              K.CONDITION)
    g.react('qubit_assay', 'Quantify the separate aliquot with the Qubit DNA HS assay',
            S.GENERIC, ((aliquot, R.ANALYTE), (assay, R.CONDITION)), (measured, mass_estimate),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Source analytical assay.'))
    return retained, mass_estimate

from dataclasses import dataclass
from illumina import P5, TRUSEQ_READ1

SOURCE='Published PMC8599856 Methods59–73/Results147/163; publishedTableS1 XLSXwholeadapterrows/underlinedRTAarm; supplementaryPDFidentity/Note1–2 only. Historical RNA002 revR overview read; actual study kit assignment open.'
PAGE_FILE = 'tera-seq.html'
RTA_SOURCE = 'Published Methods, TERA3 (PMC8599856 JATS line 69), and Supplementary Table S1.'
# Source TableS1 has this canonical base order, but it is an RNA adapter for ONT,
# not an Illumina primer or sample/cell identifier.
ADAPTER5=(P5+TRUSEQ_READ1[4:]).replace('T','U')
RNA3='GUGUCAGUCACUUCCAGC'
DNA3='GG'
RTA_TOP='GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC'
RTA_CORE='GGCTTCTTCTTGCTCTTAGG'
RTA_BOTTOM='GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCCCGCTGGAAGTGACTGACAC'

@dataclass(frozen=True)
class MixedAdapter:
    rna:str=RNA3
    dna:str=DNA3
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or not self.dna or set(self.dna)-set('ACGT'):raise ValueError('Explicit ordered RNA and DNA blocks required')
    def scene(self):
        sc=Scene();sc.strand('adapter3',[Segment('Source RNA block',self.rna,note='Ribonucleosides'),Segment('Source last two DNA bases',self.dna,note='Deoxyribonucleosides')],mod5='phosphate');return sc
    def flatten_as_dna(self):raise ValueError('Source adapter is mixed RNA/DNA, not ordinary DNA')

def adapter5_scene(hydroxyl=False):
    sc=Scene();sc.strand('adapter5',[Segment('Source58ntRNA',ADAPTER5,note='Source TableS1 allRNA; identical Illumina-like base order does not confer Illumina use')],mod5='photocleavable biotin',mod3='phosphate' if hydroxyl else '');return sc

def five_ligation_reference(*, hydroxyl=False):
    """Show the source-qualified donor and acceptor for an eligible transcript."""
    pre = adapter5_scene(hydroxyl)
    adapter = pre.strands['adapter5'].segs[0]
    target = role('native transcript; internal RNA sequence unassigned')
    substrate_end = 'hydroxyl' if hydroxyl else 'monophosphate'
    adapter_end = 'phosphate' if hydroxyl else 'hydroxyl'
    pre.strand('native RNA', [target], mod5=substrate_end)
    pre.ligation_end('adapter5', adapter.name, kind='single-strand', polarity='3-prime',
                     owner='adapter', text=f'Adapter RNA 3′ {adapter_end}')
    pre.ligation_end('native RNA', target.name, kind='single-strand', polarity='5-prime',
                     owner='substrate', text=f'Eligible native RNA 5′ {substrate_end}')
    geometry = AdapterLigationGeometry.known(
        'single-strand', pre,
        statement=f'TERA-Seq Methods and Supplementary Table S1 specify the adapter '
                  f'3′ {adapter_end} and eligible transcript 5′ {substrate_end}.')
    product = Scene()
    product.strand('5′ tagged RNA', [adapter, target], mod5='photocleavable biotin',
                   label='Representative 5′ adapter-bearing native RNA')
    product.junction('5′ tagged RNA', adapter.name, target.name, 'sealed adapter–RNA junction')
    return geometry, product


def rta_top_parts():
    return [Segment('Known duplex core', RTA_CORE),
            Segment('Source top3primeextension', RTA_TOP[len(RTA_CORE):])]


def rta_bottom_parts():
    tail=revcomp((RNA3+DNA3).replace('U','T'))
    core_partner=revcomp(RTA_CORE)
    if not RTA_TOP.startswith(RTA_CORE) or not RTA_BOTTOM.endswith(core_partner+tail):
        raise ValueError('Source duplex/adapter-binding arms disagree')
    lead=RTA_BOTTOM[:-len(core_partner+tail)]
    return [Segment('Source bottom5primeextension', lead),
            Segment('Core complement', core_partner),
            Segment('Underlined adapter-binding3primearm', tail)]


def rta_scene():
    sc=Scene()
    sc.strand('top',rta_top_parts(),mod5='phosphate')
    sc.anneal('bottom',rta_bottom_parts(),to='top',pair=('Core complement','Known duplex core'),
              unpaired=('Source bottom5primeextension','Underlined adapter-binding3primearm'))
    return sc


def assemble_rta(graph):
    top = Scene()
    top.strand('RTA top', rta_top_parts(), mod5='phosphate')
    bottom = Scene()
    bottom.strand('RTA bottom', rta_bottom_parts())
    top_stock = graph.input('rta_top', 'Phosphorylated custom RTA top oligo',
                            K.OLIGO, state=top, source=RTA_SOURCE)
    bottom_stock = graph.input('rta_bottom', 'Custom RTA bottom oligo with 3′ priming arm',
                               K.OLIGO, state=bottom, source=RTA_SOURCE)
    buffer = graph.input('rta_annealing_buffer',
                         '1× annealing buffer with Tris–HCl pH 8.0, NaCl and EDTA',
                         K.CONDITION, source=RTA_SOURCE)
    programme = graph.input('rta_annealing_programme',
                            'Equal oligo volumes, 95 °C for 10 minutes, slow cooling to room temperature',
                            K.CONDITION, source=RTA_SOURCE)
    duplex = graph.product('rta', 'Annealed custom RTA stock', K.ADAPTER,
                           state=rta_scene(), source=RTA_SOURCE)
    graph.react('assemble_rta', 'Anneal the two custom RTA oligos and cool to room temperature',
                S.HYBRIDIZATION, ((top_stock,R.TEMPLATE),(bottom_stock,R.STRUCTURAL),(buffer,R.CONDITION),
                                  (programme,R.CONDITION)),
                (duplex,), changes_molecule=False, source=RTA_SOURCE)
    use = graph.product('rta_ligation_aliquot', 'Annealed RTA aliquot selected for ligation',
                        K.ADAPTER, state=duplex.state, source=RTA_SOURCE)
    reserve = graph.product('rta_storage', 'Other annealed RTA aliquots stored at −20 °C',
                            K.ADAPTER, state=duplex.state, source=RTA_SOURCE)
    graph.react('allocate_rta', 'Aliquot annealed RTA for use and frozen storage',
                S.SPLIT, ((duplex, R.TEMPLATE),), (use, reserve),
                changes_molecule=False, source=RTA_SOURCE)
    graph.mark_terminal(Terminal(reserve.id, Disposition.STORED, 'Source −20 °C stock outside this reaction.'))
    graph.declare_reviewed_scope(('rta_top', 'rta_bottom', 'rta_annealing_buffer', programme.id, 'assemble_rta',
                                  'allocate_rta', use.id, reserve.id), RTA_SOURCE)
    return use


NATIVE_RNA = 'selected native RNA; internal sequence unassigned'


def native_three_parts(*, both=False):
    five = list(adapter5_scene().strands['adapter5'].segs) if both else []
    return [*five, role(NATIVE_RNA),
            *MixedAdapter().scene().strands['adapter3'].segs]


def mark_five_junction(sc, strand):
    sc.junction(strand, 'Source58ntRNA', NATIVE_RNA, 'sealed 5′ adapter–RNA junction')


def tagged_three_scene(*, both=False):
    sc=Scene()
    sc.strand('3′ adapted RNA',native_three_parts(both=both),mod3='OH',
              mod5='photocleavable biotin' if both else '',
              label='representative native RNA carrying the mixed 3′ adapter')
    sc.junction('3′ adapted RNA',NATIVE_RNA,'Source RNA block','sealed 3′ RNA–adapter junction')
    if both:
        mark_five_junction(sc,'3′ adapted RNA')
    return sc


def three_ligation_geometry(stock):
    sc = deepcopy(stock)
    sc.strand('RNA',[role('eligible native RNA with 3′-OH')],mod3='OH')
    sc.ligation_end('adapter3','Source RNA block',kind='single-strand',polarity='5-prime',owner='adapter',
                    text='RNA adapter 5′ phosphate')
    sc.ligation_end('RNA','eligible native RNA with 3′-OH',kind='single-strand',polarity='3-prime',
                    owner='substrate',text='native RNA 3′ hydroxyl')
    return AdapterLigationGeometry.known('single-strand',sc,
        statement='Table S1 prints a 5′-phosphorylated RNA/DNA adapter. T4 RNA ligase 1 joins its '
                  'RNA 5′ end to an eligible native RNA 3′ end.')


def splinted_rta_scene(*, sealed=False, copied=False, both=False, retained=None):
    sc=Scene()
    native = (native_three_parts(both=both) if retained is None
              else retained.strands['3′ adapted RNA'].segs)
    top=rta_top_parts()
    bottom=rta_bottom_parts()
    sc.strand('native strand',[*native,*top] if sealed else native,
              label=('local native RNA–RTA hybrid window' if copied else
                     'one sealed native RNA–RTA molecule' if sealed else 'native RNA with mixed 3′ adapter'),
              mod3='' if sealed else 'OH', mod5='photocleavable biotin' if both else '')
    sc.junction('native strand', NATIVE_RNA, 'Source RNA block', 'retained 3′ RNA–adapter junction')
    if both:
        mark_five_junction(sc,'native strand')
    unpaired = ['Source bottom5primeextension']
    if copied:
        extension = role('copied cDNA extent unassigned')
        bottom.append(extension)
        unpaired.append(extension.name)
    sc.anneal('splint',bottom,to='native strand',
              pair=('Underlined adapter-binding3primearm','Source RNA block'),
              unpaired=unpaired,
              label='RTA-primed cDNA on the native RNA' if copied else 'custom RTA bottom strand')
    if sealed:
        sc.junction('native strand','Source last two DNA bases','Known duplex core',
                    'sealed DNA–DNA junction')
    else:
        sc.anneal('RTA top',top,to='splint',pair=('Known duplex core','Core complement'),
                  above=True,mod5='phosphate',label='separate DNA donor')
        sc.ligation_end('RTA top','Known duplex core',kind='splinted',polarity='5-prime',owner='adapter',
                        text='RTA top 5′ phosphate at the nick')
        sc.ligation_end('native strand','Source last two DNA bases',kind='splinted',polarity='3-prime',
                        owner='substrate',text='mixed adapter DNA 3′ end at the nick')
    return sc


def affinity(g,key,x,label,*,retained):
    beads = g.input(key + '_beads', label, K.SELECTION)
    k = g.product(key + '_kept', retained, K.MOLECULAR, state=x.state)
    w = g.product(key + '_removed', 'Physically separated fraction; partition unquantified', K.WASTE)
    g.react(key,label,S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(k,w))
    g.discard(w,'Physical capture separation; no perfect biological specificity assumed')
    return k


def capture_polya(g, rna):
    source = ('Published TERA-Seq RNA preparation and reagent table (PMC8599856, '
              'JATS lines 61 and 233); Thermo Fisher Dynabeads Oligo(dT)25, cat. 61002.')
    oligo = Segment('Bead-bound oligo(dT)25', 'T' * 25)
    stock = Scene()
    stock.strand('capture DNA', [oligo], label='DNA covalently attached to the beads')
    beads = g.input('polya_beads', 'Dynabeads Oligo(dT)25', K.SELECTION,
                    state=stock, source=source)
    tail = Segment('Representative poly(A) contact', 'A' * 25, inferred=True)
    contact = Scene()
    contact.strand('RNA', [Segment('RNA body and any upstream tail', 'X' * 16,
                                   placeholder=True), tail], label='Captured polyadenylated RNA')
    contact.anneal('capture DNA', [oligo], to='RNA', pair=(oligo.name, tail.name),
                   label='Bead-bound DNA in a representative pairing register')
    bound = g.product('polya_kept', 'Bead-associated poly(A) RNA preparation',
                      K.MOLECULAR, state=contact)
    liquid = g.product('polya_removed', 'Separated liquid fraction', K.WASTE)
    g.react('polya', 'Capture polyadenylated RNA on Dynabeads Oligo(dT)25',
            S.AFFINITY_CAPTURE, ((rna, R.TEMPLATE), (beads, R.SELECTION)),
            (bound, liquid), source=source)
    g.discard(liquid, 'Separated capture liquid; exact partition remains open.')
    g.declare_reviewed_scope(('polya_beads', 'polya'), source)
    return bound


def deplete_abundant_rnas(g, rna):
    source = 'TERA-Seq RNA preparation and rRNA subtraction; cited Akron3 Methods (ref. 9)'
    probes = g.input('depletion_probes', 'Biotinylated antisense DNA probes for rRNA and '
                     'abundant small noncoding RNA', K.OLIGO,
                     state=scene('probes','[exact study probe inventory unassigned]'))
    local_duplex = Scene()
    local_duplex.strand('target RNA', [Segment('selected RNA target', 'NNNN', placeholder=True,
                                           note='Exact sequence and paired extent unassigned')])
    local_duplex.anneal('antisense DNA', [Segment('selected antisense DNA probe', 'NNNN',
                                                 placeholder=True)],
                        to='target RNA', pair=('selected antisense DNA probe', 'selected RNA target'),
                        label='Representative biotinylated probe–RNA duplex')
    hybridized = g.product('depletion_hybridized', 'RNA and DNA probe mixture with target '
                           'hybrids and unbound material', K.MOLECULAR, state=local_duplex)
    g.react('depletion_hybridize', 'Anneal biotinylated DNA probes to target RNAs',
            S.HYBRIDIZATION, ((rna, R.TEMPLATE), (probes, R.STRUCTURAL)), (hybridized,),
            source=source)
    beads = g.input('deplete_beads', 'Streptavidin magnetic beads', K.SELECTION, source=source)
    depleted = g.product('deplete_kept', 'Retained liquid RNA fraction after subtraction',
                         K.MOLECULAR, state=rna.state)
    removed = g.product('deplete_removed', 'Separated bead fraction with captured hybrids',
                        K.WASTE, state=local_duplex)
    g.react('deplete', 'Separate the bead-associated hybrids and retain the RNA eluate',
            S.AFFINITY_CAPTURE, ((hybridized,R.TEMPLATE),(beads,R.SELECTION)),
            (depleted,removed), source=source)
    g.discard(removed, 'The captured hybrid class belongs to the removed bead fraction. '
                       'Incomplete subtraction and carryover remain possible.')
    g.declare_reviewed_scope(('depletion_probes','depletion_hybridize','deplete_beads','deplete'),
                             source)
    return depleted


def protocol_graph_for(mode='both'):
    if mode not in {'5p','5oh','cap','cap_5p','tera3','both'}:raise ValueError('Explicit source TERA branch required')
    g=ProtocolGraph('TERA-seq '+mode+' — selected published path',authority=SOURCE,representation='published_instance')
    preparation = 'Published TERA-Seq Methods, RNA preparation (PMC8599856 JATS line 61).'
    cells = g.input('hela_cells', 'HeLa cells for the selected human library', K.MOLECULAR,
                    primary=True, source=preparation)
    trizol = g.input('trizol', 'TRIzol used for immediate lysis and RNA extraction',
                     K.CONDITION, source=preparation)
    extracted = g.product('extracted_total_rna', 'HeLa total RNA recovered after TRIzol extraction',
                          K.MOLECULAR)
    g.react('extract_total_rna', 'Lyse cells immediately in TRIzol and extract total RNA',
            S.EXTRACTION, ((cells, R.TEMPLATE), (trizol, R.CONDITION)), (extracted,),
            source=preparation)
    dnase = g.input('dnase', 'Source DNase treatment delegated to Akron-seq (reference 43)',
                    K.CATALYST, source=preparation)
    x = g.product('total_rna', 'DNase-treated HeLa total RNA before integrity assessment',
                  K.MOLECULAR)
    g.react('digest_residual_dna', 'Treat the recovered total RNA with DNase',
            S.DIGESTION, ((extracted, R.TEMPLATE), (dnase, R.CATALYST)), (x,),
            source=preparation, reason='The defining Methods delegate the DNase preparation '
                                      'to reference 43. The schematic does not assign stock composition.')
    g.declare_reviewed_scope((cells.id, trizol.id, 'extract_total_rna', dnase.id,
                              'digest_residual_dna'), preparation)
    x = check_rna_integrity(g, x)
    if mode in {'tera3','both'}:
        prep_source = 'Published TERA-Seq RNA preparation, PMC8599856 JATS line 61'
        depletion_input = g.product('depletion_input', 'Approximately 100–130 µg total RNA for subtraction',
                                    K.MOLECULAR, source=prep_source)
        remainder = g.product('untransferred_total_rna', 'Unassigned remainder of extracted total RNA',
                              K.MOLECULAR, source=prep_source)
        g.react('allocate_depletion_rna', 'Allocate total RNA to abundant-RNA subtraction',
                S.SPLIT, ((x,R.TEMPLATE),), (depletion_input,remainder),
                changes_molecule=False, source=prep_source)
        g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                                 'The paper gives the depletion input range and leaves total recovery unassigned.'))
        g.declare_reviewed_scope(('allocate_depletion_rna',),prep_source)
        x = deplete_abundant_rnas(g, depletion_input)
    else:
        x = capture_polya(g, x)
    if mode=='cap':
        x=op(g,'cip',x,'OnbeadQuickCIPdephosphorylation',S.DEPHOSPHORYLATION,reagent='QuickCIP/historicalconditionsunreviewed',product='Noncappedaccessible5Pclassesdephosphorylated; cappedRNAandotherclassesretained')
        x = clean(g, 'cip_wash', x, 'Wash the retained oligo(dT) beads three times with Washing Buffer B')
        x = clean(g, 'cip_thermopol_exchange', x,
                  'Exchange the retained beads into 1× ThermoPol before RppH treatment')
        g.declare_reviewed_scope(('cip_wash_condition', 'cip_wash',
                                  'cip_thermopol_exchange_condition', 'cip_thermopol_exchange'),
                                 'Published capped-RNA TERA protocol, JATS line 67.')
    if mode in {'cap','cap_5p','both'}:
        decapped = Scene()
        decapped.strand('selected RNA', [role('Previously capped native RNA')],
                        label='Decapped RNA eligible for 5′ ligation', mod5='monophosphate')
        x=op(g,'decap',x,'RppH37C70min200ul' if mode!='both' else 'RppH37C75min350ul',
             S.END_REPAIR,reagent='RppH/Thermopolbuffer;20ulstockfor5TERAor35ulforboth',
             product='Decapped RNA among other retained end classes and reaction components',
             state=decapped)
        x=op(g,'edta',x,'Source1ul500mMEDTAquench',S.QUENCHING,reagent='SourceEDTA',
             state=x.state)
        x=clean(g,'decap_clean',x,'SourceRNACleanXP1x/20ulelution' if mode=='both' else 'ThreeWashingBufferB/oneRNL1bufferwash')
    if mode!='tera3':
        a=g.input('five_adapter','Published5primePCBio58ntRNA'+('/3PhosforRtcB' if mode=='5oh' else ';free3primeRNAterminus'),K.ADAPTER,state=adapter5_scene(mode=='5oh'))
        geometry, state = five_ligation_reference(hydroxyl=mode == '5oh')
        x=op(g,'five_ligation',x,'RtcB joins the 3′-phosphorylated adapter to 5′-OH RNA on beads' if mode=='5oh' else ('T4RNL1 37C3h7.5percentPEG' if mode=='both' else 'OnbeadT4RNL1 37C3h12.5percentPEG'),
             S.LIGATION,reagent='RtcB/sourcebuffer' if mode=='5oh' else 'T4RNAligase1/sourcePEGbuffer',
             structural=(a,),product='5′-adapted RNA classes with unligated RNA, adapter and reagents',
             geometry=geometry,state=state)
        if mode=='both':
            x=affinity(g,'five_capture',x,'MyOneC1streptavidincaptureof5prime-adaptedRNA',retained='PCBio-associatedRNA/beadswithcarryover; actualunboundmaterialseparated')
            x = clean(g, 'five_wash', x, 'Wash captured RNA on its beads three times with BW Buffer')
            x = clean(g, 'five_reaction_wash', x,
                      'Exchange the retained beads into RNA ligation Reaction Buffer before 3′ ligation')
        else:
            x=clean(g,'five_wash',x,'ThreeWashingBufferBwashes; retainedpolyAbeadfraction')
            x = clean(g, 'five_release', x, 'Elute RNA from oligo-dT beads in water at 75 °C')
            rebound_label = ('Capture the water eluate on 1.8× RNAClean XP' if mode == '5p'
                             else 'Capture the water eluate on RNAClean XP')
            x = affinity(g, 'five_rna_clean', x, rebound_label,
                         retained='RNA retained on the cleanup beads before water elution')
            volume = ' in 9.5 µL water' if mode == '5p' else ' in RNase-free water'
            x = clean(g, 'five_rna_elute', x, 'Elute the bead-retained RNA' + volume)
    if mode in {'tera3','both'}:
        a=g.input('three_adapter','Published5primephosphate18RNA+2DNAadapter',K.ADAPTER,state=MixedAdapter().scene(),chemical_state=MixedAdapter())
        x=op(g,'three_ligation',x,'T4RNL1 37C3h'+('12.5percentPEGonbeads' if mode=='both' else '7.5percentPEGsolution'),S.LIGATION,reagent='T4RNAligase1/sourcePEGbuffer',structural=(a,),product='3′-adapted RNA classes plus unligated RNA, adapter and reagents',
             geometry=three_ligation_geometry(a.state),state=tagged_three_scene(both=mode=='both'))
        if mode=='both':
            x=clean(g,'three_wash',x,'ThreeBWwashes')
            x = clean(g, 'release', x, 'Elute RNA from streptavidin beads in 50 µL formamide/EDTA')
            x = affinity(g, 'release_rna_clean', x, 'Capture released RNA on 1.8× RNAClean XP',
                         retained='Doubly adapted RNA on RNAClean XP beads before water elution')
            x = clean(g, 'release_rna_elute', x, 'Elute adapted RNA in 9.5 µL nuclease-free water')
        else:x=clean(g,'three_clean',x,'1xRNACleanXP/9.5ulelution')
        rta=assemble_rta(g)
    else:rta=g.input('rta','HistoricalRNA001/002 RTAstock;wholegeometryunreviewed',K.ADAPTER,state=scene('rta','[historical RTA]'))
    custom_rta = mode in {'tera3','both'}
    geometry = None
    if custom_rta:
        retained_three = x.state
        geometry = AdapterLigationGeometry.known(
            'splinted', splinted_rta_scene(both=mode=='both', retained=retained_three),
            statement='The written 20-base RTA bottom arm pairs across the mixed 3′ adapter. '
                      'The nick lies at the mixed adapter’s DNA 3′ end and the phosphorylated '
                      '5′ end of the RTA top strand.')
    rta_buffer = g.input('rta_ligation_buffer', 'NEB 1× Quick ligase buffer',
                         K.CONDITION, source='Published TERA-Seq Methods, JATS lines 65, 69 and 71')
    rta_incubation = g.input('rta_ligation_incubation', '15 min at 30 °C for RTA ligation',
                             K.CONDITION, source='Published TERA-Seq Methods, JATS line 65')
    g.declare_reviewed_scope((rta_buffer.id, rta_incubation.id),
                             'Published TERA-Seq Methods JATS line 65; carried into lines 69 and 71')
    x=op(g,'rta_ligation',x,'Ligate RTA with source T4 DNA ligase',S.LIGATION,
         reagent='T4 DNA ligase', structural=(rta,), conditions=(rta_buffer, rta_incubation),
         product='RTA-associated RNA classes plus other RNA, adapters and reagents',
         geometry=geometry, state=(splinted_rta_scene(sealed=True, both=mode=='both', retained=retained_three)
                                   if custom_rta else x.state))
    # RTA supplies the RT primer in the same ligation preparation.
    rt_template = g.product('rt_template', 'RTA-associated RNA in the prepared mixture',
                            K.MOLECULAR, state=x.state)
    primer_state = None
    if custom_rta:
        primer_state = Scene()
        primer_state.strand('RTA bottom', rta_bottom_parts(),
                            label='The same custom RTA bottom strand supplies the RT primer')
    rt_primer = g.product('rt_primer', 'Co-present RTA priming strand; same supplied adapter',
                          K.OLIGO, state=primer_state,
                          source=RTA_SOURCE if custom_rta else None)
    g.react('rt_components', 'Use the RNA template and RTA primer from the same preparation',
            S.GENERIC, ((x,R.TEMPLATE),), (rt_template,rt_primer), changes_molecule=False)
    hybrid = (splinted_rta_scene(sealed=True, copied=True, both=mode=='both', retained=retained_three)
              if custom_rta else deepcopy(rt_template.state))
    if not custom_rta:
        hybrid.strand('companion cDNA', [role('First-strand cDNA; copied interval unassigned')],
                      label='Companion cDNA of the reported hybrid', rev=True)
        hybrid.note(next(iter(hybrid.strands)),
                    'The retained prep carries RTA. Its historical strand register remains open.')
    x = op(g, 'rt', rt_template, 'Extend the RTA primer on the native RNA',
           S.REVERSE_TRANSCRIPTION, reagent='Source SuperScript III',
           structural=(rt_primer,), state=hybrid,
           product='Native RNA with companion cDNA and other reaction components')
    x = affinity(g, 'rt_clean', x, 'Recover the RNA/cDNA hybrid on RNAClean XP beads',
                 retained='RNA/cDNA hybrid associated with cleanup beads')
    x = clean(g, 'rt_elute', x, 'Elute the RNA/cDNA hybrid in 20 µL nuclease-free water')
    motor = g.input('sequencing_adapter', 'Study nanopore sequencing adapter; commercial stock unassigned',
                    K.ADAPTER, state=scene('sequencing adapter', '[native motor adapter strands unresolved]'))
    geometry = AdapterLigationGeometry.unavailable(
        'The study describes ligating a sequencing adapter to the RTA-bearing RNA/cDNA hybrid. '
        'The historical RNA002 comparator names RMX and shows a hybrid before adapter attachment. '
        'The source used the RNA002 Guppy configuration for data processing; that setting '
        'does not identify the physical stock in this reaction. The junction and motor '
        'strand architecture remain open.',
        x.state, motor.state)
    motor_in_library = deepcopy(x.state)
    if custom_rta:
        motor_in_library.note(next(iter(motor_in_library.strands)),
                              'The sequencing adapter is attached to the preparation. '
                              'The receiving strand, junction and motor assembly remain unresolved.')
    motor_reaction_view = deepcopy(motor_in_library)
    motor_reaction_view.strand("unassigned library reaction material", [
        role("Possible unligated RNA, adapter and reaction components")
    ], label="Separate possible material before final bead recovery")
    motor_source = 'Published TERA-seq Methods, PMC8599856 lines 65, 69–73'
    motor_ligase = g.input('motor_adapter_reagent', 'T4 DNA ligase', K.CATALYST,
                           source=motor_source)
    motor_buffer = g.input('motor_adapter_buffer', 'Source 1× NEB Quick ligation buffer', K.CONDITION,
                           source=motor_source)
    motor_conditions = g.input('motor_adapter_incubation',
                               'Native sequencing adapter ligation at 30 °C for 15 min',
                               K.CONDITION, source=motor_source)
    motor_product = g.product('motor_adapter_product',
                              'Motor-adapter-associated native RNA/cDNA and reaction companions',
                              K.MOLECULAR, state=motor_reaction_view)
    g.react('motor_adapter', 'Attach sequencing adapter to the RTA-bearing hybrid (30 °C, 15 min)',
            S.LIGATION, ((x, R.TEMPLATE), (motor, R.STRUCTURAL), (motor_ligase, R.CATALYST),
                         (motor_buffer, R.CONDITION), (motor_conditions, R.CONDITION)), (motor_product,),
            geometry=geometry, source=motor_source)
    x = motor_product
    cleanup_source = ('Published TERA-seq Methods lines 65, 69–73; ONT RNA002 '
                      'DRS_9080_v2_revR_14Aug2019, steps 24–32 as a reference.')
    cleanup_beads = g.input('final_clean_beads', 'Source RNAClean XP beads', K.SELECTION,
                            source=cleanup_source)
    retained = g.product('final_bound', 'Native RNA/cDNA library retained with cleanup beads',
                         K.MOLECULAR, state=x.state)
    initial_liquid = g.product('final_unbound', 'Separated magnetic capture supernatant',
                               K.WASTE, inferred=True)
    g.react('final_capture', 'Capture the adapted library on RNAClean XP beads',
            S.AFFINITY_CAPTURE, ((x,R.TEMPLATE),(cleanup_beads,R.SELECTION)),
            (retained,initial_liquid), source=cleanup_source)
    g.discard(initial_liquid, 'The reference magnetic workup removes this liquid.')
    wash_buffer = g.input('final_wash_buffer', 'RNA002 reference Wash Buffer (WSB)',
                          K.CONDITION, source=cleanup_source, inferred=True)
    wash_steps = []
    for number in (1, 2):
        washed = g.product(f'final_washed_{number}', 'Library retained on washed beads',
                           K.MOLECULAR, state=retained.state, inferred=True)
        wash_waste = g.product(f'final_wash_waste_{number}', 'Separated reference wash liquid',
                               K.WASTE, inferred=True)
        wash_step = f'final_wash_{number}'
        g.react(wash_step, f'INFERRED — wash retained library on the beads ({number} of 2)',
                S.CLEANUP, ((retained,R.TEMPLATE),(wash_buffer,R.CONDITION)),
                (washed,wash_waste), source=cleanup_source)
        g.discard(wash_waste, 'The RNA002 reference procedure removes this wash liquid.')
        retained = washed
        wash_steps.append(wash_step)
    elution = g.input('final_clean_condition', 'Source 21 µL Elution Buffer',
                      K.CONDITION, source=cleanup_source)
    x = g.product('final_clean_kept', 'Recovered native RNA library eluate',
                  K.MOLECULAR, state=motor_in_library)
    residue = g.product('final_residual_beads', 'Used beads with possible retained RNA',
                        K.MOLECULAR, inferred=True)
    g.react('final_clean', 'Recover the adapted native RNA library in the eluate',
            S.EXTRACTION, ((retained,R.TEMPLATE),(elution,R.CONDITION)), (x,residue),
            source=cleanup_source)
    g.mark_terminal(Terminal(residue.id,Disposition.UNRESOLVED,
                             'Used beads remain outside the selected sequencing eluate.'))
    g.declare_reviewed_scope((
        'final_clean_beads', 'final_capture', 'final_wash_buffer',
        *wash_steps, 'final_clean_condition', 'final_clean',
    ), cleanup_source)
    x, mass_estimate = quantify_library(g, x)
    loading_source = 'Published TERA-seq Methods and discussion of sequencing bias, JATS lines 73 and 141.'
    lib = g.product('library', 'Native RNA library allocated to the MinION flow cell',
                    K.LIBRARY, state=x.state)
    reserve = g.product('library_loading_remainder', 'Recovered library outside the loading allocation, if any',
                        K.MOLECULAR)
    g.react('identity', 'Allocate the measured library by sample mass for flow-cell loading',
            S.SPLIT, ((x,R.TEMPLATE), (mass_estimate,R.CONDITION)), (lib, reserve),
            changes_molecule=False, source=loading_source,
            reason='The study describes loading by total sample mass. Exact loading mass, '
                   'remaining stock and historical running-buffer preparation are unassigned.')
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'Amount and fate of stock outside loading remain unassigned.'))
    acquisition = ('Published MinION R9.4 FLO-MIN106; 48- or 72-hour direct RNA runs from 3′ to 5′. '
                   'Each TERA-Seq library is prepared separately and goes to one flow cell '
                   '(Results, PMC8599856 line 197). Adapter detection and RNA selection are '
                   'downstream analysis.')
    if mode == 'both':
        acquisition += (' RunInfo identifies HeLa 5TERA3 replicate 1 as SRX9413821/SRR12961083, '
                        'a MinION single-read deposit. The workbook Reads sheet matches 1,721,453 spots. '
                        'The original SRA record gives variable lengths with mean 462.66 and '
                        'standard deviation 415.90 bases. '
                        'The reported untrimmed Guppy basecalling and later cutadapt steps describe processing; '
                        'they do not independently establish whether the submitted reads preserve a motor-proximal '
                        'interval. Historical kit and probe originals remain open.')
    flow_cell = g.input('minion_flow_cell', 'MinION with R9.4 FLO-MIN106 flow cell',
                        K.CONDITION, source=loading_source)
    loaded = g.product('loaded_library', 'Allocated native RNA library on the flow cell',
                       K.LIBRARY, state=lib.state)
    g.react('load_flow_cell', 'Load the allocated library on its own flow cell',
            S.GENERIC, ((lib, R.TEMPLATE), (flow_cell, R.CONDITION)), (loaded,),
            changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope((flow_cell.id, 'load_flow_cell', loaded.id), loading_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Basecall the native RNA signal with Guppy using FLO-MIN106 and '
                             'SQK-RNA002 parameters, then detect terminal adapter sequences with '
                             'Cutadapt. The basecaller setting does not assign the library reagent.'},
        limitation=acquisition))
    g.declare_reviewed_scope(('total_rna','rna_integrity'),
                             'Published TERA-Seq RNA preparation (PMC8599856 JATS line 61). The QC aliquot branches from the same DNase-treated RNA preparation.')
    if mode=='both':
        g.declare_reviewed_scope(
            ('decap_reagent','decap','edta_reagent','edta','decap_clean_condition','decap_clean',
             'five_adapter','five_ligation_reagent','five_ligation','five_capture_beads',
             'five_capture','five_wash_condition','five_wash','five_reaction_wash_condition',
             'five_reaction_wash','three_adapter',
             'three_ligation_reagent','three_ligation','three_wash_condition','three_wash',
             'release_condition','release','release_rna_clean_beads','release_rna_clean',
             'release_rna_elute_condition','release_rna_elute'),
            'Published 5TERA3 procedure (PMC8599856 JATS line 71) and Supplementary Table S1.')
    if custom_rta:
        g.declare_reviewed_scope(('rta_ligation_reagent','rta_ligation','rt_components',
                                  'rt_reagent','rt','rt_clean_beads','rt_clean','rt_elute_condition','rt_elute'),
                                 'Published TERA3/5TERA3 handoff (JATS lines 69–71), shared ligation and RT Methods (line 65), and Supplementary Table S1.')
        g.declare_reviewed_scope(('sequencing_adapter','motor_adapter_reagent','motor_adapter_buffer',
                                  motor_conditions.id,'motor_adapter',
                                  'qubit','qubit_dna_hs',
                                  'qubit_assay','identity','library'),
                                 'Published TERA3/5TERA3 handoff and common sequencing Methods (JATS lines 65, 69–73). This scope identifies the operation and run, with historical motor chemistry open.')
    g.add_source_item(SourceItem(
        'pending', 'Cited depletion procedure and historical nanopore motor interface',
        'The Akron3 Methods and Supplementary Table 2 support the precursor depletion approach. '
        'Published TERA Methods and Results also cite the detailed Akron-seq protocol '
        '(reference 43, DOI 10.1038/s41596-019-0151-9) for initial RNA preparation and depletion. '
        'Its applicable full text and study-specific probe membership remain open. '
        'The selected historical nanopore kit and exact motor interface remain unassigned.'))
    return g

def protocol_graph():return protocol_graph_for()


def render_page():
    from seqprimers import ReadContent, read_spec_table
    graph = protocol_graph()
    plan = graph.sequencing['loaded_library']
    start = graph.materials['decap_clean_kept']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('five_capture_kept', 'Tag and capture the original 5′ end',
         'The 5′ adapter marks the newly exposed end, and biotin retains the tagged RNA on beads.'),
        ('three_ligation_product', 'Tag the original 3′ end of the captured RNA',
         'The second adapter marks the opposite end of the same selected RNA molecule.'),
        ('rta_ligation_product', 'Join the custom RT adapter to the tagged RNA',
         'The adapter duplex supplies the retained primer for the companion cDNA.'),
        ('rt_product', 'Extend the RT primer on the doubly tagged RNA',
         'The RNA remains present in the hybrid and is the strand read by MinION.'),
        ('motor_adapter_product', 'Attach the commercial sequencing adapter',
         'The source reports attachment to the recovered preparation. '
         'The occupied junction and historical motor kit remain open.'),
        ('final_clean_kept', 'Recover the native RNA sequencing library',
         'The sequenced RNA retains both original-end tags after bead recovery.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head('TERA-Seq'),
        '<main class="wrap"><h1>TERA-Seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((ReadContent('Read 1', 'variable', 'Native RNA in the 3′-to-5′ direction',
                                    'Detect both terminal adapters to identify the transcript ends'),),
                        'The matched HeLa 5TERA3 archive stores one variable-length read per spot. '
                        'The companion cDNA is part of the preparation. The historical motor '
                        'kit and occupied contact remain open.'),
        '<h2>From the recovered RNA to the doubly tagged library</h2>',
        workflow_panel(route),
        '<details><summary>Full tagged RNA preparation and separate material outcomes</summary>',
        protocol_graph_panels(graph, private_preview=True, collapse_precursors=True),
        '</details>',
        '<details><summary>MinION acquisition and matched HeLa archive</summary>',
        info(plan.read_uses['Read 1']), info(plan.limitation),
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/SRR12961083">SRA HeLa 5TERA3 replicate 1</a></p>',
        '</details>',
        '<details><summary>Prepare the custom reverse-transcription adapter</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rta')),
        '</details>',
        '<details><summary>Total RNA integrity check</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rna_integrity_measured'), reference=True),
        '</details>',
        '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();a=protocol_graph_for('5p');b=protocol_graph_for('cap');h=protocol_graph_for('5oh')
    c('Bothendcaptureonlyafter5adapterligation',g.steps['five_capture'].inputs[0].material,'five_ligation_product')
    c('5TERAdoesnotinventstreptavidin5adapterenrichment','five_capture'in a.steps,False)
    c('Capped route exchanges washed beads into ThermoPol before decapping',
      (b.steps['cip_thermopol_exchange'].inputs[0].material, b.steps['decap'].inputs[0].material),
      ('cip_wash_kept', 'cip_thermopol_exchange_kept'))
    c('BothroutehasnoinventedCIP','cip'in g.steps,False)
    c('5OHroutehasnoinventeddecapping','decap'in h.steps,False)
    c('RNAretainedafterRT',g.steps['rt_clean'].inputs[0].material,'rt_product')
    c('RT primer is allocated from the RTA ligation, not a fresh stock',
      g.steps['rt_components'].inputs[0].material, 'rta_ligation_product')
    c('Motor ligation receives the recovered RTA-primed hybrid',
      g.steps['motor_adapter'].inputs[0].material, 'rt_elute_kept')
    c('Library retains the verified RNA/cDNA strands after the Qubit split',
      g.materials['library'].state.strands, g.materials['rt_product'].state.strands)
    try:MixedAdapter().flatten_as_dna();bad=False
    except ValueError:bad=True
    c('MixedadapterrejectsordinaryDNAcollapse',bad,True)
    c('Partialgraphcannotpublish',bool(g.publication_problems()),True)
    src=Source(sources_root()/'tera-seq__10.1093+nar+gkab713'/'nar_gkab713_supp_gkab713_supplemental_files_Supplementary_Table_1-Updated3.xlsx.txt','get_sources --slugs tera-seq__10.1093+nar+gkab713')
    if have(c,src,label='publishedTableS1'):
        t=src.path.read_text();c('WholeRTAtoptranscription',RTA_TOP in t,True);c('WholeRTAbottomtranscription',RTA_BOTTOM in t,True);c('Source3PhosRtcBvariant','/3Phos/'in t,True);c('Sourcemixedadapterliteral','5Phos/rGrUrGrUrCrArGrUrCrArCrUrUrCrCrArGrCGG'in t,True)
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'sra-SRR12961083-full.xml',
                     'https://www.ncbi.nlm.nih.gov/sra/SRR12961083')
    if have(c, archive):
        record = ET.parse(archive.path)
        run = record.find(".//RUN[@accession='SRR12961083']")
        reads = run.findall('./Statistics/Read')
        c('Matched HeLa 5TERA3 archive stores one variable read per spot',
          (record.findtext('.//INSTRUMENT_MODEL'),
           [(int(read.get('count')), float(read.get('average')), float(read.get('stdev')))
            for read in reads]), ('MinION', [(1721453, 462.66, 415.90)]))
    c.report()
if __name__=='__main__':selftest()
