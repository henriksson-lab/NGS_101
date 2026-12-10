"""Protocol-owned source-qualified incomplete molecular graph."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, revcomp,
                      feature, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from pcr import PCRGeometry
from protocol_views import render_annotations
from protocol_model import role
from seqprimers import read_spec, read_spec_table

def clean(g,key,x,label,*,state=None,kept_kind=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered preparation; exact carryover unquantified',kept_kind or (K.LIBRARY if x.kind is K.LIBRARY else K.MOLECULAR),state=state)
    rest=g.product(key+'_rest','Actual physically separated workup fractions; no perfect molecular partition inferred',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,rest));g.discard(rest,'Actual source workup separation.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; precise geometry unassembled',catalyst=False,product=None,reason='Source operation known; internal molecular geometry and remnant fates unassembled.',molecular_reagent=False,additional=(),product_kind=K.MOLECULAR,state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else (K.MOLECULAR if molecular_reagent else K.CONDITION))
    out=g.product(key+'_product',product or label+'; accompanying physical reaction remnants retained',product_kind,state=state)
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else (R.STRUCTURAL if molecular_reagent else R.CONDITION)))+tuple(additional),(out,),reason=reason);return out

def oligo_scene(name,sequence,*,mod5='',mod3=''):
    sc=Scene();sc.strand(name,[Segment(name,sequence)],mod5=mod5,mod3=mod3);return sc


from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, ClosedCircle
from protocol_graph import Terminal,Disposition
SOURCE='VanDamme etal.2022 DOI10.1038/s41467-022-28602-3 publishedPMC8854666 Methods175–223/Fig2; publishedSI chemicalcharacterizationandSupplementaryFig1; reporting-summaryidentityonly.'
ADAPTER_BODY='AGATCGGAAGAGCGGTTCAG'
PAGE_FILE = 'sharc-exo.html'
@dataclass(frozen=True)
class CrosslinkedPair:
    chains:tuple[str,str]
    sites:tuple[int,int]
    five_ends:tuple[str,str]
    three_ends:tuple[str,str]
    def __post_init__(self):
        if len(self.chains)!=2 or len(self.sites)!=2 or any(not s or set(s)-set('ACGU') for s in self.chains) or any(type(i)is not int or not 0<=i<len(s) for s,i in zip(self.chains,self.sites)):raise ValueError('selected pair needs two actual RNA chains and explicit2OHcrosslink sites')
        if len(self.five_ends)!=2 or len(self.three_ends)!=2 or any(e not in {'OH','phosphate','unassigned'} for e in self.five_ends+self.three_ends):raise ValueError('explicit per-chain terminal chemistry required')
    def trim_selected(self,ends,retained_three_ends):
        # Caller-selected exonuclease retention bounds, not predicted RNaseR endpoints.
        if len(ends)!=2 or any(type(e)is not int or not i<e<=len(s) for s,i,e in zip(self.chains,self.sites,ends)):raise ValueError('retained3primebounds must preserve selectedcrosslink sites')
        kept=tuple(s[:e] for s,e in zip(self.chains,ends));released=tuple(s[e:] for s,e in zip(self.chains,ends))
        return CrosslinkedPair(kept,self.sites,self.five_ends,retained_three_ends),released
    def ligate_selected(self):
        # This selected source-compatible3OH/5P class joins suppliedchain1tochain2;
        # population polarity/alternative ligations/efficiency remainunassembled.
        if self.three_ends[0]!='OH' or self.five_ends[1]!='phosphate':raise ValueError('selected Rnl1 class requires explicit3OH and5phosphate partners, not inferred unknown ends')
        return JoinedRNA(self.chains[0]+self.chains[1],len(self.chains[0]),(self.sites[0],len(self.chains[0])+self.sites[1]))
@dataclass(frozen=True)
class JoinedRNA:
    sequence:str
    junction:int
    bridge_sites:tuple|None
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or not 0<self.junction<len(self.sequence):raise ValueError('selected ligatedRNA needs actual sequence andjunction')
        if self.bridge_sites is not None and (len(self.bridge_sites)!=2 or any(type(i)is not int or not 0<=i<len(self.sequence) for i in self.bridge_sites)):raise ValueError('actualcrosslinkpositionsrequired')
    def reverse_bridge_selected(self):
        if self.bridge_sites is None:raise ValueError('selected complete reversal requires an existingbridge')
        return replace(self,bridge_sites=None),'unassembled hydrolyzed crosslink-reagent residue products'
    def complementary_insert_reference(self):
        # A reference relation only, not an RT-primer-derived fullfirststrand or predictedRToutcome.
        return ''.join({'A':'T','C':'G','G':'C','U':'A'}[b] for b in self.sequence[::-1])

def adapter():
    sc=Scene();sc.strand('adapter',[Segment('body',ADAPTER_BODY),Segment('terminal_ddc','C',note='Actualsource3ddCcytidinenucleotide')],mod5='rApp',mod3='ddC:no3OH');sc.ligation_end('adapter','body',through='terminal_ddc',kind='single-strand',owner='adapter',polarity='5-prime');return sc

def prepare_p4p6_rna(graph):
    source = 'Published PMC8854666 Methods, In vitro SHARC-exo analysis of the P4–P6 RNA'
    template = Scene.duplex([
        Segment('Reported T7 promoter', 'TAATACGACTCACTATAG'),
        Segment('P4–P6 template region', 'XXX...XXX', placeholder=True),
    ], label='Purified P4–P6 transcription template with reported promoter')
    dna = graph.input('p4p6_transcription_template', 'PCR- and gel-purified P4–P6 DNA',
                      K.MOLECULAR, state=template, primary=True, source=source)
    polymerase = graph.input('p4p6_t7', 'T7 RNA polymerase in MEGAscript AM1334',
                             K.CATALYST, source=source)
    rna = graph.product('p4p6_transcript', 'Transcribed P4–P6 RNA and reaction companions',
                        K.MOLECULAR)
    graph.react('transcribe_p4p6', 'Transcribe the purified P4–P6 template',
                S.TRANSCRIPTION, ((dna, R.TEMPLATE), (polymerase, R.CATALYST)),
                (rna,), source=source)
    recovered = clean(graph, 'p4p6_rna', rna,
                      'Recover transcribed P4–P6 RNA from denaturing PAGE')
    graph.declare_reviewed_scope(('p4p6_transcription_template', 'p4p6_t7',
                                  'transcribe_p4p6', 'p4p6_rna_condition', 'p4p6_rna'), source)
    return recovered


def graph_for_branch(branch='vivo',trim=True):
    if branch not in {'vivo','p4p6'} or type(trim)is not bool:raise ValueError('actualsourcevivoorP4P6branch andtrimmingcontrolrequired')
    g=ProtocolGraph('SHARC-exo — '+branch+('/exo' if trim else '/noexo'),authority=SOURCE,representation='published_instance')
    if branch == 'p4p6':
        x = prepare_p4p6_rna(g)
        x=op(g,'refold',x,'SourceP4P6RNA90°C5min/ice/Mgaddition thenwarmingtoRT',S.THERMAL_TREATMENT,reagent='sourceP4P6refoldingbufferandMg2+')
    else:
        x = g.input('sample', 'Source HeLa or HEK293T cell population', K.MOLECULAR, primary=True)
    crosslink_environment=g.input('crosslink_environment','Actual source30minRT exposure; distinct concentration/control experiments, not one mixed dose',K.CONDITION)
    x=op(g,'crosslink',x,'SourceDPIcrosslink30minRT'+(';source0/5/12.5/25mMconditions' if branch=='vivo' else ';5µl50mMDPIinto45µlRNA;matchedDMSOcontrol'),S.CROSS_LINKING,reagent='Actual prepared CDI-activated dipicolinicacid(DPI)/DMSO molecular reagent; concentration/control choice unassigned in generic trace',molecular_reagent=True,additional=((crosslink_environment,R.CONDITION),),product='SelectedRNA2OHcrosslinkclasses plusmonoadducts/unmodifiedRNA/cellorbufferremnants; noexactdistance/site/yieldprediction')
    if branch=='vivo':
        x=clean(g,'cellwash',x,'Source crosslinksolutionremoval andtwicePBSwash')
        x=op(g,'lysis',x,'Source6MGuSCNlysis/manualshake/EDTA/PBS/needlepassage',S.EXTRACTION,reagent='sourceTNAextractionbuffers')
        x=op(g,'pk',x,'SourceProteinaseK1mg/ml37°C1h',S.DEPROTEINIZATION,catalyst=True,reagent='sourceProteinaseK',product='CrosslinkedRNAplusDNA/proteindigestionproducts/buffers; PKisnotphysicalremoval')
        x = clean(g, 'tna_precipitate', x, 'Precipitate total nucleic acids after proteinase K')
        x = clean(g, 'tna_wash_1', x, 'Wash the total nucleic acid pellet with ethanol')
        x = clean(g, 'tna_wash_2', x, 'Repeat the ethanol wash of the pellet')
        water = g.input('tna_water', 'Nuclease-free water for resuspension', K.CONDITION)
        dissolved = g.product('tna_resuspended', 'Resuspended total nucleic acids', K.MOLECULAR)
        g.react('tna_resuspend', 'Resuspend the washed pellet before DNase',
                S.GENERIC, ((x, R.TEMPLATE), (water, R.CONDITION)),
                (dissolved,), changes_molecule=False)
        x = dissolved
        g.declare_reviewed_scope((
            'tna_precipitate_condition', 'tna_precipitate', 'tna_wash_1_condition', 'tna_wash_1',
            'tna_wash_2_condition', 'tna_wash_2', 'tna_water', 'tna_resuspend',
        ), 'Published Methods, Extraction of crosslinked RNA, PDF text lines 1671–1684')
        x=op(g,'dnase',x,'SourceTURBODNase37°C20min',S.DIGESTION,catalyst=True,reagent='sourceTURBODNase',product='RNAplusDNAdigestionproducts/reagentsuntilsubsequentphysicalrecovery')
        x=clean(g,'rna_recover',x,'SourceNaOAc/phenol/isopropanolRNArecovery')
        g.declare_reviewed_scope((
            'sample', 'crosslink_environment', 'crosslink_reagent', 'crosslink',
            'cellwash', 'cellwash_condition', 'lysis', 'lysis_reagent', 'pk', 'pk_reagent',
            'dnase', 'dnase_reagent', 'rna_recover', 'rna_recover_condition',
        ), 'Published SHARC-exo Methods, Cell culture, In vivo crosslinking and Extraction of '
           'crosslinked RNA (PMC8854666 JATS lines 169–183); the cited extraction review '
           'does not establish any unstated study settings.')
    else:x=clean(g,'invitro_recover',x,'SourceP4P6RNAethanolprecipitation')
    mn=g.input('rnaseiii_mn','Actual5mM MnCl2 contribution',K.MOLECULAR)
    shortcut=g.input('rnaseiii_buffer','Actual1x supplied Shortcut buffer',K.CONDITION)
    x=op(g,'rnaseiii',x,'SourceRNaseIII/Mn2+37°C5minfragmentation',S.DIGESTION,catalyst=True,reagent='Actual10ul source RNaseIII catalyst',additional=((mn,R.STRUCTURAL),(shortcut,R.CONDITION)),product='CrosslinkedRNAfragmentcomplexes,unlinkedRNAandcleavageproductsretaineduntilworkup; exactendsunassembled')
    x=clean(g,'fragment_recover',x,'SourcephenolstopandNaOAc/GlycoBlue/ethanolrecovery')
    crosslinked_rna = Scene()
    crosslinked_rna.strand('recovered RNA class', [
        Segment('Gel-selected crosslinked RNA', '[partner identities and ligating ends unassigned]',
                placeholder=True),
    ])
    x=clean(g,'dd2d',x,'Source8%first/16%seconddenaturingureaMOPS2Dgels;exciseabovediagonal/gelcrushRNArecovery',
            state=crosslinked_rna)
    g.declare_reviewed_scope((
        'rnaseiii_mn', 'rnaseiii_buffer', 'rnaseiii_reagent', 'rnaseiii',
        'fragment_recover', 'fragment_recover_condition', 'dd2d', 'dd2d_condition',
    ), 'Published SHARC-exo Methods, RNA fragmentation and DD2D purification '
       '(PMC8854666 JATS lines 185–193).')
    if branch=='p4p6':
        selected=g.product('p4p6_selected_fraction','Source DD2D RNA aliquot selected for'+('RNaseR' if trim else 'noRNaseR')+' branch',K.MOLECULAR,state=x.state)
        companion=g.product('p4p6_companion_fraction','Paired source DD2D aliquot for'+('noRNaseR' if trim else 'RNaseR')+' comparison; separate physical material',K.MOLECULAR,state=x.state)
        g.react('p4p6_split','Published main221 divides DD2D RNA into two actual fractions',S.SPLIT,((x,R.TEMPLATE),),(selected,companion));g.mark_terminal(Terminal(companion.id,Disposition.UNRESOLVED,'Paired control library follows its separate graph_for_branch invocation; no aliquot duplicated into selected route.'));x=selected
    if trim:
        trim_atp=g.input('rnaser_atp','Actual5mM ATP molecular contribution to RNaseR',K.MOLECULAR)
        trim_buffer=g.input('rnaser_buffer','Actual1xRNaseR digestion buffer',K.CONDITION)
        x=op(g,'rnaser',x,'SourceRNaseR'+('45°C2/12/24h' if branch=='vivo' else '37°C2hP4P6fraction')+'; noexactcrosslink-to-stopdistanceimposed',S.DIGESTION,catalyst=True,reagent='Actual20U source RNaseR catalyst',additional=((trim_atp,R.STRUCTURAL),(trim_buffer,R.CONDITION)),product='SelectedtrimmedcrosslinkedRNAs plusreleasedresidueproducts/untrimmedRNAs/enzymes; noinstantphysicalpurification')
        x=clean(g,'trim_recover',x,'SourceNaOAc/GlycoBlue/ethanolrecoveryaftertrimming',
                state=crosslinked_rna)
        if branch == 'vivo':
            g.declare_reviewed_scope((
                'rnaser_atp', 'rnaser_buffer', 'rnaser_reagent', 'rnaser',
                'trim_recover', 'trim_recover_condition',
            ), 'Published SHARC-exo Methods, RNase R treatment (PMC8854666 JATS line 197).')
    lig=g.input('proximity_rnl1','Actual5ul sourceT4RNA ligase1 catalyst',K.CATALYST);y=g.product('proximity_mix','NewphosphodiesterjoinedRNAclassesretainchemicalcrosslinks,plusalternative/unligatedRNA/reagents',K.MOLECULAR)
    lig_atp=g.input('proximity_atp','Actual1ul0.1mM ATP contribution',K.MOLECULAR)
    lig_inhibitor=g.input('proximity_inhibitor','Actual1ulSuperaseIn contribution',K.MOLECULAR)
    lig_buffer=g.input('proximity_buffer','Actual2ul10xligation buffer',K.CONDITION)
    g.react('proximity_ligate','SourceRNAproximityligation BEFORE decrosslinking',S.PROXIMITY_LIGATION,((x,R.TEMPLATE),(lig,R.CATALYST),(lig_atp,R.STRUCTURAL),(lig_inhibitor,R.STRUCTURAL),(lig_buffer,R.CONDITION)),(y,),geometry=AdapterLigationGeometry.unavailable(
        'The retained crosslinked RNA fraction enters proximity ligation before crosslink reversal. '
        'The receiving ends, partner register and occupied junctions remain open.', x.state))
    stopped = op(g, 'prox_lig_heat_stop', y, 'Stop proximity ligation by heating',
                 S.QUENCHING, reagent='Two-minute boil',
                 product='Heat-stopped ligation mixture with precipitate still present')
    clarified = clean(g, 'prox_lig_clarify', stopped,
                      'Centrifuge and retain the RNA-containing supernatant')
    x = clean(g, 'lig_recover', clarified, 'Precipitate and recover RNA with ethanol')
    g.declare_reviewed_scope((
        'proximity_rnl1', 'proximity_atp', 'proximity_inhibitor', 'proximity_buffer',
        'proximity_ligate', 'prox_lig_heat_stop', 'prox_lig_heat_stop_reagent',
        'prox_lig_clarify', 'prox_lig_clarify_condition', 'lig_recover', 'lig_recover_condition',
    ), 'Published SHARC-exo Methods, Proximity ligation (PMC8854666 JATS line 201); '
       'the reagent additions and workup are explicit in the article. Native partner '
       'identities and occupied ends remain open.')
    borate = g.input('decrosslink_borate', 'Published 5× borate decrosslinking buffer, pH 11',
                     K.CONDITION)
    water = g.input('decrosslink_dilute_reagent', 'Nuclease-free water for the borate working mix',
                    K.CONDITION)
    diluted = g.product('decrosslink_dilute_product', 'Ligated RNA with crosslinks retained in the '
                        'diluted reaction mixture', K.MOLECULAR, state=x.state)
    g.react('decrosslink_dilute', 'Prepare the ligated RNA in 1× borate', S.GENERIC,
            ((x, R.TEMPLATE), (water, R.CONDITION), (borate, R.CONDITION)), (diluted,),
            changes_molecule=False)
    x = op(g, 'decrosslink', diluted, 'Reverse the RNA crosslinks at 45 °C for 2 h',
           S.CHEMICAL_CONVERSION, reagent='Heat treatment of the prepared borate mixture',
           product='RNA with new ligation junctions, released crosslink material and reaction companions')
    x=clean(g,'debridge_recover',x,'Sourceethanol/GlycoBluerecovery')
    g.declare_reviewed_scope(('decrosslink_borate', 'decrosslink_dilute_reagent', 'decrosslink_dilute',
                              'decrosslink_reagent', 'decrosslink', 'debridge_recover_condition',
                              'debridge_recover'),
                             'Published SHARC-exo Methods, Reverse crosslinking.')
    acceptor = Scene()
    insert = Segment('recovered RNA', '[exact insert and end occupancy unresolved]', placeholder=True)
    acceptor.strand('selected RNA end', [insert], mod3='OH')
    acceptor.ligation_end('selected RNA end', insert.name, kind='single-strand',
                          polarity='3-prime', owner='substrate')
    x = op(g, 'adapter_heat', x, 'Heat the recovered RNA and snap-cool before adding the adapter',
           S.THERMAL_TREATMENT, reagent='80 °C for 90 s, then ice',
           product='Heated and cooled recovered RNA preparation', state=acceptor)
    acceptor_parts = x.state.strands['selected RNA end'].segs
    a=g.input('ddc_adapter','Source/5rApp/AGATCGGAAGAGCGGTTCAG/3ddC/',K.ADAPTER,state=adapter())
    lig=g.input('adapter_rnl1','SourceT4RNAligase1RT3h',K.CATALYST)
    adapter_parts = a.state.strands['adapter'].segs
    ligated = Scene()
    ligated.strand('adapted RNA', [*acceptor_parts, *adapter_parts], mod3='ddC:no3OH',
                   label='Representative RNA with its 3′ adapter joined')
    ligated.junction('adapted RNA', insert.name, adapter_parts[0].name,
                     text='RNA–adapter phosphodiester junction')
    y=g.product('adapter_mix','RNA ligation mixture with adapted RNA, free adapter and other components',
                K.MOLECULAR,state=ligated)
    adapter_supplies=g.input('adapter_supplies','Actual2ulDMSO/5ulPEG8000/1ul0.1MDTT/1ulSuperaseIn; molecularinventory grouping, not premix',K.MOLECULAR)
    adapter_buffer=g.input('adapter_buffer','Actual2ul10xT4RNA ligase buffer',K.CONDITION)
    g.react('adapter_ligate','SourceadenylatedddCadapterligation',S.LIGATION,((x,R.TEMPLATE),(a,R.STRUCTURAL),(lig,R.CATALYST),(adapter_supplies,R.STRUCTURAL),(adapter_buffer,R.CONDITION)),(y,),geometry=AdapterLigationGeometry.known('single-strand',x.state,a.state,statement='Published Methods describe a 5′ preadenylated donor with 3′ ddC. The 3′ hydroxyl is shown for the selected RNA acceptor class.'))
    dead_buffer=g.input('adapter_digest_buffer','Actual3ul10xRecJf buffer contribution',K.CONDITION)
    dead_inhibitor=g.input('adapter_digest_inhibitor','Actual1ulSuperaseIn contribution',K.MOLECULAR)
    x=op(g,'free_adapter_digest',y,'Digest free adapter with RecJf and 5′ Deadenylase',S.DIGESTION,catalyst=True,reagent='Actual2ulRecJf and1ul5primeDeadenylase catalyst contributions; not a documented premix',additional=((dead_buffer,R.CONDITION),(dead_inhibitor,R.STRUCTURAL)),product='RNAplusadapterdigestionproducts/reagents; noidealperfectligationoradapterclearance',state=ligated)
    water = g.input('adapter_cleanup_water', 'Water added after the free-adapter digest',
                    K.CONDITION)
    diluted = g.product('adapter_cleanup_input', 'Diluted digestion mixture before column binding',
                        K.MOLECULAR, state=x.state)
    g.react('adjust_adapter_cleanup_input', 'Bring the digested adapter mixture to 50 µL before purification',
            S.GENERIC, ((x, R.TEMPLATE), (water, R.CONDITION)), (diluted,), changes_molecule=False)
    x=clean(g,'adapter_clean',diluted,'Source Zymo RNA Clean & Concentrator-5 recovery',state=diluted.state)
    g.declare_reviewed_scope(
        ('adapter_heat', 'adapter_heat_reagent', 'ddc_adapter','adapter_rnl1','adapter_supplies','adapter_buffer','adapter_ligate',
         'adapter_digest_buffer','adapter_digest_inhibitor','free_adapter_digest_reagent',
         'free_adapter_digest','adapter_cleanup_water','adjust_adapter_cleanup_input','adapter_clean_condition','adapter_clean'),
        'Published SHARC-exo Methods, 3′ adapter ligation (PMC8854666 JATS line 209).')
    p = g.input('barcoded_rt', 'Source barcoded RT primer; order and identifier geometry open', K.OLIGO)
    rt = g.input('ssiv', 'Source SuperScript IV', K.CATALYST)
    copying = Scene()
    copying.strand('original RNA', [role('Adapter-ligated RNA template')])
    copying.strand('new cDNA', [role('First-strand cDNA')])
    y = g.product('rt_mix', 'First-strand cDNA with parental RNA and reaction companions',
                  K.MOLECULAR, state=copying)
    nts=g.input('rt_nt','Actual1ul10mMdNTP contribution supplied before primer annealing',K.MOLECULAR)
    primed=g.product('primed','Actual RNA/1pmolbarcodedprimer/dNTP mixture after65C5minthenice; whole binding geometry unassembled',K.MOLECULAR)
    prime_condition=g.input('prime_condition','Actual65C5minthenrapidice',K.CONDITION)
    g.react('primer_anneal','Actual source RNA/primer/dNTP annealing preparation',S.HYBRIDIZATION,((x,R.TEMPLATE),(p,R.STRUCTURAL),(nts,R.STRUCTURAL),(prime_condition,R.CONDITION)),(primed,))
    reference_source = 'Chemical crosslinking and ligation methods, PMC10994722, library oligonucleotide table'
    adapter_suffix = Segment('Reference adapter RT contact', ADAPTER_BODY[-9:], inferred=True)
    rt_suffix = Segment('Reference terminal nine primer bases', 'CTGAACCGC', inferred=True)
    upstream = Segment('Rest of the reference primer, including spacer and barcodes',
                       '[primer remainder]', placeholder=True)
    contact = Scene()
    contact.strand('ligated RNA', [
        Segment('RNA insert', 'X' * 24, placeholder=True),
        Segment('Reference adapter upstream sequence', ADAPTER_BODY[:-9], inferred=True),
        adapter_suffix,
        Segment('Terminal dideoxycytidine', 'C', inferred=True),
    ], mod3='ddC')
    contact.anneal('reference RT primer', [upstream, Segment('Unpaired reference primer bases', 'TA',
                   inferred=True), rt_suffix], to='ligated RNA',
                   pair=(rt_suffix.name, adapter_suffix.name), unpaired=(upstream.name,
                   'Unpaired reference primer bases'))
    g.annotate(DetailView('primer_anneal', 'INFERRED — later protocol RT contact',
                          reference_source + ' prints the same adapter body and an RT primer whose '
                          'terminal nine DNA bases pair. The study native order and barcode remain open.',
                          state=contact))
    buffer=g.input('rt_buffer','Actual4ul5xMn2+buffer:Tris-HCl8.3/CH3COOK/MnCl2 source1x50mM/75mM/1.5mM',K.CONDITION)
    dtt=g.input('rt_dtt','Actual2ul0.1MDTT contribution',K.MOLECULAR)
    inhibitor=g.input('rt_inhibitor','Actual1ulSuperaseIn contribution',K.MOLECULAR)
    g.react('rt','SourceSSIVreverse transcription AFTERchemicalreversal',S.REVERSE_TRANSCRIPTION,((primed,R.TEMPLATE),(rt,R.CATALYST),(buffer,R.CONDITION),(dtt,R.STRUCTURAL),(inhibitor,R.STRUCTURAL)),(y,))
    copy_contact = Scene()
    copy_contact.strand('ligated RNA', contact.strands['ligated RNA'].segs, mod3='ddC')
    copied_adapter = Segment('Complement copied from the upstream adapter region',
                             revcomp(ADAPTER_BODY[:-9]), inferred=True)
    copied_rna = Segment('RNA-derived DNA', 'X' * 24, placeholder=True, inferred=True)
    copy_contact.anneal('reference first strand', [upstream, Segment('Unpaired reference primer bases',
                        'TA', inferred=True), rt_suffix, copied_adapter, copied_rna],
                        to='ligated RNA', pair=(rt_suffix.name, adapter_suffix.name),
                        unpaired=(upstream.name, 'Unpaired reference primer bases'))
    g.annotate(DetailView('rt', 'INFERRED — first strand from the later primer contact',
                          'The selected reference copy retains the primer and copies the upstream '
                          'adapter DNA before the RNA-derived sequence. Historical primer and '
                          'first-strand population remain open.', state=copy_contact))
    rt_heat = g.input('rt_heat_stop', '80 °C for 10 min, then hold at 10 °C', K.CONDITION)
    cooled = g.product('rt_heat_stopped', 'Heat-treated SSIV mixture before RNase addition',
                       K.MOLECULAR, state=y.state)
    g.react('stop_rt', 'Heat the RT mixture and cool before RNA removal', S.THERMAL_TREATMENT,
            ((y, R.TEMPLATE), (rt_heat, R.CONDITION)), (cooled,), changes_molecule=False)
    rnase_mix = g.input('rna_digest_rnase_at1', 'Source RNase A/T1 mix', K.CATALYST)
    x = op(g, 'rna_digest', cooled, 'Digest the RNA after reverse transcription at 37 °C for 30 min', S.DIGESTION,
           catalyst=True, reagent='Source RNase H',
           additional=((rnase_mix, R.CATALYST),),
           product='cDNA with RNA digestion products and remaining reaction material before cleanup')
    circle = circular_cdna_reference()
    linear_view = Scene()
    linear_view.strand('cDNA', list(circle.linear), label='Representative linear cDNA before closure')
    column_source = 'Zymo DNA Clean & Concentrator-5 v1.2.1, comparator column protocol'
    column = g.input('dna_cleanup_column', 'Comparator DNA-binding column and binding solution',
                     K.SELECTION, source=column_source, inferred=True)
    retained = g.product('dna_cleanup_bound', 'Representative linear cDNA retained on the column',
                         K.MOLECULAR, state=linear_view, inferred=True)
    flow = g.product('dna_cleanup_flow', 'Separated column flow-through', K.WASTE)
    g.react('dna_cleanup_bind', 'INFERRED — retain cDNA on the named product-family column',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (column, R.SELECTION)), (retained, flow),
            source=column_source)
    g.discard(flow, 'Column flow-through does not enter circularization.')
    washed = clean(g, 'dna_cleanup_wash', retained, 'INFERRED — wash DNA while retained on the column',
                   state=linear_view)
    x = clean(g, 'dna_cleanup', washed, 'INFERRED — elute retained cDNA before circularization',
              state=linear_view)
    g.declare_reviewed_scope((
        'dna_cleanup_column', 'dna_cleanup_bind', 'dna_cleanup_wash_condition', 'dna_cleanup_wash',
    ), column_source + '; the published Reverse transcription Methods name the same '
       'product family for cDNA recovery. Study-era revision and conditions remain open.')
    cat=g.input('circligaseii','Actual1ul sourceCircLigaseII catalyst; Mn2+ and buffer supplied separately',K.CATALYST)
    circularized_state = circle
    if branch == 'vivo':
        possible_linear = Scene()
        possible_linear.strand('Linear cDNA', list(circle.linear),
                               label='Possible unclosed first strand remaining in the same mixture')
        circularized_state = (*circle.rows(), *possible_linear.rows())
    y = g.product('circles','Circular cDNA population with unclosed material and reaction companions',
                  K.MOLECULAR, state=circularized_state, chemical_state=circle)
    circle_mn=g.input('circle_mn','Actual1ul50mMMnCl2 contribution',K.MOLECULAR)
    circle_buffer=g.input('circle_buffer','Actual10xCircLigaseIIbuffer contribution; volume unassigned',K.CONDITION)
    g.react('circularize','SourcecDNAcircularization',S.CIRCULARIZATION,((x,R.TEMPLATE),(cat,R.CATALYST),(circle_mn,R.STRUCTURAL),(circle_buffer,R.CONDITION)),(y,),geometry=CircularizationGeometry.known(
        'single-strand intramolecular ligation',
        statement='The published Methods specify CircLigase II circularization of purified cDNA. '
                  'The product shows qualitative closure of that strand. The barcoded RT primer, '
                  'backbone details and exact junction bases remain open.'))
    heat_stop = g.input('circle_heat_stop', 'Source heat-stop conditions', K.CONDITION)
    stopped = g.product('stopped_circles', 'Heat-stopped circularization mixture carrying circular cDNA into PCR',
                        K.MOLECULAR, state=y.state, chemical_state=y.chemical_state)
    g.react('stop_circularization', 'Heat-stop circularization at 80 °C for 10 min', S.THERMAL_TREATMENT,
            ((y, R.TEMPLATE), (heat_stop, R.CONDITION)), (stopped,), changes_molecule=False)
    supplies=g.input('pcr_supplies','Actual source PCR supply inventory; stockcount,packaging,precursorrecipe unreviewed',K.MOLECULAR)
    pf=g.product('pcr_forward','Actual source PCR forward functional primer class; body/landing unreviewed',K.OLIGO)
    pr=g.product('pcr_reverse','Actual source PCR reverse functional primer class; body/landing unreviewed',K.OLIGO)
    pe=g.product('pcr_enzyme','Actual source PCR catalyst class; identity unreviewed',K.CATALYST)
    pn=g.product('pcr_nt','Actual PCR nucleotide class; composition/dose unreviewed',K.MOLECULAR)
    pb=g.product('pcr_buffer','Actual PCR buffer class; composition/dose unreviewed',K.CONDITION)
    g.react('pcr_components','Expose actual functional PCR supplies; not a documented master stock',S.GENERIC,((supplies,R.STRUCTURAL),),(pf,pr,pe,pn,pb),changes_molecule=False)
    _, retained_cdna = stopped.chemical_state.linear
    amplified_duplex = Scene.duplex([
        Segment('First unassigned library interval', 'XXXX...XXXX', placeholder=True),
        replace(retained_cdna, top='XXXX...XXXX'),
        Segment('Second unassigned library interval', 'XXXX...XXXX', placeholder=True),
    ], label='INFERRED — duplex copy of the retained cDNA interval')
    amplified_duplex.note("top", "The insert derives from the closed cDNA class. Its native PCR "
                          "primer contacts, copy boundaries and ligation-junction placement remain open.")
    library=g.product('pcr_product','Actual source amplified DNA library and reaction companions; complete assembly unreviewed',
                      K.LIBRARY,state=amplified_duplex)
    g.react('pcr_boundary','Source library PCR on circularized cDNA',S.PCR,((stopped,R.TEMPLATE),(pf,R.STRUCTURAL),(pr,R.STRUCTURAL),(pe,R.CATALYST),(pn,R.NUCLEOTIDES),(pb,R.CONDITION)),(library,),geometry=PCRGeometry.unavailable(stopped.state, reason='The heat-stopped circularization mixture enters PCR directly. The selected closed cDNA and '
                    'any linear carryover have unresolved primer sites. The cited targeted PCR does not identify this library pair.'),
            source='Published SHARC-exo Methods, cDNA circularization and library generation')
    g.declare_reviewed_scope((supplies.id, 'pcr_components', 'pcr_boundary'), 'Published SHARC-exo Methods, cDNA '
                             'circularization and library generation (PMC8854666 JATS '
                             'line 217), direct use of the heat-stopped circularization '
                             'product. Reagents and contacts remain open.')
    size_source = 'Published SHARC-exo Methods, cDNA circularization and library generation'
    gel = g.input('library_native_gel', '6% native TBE gel', K.SELECTION)
    selected_band = g.product('library_gel_band', 'Excised library gel region at 175 bp and above',
                              K.LIBRARY, state=library.state)
    excluded = g.product('library_gel_excluded', 'Material outside the retained gel interval', K.WASTE)
    g.react('select_library_band', 'Excise the 175 bp-and-above amplified-DNA interval',
            S.SELECTION, ((library, R.TEMPLATE), (gel, R.SELECTION)), (selected_band, excluded),
            source=size_source)
    g.discard(excluded, 'Gel outside the retained interval.')
    crushed_band = g.product('crushed_library_gel', 'Crushed selected gel carrying amplified DNA',
                             K.MOLECULAR, state=selected_band.state)
    g.react('crush_library_gel', 'Crush the excised native gel slice before extraction',
            S.GENERIC, ((selected_band, R.TEMPLATE),), (crushed_band,),
            changes_molecule=False, source=size_source)
    x = clean(g, 'size', crushed_band, 'Recover the sequencing library from the crushed selected gel slice',
              state=crushed_band.state, kept_kind=K.LIBRARY)
    g.declare_reviewed_scope(('library_native_gel', 'select_library_band', 'crushed_library_gel', 'crush_library_gel', 'size_condition', 'size', x.id),
                             size_source)
    if branch == 'p4p6':
        acquisition_source = 'Published SHARC-exo Methods, In vitro SHARC-exo analysis of the P4–P6 RNA'
        device = g.input('p4p6_miseq', 'Illumina MiSeq', K.CONDITION, source=acquisition_source)
        submitted = g.product('p4p6_submitted', 'Recovered P4–P6 library at MiSeq submission',
                              K.LIBRARY, state=x.state)
        g.react('p4p6_submit', 'Submit the recovered P4–P6 library',
                S.GENERIC, ((x, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
                changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((device.id, 'p4p6_submit'), acquisition_source)
        run = 'SRR15987999' if trim else 'SRR15987997'
        mean = 55 if trim else 70
        g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1',),
            limitation=f'Matched P4–P6 run {run} reports single-end MiSeq sequencing and a mean '
                       f'of {mean} deposited bases per spot. Exact cycle mask and primer remain open.'))
    elif trim:
        g.sequence(x, SequencingPlan(acquired_roles=('Read 1',),
            read_uses={'Read 1': 'Map the library insert to identify continuous reads or joined RNA intervals.'},
            limitation='The deposited HeLa runs are single-end NovaSeq 6000. GEO '
                       'GSM5112821/SRX10181459 identifies one RNase R-trimmed HeLa library. '
                       'Its run SRR13797235 reports one populated read per spot with a mean '
                       'of 54.46 deposited bases and standard deviation of 25.27 bases. '
                       'The instrument cycle setting remains open. '
                       'The published analysis trims the 3′ adapter, collapses duplicate reads, '
                       'and removes the 5′ header before reference alignment. These processing '
                       'steps leave the physical read and primer geometry unresolved. '
                       'Published Supplementary Table 1 counts reads at least 20 bases long '
                       'after preprocessing, separate from the instrument cycle setting.'))
    else:
        g.sequence(x, SequencingPlan(acquisition='unspecified',
            limitation='This HeLa preparation omits RNase R trimming. Its matched run, '
                       'instrument cycles and sequencing primer remain unassigned here.'))
    g.declare_reviewed_scope((
        'barcoded_rt', 'ssiv', 'rt_nt', 'prime_condition', 'primer_anneal', 'rt_buffer', 'rt_dtt',
        'rt_inhibitor', 'rt', 'rt_heat_stop', 'stop_rt', 'rna_digest_reagent', 'rna_digest_rnase_at1', 'rna_digest', 'dna_cleanup_condition', 'dna_cleanup',
        'circligaseii', 'circle_mn', 'circle_buffer', 'circularize', 'circle_heat_stop', 'stop_circularization',
    ), 'Published SHARC-exo Methods, Reverse transcription and cDNA circularization; exact primer order open')
    g.add_source_item(SourceItem('pending','Actualspecificextraction/ligation/librarypredecessors andbarcodedRTprimeroriginal','Published Methods lines 181 and 201 point to references 1 and 2, which resolve to broad '
                                 'reviews. These locators leave the specific delegated extraction and ligation '
                                 'procedures unidentified. The barcoded RT primer specification remains open; '
                                 'the library PCR paragraph cites Byeon et al. 2021. The recovered associated manuscript '
                                 'Methods use linear target-specific amplicons. SHARC uses heat-stopped '
                                 'CircLigase products. The final-version comparison, native primer '
                                 'contacts and cycling assignment remain open.'))
    return g

def circular_cdna_reference():
    """Represent the reported closed topology without reconstructing the RT oligo."""
    precursor = Construct([
        Segment('RT primer region', '[RT primer-derived region]', placeholder=True),
        Segment('copied RNA and junctions', '[variable cDNA]', placeholder=True),
    ], name='Representative circular cDNA (backbone details open)')
    return ClosedCircle(precursor, 'copied RNA and junctions', 'RT primer region')

def protocol_graph():return graph_for_branch()


def retained_library_walkthrough(graph):
    materials = graph.materials
    initial = materials['trim_recover_kept'].state
    route = Workflow(MolecularState('Gel-selected RNA after RNase R trimming',
                                    tuple(initial.rows())), track_graph=False)
    route.react('Join nearby RNA fragments, then reverse the crosslinks',
                materials['adapter_heat_product'].state.rows(),
                name='Recovered RNA after proximity ligation and crosslink reversal',
                note='The phosphodiester junction can persist after the chemical link is reversed. '
                     'Native partners and occupied ends remain open.')
    route.react('Attach the 3′ adapter to an eligible RNA end',
                materials['adapter_mix'].state.rows(), name='RNA with its 3′ adapter joined')
    route.react('Copy adapted RNA and recover the cDNA',
                materials['dna_cleanup_kept'].state.rows(),
                name='Linear cDNA after RNA removal and column recovery',
                note='The barcoded RT primer contributes a region of the first strand. '
                     'Its native order and pairing footprint remain open.')
    route.react('Close the selected cDNA strand',
                materials['circles'].chemical_state.rows(), name='Selected circular cDNA class')
    route.react('Amplify the circularized cDNA preparation',
                materials['pcr_product'].state.rows(), name='Amplified library with partial geometry')
    route.react('Recover the selected library size interval',
                materials['size_kept'].state.rows(), name='Native gel-selected sequencing library')
    return route


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['size_kept']
    read, = plan.acquired_roles
    return '\n'.join((
        head('SHARC-exo'),
        '<main class="wrap"><h1>SHARC-exo</h1>',
        '<p><a href="01_sharc_exo.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec(read, None, plan.read_uses[read], 'include'),),
                        'Selected RNase R-trimmed HeLa library; one deposited read per spot.'),
        '<p>After adapter and header removal, continuous alignments cover one RNA interval. '
        'Filtered split alignments identify candidate RNA contacts from joined intervals. '
        'The physical RT barcode order, PCR primer sites and cycle setting remain open.</p>',
        '<h2>From gel-selected crosslinked RNA to the selected library</h2>',
        workflow_panel(retained_library_walkthrough(graph)),
        '<details><summary>HeLa deposit and read processing</summary>',
        info(plan.limitation),
        '</details>',
        '<details><summary>Full in vivo preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'size_kept')),
        '</details>',
        '<details><summary>Later RT primer contact and copied interval</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Independent P4–P6 RNA preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph_for_branch('p4p6'), 'p4p6_rna_kept'),
                       reference=True),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();r=CrosslinkedPair(('ACGUAC','GGAUU'),(1,2),('phosphate','phosphate'),('OH','OH'));kept,released=r.trim_selected((4,4),('OH','OH'));joined=kept.ligate_selected();reversed_rna,products=joined.reverse_bridge_selected()
    c('exotrimretainsselectedanchor-bearingRNA',kept.chains,('ACGU','GGAU'))
    c('physicalreleasedresidueidentitiesremainseparate',released,('AC','U'))
    c('proximityligationcreatesRNAjunctionwithoutremovingcrosslink',joined.bridge_sites,(1,6))
    c('debridgepreservesligatedRNAsequenceandjunction',(reversed_rna.sequence,reversed_rna.junction),('ACGUGGAU',4))
    c('bridgeproductsnotmistakenforphysicalRNAdeletion',(reversed_rna.bridge_sites,bool(products)),(None,True))
    c('complementaryinsertreferenceisnotRNAdeletion',reversed_rna.complementary_insert_reference(),'ATCCACGT')
    try:r.trim_selected((1,4),('OH','OH'));bad=False
    except ValueError:bad=True
    c('selectedtrimmingcannotdeleteitsretainedcrosslinkanchor',bad,True)
    c('ddCisarealterminalcytidine',adapter().strands['adapter'].segs[-1].top,'C')
    g=protocol_graph()
    c('DPI is an actual molecular contributor',g.materials['crosslink_reagent'].kind,K.MOLECULAR)
    c('RNaseR ATP is separate from enzyme',g.materials['rnaser_atp'].kind,K.MOLECULAR)
    c('RT consumes already prepared RNA/primer/dNTP mixture',g.steps['rt'].inputs[0].material,'primed')
    c('Circle Mn2+ contribution is not an enzyme',g.materials['circle_mn'].kind,K.MOLECULAR)
    c('Library PCR receives the heat-stopped circularization mixture',
      g.steps['pcr_boundary'].inputs[0].material, 'stopped_circles')
    c('PCR functional components derive from source supply inventory',g.producer_of('pcr_forward').id,'pcr_components')
    c('RNaseRnegativecontrolnotgivenexotrim','rnaser' not in graph_for_branch(trim=False).steps,True)
    c('The trimmed archive read assignment is scoped to the trimmed HeLa branch',
      (g.sequencing['size_kept'].acquired_roles,
       graph_for_branch(trim=False).sequencing['size_kept'].acquired_roles),
      (('Read 1',), ()))
    c('all source branches preserve geometry/source limits',all(graph_for_branch(b,t).publication_problems() for b in ('vivo','p4p6') for t in (True,False)),True)
    c('P4P6pairedfraction is physically retained separately',graph_for_branch('p4p6').terminals['p4p6_companion_fraction'].disposition,Disposition.UNRESOLVED)
    p=Source(sources_root()/'sharc-exo__10.1038+s41467-022-28602-3'/'s41467-022-28602-3_PMC8854666.xml.txt','get_sources --slugs sharc-exo__10.1038+s41467-022-28602-3;publishedMethods209/213')
    if have(c,p,label='originalchemistrytranscription'):
        t=p.path.read_text();c('sourceprintsactualrAppddCadapter','/5rApp/'+ADAPTER_BODY+'/3ddC/' in t,True);c('sourceprints10hRTafter45Cdecrosslink','42°Cfor10h' in ''.join(t.split()) and '2hat45°C' in ''.join(t.split()),True)
    c.report()
if __name__=='__main__':selftest()
