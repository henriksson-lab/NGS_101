"""Protocol-owned source-qualified incomplete molecular graph."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SourceCoverage, SequencingPlan, DepositedReadLayout, Terminal, Disposition, DetailView, AnnotationSlot
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import render_annotations, sequencing_limitation
from illumina import TRUSEQ_READ1
from seqprimers import TRUSEQ, locate, read_spec, read_spec_table

def clean(g,key,x,label):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered preparation; exact carryover unquantified',x.kind,state=x.state)
    rest=g.product(key+'_rest','Actual physically separated workup fractions; no perfect molecular partition inferred',K.WASTE)
    ports=[(x,R.TEMPLATE),(condition,R.CONDITION)]
    if any(word in label.lower() for word in ('precip','ethanol','isopropanol')):
        carrier=g.input(key+'_carrier','Actual source precipitation carrier glycogen(ifRNAquantified) orGlycoBlue; source5–10ug/choice/carryover unassigned',K.MOLECULAR);ports.append((carrier,R.STRUCTURAL))
    g.react(key,label,S.CLEANUP,ports,(kept,rest));g.discard(rest,'Actual source workup separation.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; precise geometry unassembled',catalyst=False,molecular=False,product=None,reason='Source operation known; internal molecular geometry and remnant fates unassembled.',state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION)
    out=g.product(key+'_product',product or label+'; accompanying physical reaction remnants retained',K.MOLECULAR,state=state)
    ports=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION)]
    if molecular:
        cond=g.input(key+'_conditions',label+'; actualsourceconditions, notadditionalmoleculardose',K.CONDITION);ports.append((cond,R.CONDITION))
    g.react(key,label,kind,ports,(out,),reason=reason);return out

def oligo_scene(name,sequence,*,mod5='',mod3=''):
    sc=Scene();sc.strand(name,[Segment(name,sequence)],mod5=mod5,mod3=mod3);return sc

from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from illumina import P5,P7
SOURCE='Zinshteyn et al. DOI10.1093/nar/gky1172; published PMC6326810 Methods58–80 and original SupplementaryTableS1; final issue2019/online2018.'
K562_DEPOSIT = DepositedReadLayout(
    'SRR7057440', (('Read 1', 50),), 'https://www.ncbi.nlm.nih.gov/sra/SRR7057440')
LINKER_BODY='CACTCGGGCACCAAGGA'
REVERSE_ARM = 'GTGACTGGAGTTCAGACGTGTGCTCTTCCG'
INDEX = feature('laser.pcr_sample', 'sample_index', 'whitelist',
                whitelist='Published Supplementary Table S1 reverse primer members')
RT_WRITTEN='/5Phos/AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC/iSP18/CACTCA/iSp18/TTCAGACGTGTGCTCTTCCGATCTGTCCTTGGTGCCCGAGTG'
@dataclass(frozen=True)
class DNA:
    name:str
    sequence:str
    def __post_init__(self):
        if not self.name or not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('named exact DNA blocks required')
@dataclass(frozen=True)
class Spacer:
    name:str
    code:str
    def __post_init__(self):
        if not self.name or self.code not in {'/iSP18/','/iSp18/'}:raise ValueError('only actual source-written internal spacer codes supported')
@dataclass(frozen=True)
class Payload:
    name:str
    origin:str
    def __post_init__(self):
        if not self.name or not self.origin:raise ValueError('variable RNA-derived DNA requires molecular provenance')
@dataclass(frozen=True)
class PrimerBackbone:
    nodes:tuple
    circular:bool=False
    def __post_init__(self):
        if not isinstance(self.nodes,tuple) or not self.nodes or not all(isinstance(n,(DNA,Spacer,Payload)) for n in self.nodes) or len({n.name for n in self.nodes})!=len(self.nodes):raise ValueError('ordered uniquely named nucleotide/spacer/payload nodes required')
        if not isinstance(self.nodes[0],DNA) or isinstance(self.nodes[-1],Spacer):raise ValueError('source backbone ends must be nucleotide material')
    def extend_selected(self):
        if self.circular or any(isinstance(n,Payload) for n in self.nodes):raise ValueError('RT extension requires the original linear primer')
        return replace(self,nodes=self.nodes+(Payload('cdna','source complementary RNA copy; selected full-length or stopped endpoint unassembled'),))
    def close(self):
        if self.circular or not isinstance(self.nodes[-1],Payload):raise ValueError('source circle needs extended linear cDNA, not bare primer')
        return replace(self,circular=True)
    def exact_sequence(self):
        if any(not isinstance(n,DNA) for n in self.nodes):raise ValueError('non-nucleotide links and variable copies cannot be erased into an ordinary DNA sequence')
        return ''.join(n.sequence for n in self.nodes)
    def written(self):return ('circle(' if self.circular else '/5Phos/')+''.join(n.sequence if isinstance(n,DNA) else n.code if isinstance(n,Spacer) else '['+n.origin+']' for n in self.nodes)+(')' if self.circular else '')
    def scene(self, *, forward_pcr=False):
        sc = Scene()
        segments = []
        for node in self.nodes:
            if isinstance(node, DNA):
                if forward_pcr and node.name == 'five':
                    footprint = revcomp(P5[-20:])
                    prefix, match, suffix = node.sequence.partition(footprint)
                    if not match or suffix:
                        raise ValueError('oBZ287 footprint must end at the first C18 spacer')
                    segments.extend((Segment(node.name, prefix), Segment('oBZ287 site', match)))
                else:
                    segments.append(Segment(node.name, node.sequence))
            elif isinstance(node, Spacer):
                segments.append(Segment(node.name, '[C18 linker]', placeholder=True,
                                        note='Non-nucleotide covalent node, no base length'))
            else:
                segments.append(Segment(node.name, '[' + node.origin + ']', placeholder=True))
        sc.strand('backbone', segments,
                  label='source circle, opened for display' if self.circular else 'source primer/cDNA',
                  mod5='' if self.circular else 'phosphate')
        if forward_pcr:
            sc.anneal('oBZ287', [Segment('5′ tail', P5[:-20]), Segment('3′ footprint', P5[-20:])],
                      to='backbone', pair=('3′ footprint', 'oBZ287 site'), unpaired=('5′ tail',))
        return sc

@dataclass(frozen=True)
class RTMixture:
    selected_cdna:PrimerBackbone
    def scene(self):
        sc=self.selected_cdna.scene()
        sc.strand('original_rna',[Segment('rna','[original modified RNA population retained before NaOH hydrolysis]',placeholder=True)])
        sc.strand('companions',[Segment('carryover','[possible unextended RT primer, enzymes and reagent remnants]',placeholder=True)])
        return sc

def rt_primer():
    return PrimerBackbone((DNA('five','AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC'),Spacer('spacer1','/iSP18/'),DNA('middle','CACTCA'),Spacer('spacer2','/iSp18/'),DNA('three','TTCAGACGTGTGCTCTTCCGATCTGTCCTTGGTGCCCGAGTG')))

def reverse_primer_family():
    return Construct([
        Segment('P7', P7),
        Segment('Sample index', 'N' * 6, placeholder=True, feature=INDEX),
        Segment('Source reverse arm', REVERSE_ARM),
    ], name='Table S1 barcoded reverse primer family')


def reverse_contact_on_copy(circle):
    """Project the 5′-ordered circle arc that a forward copy can reach without traversing C18."""
    if not circle.circular:
        raise ValueError('The copied arc must span the cDNA circularization junction')
    singles = circle.scene().strands['backbone'].segs
    left = circle.nodes.index(next(node for node in circle.nodes if node.name == 'spacer2')) + 1
    right = circle.nodes.index(next(node for node in circle.nodes if node.name == 'spacer1'))
    copy_arc = Construct([*singles[left:], *singles[:right]],
                         name='Circle arc between the two spacers through the ligation junction')
    forward = PrimerExtension(
        copy_arc, Construct([Segment('oBZ287', P5)]), 20,
        'Conditional copy through the circularization junction and along the downstream primer block.')
    copied_window = forward.product('Conditional oBZ287 copy window')
    return PrimerExtension(
        copied_window, reverse_primer_family(), 20,
        'The shared 3′ arm can dock if the forward copy reaches the downstream footprint. '
        'That route crosses the circularization junction and requires no spacer traversal. '
        'The study member, occupied sites and actual copy endpoints remain unresolved.')


def conditional_pcr_duplex(reverse_contact):
    """A selected two-primer product if both extensions reach the drawn bounds."""
    copied = reverse_contact.product('Two-primer product across the circle junction')
    parts = [
        Segment('RNA-derived DNA insert', 'NNNNNNNN', placeholder=True,
                note='Sequence and length unassigned')
        if part.placeholder and part.feature is None else replace(part, inferred=True)
        for part in copied
    ]
    return Scene.duplex(parts, label='INFERRED representative PCR duplex')



def linker_scene():
    # ddC is a cytidine nucleotide as well as a 3-prime block; it is not deleted from the template.
    sc=Scene();sc.strand('linker',[Segment('body',LINKER_BODY),Segment('terminal_ddc','C',note='source terminal dideoxycytidine nucleotide')],mod5='pre-adenylated',mod3='ddC: no3OH');sc.ligation_end('linker','body',through='terminal_ddc',kind='single-strand',owner='adapter',polarity='5-prime');return sc
def rt_linker_contact():
    linker = Segment('ligated oBZ191 including terminal ddC', LINKER_BODY + 'C')
    sequence = rt_primer().nodes[-1].sequence
    contact = Segment('oBZ192 3′ priming interval', sequence[-len(linker):])
    scene = Scene()
    scene.strand('linker', (linker,), mod3='ddC: no 3′ OH')
    scene.anneal('primer', (
        Segment('adjacent 3′ primer block', sequence[:-len(linker)]), contact,
    ), to='linker', pair=(contact.name, linker.name))
    scene.note('primer', 'The upstream primer blocks and two C18 spacers remain in the full reagent inventory.')
    return scene


@dataclass(frozen=True)
class ProbedRNA:
    sequence:str
    c8_adducts:frozenset[int]
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i] not in 'AG' for i in self.c8_adducts):raise ValueError('selected C8 adducts require actual source A/G residues')
    def selected_dna(self,substitutions=None,stop=None):
        # Explicit conditional copying outcomes only; adduct identity is not itself a mutation.
        changes=dict(substitutions or {})
        if set(changes)-self.c8_adducts or any(b not in 'ACGT' for b in changes.values()):raise ValueError('selected mutation outcomes require explicit source-adduct positions and DNA bases')
        if stop is not None and (stop not in self.c8_adducts or changes):raise ValueError('selected stop and mutation classes must be separately supplied')
        positions=range(len(self.sequence)-1,stop if stop is not None else -1,-1)
        return ''.join(changes.get(i,{'A':'T','C':'G','G':'C','U':'A'}[self.sequence[i]]) for i in positions)

def graph_for_branch(branch='map',rt='ssii',sample='ecoli'):
    if branch not in {'map','stop'} or rt not in {'ssii','tgirt'} or sample not in {'ecoli','k562','yeast'} or rt=='tgirt' and sample!='ecoli':raise ValueError('source branch or RT/sample combination unsupported')
    g=ProtocolGraph('LASER-Seq — '+sample+'/'+branch+'/'+rt,authority=SOURCE,representation='published_instance')
    x=g.input('rna_source','Source '+sample+' ribosome/cell preparation; actual adduct sites unassigned',K.MOLECULAR,primary=True)
    x=op(g,'photochemistry',x,'Source NAz/UV: '+('K562300mM,1or3minUV' if sample=='k562' else 'ribosome NAz addition and3minUV after source incubation'),S.CHEMICAL_CONVERSION,reagent='Actual reactive nicotinoyl azide; UV/temperature separateconditions, sourcebranchspecificconcentrations',molecular=True,product='RNA population with selected A/G C8 adducts plus unreacted probe/protein/cell material; no deterministic mutation/stop assignment')
    if sample == 'k562':
        trizol = g.input('trizol', 'Source TRIzol', K.CONDITION)
        lysate = g.product('trizol_lysate', 'TRIzol lysate from the treated K562 sample', K.MOLECULAR)
        g.react('trizol_lysis', 'Add TRIzol after probing', S.GENERIC,
                ((x, R.TEMPLATE), (trizol, R.CONDITION)), (lysate,), changes_molecule=False)
        ethanol = g.input('direct_zol_ethanol_reagent', 'Ethanol for column loading', K.CONDITION)
        loading = g.product('direct_zol_loading', 'RNA-containing lysate in column-binding conditions',
                            K.MOLECULAR)
        g.react('direct_zol_ethanol', 'INFERRED — add ethanol before column loading', S.GENERIC,
                ((lysate, R.TEMPLATE), (ethanol, R.CONDITION)), (loading,), changes_molecule=False)
        x = loading
        x = clean(g, 'direct_zol_bind', x, 'INFERRED — retain RNA on the Direct-zol spin column')
        x = clean(g, 'direct_zol_prewash_1', x, 'INFERRED — first Direct-zol prewash')
        x = clean(g, 'direct_zol_prewash_2', x, 'INFERRED — second Direct-zol prewash')
        x = clean(g, 'direct_zol_wash', x, 'INFERRED — wash the column and remove residual wash liquid')
        x = clean(g, 'extract', x, 'INFERRED — elute total RNA from the washed column')
        g.declare_reviewed_scope((
            'direct_zol_ethanol', 'direct_zol_ethanol_reagent', 'direct_zol_bind', 'direct_zol_bind_condition',
            'direct_zol_prewash_1', 'direct_zol_prewash_1_condition', 'direct_zol_prewash_2',
            'direct_zol_prewash_2_condition', 'direct_zol_wash', 'direct_zol_wash_condition',
            'extract', 'extract_condition',
        ), 'Zymo Direct-zol RNA MiniPrep manufacturer manual v1.0.5, RNA Purification p. 5, conditional reference')
    else:x=clean(g,'extract',x,'Source isopropanol recovery, PCA extraction until protein interface gone, chloroform and ethanol recovery')
    x=op(g,'fragment',x,'Source10mMZnCl2 fragmentation95°C5min',S.FRAGMENTATION,reagent='ActualsourceZnCl2 molecularcontributor; heat separatecondition',molecular=True,product='Fragmented adduct-bearing RNA plus physical cleavage products; exact termini unassigned')
    x=op(g,'quench',x,'Source ice and immediate EDTA20mM quench',S.QUENCHING,reagent='ActualsourceEDTA molecularquench; ice separatecondition',molecular=True)
    x = clean(g, 'rna_ethanol', x, 'Source ethanol precipitation after fragmentation quench')
    x = clean(g, 'rna_size', x, 'Source denaturation and 10% urea PAGE. Retain the gel slice at '
              '100–120 bp on the non-denatured DNA ladder')
    x = clean(g, 'rna_gel_elution', x, 'Source mechanical gel shredding and hot-water elution. '
              'Retain the Spin-X filtrate')
    x = clean(g, 'rna_isopropanol', x, 'Source isopropanol precipitation of the RNA gel eluate')
    fragment = Segment('Selected RNA fragment', 'X' * 24, placeholder=True)
    acceptor = Scene()
    acceptor.strand('RNA', [fragment], label='INFERRED — ligation-competent RNA', mod3='OH')
    acceptor.ligation_end('RNA', fragment.name, kind='single-strand', owner='substrate',
                          polarity='3-prime')
    x=op(g,'pnk',x,'INFERRED — selected 3′ hydroxyl after source T4 PNK treatment',
         S.DEPHOSPHORYLATION,catalyst=True,
         reagent='Source T4 PNK and PNK buffer, 37 °C for 1 h; no ATP addition listed',
         state=acceptor)
    linker = linker_scene()
    a=g.input('linker','Published oBZ191: /preA/CACTCGGGCACCAAGGA/ddC/; purchased5phosphate then preadenylated in-house',K.ADAPTER,state=linker)
    linked = Segment('oBZ191 body with terminal ddC', LINKER_BODY+'C')
    sealed = Scene()
    sealed.strand('RNA–oBZ191', [fragment, linked], mod3='ddC: no 3′ OH')
    sealed.junction('RNA–oBZ191', fragment.name, linked.name)
    lig=g.input('rnl2','Source T4RNA ligase2truncated37°C3h',K.CATALYST);joined=g.product('ligated','Source RNA-linker product population plus unligated material; terminal ddC retained as nucleotide/block',K.MOLECULAR,state=sealed,inferred=True)
    g.react('ligate3','INFERRED — seal the selected RNA 3′ end to oBZ191',S.LIGATION,
            ((x,R.TEMPLATE),(a,R.STRUCTURAL),(lig,R.CATALYST)),(joined,),
            geometry=AdapterLigationGeometry.known(
                'single-strand',x.state,linker,
                statement='The selected RNA 3′ hydroxyl joins the Table S1 activated oBZ191 5′ end. '
                          'The distal ddC nucleotide and block remain.'))
    x=clean(g,'lig_cleanup',joined,'Source isopropanol recovery')
    if sample=='ecoli':
        chosen=g.product('rt_selected','Actual selected Ecoli RNA allocation for '+rt+' branch; volumes unassigned',K.MOLECULAR,state=x.state);other=g.product('rt_other','Other actual source EcoliRNA RTbranch allocation; amount/furthertraceunassembled',K.MOLECULAR)
        g.react('rt_allocation','Source EcoliRNA split beforealternativeRTs, notduplicatedwhole stock',S.SPLIT,((x,R.TEMPLATE),),(chosen,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Other source RTbranch outside selectedtrace.'));x=chosen
    primer=g.input('rt_primer','Published oBZ192 with5phosphate and two non-nucleotide18atom spacers',K.OLIGO,state=rt_primer().scene(),chemical_state=rt_primer())
    if rt=='ssii':
        anneal_buffer=g.input('rt_anneal_buffer','Actual source MaPBasic buffer for6ulRNA/primerannealing preparation',K.CONDITION)
        retained=g.product('retained_rt_primer','Same source oBZ192 carriedthroughannealing; notfreshaddition',K.OLIGO,state=rt_primer().scene(),chemical_state=rt_primer())
        prepared=g.product('annealed_rna','Source RNA/annealing context; no physical fractionation',K.MOLECULAR,state=rt_linker_contact())
        temp=g.input('rt_anneal_temperature','Source65C4min/55C2min/45C2min/42C2min/ice',K.CONDITION)
        g.react('rt_anneal','SourceRNA+primer annealing BEFOREfresh6ulextensionmix',S.HYBRIDIZATION,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(anneal_buffer,R.CONDITION),(temp,R.CONDITION)),(prepared,retained));x=prepared;primer=retained
    stock=g.input('rt_supplies','Actual source6ulSSIIextensionmix' if rt=='ssii' else 'Actual sourceTGIRT10ulreaction reagentinventory; stockcount/packagingunassigned',K.MOLECULAR)
    cat=g.product('rt_enzyme','Copresentactual'+('SSII' if rt=='ssii' else 'TGIRTIII')+' catalystcomponent',K.CATALYST)
    nts=g.product('rt_nucleotides','Actual source dNTP component ofsameRTsupplies',K.MOLECULAR)
    protective=g.product('rt_protection','Actual copresentSUPERaseIn/protectivereagents, notanotherfreshstock',K.MOLECULAR)
    conditions=g.product('rt_conditions','SameactualRTbuffer/Mn2+forSSII/DTT conditions; source42C1hSSII or60C1hTGIRT',K.CONDITION)
    g.react('rt_components','ActualRTsupplycomponents, noextraindependent doses',S.GENERIC,((stock,R.TEMPLATE),),(cat,nts,protective,conditions),changes_molecule=False)
    cdna=g.product('cdna','Source RT mixture: ordered spacer-containing extended primer, original RNA and reagent remnants retained',K.MOLECULAR,state=RTMixture(rt_primer().extend_selected()).scene(),chemical_state=RTMixture(rt_primer().extend_selected()))
    g.react('rt','Source '+rt+' reverse transcription',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(cat,R.CATALYST),(nts,R.STRUCTURAL),(protective,R.STRUCTURAL),(conditions,R.CONDITION)),(cdna,))
    selected_cdna = cdna.chemical_state.selected_cdna
    hydrolysis_view = selected_cdna.scene()
    hydrolysis_view.strand('hydrolysis products', [
        Segment('RNA fragments and reaction companions',
                '[hydrolyzed RNA and other reaction components]', placeholder=True)
    ])
    x = op(g, 'alkaline', cdna, 'Hydrolyze the original RNA after reverse transcription',
           S.CHEMICAL_CONVERSION, reagent='Source sodium hydroxide', molecular=True,
           product='Spacer-containing cDNA with RNA hydrolysis products and other companions',
           state=hydrolysis_view)
    x = clean(g, 'cdna_precipitation', x, 'Source cDNA precipitation after RNA hydrolysis')
    gel_source = 'Zinshteyn et al. LASER-seq, published Library preparation, PMC6326810 line 76'
    gel = g.input('cdna_size_condition', '10% TBE–urea gel', K.SELECTION, source=gel_source)
    selected_region = ('full-length cDNA' if branch == 'map' else
                       'cDNA from about 20 nt above the primer to about 20 nt below full length')
    band = g.product('cdna_size_kept', 'Excised region for ' + selected_region,
                     K.MOLECULAR, state=selected_cdna.scene(), source=gel_source)
    excluded = g.product('cdna_size_rest', 'Material outside the selected gel region', K.WASTE)
    g.react('cdna_size', 'Select the gel region for ' + selected_region,
            S.SELECTION, ((x, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
            changes_molecule=False, source=gel_source)
    g.discard(excluded, 'Gel regions outside the selected cDNA interval.')
    x = clean(g, 'cdna_gel_elution', band, 'Source gel shredding, hot-water elution, Spin-X filtration '
              'and isopropanol precipitation as for the RNA gel extraction')
    circle=selected_cdna.close();circle_stock=g.input('circle_stock','Actual sourceCircLigasepreparation15.5ulTris+2ul10xbuffer+1ul1mMATP+1ul50mMMnCl2+.5ulCircLigaseI',K.MOLECULAR)
    cat=g.product('circligase','Actual copresentCircLigaseI catalyst',K.CATALYST);circle_atp=g.product('circle_atp','ActualcopresentATP substrate fromsameCircLigase mix',K.MOLECULAR);circle_conditions=g.product('circle_conditions','Co-present Mn²⁺ and buffer for the 60 °C circularization',K.CONDITION)
    g.react('circle_components','SameactualCircLigase mixture components, notextrafresh doses',S.GENERIC,((circle_stock,R.TEMPLATE),),(cat,circle_atp,circle_conditions),changes_molecule=False)
    circular_state = circle.scene()
    if sample in {'k562', 'yeast'}:
        circular_state = circularize_ssdna(
            Construct(circular_state.strands['backbone'].segs,
                      name='Closed host cDNA with C18 spacers'),
            five_prime_phosphate=True,
        )
    out=g.product('circle_material','Source circular cDNA class retaining BOTH source spacers; unclosed/reaction material not assumed absent',K.MOLECULAR,state=circular_state,chemical_state=circle)
    g.react('circle','Source cDNA intramolecular circularization',S.CIRCULARIZATION,((x,R.TEMPLATE),(cat,R.CATALYST),(circle_atp,R.STRUCTURAL),(circle_conditions,R.CONDITION)),(out,),geometry=CircularizationGeometry.known('single-strand intramolecular ligation',statement='MainMethods76 and source5phosphate RTprimer; complete circle-to-PCR path unassembled, spacer traversal not assumed.'))
    circle_source = 'Zinshteyn et al. LASER-seq, published Library preparation, PMC6326810 line 76'
    stop_heat = g.input('circle_stop_heat', '80 °C for 20 min after circularization',
                        K.CONDITION, source=circle_source)
    stopped = g.product('heat_stopped_circle', 'Heat-stopped circularization mixture for PCR',
                        K.MOLECULAR, state=out.state, chemical_state=out.chemical_state)
    g.react('stop_circle', 'Heat-stop circularization before using the same cDNA preparation in PCR',
            S.THERMAL_TREATMENT, ((out, R.TEMPLATE), (stop_heat, R.CONDITION)),
            (stopped,), changes_molecule=False, source=circle_source)
    g.declare_reviewed_scope((stop_heat.id, 'stop_circle'), circle_source)
    forward_order = Construct([Segment('Source oBZ287', P5)], name='oBZ287 forward primer')
    f=g.input('pcr_f','Source oBZ287 forward primer',K.OLIGO,state=forward_order)
    r=g.input('pcr_r','Source barcoded reverse-primer family Table S1; member unassigned',K.OLIGO,
              state=reverse_primer_family())
    supplies=g.input('pcr_supplies','ActualsourcePCRpreparation supplies; dose/stockcount/freshversusretainedcatalyst provenance unassembled, no borrowedpolymeraseidentity',K.MOLECULAR)
    target=g.product('pcr_template','Same source circularcDNA/primer/reagentcontext; copresentfunctionsrepresentedseparately, notphysicalfractionation',K.MOLECULAR,state=stopped.state,chemical_state=stopped.chemical_state)
    f_retained=g.product('pcr_forward','Same sourceforwardprimer inactualPCRpreparation',K.OLIGO,state=f.state);r_retained=g.product('pcr_reverse','Same source reverse-primer family contribution',K.OLIGO,state=r.state)
    poly=g.product('pcr_enzyme','ActualPCRcatalyticfunction; identity/addedversuscarriedprovenanceunassembled',K.CATALYST);pcr_nt=g.product('pcr_nt','ActualPCRnucleotides; dose/sourceprovenanceunassembled',K.MOLECULAR)
    g.react('pcr_components','ActualsourcePCRpreparation inventory, notassertedcommercialpremixorfreshenzymedose',S.GENERIC,((stopped,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(supplies,R.STRUCTURAL)),(target,f_retained,r_retained,poly,pcr_nt),changes_molecule=False)
    limitation = ('The two C18 spacers remain on the original circle. '
                  'The reverse primer requires a first copy extending across the ligation '
                  'junction. Whole PCR products remain unresolved.')
    if sample in {'k562', 'yeast'}:
        pcr_geometry = StrandPCRGeometry(
            target.state, (PCRStrandContact('circle', f_retained.id, forward_order, 20),),
            'Table S1 oBZ287 contact on the retained closed cDNA. ' + limitation,
        )
    else:
        pcr_geometry = PCRGeometry.unavailable(target.state, reason=limitation)
    reverse_contact = reverse_contact_on_copy(target.chemical_state)
    selected_duplex = conditional_pcr_duplex(reverse_contact)
    pcr_mix = conditional_pcr_duplex(reverse_contact)
    pcr_mix.strand('remaining circle template class',
                   target.chemical_state.scene().strands['backbone'].segs,
                   label='Original circular cDNA opened for display')
    amp=g.product('amp','PCR product mixture with a conditional copied duplex and the '
                  'original spacer-bearing circular template class',K.LIBRARY,state=pcr_mix,
                  inferred=True)
    g.react('pcr', 'Source 8–12-cycle PCR', S.PCR,
            ((target,R.TEMPLATE),(f_retained,R.STRUCTURAL),(r_retained,R.STRUCTURAL),
             (poly,R.CATALYST),(pcr_nt,R.STRUCTURAL)), (amp,), geometry=pcr_geometry)
    if pcr_geometry.availability == 'unavailable':
        g.annotate(DetailView(
            'pcr', 'INFERRED — oBZ287 contact on the circular template',
            'The Table S1 forward primer pairs locally on the original circle. '
            'The reverse view is conditional on copying across the ligation junction.',
            state=target.chemical_state.scene(forward_pcr=True)))
    g.annotate(DetailView(
        'pcr', 'INFERRED — Reverse primer on a conditional oBZ287 copy',
        reverse_contact.statement, state=reverse_contact.rows()))
    final_gel = g.input('final_gel_condition', 'Source final PCR gel purification', K.SELECTION)
    gel_product = g.product('final_gel_kept', 'Gel-purified PCR library with conditional '
                            'selected duplex', K.LIBRARY, state=selected_duplex, inferred=True)
    gel_remainder = g.product('final_gel_rest', 'Other gel fractions', K.WASTE)
    g.react('final_gel', 'Retain the source-selected PCR gel fraction', S.SELECTION,
            ((amp, R.TEMPLATE), (final_gel, R.SELECTION)), (gel_product, gel_remainder))
    g.discard(gel_remainder, 'Gel fractions outside the source selection.')
    g.annotate(DetailView(
        'final_gel', 'INFERRED — selected spacer-free library duplex',
        'The two Table S1 primers bound this reference product if the forward copy reaches '
        'the reverse footprint across the circle junction and the reverse copy reaches '
        'the forward primer end. The sample index member, observed product boundaries and '
        'recovery of this class are open.',
        state=selected_duplex))
    read_template = Construct(selected_duplex.strands['top'].segs)
    landing = locate(read_template, TRUSEQ['R1'])
    if landing is None or landing.reads_from != 'RNA-derived DNA insert':
        raise ValueError('The conditional Read 1 footprint must start at the insert')
    read_contact = PrimerExtension(
        read_template, Construct([Segment('Reference TruSeq Read 1', TRUSEQ_READ1)]),
        len(TRUSEQ_READ1), 'The complete reference primer pairs across the copied RT-primer '
        'and oBZ287 intervals and reads toward the insert.')
    g.annotate(DetailView(
        'final_gel', 'INFERRED — Read 1 starts at the selected insert',
        read_contact.statement + ' The reported trimming motif is at the far side of the '
        'insert in this read orientation. The actual run primer remains open.',
        state=read_contact.rows()))
    loaded=g.product('loading_selected','Selected library contribution; amount unassigned',
                     K.LIBRARY, state=gel_product.state)
    remaining=g.product('loading_remainder','Untransferred final DNA stock; fate unassigned',
                        K.LIBRARY, state=gel_product.state)
    g.react('loading','Source selected library contribution',S.SPLIT,
            ((gel_product,R.TEMPLATE),),(loaded,remaining))
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Untransferred source DNA stock.'))
    acquisition = ('Published Library preparation Methods, HiSeq 2500 single-end 50 bp. '
                   'Exact sequencing-primer landing and circle-to-PCR topology remain unresolved.')
    if sample == 'k562' and branch == 'map':
        acquisition += (' The one-minute K562 NAz sample GSM3108543 links SRX3988466/SRR7057440. '
                        'Official SRA XML lists HiSeq 2500 single-end with a fixed deposited length of 50 bases.')
    run_source = 'Published LASER-seq Library preparation Methods, PMC6326810 PDF text lines 725–726'
    hiseq = g.input('hiseq_2500', 'Illumina HiSeq 2500', K.CONDITION, source=run_source)
    submitted = g.product('sequencing_input', 'Selected library presented for HiSeq acquisition',
                          K.LIBRARY, state=loaded.state, source=run_source)
    g.react('submit_library', 'Submit the selected library for single-end acquisition',
            S.GENERIC, ((loaded,R.TEMPLATE),(hiseq,R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((hiseq.id, 'submit_library', submitted.id), run_source)
    read_use = 'Trim the reported 3′ adapter motif and filter low-quality bases. '
    if branch == 'map':
        read_use += 'Align reads and count mutations and coverage.'
    else:
        read_use += 'Align trimmed reads and count 5′ ends, ignoring soft-clipped bases.'
    g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
                                        read_uses={'Read 1': read_use}, limitation=acquisition,
                                        deposited_reads=(K562_DEPOSIT,) if (sample, branch) == ('k562', 'map') else ()))
    g.declare_reviewed_scope(('final_gel_condition', 'final_gel', 'loading', loaded.id),
                             'Published Methods, Library preparation, PMC6326810 PDF p. 47')
    if sample == 'k562':
        g.declare_reviewed_scope(
            ('rna_source', 'photochemistry', 'photochemistry_reagent',
             'photochemistry_conditions', 'trizol', 'trizol_lysis'),
            'Published PMC6326810 line 64, in vivo treatment of K562 cells')
        g.declare_reviewed_scope(
            ('fragment', 'fragment_conditions', 'fragment_reagent', 'quench',
             'quench_conditions', 'quench_reagent', 'rna_ethanol', 'rna_ethanol_carrier',
             'rna_ethanol_condition', 'rna_gel_elution', 'rna_gel_elution_condition',
             'rna_isopropanol', 'rna_isopropanol_carrier', 'rna_isopropanol_condition',
             'rna_size', 'rna_size_condition', 'pnk', 'pnk_reagent', 'ligate3', 'linker',
             'rnl2', 'lig_cleanup', 'lig_cleanup_carrier', 'lig_cleanup_condition',
             'rt', 'rt_anneal', 'rt_anneal_buffer', 'rt_anneal_temperature', 'rt_components',
             'rt_primer', 'rt_supplies', 'alkaline', 'alkaline_conditions', 'alkaline_reagent',
             'cdna_precipitation', 'cdna_precipitation_carrier', 'cdna_precipitation_condition',
             'cdna_size', 'cdna_size_condition', 'cdna_gel_elution',
             'cdna_gel_elution_carrier', 'cdna_gel_elution_condition', 'circle',
             'circle_components', 'circle_stock', 'pcr_supplies', 'pcr_components',
             'pcr', 'pcr_f', 'pcr_r'),
            'Published PMC6326810 line 76, library preparation, and the previously checked '
            'Table S1 linker, RT and PCR orders. Scope covers the reported preparations, '
            'without assigning exact occupied PCR sites or unnamed PCR reagent stock.')
    g.add_source_item(SourceItem(
        'predecessors', 'Cited library precedents, NAz synthesis and K562 RNA extraction',
        'Methods reference 31 supports the circular cDNA design. References 22 and 23 use '
        'different library architectures and do not supply the LASER-Seq PCR finishing recipe. '
        'Reference 8 (Feng et al. 2018, PMC6203945) Supplementary Note 1 makes nicotinoyl '
        'azide from nicotinic acid and sodium azide; it adds no library chemistry. Direct-zol '
        'is a standard vendor RNA column kit used as directed except DNase omission.'))
    g.cover_source_item(SourceCoverage('predecessors', 'modelled', 'pcr', reason=(
        'Reviewed 2026-12-20: refs. 8, 22, 23 and 31 read for their delegated scope; NAz enters '
        'the graph as the supplied reagent named by ref. 8. Direct-zol is a standard kit '
        '(user rule 2026-12-20, no exact historical revision required); its column handling is '
        'shown as inferred from the manufacturer manual. The circle-to-PCR finishing geometry '
        'is drawn as a labelled conditional inference with the index member, copy endpoints '
        'and spacer behaviour left open on the page.')))
    return g

def protocol_graph():
    return graph_for_branch(sample='k562')


PAGE_FILE = 'laser-seq.html'


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['sequencing_input']
    start = graph.materials['pnk_product']
    route = Workflow(MolecularState('Size-selected K562 RNA after end preparation',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('ligated', 'Join the linker to the RNA 3′ end',
         'The activated oBZ191 linker retains its terminal ddC block.'),
        ('cdna', 'Copy the linked RNA',
         'oBZ192 contributes two non-nucleotide C18 spacers to the extended cDNA.'),
        ('cdna_size_kept', 'Retain the full-length cDNA class',
         'The original RNA is hydrolyzed before the LASER-MaP gel selection.'),
        ('circle_material', 'Close the cDNA circle',
         'Joining the cDNA ends keeps the two C18 spacers on the original circle.'),
        ('amp', 'Amplify through the ligation junction',
         'The forward contact is checked on the retained circle. If copying reaches the reverse '
         'site and back to the forward end, the amplified duplex spans the insert without either spacer.'),
        ('final_gel_kept', 'Recover the PCR library',
         'The selected duplex is conditional. The native insert boundaries and acquired index roles remain open.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return "\n".join((
        head('LASER-Seq'), f'<main class="wrap"{" data-protocol-complete=\"true\"" if graph.publishable else ""}><h1>LASER-Seq</h1>',
        '<p><a href="01_laser_seq.html">Research notes</a></p>',
        '<p>The selected K562 LASER-MaP library reports nucleotide accessibility through '
        'mismatches in the copied DNA relative to the reference RNA. The separately '
        'analysed RT-stop assay counts aligned 5′ ends.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', plan.read_lengths['Read 1'],
                        'Map the RNA-derived insert and count mismatches and covering reads '
                        'after trimming. The UV-only library supplies the background.',
                        'include'),),
                        'The matched HiSeq 2500 run deposits a single fixed 50-base read. Its native '
                        'sequencing-primer contact remains open.'),
        '<h2>From the RNA fragment to the selected library</h2>',
        workflow_panel(route),
        '<details><summary>Full K562 library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'sequencing_input')), '</details>',
        '<details><summary>Circle and sequencing primer contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Matched K562 archive and read processing</summary>',
        info(SOURCE), sequencing_limitation(plan),
        f'<p><a href="{K562_DEPOSIT.source_url}">Matched run SRR7057440</a></p>', '</details>',
        "</main>",
    ))


def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check
    c=Check();p=rt_primer();circle=p.extend_selected().close()
    c('RT and closure preserve both ordered non-nucleotide nodes',[(n.name,n.code) for n in circle.nodes if isinstance(n,Spacer)],[('spacer1','/iSP18/'),('spacer2','/iSp18/')])
    try:circle.exact_sequence();bad=False
    except ValueError:bad=True
    c('spacer-containing circle cannot flatten to ordinary DNA',bad,True)
    c('RT mixture retains originalRNA independently before chemical hydrolysis','original_rna' in protocol_graph().materials['cdna'].state.strands,True)
    c('ddC contributes a real terminal cytidine', ''.join(s.top for s in linker_scene().strands['linker'].segs),LINKER_BODY+'C')
    r=ProbedRNA('ACGU',frozenset({2}));c('C8 adduct does not physically replace RNA base',r.sequence,'ACGU')
    c('selected stop gives3prime-side complementary DNA without modified position',r.selected_dna(stop=2),'A')
    c('selected mutation is assigned in copied DNA only',r.selected_dna({2:'T'}),'ATGT')
    try:ProbedRNA('ACGU',frozenset({1}));bad=False
    except ValueError:bad=True
    c('C8 purine operation rejects cytosine as purine substrate',bad,True)
    g=protocol_graph();c('SSII uses primerretainedthroughactualannealing',g.steps['rt'].inputs[1].material,'retained_rt_primer')
    c('RT consumesactualnucleotidecomponent',g.steps['rt'].inputs[3].material,'rt_nucleotides')
    c('Circle consumesactualATP component',g.steps['circle'].inputs[2].material,'circle_atp')
    c('ActualotherEcoliRTbranchretained',graph_for_branch(sample='ecoli').terminals['rt_other'].disposition,Disposition.UNRESOLVED)
    c('FinalDNAstockremainderretained',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    insert = g.materials['amp'].state.strands['top'].segs
    c('Conditional amplified insert is visible at the sequencing handoff',
      g.materials['sequencing_input'].state.strands['top'].segs, insert)
    c('selected K562 MaP graph is publishable after source review', g.publication_problems(), [])
    c('finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/'laser-seq__10.1093+nar+gky1172'/'nar_gky1172_supp_gky1172_supplemental_files_180423_LASERseq_SuppInfo_Table_S1_Oligos.xlsx.txt',"python3 tools/get_sources.py --slugs laser-seq__10.1093+nar+gky1172; inspected original selected chemistry sections")
    if have(c,source,label="local original transcription guard"):
        c('original TableS1 retains exact two-spacer RT primer',rt_primer().written() in source.path.read_text(),True)
        table_rows = source.path.read_text().splitlines()
        members = [line.split('\t')[1].upper() for line in table_rows if '_green_lab\t' in line]
        c('Original reverse family members share the declared fixed regions',
          len(members) == 24 and all(len(member) == len(reverse_primer_family())
                                    and member.startswith(P7) and member.endswith(REVERSE_ARM)
                                    for member in members),True)
        c('original TableS1 prints nucleotide ddC with preadenylated linker','/preA/'+LINKER_BODY+'/ddC/' in source.path.read_text(),True)
    archive = Source(source.path.parent / 'sra-SRX3988466-full.xml', 'Official SRA XML for SRX3988466')
    if have(c, archive, label='Matched K562 archive'):
        doc = ET.parse(archive.path)
        c('Archive instrument and sample identity',
          (doc.findtext('.//EXPERIMENT/TITLE').split(':', 1)[0], doc.findtext('.//INSTRUMENT_MODEL')),
          ('GSM3108543', 'Illumina HiSeq 2500'))
        mates = doc.findall(f".//RUN[@accession='{K562_DEPOSIT.accession}']/Statistics/Read")
        c('Matched archive holds one fixed 50-base read',
          [(mate.get('average'), mate.get('stdev')) for mate in mates],
          [(str(length), '0') for _, length in K562_DEPOSIT.reads])
    c.report()
if __name__=='__main__':selftest()
