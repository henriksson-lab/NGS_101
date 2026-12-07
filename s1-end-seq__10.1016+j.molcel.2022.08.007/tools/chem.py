"""Private S1-END-seq associated-AM frontend and source outline; not complete END recipe."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from page import head, info

END_FINISH = 'Canela et al. 2016, END-seq Methods (PMC6299834), library finishing paragraph'
WONG_FINISH = 'Wong et al. 2021, END-seq, Table 1 and §3.5, cited by PMC9547894'
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned',*,state=None,source=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,source=source);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),source=source,**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy=tuple(self.g.product(key+'_'+name,txt,K.MOLECULAR,state=self.x.state)for name,txt,disp in branches);self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y
    def capture(self,key,label,inputs,*,state=None):
        y=self.g.product(key+'_bound','Source bead/membrane bound mixture; purity unassigned',K.MOLECULAR,state=state);u=self.g.product(key+'_unbound','Unretained physical capture fraction',K.MOLECULAR);self.g.react(key,label,S.AFFINITY_CAPTURE,((self.x,R.TEMPLATE),)+tuple(inputs),(y,u));self.g.mark_terminal(Terminal(u.id,Disposition.UNRESOLVED,'No later recovery assigned.'));self.x=y
    def finish(self,limitation):
        self.split('loading_split','Source library aliquot for loading/pooling; amounts unassembled',[('aliquot','Selected library loading aliquot',None),('remainder','Untransferred library stock',Disposition.UNRESOLVED)])
        lib=self.g.product('library','Selected source productionlibrary aliquot; other loading contributions unassigned',K.LIBRARY,state=self.x.state);self.g.react('loading_boundary','Represent source sequencing aliquot without inferred pool recipe',S.GENERIC,((self.x,R.TEMPLATE),),(lib,),changes_molecule=False);self.g.sequence(lib,SequencingPlan(limitation=limitation));self.g.add_source_item(SourceItem('pending','Whole molecular products/history-specific kit internals/read landing unassembled.','Selected bounded pass only; no confirmed absence/full chemistry proof.'));return self.g

from illumina import TRUSEQ_READ1,NEBNEXT_ARM_READ2
AD1_PREFIX=revcomp(TRUSEQ_READ1)[1:-1]
AD1_LOOP='UUTUTUU'
AD1=AD1_PREFIX+AD1_LOOP+TRUSEQ_READ1
AD2='GATCGGAAGAGCACACGTC'+'U'*8+'AGACGTGTGCTCTTCCGATCT'
RAW1='5P-'+AD1_PREFIX+'UU[Biotin-dT]U[Biotin-dT]UU'+TRUSEQ_READ1[:-1]+'*'+TRUSEQ_READ1[-1]
RAW2='5P-'+AD2[:-1]+'*'+AD2[-1]
SOURCE_OLIGO_EXCEPTIONS={'adapter1':'AssociatedAM originalKeyResources821 whole modified ordering read directly inJATS: 5P GATCGGAAGAGCGTCGTGTAGGGAAAGAGTG UU[Biotin-dT]U[Biotin-dT]UU ACACTCTTTCCCTACACGACGCTCTTCCGATC* T. Text matcher fragments Biotin-dT notation. Local normalized-original whole modified pattern plus actual model polymer fixture retain every fixed base/dU/biotinT/PS, no U-to-N/T substitution.'}
def inventory(n):
    s=Scene()
    if n==1:
        segs=[Segment('prefix',AD1_PREFIX),Segment('dU2','UU',note='Source deoxyuridines'),Segment('biotin_T1','T',note='SourcebiotindT'),Segment('dU1','U',note='Sourcedeoxyuridine'),Segment('biotin_T2','T',note='SourcebiotindT'),Segment('dU2b','UU',note='Sourcedeoxyuridines'),Segment('suffix',TRUSEQ_READ1)]
    else:segs=[Segment('prefix',AD2[:19]),Segment('dU8','U'*8,note='Source8deoxyuridines'),Segment('suffix',AD2[27:])]
    s.strand('ordering',segs,mod5='P',mod3='OH; sourcephosphorothioatefinalinternucleotidebond');return s
def inferred_stem(n):
    sequence, prefix = (AD1, AD1_PREFIX) if n==1 else (AD2, AD2[:19])
    paired_suffix = sequence[-len(prefix)-1:-1]
    scene = Scene()
    scene.strand('5′ window', [Segment('5′ arm',prefix,inferred=True)], mod5='phosphate')
    scene.anneal('3′ window', [Segment('3′ arm',paired_suffix,inferred=True),
                 Segment('terminal thymidine',sequence[-1],inferred=True)],
                 to='5′ window',pair=('3′ arm','5′ arm'),mod3='OH')
    scene.note('5′ window','INFERRED — terminal windows of one possible fold of the single ordered strand.')
    scene.overhang('3′ window','terminal thymidine',polarity='3-prime')
    return scene


def unresolved_ligation(substrate, adapter):
    return AdapterLigationGeometry.unavailable(
        'The ordered adaptor supports an inferred stem and exposed 3′ thymidine. '
        'Canela et al. describe A-tailing in the cited END-seq workup. The study '
        'recipient and ordered adapter are shown with the occupied joint unassigned.',
        substrate.state, adapter.state)
def protocol_graph():
    b=B('S1-END-seq source-specific200Ufrontend','AssociatedAMPMC9547894main203/209/Fig1caption636/KeyResources821,823; oneoriginal. Finalequivalenceunverified. LaterENDdetailedrecipeunassembled.','Source10–20millioncells; sampleallocation/applicationunassigned');g=b.g
    b.op('embed','Embed cells in source 1% agarose plugs',S.GENERIC,(b.stock('agarose','Sourceagarosephysicalmatrix',K.MOLECULAR,R.STRUCTURAL),),product='Sourceagaroseembeddedcells; exactplugnumber/allocationunassembled')
    b.op('proteinase','SourcePK1h50Cthen7h37C',S.DEPROTEINIZATION,(b.stock('pk','SourceProteinaseK'),b.cond('pk_conditions','Source50C/37C programme, otherhistoricalstockdetailsunassembled')))
    b.clean('pk_wash','Source1xWB/3xTE,15mineachretainplugs')
    b.op('rna_digest','SourceRNaseA1h37C',S.DIGESTION,(b.stock('rnase','SourceRNaseA'),))
    b.clean('rna_wash','Source3xWB/EB/2xS1buffer,15mineach;retainplugs')
    b.split('plug_allocation','Selectedplugcomponent; actualplugcount/cohortunassigned',[('selected','One selectedsourceplugcomponentfor100ulS1reaction',None),('others','Otherpossibleplug/samplematerial; allocation/fateunassembled',Disposition.UNRESOLVED)])
    b.op('s1_digest','Source200US1/100ulS1buffer37C30min perplug; NOT1.8UneuronalSSBrecipe',S.DIGESTION,(b.stock('s1','SourceThermoFisherS1nuclease200U'),b.cond('s1_buffer','40mMsodiumacetatepH4.5/300mMNaCl/2mMZnSO4')),product='SourceS1cleavedDNAstructuralclassesandunreacted/offtargetDNAcopresentinplug; no100percentspecificity')
    b.op('edta','Source10mMEDTAfinal terminatesS1',S.QUENCHING,(b.cond('edta_stock','SourceEDTA10mMfinal'),))
    plug_dna = Scene.duplex(
        [Segment('Representative genomic interval in plug', 'N' * 24, placeholder=True)],
        label='Selected S1-cleaved material retained for END-seq processing')
    plug_dna.note('top', 'The represented interval leaves the study-specific first ligating end open.')
    b.op('end_frontend','Unassembled standard END processing of the retained plug before first ligation',
         S.MAGIC,(b.stock('end_frontend_stock','ActualsourcehistoricalENDpreparation stockcomponent; detailsunassembled',
                          K.MOLECULAR,R.STRUCTURAL),), state=plug_dna)
    # Both source whole-ordering inventories are supplied once; do not infer wholefold/endstate fromthisinventory.
    a1=g.input('adapter1','SourceKeyResourcesENDadapter1'+RAW1,K.ADAPTER,state=inventory(1),chemical_state={'source_ordering':RAW1,'dU_not_T':True,'biotin_dT_count':2,'PS':'finalbond'})
    a2=g.input('adapter2','SourceKeyResourcesENDadapter2'+RAW2,K.ADAPTER,state=inventory(2),chemical_state={'source_ordering':RAW2,'dU_not_T':True,'PS':'finalbond'})
    for number,adapter in ((1,a1),(2,a2)):
        g.annotate(DetailView(adapter.id,'INFERRED — terminal stem of adapter '+str(number),
                              'Checked pairing of the ordered terminal arms in a possible fold.',
                              state=inferred_stem(number)))
    st=g.input('end_preparation','HistoricalENDligation/capturepreparation componentstock boundary; actualstockallocationsunassembled',K.MOLECULAR);l1=g.product('ligase1','Sourcefirstligationcatalystcomponent, namedidentityunassembled',K.CATALYST);l2=g.product('ligase2','Sourcesecondadapterligationcatalystcomponent, namedidentityunassembled',K.CATALYST);g.react('end_components','Representonesourcehistoricalpreparation; no freshnamedenzymeinferred',S.GENERIC,((st,R.TEMPLATE),),(l1,l2),changes_molecule=False)
    b.op('ligation1','SourceFig1biotinylatedadapterligationtoDSBends; fullendpreparationunassembled',S.LIGATION,((a1,R.STRUCTURAL),(l1,R.CATALYST)),unresolved_ligation(b.x, a1))
    captured_end = Scene.duplex([
        Segment('Representative genomic interval', 'N' * 24, placeholder=True),
    ], label='Selected DSB-derived fragment after shearing')
    captured_end.note('top', 'The ligation-installed biotinylated adapter remains on the captured class. '
                              'Its native seal and the opposite sheared end remain unassigned.')
    b.op('sonicate', 'Shear DNA after attaching the biotinylated adapter', S.FRAGMENTATION,
         (b.cond('sonicator','Historical END-seq sonication conditions unresolved'),),
         state=captured_end, product='Sheared DNA including the biotin-adapted fragment class')
    b.capture('streptavidin', 'Recover the biotin-adapted DNA on streptavidin beads',
              (b.stock('beads','Streptavidin magnetic beads',K.SELECTION,R.SELECTION),),
              state=b.x.state)
    b.op('ligation2','SourceFig1additionalIlluminaadapterinstallation; detailedhistoricalprocessingunassembled',S.LIGATION,((a2,R.STRUCTURAL),(l2,R.CATALYST)),unresolved_ligation(b.x, a2),state=b.x.state)
    genomic_interval, = b.x.state.strands['top'].segs
    opened = Scene.duplex([
        Segment('Opened region of hairpin 1', 'N' * 8, placeholder=True),
        genomic_interval,
        Segment('Opened region of hairpin 2', 'N' * 8, placeholder=True),
    ], label='Selected duplex interval after opening both hairpins')
    b.op('open_hairpins','INFERRED — open both dU-bearing hairpins with USER',
         S.DIGESTION, (b.stock('user','USER enzyme named in original END-seq'),),
         product='Selected hairpin-opened DNA and reaction companions',
         state=opened,source=END_FINISH)
    forward = g.input('end_p5', 'TruSeq P5-side primer family from the cited END-seq reference',
                      K.OLIGO, source=WONG_FINISH, inferred=True)
    reverse = g.input('end_p7', 'TruSeq P7-side primer family from the cited END-seq reference',
                      K.OLIGO, source=WONG_FINISH, inferred=True)
    _, retained_insert, _ = b.x.state.strands['top'].segs
    amplified = Scene.duplex([
        Segment('Fixed AD1-side interval in a completed END-seq copy',
                a1.state.strands['ordering'].segs[-1].top, inferred=True),
        Segment('Unassigned region spanning the copied AD1 junction', 'N' * 8, placeholder=True),
        retained_insert,
        Segment('Primer-completed arm B', 'N' * 8, placeholder=True),
    ], label='INFERRED — completed END-seq molecule with a retained AD1-side interval')
    amplified.note('top', 'The represented interval follows the cited adapter and primer families. '
                   'The printed index windows and selected study orders remain unassigned.')
    b.op('end_finish','INFERRED — amplify the hairpin-opened DNA with TruSeq primers',
         S.PCR, ((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                 b.stock('end_pcr_polymerase','PCR polymerase; study-specific identity unassigned'),
                 b.cond('end_pcr_program', 'Original END-seq reference: 16 amplification cycles; '
                        'study program unassigned')),
         geometry=PCRGeometry.unavailable(opened,reason='The source delegates to END-seq, which '
             'amplifies after USER opening. Wong Table 1 supplies the related primer families and their fixed arms. '
             'Native contacts, the printed P5 window width and the study index remain open.'),
         state=amplified,source=END_FINISH)
    return b.finish(
        'Associated manuscript: the default acquisition used a NextSeq 550 75-base '
        'single-end kit. The authors also report a 150-base paired-end kit on the '
        'instrument printed as “MiSeq 200”. When a treatment was run, the control '
        'library was sequenced in parallel on the same flow cell. No pool composition, '
        'selected run assignment, or physical index and sequencing primer contacts '
        'are established for this representative library.'
    )
PAGE_FILE = 's1-end-seq.html'
PREVIEW_TITLE = 'S1-END-seq library finishing'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    graph = protocol_graph()
    terminal, = graph.sequencing
    return "\n".join((
        head(PREVIEW_TITLE),
        '<main class="wrap"><h1>' + PREVIEW_TITLE + '</h1>',
        '<p><a href="01_s1-end-seq.html">Research notes</a></p>',
        info('Private preview of adapter and library preparation. The associated manuscript identifies the whole adapter orders. The native ligation junctions, historical workup and study run assignment remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, terminal, stop_steps={'end_frontend'})),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        info(graph.sequencing[terminal].limitation),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import re
    c=Check();g=protocol_graph();c('PKbeforeRNase',g.steps['rna_digest'].inputs[0].material,'pk_wash_kept');c('S1washbeforecleavage',g.steps['s1_digest'].inputs[0].material,'plug_allocation_selected');c('EDTAquenchesS1',g.steps['edta'].inputs[0].material,'s1_digest_product');c('Adapterbeforefragment',g.steps['sonicate'].inputs[0].material,'ligation1_product');c('Captureafterfragment',g.steps['streptavidin'].inputs[0].material,'sonicate_product');c('Unretainedcaptureopen',g.terminals['streptavidin_unbound'].disposition,Disposition.UNRESOLVED)
    c('Adapter1actualwholepolymer', ''.join(x.top for x in inventory(1).strands['ordering'].segs),'GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGUUTUTUUACACTCTTTCCCTACACGACGCTCTTCCGATCT');c('Adapter2actualwholepolymer',''.join(x.top for x in inventory(2).strands['ordering'].segs),'GATCGGAAGAGCACACGTCUUUUUUUUAGACGTGTGCTCTTCCGATCT');c('UinventorynotN',AD1.count('U'),5)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2022.08.007_PMC9547894.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2022.08.007')):
        text=re.sub(r'\s+','',p.read_text()).replace('∗','*')
        c('Sourcewholemodifiedadapter1',('5’-phosphate-'+RAW1[3:]+"-3’")in text,True);c('Sourcewholemodifiedadapter2',('5’-phosphate-'+RAW2[3:]+"-3’")in text,True)
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
