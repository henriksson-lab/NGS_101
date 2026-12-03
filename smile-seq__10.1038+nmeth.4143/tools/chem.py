from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head,info
from pcr import PCRGeometry
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=False);return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.declare_reviewed_scope(SI_CAPTURE_SCOPE,SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition

def join(g,key,inputs,label):
    y=g.product(key+'_product',label+'; unremoved companion species remain',K.MOLECULAR)
    g.react(key,label,S.MAGIC,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,),changes_molecule=False,reason='Source-reported physical surface/complex preparation; exact immobilization and association chemistry unassembled. No DNA-copy or ligation claim.');return y

def render_page():
    return head(TITLE)+'<main class="wrap"><h1>'+TITLE+'</h1>'+info(LIMIT)+'<p><a href="01_chem.html">Research notes</a></p>'+workflow_panel(workflow_from_protocol_graph(protocol_graph(),ENDPOINT))+'</main>'

TITLE='SMiLE-seq — published microfluidic TF-binding front end'
SOURCE='Published supplement MOESM206 Fig1 setup and Fig5a four-step heterodimer capture caption; main unavailable; downstream route from the companion Protocol Exchange v1, steps 3.5–4.3'
LIMIT='Private incomplete graph of the published heterodimer front end. Exact surface chemistry, DNA polymers/Cy5 attachment position, and study-specific library geometry remain open. The companion author protocol describes the release and amplification modeled here. No perfect dimer formation, affinity, membrane trapping or purity is predicted. This TF-binding method is not the unrelated PacBio WGS homonym Smile-seq.'
ENDPOINT='library'
SI_CAPTURE_SCOPE=('antibody','chip','surface','dna_bait','tf1','tf2','load','trap_reagent','trap','observe','wash_selection','wash')
@dataclass(frozen=True)
class ReporterInventory:
    body:str
    reporter:str
    attachment:str='unreviewed'
    def __post_init__(self):
        if (self.body,self.reporter) not in {('dsDNA','Cy5'),('TF1','eGFP'),('TF2','mCherry'),('anti-eGFP antibody','biotin')}:raise ValueError('Selected source reporter/body pair required')
    @property
    def dna_bases(self):return None

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    antibody=g.input('antibody','Source biotinylated anti-eGFP antibody; biotin linkage/surface geometry unreviewed',K.MOLECULAR,chemical_state=ReporterInventory('anti-eGFP antibody','biotin'))
    chip=g.input('chip','Source PDMS chip on plasma-activated glass, with flexible membrane/button and control/flow channels',K.MOLECULAR)
    x=join(g,'surface',(chip,antibody),'Fig5a Step1: source antibody immobilization under button; exact chemistry/workup unassembled')
    dna=g.input('dna_bait','Source Cy5-labelled duplex DNA binding bait; whole sequence and dye position unreviewed, not a UMI/barcode',K.OLIGO,primary=True,chemical_state=ReporterInventory('dsDNA','Cy5'))
    tf1=g.input('tf1','Source eGFP-tagged dimerizing TF1; full protein/association not instantiated',K.MOLECULAR,chemical_state=ReporterInventory('TF1','eGFP'))
    tf2=g.input('tf2','Source mCherry-tagged TF2 partner; full protein/association not instantiated',K.MOLECULAR,chemical_state=ReporterInventory('TF2','mCherry'))
    x=join(g,'load',(x,dna,tf1,tf2),'Fig5a Step2: introduce tagged partners and labelled DNA; bound/unbound species coexist')
    x=op('trap',x,'Fig5a Step3: source complexes trapped under flexible PDMS membrane; selected surviving association class only','Source control microvalves/button; no occupancy or guaranteed co-binding prediction')
    x=op('observe',x,'Source fluorescent on-chip dimer readout; observation does not ligate DNA or alter reporter identity')
    x=clean('wash',x,'Fig5a Step4: wash outside-button unbound molecules and molecular complexes; retain source membrane-protected preparation')
    release = g.input('proteinase_k', 'Protocol Exchange step 3.5 Proteinase K', K.CATALYST)
    release_buffer = g.input('release_buffer', 'Protocol Exchange step 3.5 TE', K.CONDITION)
    template = Construct([Segment('recovered bait', '[DNA bait]', placeholder=True)])
    eluate = g.product('released_dna', 'DNA collected from the chip outlet after proteolytic release',
                       K.MOLECULAR, state=template)
    g.react('library_boundary', 'Release protected DNA from the recovered complexes',
            S.EXTRACTION, ((x, R.TEMPLATE), (release, R.CATALYST), (release_buffer, R.CONDITION)),
            (eluate,))
    forward = g.input('ga2_forward', 'GA2seq FW primer', K.OLIGO)
    reverse = g.input('ga2_reverse', 'GA2seq RV primer', K.OLIGO)
    polymerase = g.input('kapa_hifi', 'KAPA HiFi polymerase', K.CATALYST)
    nucleotides = g.input('pcr_dntps', 'Protocol Exchange PCR dNTP mix', K.MOLECULAR)
    amplified = g.product('amplified_dna', 'PCR-amplified DNA recovered from the chip', K.MOLECULAR)
    g.react('amplify', 'Amplify the chip eluate with the GA2seq primer pair', S.PCR,
            ((eluate, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (nucleotides, R.STRUCTURAL)),
            (amplified,), geometry=PCRGeometry.unavailable(
                template, reason='Primer orders and landing sites require the original study Supplementary Table 6.'))
    cleaned = clean('minelute', amplified, 'Recover the purified PCR library by MinElute')
    library = g.product('library', 'Purified SMiLE-seq DNA library contribution', K.LIBRARY)
    g.react('library_handoff', 'Supply cleaned DNA to the sequencing pool', S.GENERIC,
            ((cleaned, R.TEMPLATE),), (library,), changes_molecule=False)
    end(g, library, 'The companion method names HiSeq or NextSeq 500. Original-study cycle counts, '
                    'indexes and primer geometry remain open.')
    return incomplete(g)
def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Cy5 reporter is not converted into DNA bases',ReporterInventory('dsDNA','Cy5').dna_bases,None)
    try:ReporterInventory('DNA','eGFP');bad=False
    except ValueError:bad=True
    c('Reject source-incompatible DNA/protein reporter pair',bad,True)
    c('Source surface is prepared before ligand/partner loading',g.steps['load'].inputs[0].material,'surface_product')
    c('Physical washing follows membrane trapping',g.steps['wash'].inputs[0].material,'observe_product')
    c('Library continuation consumes retained fraction',g.steps['library_boundary'].inputs[0].material,'wash_kept')
    c('Unknown dye site is not assigned 5prime',g.materials['dna_bait'].chemical_state.attachment,'unreviewed')
    c('Fluorescent observation does not produce a copied DNA molecule',g.steps['observe'].changes_molecule,False)
    c('Source-limited graph remains private',g.publishable,False);c.report()
