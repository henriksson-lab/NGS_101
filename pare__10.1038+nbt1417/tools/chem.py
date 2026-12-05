"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Scene, Segment, complement_segments, revcomp, feature,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,geometry=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    if kind==S.PCR:
        kwargs['geometry']=PCRGeometry.unavailable(
            x.state,
            reason='The source defines this native precursor topology. Exact historical primer sequences and '
                   'binding footprints remain unassigned.')
    if kind in (S.LIGATION,S.PROXIMITY_LIGATION):kwargs['geometry']=geometry or AdapterLigationGeometry('unavailable','unavailable',(scene('unassembled','[source-known ligation; full substrate/end geometry unassembled]'),),'Unreviewed geometry; not a claim of unavailable disclosure.')
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.LIGATION:
        adapter=g.input(key+'_adapter','Source ligating molecular adapter; exact historical oligo/end inventory unassembled',K.ADAPTER,state=scene(key+'_adapter','[source adapter geometry unassembled]'));inputs.append((adapter,R.STRUCTURAL))
    if kind==S.PCR:
        for arm in ('f','r'):
            primer=g.input(key+'_primer_'+arm,'Source PCR primer family; exact oligo/endpoint unassembled',K.OLIGO,state=scene(key+'_primer_'+arm,'[source primer body/index geometry unassembled]'));inputs.append((primer,R.STRUCTURAL))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='PublishedNatureSupplementaryMOESM9_ESM.pdf originalFig1p1rendered +caption65–72; Fig2selectedsignatureorientationoverview. DefiningmainDOI10.1038/nbt1417 unavailable; nofullprotocolreview.'
@dataclass(frozen=True)
class ExplicitDuplexCut:
    top:str
    top_cut:int
    bottom_cut:int
    def __post_init__(self):
        if not self.top or set(self.top)-set('ACGT') or any(type(i)!=int or not 0<i<len(self.top) for i in (self.top_cut,self.bottom_cut)):raise ValueError('ExplicitDNAandcallerselectedinternalcutcoordinatesrequired; noMmeIdefaults')
        if not self.verify_conservation():raise ValueError('BothDNAdaughterstrandsmustberetained')
    def products(self):
        return ((self.top[:self.top_cut],revcomp(self.top[:self.bottom_cut])),(self.top[self.top_cut:],revcomp(self.top[self.bottom_cut:])))
    def verify_conservation(self):
        left,right=self.products()
        return left[0]+right[0]==self.top and right[1]+left[1]==revcomp(self.top)

@dataclass(frozen=True)
class NativeEndRNA:
    sequence:str
    five_end:str='P'
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or self.five_end not in {'P','OH','cap'}:raise ValueError('ExplicitRNAandselected5endclassrequired')
    def ligate_source_five_adapter(self,adapter_rna):
        if self.five_end!='P' or not adapter_rna or set(adapter_rna)-set('ACGU'):raise ValueError('SelectedFig1ligationrequiresRNA5PandsourceRNAadapter3OH; noend-repairinferred')
        return adapter_rna+self.sequence

def native_first_cdna():
    sc = Scene()
    sc.strand("cDNA", [
        role("RT primer 5′ adapter region", inferred=True),
        Segment("primer T21 tract", "T" * 21, inferred=True),
        Segment("primer anchor V", "V", bottom="B", placeholder=True, inferred=True),
        role("variable cDNA copied toward RNA 5′ end", inferred=True),
        role("copied RNA 5′ adapter region", inferred=True),
    ], label="representative first-strand cDNA")
    sc.strand("other", [role("original RNA and other retained species; recovery unassigned")])
    return sc


def _tag_core():
    return [
        Segment("copied RNA-adapter region", "NNN...NNN", placeholder=True, inferred=True),
        Segment("duplex part of retained tag", "N" * 18, placeholder=True, inferred=True),
    ]


def _tag_overhang():
    return Segment("two-base 3′ tag overhang", "NN", placeholder=True, inferred=True)


def _mme_i_tag_scene():
    core = _tag_core()
    sc = Scene()
    sc.strand("tag", [*core, _tag_overhang()], label="5′-end tag-containing MmeI daughter")
    sc.anneal("tag_opposite", complement_segments(core), to="tag",
              pair=("duplex part of retained tag'", "duplex part of retained tag"),
              label="opposite tag strand")
    return sc


def _digested_population():
    sc = _mme_i_tag_scene()
    sc.overhang("tag", _tag_overhang().name, polarity="3-prime", owner="substrate",
                text="two-base MmeI overhang")
    sc.strand("distal", [role("distal poly(A)-side daughter; fate at this step unassigned")],
              label="co-carried distal cleavage products")
    sc.blank("distal")
    return sc


def _tag_adapter_geometry():
    sc = _mme_i_tag_scene()
    sc.ligation_end("tag", _tag_overhang().name, kind="cohesive",
                   polarity="3-prime", owner="substrate")
    sc.anneal("adapter", [
        Segment("3′ DNA adapter body", "NNN...NNN", placeholder=True, inferred=True),
        Segment("compatible degenerate adapter end", "NN", placeholder=True, inferred=True),
    ], to="tag", pair=("compatible degenerate adapter end", _tag_overhang().name),
        label="one compatible member of the 3′ DNA adapter pool")
    sc.ligation_end("adapter", "compatible degenerate adapter end", kind="cohesive",
                   polarity="3-prime", owner="adapter")
    return AdapterLigationGeometry.known(
        "cohesive", sc,
        statement="A compatible 3′ dinucleotide overhang from the DNA adapter pool "
                  "anneals to the MmeI tag overhang. Full adapter orderings are unassigned.")


def _ligated_tag_scene():
    adapter = Segment("second DNA adapter region", "NNN...NNN", placeholder=True, inferred=True)
    overhang = _tag_overhang()
    sc = Scene.duplex([*_tag_core(), overhang, adapter], label="representative ligated tag")
    sc.junction("top", overhang.name, adapter.name, "3′ adapter junction")
    sc.strand("other", [role("distal MmeI daughter and remaining ligation components")])
    sc.blank("other")
    return sc


def protocol_graph():
    g=ProtocolGraph('PARE — sourceSupplementaryFig1end-taglibrary',authority=SOURCE,representation='published_instance')
    x=g.input('rna','SourceRNApreparation, polyadenylateddecayproducts included; exactinputworkupunreviewed',K.MOLECULAR,primary=True)
    kept = g.product('poly_a_rna', 'Retained polyadenylated RNA containing native decay products',
                     K.MOLECULAR)
    other = g.product('poly_a_other', 'Nonretained isolation material; composition unassigned',
                      K.MOLECULAR)
    selection = g.input('poly_a_selection', 'Source poly(A) isolation; reagent and method unassigned',
                        K.SELECTION)
    g.react('poly_a_isolate', 'Isolate polyadenylated RNA before native 5′ adapter ligation',
            S.SELECTION, ((x, R.TEMPLATE), (selection, R.SELECTION)), (kept, other),
            source='Published Supplementary Figure 1, step 1.')
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, 'Nonretained material outside the library route'))
    decay = role('native polyadenylated RNA')
    adapter = role('5′ RNA adapter')
    stock = Scene()
    stock.strand('adapter RNA', [adapter], mod3='OH')
    a = g.input('five_rna_adapter', 'Source RNA adapter for the native RNA 5′ end',
                K.ADAPTER, state=stock)
    catalyst = g.input('rna_ligase', 'Source RNA ligase', K.CATALYST)
    ends = Scene()
    ends.strand('RNA template', [decay], mod5='p')
    ends.strand('RNA adapter', [adapter], mod3='OH')
    ends.ligation_end('RNA template', decay.name, kind='single-strand',
                      polarity='5-prime', owner='substrate')
    ends.ligation_end('RNA adapter', adapter.name, kind='single-strand', polarity='3-prime')
    ligated = Scene()
    ligated.strand('Representative product', [adapter, decay])
    ligated.junction('Representative product', adapter.name, decay.name,
                     'Adapter 3′ hydroxyl to native RNA 5′ phosphate')
    ligated.strand('Reaction companions', [role('unligated RNA, adapter and reaction material')])
    y = g.product('rna_ligated', '5′-adapter RNA and unligated companions',
                  K.MOLECULAR, state=ligated)
    g.react('ligate_five', 'Ligate the RNA adapter to the native 5′ phosphate',
            S.LIGATION, ((kept,R.TEMPLATE),(a,R.STRUCTURAL),(catalyst,R.CATALYST)),(y,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', ends,
                statement='The selected native RNA has a ligation-competent 5′ phosphate. '
                          'The adapter contributes a 3′ hydroxyl. Exact bases remain open.'))
    x=op(g,'rt',y,'INFERRED selected strand — oligo(dT)-adapter first-strand RT',reagent='Sourceoligo(dT)/adapterprimerandRTcomponentsunreviewed',product='cDNAplusoriginaladapterRNA/unextendedprimers/remnants; sourceVT21printedprimerinventory, completebodyunassembled',
         state=native_first_cdna())
    x=op(g,'short_pcr',x,'SourceFig1step4shortPCRgeneratesdsDNAtemplates',S.PCR,reagent='SourcepreMmeIPCRprimers/polymeraseunreviewed',product='Sourceadapter-bearingdsDNAcopies plusoriginalRNA/cDNA/reagentcompanions; fullcopygeometryunassembled')
    x=op(g,'mme_i',x,'INFERRED representative — MmeI generates a staggered tag end',S.DIGESTION,reagent='Source MmeI; source Figure 1 plus native MmeI N20/N18 cut model',product='SourceMmeIreactioncontainsboth5tag-bearingDNAanddistalpolyA-endDNAproducts plusuncutDNA/othercompanions; nophysicaldistalfragmentremovalasserted',
         state=_digested_population())
    x=op(g,'dna_adapter',x,'INFERRED representative — ligate the degenerate-overhang DNA adapter',S.LIGATION,reagent='Source 3′ DNA adapter pool; exact body sequences unassigned',product='Adapter-ligatedDNAclasses andbothMmeIdaughterclasses/unligatedadapters/reagents remaininsourcereaction',
         state=_ligated_tag_scene(),geometry=_tag_adapter_geometry())
    x=op(g,'final_pcr',x,'SourceFig1step7taglibraryPCR',S.PCR,reagent='SourcefinalPCRprimer/polymeraseinventoryunreviewed',product='Sourceamplifiedtaglibraryclasses plusoriginaltemplates/distalDNAdaughters/reactioncompanions; noperfectamplificationselectionassumed')
    x=clean(g,'page',x,'SourcefinalPAGEpurificationoftaglibrary; exactband/quantitativepartitionunreviewed')
    x=qc_split(g,'qc',x,'SourceFig1QCbranchwithretainedSBSproductionpreparation; exactassay/aliquotunreviewed')
    g.sequence(x,SequencingPlan(acquisition='unspecified',limitation='PublishedSupplementaryFig1SBSsequencing; exactinstrument/run/index/primergeometryunreviewed. Mappedend-tagsreportRNAcleavagepositions, notphysicalmiRNA-targetpairedmolecules.'))
    g.add_source_item(SourceItem('pending','Definingpublishedmainandactualdetailedlibrary/oligoreagentsources','MainDOIroutenoopenfulltext. PublishedSIactualworkflowread; historical adapter sequences and full RT/PCR/read geometry remain unassembled, noabsenceclaim.'))
    return g

PAGE_FILE = 'pare.html'

def render_page():
    graph = protocol_graph()
    return "\n".join((
        head("PARE"), '<main class="wrap"><h1>PARE</h1>',
        '<p><a href="01_pare.html">Research notes</a></p>',
        info('Private preview of the source library route. INFERRED — the displayed regional '
             'MmeI product follows the reported cleavage register. Exact adapter orders and '
             'full primer contacts remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'qc_retained')),
        '</main></body></html>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();cut=ExplicitDuplexCut('ACGTACGT',6,4);left,right=cut.products()
    c('ExplicitstaggeredcutretainsbothDNAproducts',cut.verify_conservation(),True)
    c('Bottomstrandconservationusesphysical5to3order',right[1]+left[1],revcomp(cut.top))
    c('Native5PligationpreservesRNAsequence',NativeEndRNA('ACGU').ligate_source_five_adapter('GGA'),'GGAACGU')
    try:NativeEndRNA('ACGU','OH').ligate_source_five_adapter('GGA');bad=False
    except ValueError:bad=True
    c('CannotinventRNA5endphosphorylation',bad,True)
    g=protocol_graph();c('MmeIdistalproductsnotdiscardedbeforeligation','bothMmeIdaughterclasses' in g.materials['dna_adapter_product'].label,True)
    c('QCassaydoesnotfeedSBSproduction','qc_retained' in g.materials and g.materials['qc_assay'].kind==K.QC,True)
    p=Source(sources_root()/'pare__10.1038+nbt1417'/'nbt1417_41587_2008_BFnbt1417_MOESM9_ESM.pdf.txt','get_sources --slugs pare__10.1038+nbt1417; Fig1renderinspected')
    if have(c,p,label='publishedsupplement'):
        t=p.path.read_text();c('ActualcaptionestablishesMmeIthenoverhangadapterligation','digested with MmeI' in t and 'overhang region' in t,True)
    c.report()
if __name__=='__main__':selftest()
