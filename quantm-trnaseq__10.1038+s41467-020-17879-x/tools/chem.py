"""Source-qualified QuantM tRNA library and readout."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_graph import AnnotationSlot,DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition, SourceCoverage,SourceDiscrepancy,SourceClaim
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,chemical_state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,chemical_state=chemical_state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,inputs=()):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,
                         state=self.x.state, chemical_state=self.x.chemical_state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y


from adapter_ligation import AdapterLigationGeometry
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,TRUSEQ_SMALL_RNA_RA5
from protocol_model import role
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from seqprimers import custom
import re
PAGE_FILE = 'quantm-trnaseq.html'
TITLE = 'QuantM-tRNA-seq — terminal capture and cDNA closure'

SOURCE_ORDERS={'ad5_A':'TTCCAACTGGATACTGrGrA','ad5_G':'TTCCAACTGGATACTGrGrG','ad5_U':'TTCCAACTGGATACTGrGrU','ad5_C':'TTCCAACTGGATACTGrGrC','ad3':"/5'Phos/GTATCCAGTTGGAATTCTCGGGTGCCAAGG/3ddC/",'rt':"/5'phos/NNGATCGTCGGACTGTAGAACTCTGAACGTGT/iSp18/CCTTGGCACCCGAGAATT",'pcr_f':'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA','pcr_r':'CAAGCAGAAGACGGCATACGAGAT[BARCODE]GTGACTGGAGTTCCTTGGCACCCGAGA'}
AD5_STEM='TTCCAACTGGATAC'
AD3_STEM=revcomp(AD5_STEM)
AD3_BODY=re.sub(r'/[^/]+/','',SOURCE_ORDERS['ad3'])
RT_LEFT=SOURCE_ORDERS['rt'].split('/iSp18/')[0].rsplit('/',1)[-1]
RT_BIND=SOURCE_ORDERS['rt'].split('/iSp18/')[1]
FORWARD_CONTACT = RT_LEFT[-25:]
INDEXED_CONTACT = RT_BIND[:15]
READ1 = custom('Read 1', 'Inferred RA5-derived Read 1 footprint', TRUSEQ_SMALL_RNA_RA5,
               'Published Fig. 1a, Fig. 2e, read preprocessing and Supplementary Data 1',
               'The compatible RA5 contact places the first two read bases at the closure junction. '
               'The publication does not name the Read 1 sequencing primer loaded on the NextSeq 550.')
AUTHORITY='PublishedPMC7428014 main59/189/193 andFig1p4; publishedData1MOESM5 actualmodifiedlibraryorders andSI1. UntreatedHEK293 branch; noYAMAT/DM/mim constructor inheritance.'
CIRCLIGASE_REFERENCE = 'Epicentre CircLigase ssDNA Ligase, EPILIT222 Rev. A (October 2012), §§4–5.'
SOURCE_OLIGO_EXCEPTIONS={'ad3':'Published Data1 whole order ends /3ddC/, a physical terminal dideoxy-C nucleotide. Model retains that additional C; generic source parser can remove the modification without retaining its nucleotide. Narrow raw-order extraction exception backed by whole original workbook fixture, not a chemistry or source-absence exemption.'}
PCR_PRIMER_EXCEPTIONS = {
    'pcr': 'Published Supplementary Data 1 gives the complete fixed flanks of the ordered '
           'indexed PCR primer around a symbolic [BARCODE]. The selected HEK293 index member '
           'and the width of that slot are unassigned, so the model keeps the variable-width '
           'window and checks the published 3′ contact on the first PCR copy.'
}
def canon(text):
    # Reuse exact canonical sequences only when present in the source body.
    for x in sorted((P5,P7,TRUSEQ_READ1,TRUSEQ_READ2),key=len,reverse=True):
        if x in text:return [Segment('source fixed prefix',text[:text.index(x)])] * bool(text[:text.index(x)])+[Segment('source canonical body',x)]+([Segment('source fixed suffix',text[text.index(x)+len(x):])]if text[text.index(x)+len(x):]else[])
    return [Segment('source fixed body',text)]
def oligo_scene(name):
    s=Scene()
    if name.startswith('ad5_'):
        base=name[-1];parts=[Segment('ad5 stem',AD5_STEM),Segment('ad5 DNA TG','TG'),Segment('ad5 RNA rG','G'),Segment('ad5 terminal ribobase',base)]
        s.strand('oligo',parts);s.ligation_end('oligo','ad5 terminal ribobase',kind='splinted',polarity='3-prime',owner='adapter',text='Source3OH terminal ribonucleotide ligation leg; occupied tRNA junction unassembled')
    elif name=='ad3':
        s.strand('oligo',[Segment('ad3 stem',AD3_STEM),Segment('ad3 fixed tail',AD3_BODY[len(AD3_STEM):]),Segment('physical terminal ddC','C',note='Additional terminal dideoxycytidine nucleotide')],mod5='P',mod3='ddC')
        s.ligation_end('oligo','ad3 stem',kind='splinted',polarity='5-prime',owner='adapter',text='Source5P ligation leg, full tRNA junction unassembled')
    elif name=='rt':
        s.strand('oligo', rt_parts(), mod5='P')
    elif name=='pcr_r':
        left, right = SOURCE_ORDERS[name].split('[BARCODE]')
        s.strand('oligo', (
            Segment('P7', left),
            Segment('sample index', '[BARCODE]', placeholder=True,
                    feature=feature('quantm.sample', 'sample_index', 'unknown',
                                    note='Published primer family; used value and width unassigned.')),
            Segment('Indexed arm', right),
        ))
    else:s.strand('oligo',canon(SOURCE_ORDERS[name]))
    return s

def rt_parts():
    return (
        Segment('source RT NN', 'NN', placeholder=True, note='Degenerate bases used to assess closure-junction bias'),
        Segment('source RT left DNA', RT_LEFT[2:]),
        role('nonnucleotide iSp18'),
        Segment('source RT binding DNA', RT_BIND),
    )


def circle_first_copy(circle):
    """Represent the forward-primed arc that supplies the indexed primer site."""
    forward = SOURCE_ORDERS['pcr_f']
    nn, left, _, binding, *cdna = circle.linear.segments
    left_prefix = nn.top + left.top[:-len(FORWARD_CONTACT)]
    copied_left = revcomp(left_prefix)
    if forward + copied_left[:-2] != P5 + TRUSEQ_SMALL_RNA_RA5:
        raise ValueError('the forward primer and copied RT handle must supply P5 and RA5 before NN')
    return Construct((
        Segment('P5', P5),
        Segment('RA5-derived Read 1 site', TRUSEQ_SMALL_RNA_RA5, 'r1', inferred=True),
        Segment('Copied junction NN', copied_left[-2:], placeholder=True, inferred=True),
        *complement_segments(cdna, suffix=''),
        Segment('Remaining copied RT binding arm', revcomp(binding.top[len(INDEXED_CONTACT):]),
                inferred=True),
        Segment('Copied indexed-primer target', revcomp(INDEXED_CONTACT), inferred=True),
    ), name='Conditional DNA copy across the closure junction')


def indexed_pcr_contact(first_copy, index):
    """Conditional indexed-primer site on the opposite RT-derived arm."""
    indexed_prefix, indexed_body = SOURCE_ORDERS['pcr_r'].split('[BARCODE]')
    if not indexed_body.endswith(INDEXED_CONTACT):
        raise ValueError('the indexed primer must contact the complementary copy of the RT priming arm')
    view = Scene()
    view.strand('conditional first copy', first_copy.segments, label=first_copy.name)
    view.anneal('indexed primer', (
        Segment('Indexed primer fixed 5′ leader', indexed_prefix),
        index,
        Segment('Indexed primer free tail', indexed_body[:-len(INDEXED_CONTACT)]),
        Segment('Indexed primer 3′ contact', INDEXED_CONTACT),
    ), to='conditional first copy', pair=('Indexed primer 3′ contact', 'Copied indexed-primer target'),
                unpaired=('Indexed primer fixed 5′ leader', 'sample index', 'Indexed primer free tail'))
    view.junction('conditional first copy', 'Copied junction NN',
                  'Variable tRNA interval to the RT stop', 'Copied CircLigase junction')
    return view


def captured_trna_scene(*, with_rt_primer=False):
    # Figure 1a shows both couplings. Data 1 supplies the representative rGrA
    # adapter and RT oligo. Only the matching discriminator is inferred.
    ad5_extension = SOURCE_ORDERS['ad5_A'][len(AD5_STEM):].replace('r', '')
    trna_overhang = revcomp(ad5_extension).replace('T', 'U')
    rt_site = revcomp(RT_BIND)
    if not AD3_BODY.endswith(rt_site):
        raise ValueError('QuantM RT primer does not match the source 3′ adapter tail')

    scene = Scene()
    scene.strand('captured', (
        Segment('5′ adapter DNA', AD5_STEM + ad5_extension[:-2]),
        Segment('5′ adapter rGrA', ad5_extension[-2:]),
        role('tRNA body'),
        Segment('selected discriminator', trna_overhang[0], inferred=True),
        Segment('mature CCA', trna_overhang[1:]),
        Segment('3′ adapter stem and linker', AD3_BODY[:-len(rt_site)]),
        Segment('3′ adapter RT landing site', rt_site),
        Segment('physical terminal ddC', 'C'),
    ), label='Selected adapter-linked tRNA', mod3='ddC')
    scene.junction('captured', '5′ adapter rGrA', 'tRNA body', 'Ligated tRNA 5′ end')
    scene.junction('captured', 'mature CCA', '3′ adapter stem and linker', 'Ligated tRNA 3′ end')
    if with_rt_primer:
        primer = rt_parts()
        scene.anneal('rt', primer, to='captured',
                     pair=('source RT binding DNA', '3′ adapter RT landing site'),
                     unpaired=tuple(segment.name for segment in primer[:-1]),
                     label='RT primer', mod5='P')
    return scene


def adapter_scene():
    s=Scene();s.strand('ad5',[Segment('ad5 stem',AD5_STEM),Segment('CCA/discriminator overhang','TGGA')]);s.anneal('ad3',[Segment('ad3 stem',AD3_STEM),Segment('ad3 unpaired tail',AD3_BODY[len(AD3_STEM):]),Segment('ad3 ddC','C')],to='ad5',pair=('ad3 stem','ad5 stem'),mod5='P',mod3='ddC',unpaired=('ad3 unpaired tail','ad3 ddC'))
    s.ligation_end('ad5','CCA/discriminator overhang',kind='splinted',polarity='3-prime',owner='adapter',text='Representative source rG/rA3OH leg; maturetRNA partner unassembled')
    s.ligation_end('ad3','ad3 stem',kind='splinted',polarity='5-prime',owner='adapter',text='Source5P leg; actual heterogeneous tRNA ends/product unassembled');return s

def source_oligo(b,key,name):
    chem={'source_ordering':SOURCE_ORDERS[name]}
    if name.startswith('ad5_'):chem['sugar_blocks']=[{'start':0,'end':16,'sugar':'DNA'},{'start':16,'end':18,'sugar':'RNA','raw':'rGr'+name[-1]}]
    if name=='ad3':chem.update({'terminal_nucleotide':'ddC additional C','five_prime':'P','three_prime':'dideoxy'})
    if name=='rt':chem.update({'five_prime':'P','non_nucleotide_parts':[{'identity':'iSp18','after_base':len(RT_LEFT),'bases':False}],'NN_purpose':'closure-junction bias assessment'})
    state = oligo_scene(name)
    if name in ('pcr_f', 'pcr_r'):
        chem = Construct(state.strands['oligo'].segs, name='Published QuantM PCR primer')
    return b.g.input(key.lower(),'Source whole modified '+name,K.OLIGO,state=state,chemical_state=chem)

def protocol_graph():
    b=B('QuantM-tRNAseq selected matureCCA capture and truncatedcDNA recovery',AUTHORITY,'SourceHEK293totalRNA, selecteduntreatedbranch');g=b.g
    g.add_source_item(SourceItem('rna_variant_notation','Main189 writes5prime-adapter variant rGrT; actualData1 named5primeAD ordering has rGrU.','Model uses explicit Data1 ordering and preserves both source notations; actual ordered/used variant unverified, no silentT/U repair.'))
    g.add_source_item(SourceItem('boundary','Main59/Fig1: BOTHtRNAends captured using matureCCA-compatible adapter, PAGE retains truncated+fullcDNAs before circularization.','Combination of capture and postRT product fates, not circularization alone or a tissue panel. Mapping10nt threshold is computational, not physicalRNA sizecut.'))
    initial_qc_source = 'Published QuantM-tRNAseq Methods, PMC7428014 JATS line 189'
    nano = g.product('input_nano_aliquot', 'Total RNA for NanoDrop measurement', K.QC)
    integrity = g.product('input_integrity_aliquot', 'Total RNA for integrity assessment', K.QC)
    production = g.product('input_qc_remainder', 'Total RNA stock retained for deacylation', K.MOLECULAR)
    g.react('input_qc', 'Allocate RNA to separate analytical measurements', S.SPLIT,
            ((b.x,R.TEMPLATE),), (nano,integrity,production),
            source=initial_qc_source, changes_molecule=False)
    for key, aliquot, assay, result in (
        ('input_nano', nano, 'Thermo Fisher NanoDrop', 'Measured total RNA concentration'),
        ('input_integrity', integrity, '1.2% denaturing formaldehyde agarose gel', 'Checked RNA integrity'),
    ):
        instrument = g.input(key + '_assay', assay, K.CONDITION, source=initial_qc_source)
        measured = g.product(key + '_measured', result, K.QC)
        g.react(key + '_measure', result, S.GENERIC,
                ((aliquot,R.TEMPLATE),(instrument,R.CONDITION)), (measured,),
                source=initial_qc_source, changes_molecule=False)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material outside the library.'))
    b.x = production
    b.op('deacylate','Remove terminal amino acids from the RNA preparation',S.CHEMICAL_CONVERSION,inputs=(b.cond('deacyl_conditions','Actualsourcebasicdeacylation'),),product='Source deacylated totalRNA mixture; matureCCA5P/3OH subset and other RNA classes, conversion unassembled')
    b.aliquot('one_ug','Actual1ug deacylatedRNA selected','Actual1ug selected RNA','Untransferred deacylated RNA stock')
    ad5=[source_oligo(b,'ad5_'+x,'ad5_'+x)for x in ('A','G','U','C')];ad3=source_oligo(b,'ad3','ad3')
    g.cover_source_item(SourceCoverage(
        'rna_variant_notation', 'modelled', 'ad5_u',
        'Represent the explicit ribouridine order from Supplementary Data 1. The representative '
        'ligation uses the rGrA branch. The printed Methods discrepancy and uncertainty remain visible.'))
    g.annotate(SourceDiscrepancy(
        'ad5_u', 'The published 5′ adapter variant has two spellings',
        (SourceClaim('Published Methods, JATS line 189', 'rGrT'),
         SourceClaim('Supplementary Data 1, 5′ AD order', 'rGrU')),
        'Use the explicit Data 1 oligo order for the rGrU stock reference.',
        'Figure 1 identifies the terminal positions as ribonucleotides. '
        'The representative ligation shows the separate rGrA variant.',
        'Neither source says which spelling matches the oligo actually ordered.',
        slot=AnnotationSlot.INTRO,
    ))
    duplex=g.product('annealed_adapters','ActualRNA+10pmol3adapter/10pmoltotal4member5adapter mixture; occupiedRNA/complexstatesunassembled',K.MOLECULAR)
    g.react('adapter_anneal','SourceRNA+adapters95C2min/37C15min5mMTris8/.5mMEDTA/10mMMgCl2',S.HYBRIDIZATION,((b.x,R.TEMPLATE),)+tuple((x,R.STRUCTURAL)for x in ad5)+((ad3,R.STRUCTURAL),b.cond('adapter_hyb_conditions','Actual5mMTris8/.5mMEDTA/10mMMgCl2')),(duplex,));b.x=duplex
    acceptor = Scene()
    acceptor.strand('mature tRNA', (role('Native tRNA body'), Segment('Mature CCA terminus', 'CCA')),
                    label='Selected mature tRNA end class', mod5='P', mod3='OH')
    rna_component=g.product('heated_rna_component','RNA component of same heated RNA/adapter mixture; occupiedcomplexstateunassembled',K.MOLECULAR,state=acceptor)
    adapter_component=g.product('heated_adapter_component','Copresent adapter components of same heated mixture; no newfreeadapteraddition, occupiedstatesunassembled',K.ADAPTER,state=adapter_scene())
    g.react('heated_components','Same-tube heated mixture component inventory, not physicalfractions or fresh additions',S.GENERIC,((duplex,R.TEMPLATE),),(rna_component,adapter_component),changes_molecule=False);b.x=rna_component
    b.op('capture_ligation','INFERRED — selected product of ligation at both tRNA ends',S.LIGATION,((adapter_component,R.STRUCTURAL),b.cat('rnl2','ActualsourceRnl2'),b.cond('rnl2_conditions','SourceRNA-ligasebuffer; fullmanufacturerrecipeunassembled')),geometry=AdapterLigationGeometry.known('splinted',rna_component.state,adapter_component.state,statement='Known source14bp duplex and two ligation legs; representative rGrA/actual4variantmix, whole tRNA/occupied/sealed products unassembled.'),product='Ligation preparation with representative doubly sealed tRNA; other product classes unassigned',state=captured_trna_scene())
    b.clean('lig_precip','Sourceethanol/two75percentethanol/10ulwater',inputs=(b.stock('glycoblue_lig','ActualGlycoBluecarrier forligationprecipitation'),))
    rt=source_oligo(b,'rt_primer','rt')
    rt_source = 'Published QuantM Methods, PMC7428014 JATS line 189, primer hybridization and cDNA synthesis'
    annealed = g.product('rt_anneal_product', 'Representative tRNA RT priming complex',
                         K.MOLECULAR, state=captured_trna_scene(with_rt_primer=True))
    carried_rt = g.product('rt_primer_carried', 'RT primer in the same annealed mixture',
                           K.OLIGO, state=rt.state, chemical_state=rt.chemical_state)
    g.react('rt_anneal', 'INFERRED — RT primer anneals to the selected ligated tRNA',
            S.HYBRIDIZATION,
            ((b.x, R.TEMPLATE), (rt, R.STRUCTURAL),
             b.cond('rt_anneal_conditions', 'Source primer hybridization and cooled anneal')),
            (annealed, carried_rt), source=rt_source)
    b.x = annealed
    rtstock=g.input('rt_inventory','SuperScript IV reverse transcription supplies',
                    K.MOLECULAR, source=rt_source)
    enzyme=g.product('rt_ssiv','SuperScript IV enzyme contribution',K.CATALYST)
    nt=g.product('rt_nt','dNTPs for cDNA synthesis (concentration not stated in Methods)',K.MOLECULAR)
    g.react('rt_inventory_components','Account for the reverse transcription supplies',
            S.GENERIC,((rtstock,R.TEMPLATE),),(enzyme,nt),changes_molecule=False,source=rt_source)
    g.declare_reviewed_scope(('rt_inventory', 'rt_inventory_components'), rt_source)
    b.op('rt','Reverse-transcribe the RNA using its annealed primer',S.REVERSE_TRANSCRIPTION,
         inputs=((carried_rt,R.STRUCTURAL),(enzyme,R.CATALYST),(nt,R.STRUCTURAL),b.cond('rt_program','55 °C for 60 min')),product='SourceRNA/cDNAhybrids includingfull-length and modification/structure-truncatedcDNAs; wholeproductsunassembled')
    g.declare_reviewed_scope(('rt_program',), rt_source)
    copied_start = complement_segments(annealed.state.strands['captured'].segs[3:6], suffix='')
    body = Construct((*rt_parts(), *(replace(part, inferred=True) for part in copied_start),
                      role('Variable tRNA interval to the RT stop', inferred=True)),
                     name='Representative RT-primer-bearing cDNA')
    linear_view = Scene()
    linear_view.strand('cDNA', list(body), mod5='P', mod3='OH',
                       label='Selected ligatable cDNA class')
    b.op('rna_hydrolyze','Source.1NNaOH98C20min RNA hydrolysis',S.CHEMICAL_CONVERSION,
         inputs=(b.cond('naoh','ActualNaOHprogramme'),),state=linear_view,
         product='SourcecDNA preparation afterRNAhydrolysis; freeRNAhydrolysisproducts/carryoverunassembled')
    b.clean('post_rt_precip','Sourceethanol/two75percentwashes/12ulwater',inputs=(b.stock('glycoblue_rt','ActualGlycoBluecarrier'),))
    b.clean('page','Excise the observed tRNA-derived cDNA bands from denaturing PAGE',
            inputs=(b.stock('sybr_gold','Actual SYBR Gold stain'),))
    g.cover_source_item(SourceCoverage('boundary', 'modelled', 'page'))
    b.op('shear_cdna_gel', 'Shear the excised PAGE slices into the receiving tube',
         S.GENERIC, inputs=(b.cond('nested_tubes', 'Nested tubes centrifuged to shear the gel'),),
         product='Crushed PAGE gel containing the selected cDNAs', state=b.x.state)
    b.op('elute_cdna', 'Elute cDNA from the crushed PAGE gel during freeze and overnight incubation',
         S.GENERIC,
         inputs=(b.cond('page_elution', 'NaCl/Tris/EDTA; dry ice for 30 min, then room temperature overnight'),),
         product='Elution slurry with cDNA released from the crushed gel', state=b.x.state)
    g.declare_reviewed_scope(('nested_tubes', 'shear_cdna_gel', 'page_elution', 'elute_cdna'),
                             'Published QuantM Methods, PMC7428014 line 189.')
    b.clean('extract_cdna', 'Isopropanol-precipitate the eluted cDNA, wash twice and resuspend',
            inputs=(b.stock('glycoblue_extract', 'GlycoBlue carrier for cDNA precipitation'),))
    retained = b.x.state.strands['cDNA']
    body = Construct(retained.segs, name='Recovered RT-primer-bearing cDNA')
    closed = circularize_ssdna(body, five_prime_phosphate=(retained.mod5 == 'P'))
    other_cdna = Scene()
    other_cdna.strand('circularization residuals',
                      [role('Possible unclosed linear cDNA and adenylated intermediate')],
                      label='Other molecular classes in the same ligation mixture')
    circle_mixture = tuple(closed.rows()) + tuple(other_cdna.rows())
    b.op('circle','Close a single cDNA strand with CircLigase at 60°C for 1 h',S.CIRCULARIZATION,
         inputs=(b.cat('circligase','Epicentre CircLigase, study concentration 0.5 U/µL'),
                 b.stock('circ_atp','ATP supply in the named CircLigase reference; study dose unassigned',
                         source=CIRCLIGASE_REFERENCE, inferred=True),
                 b.cond('circle_conditions','CircLigase reaction conditions; study buffer and MnCl₂ assignment unresolved')),
         state=circle_mixture, chemical_state=closed, geometry=CircularizationGeometry.known(
             'single-strand intramolecular ligation',
             statement='Figure 2e tracks the junction between the copied 3′ end and the degenerate 5′ RT-primer bases.'),
         product='CircLigase mixture with a representative closed cDNA and possible unclosed products')
    b.op('circle_heat_stop','Terminate the CircLigase reaction at 80°C for 20 min',
         S.THERMAL_TREATMENT, inputs=(b.cond('circle_stop_condition','Source heat termination'),),
         state=b.x.state, chemical_state=b.x.chemical_state, product='Heat-treated circularization mixture')
    g.declare_reviewed_scope(('circ_atp',), CIRCLIGASE_REFERENCE +
                             ' ATP-dependent enzyme reference; actual study ATP amount unassigned.')
    b.clean('circle_precip','Sourceethanol/two75percentwashes/12.5ulwater',inputs=(b.stock('glycoblue_circle','ActualGlycoBluecarrier'),))
    pf=source_oligo(b,'pcr_forward','pcr_f');pr=source_oligo(b,'pcr_reverse','pcr_r')
    q5_scope = ('Published PMC7428014, methods and Supplementary Data 1. NEB M0544 product '
                'instructions distinguish the Ultra II master mix from separately supplied oligos. '
                'Use the source-ordered QuantM primers, with the study stock revision and '
                'cycling conditions beyond the stated seven cycles unassigned.')
    master = g.input('q5_master', 'NEBNext Ultra II Q5 Master Mix', K.MOLECULAR, source=q5_scope)
    pol=g.product('q5_enzyme','SameactualcommercialmasterQ5polymerase',K.CATALYST);pnt=g.product('q5_nt','SameactualcommercialmasterdNTP inventory; doseunassigned',K.MOLECULAR);pbuf=g.product('q5_buffer','Sameactualcommercialmasterconditions',K.CONDITION)
    g.react('q5_components', 'Identify the co-present master mix contributions',
            S.GENERIC, ((master, R.TEMPLATE),), (pol, pnt, pbuf),
            changes_molecule=False, source=q5_scope)
    g.declare_reviewed_scope(('q5_components',), q5_scope)
    forward_contact = revcomp(FORWARD_CONTACT)
    reverse_contact = INDEXED_CONTACT
    if not SOURCE_ORDERS['pcr_f'].endswith(forward_contact) or not SOURCE_ORDERS['pcr_r'].endswith(reverse_contact):
        raise ValueError('QuantM PCR primers do not match the reported RT-derived handle intervals')
    pcr_contact_scope = (
        f'The forward primer has a {len(forward_contact)}-base 3′ match to the circular RT-derived '
        f'handle. The indexed primer has a {len(reverse_contact)}-base 3′ match to a complementary '
        'copy of the other handle. That copy can follow the circular DNA arc in the reference '
        'without crossing iSp18. Actual first-copy extent and occupied products remain open.')
    contact = PCRStrandContact('circle', pf.id, pf.chemical_state, len(forward_contact))
    geometry = StrandPCRGeometry(b.x.chemical_state, (contact,), pcr_contact_scope)
    first_copy = circle_first_copy(b.x.chemical_state)
    native_index = next(part for part in pr.state.strands['oligo'].segs if part.feature)
    first_copy_view = indexed_pcr_contact(first_copy, native_index)
    second_copy = PrimerExtension(first_copy, pr.chemical_state, len(INDEXED_CONTACT),
                                 pcr_contact_scope).product('Indexed-primer daughter')
    copied_indexed_primer = tuple(
        replace(segment, inferred=True)
        for segment in complement_segments(pr.state.strands['oligo'].segs)
    )
    library_construct = Construct((*first_copy.segments[:-1], *copied_indexed_primer),
                                 name='Inferred QuantM amplicon from a truncated HEK293 cDNA')
    reciprocal = Construct(complement_segments(second_copy.segments))
    if not PrimerExtension.matches_reference(reciprocal, library_construct):
        raise ValueError('The selected QuantM PCR daughters must account for the final library')
    library_view = Scene.duplex(
        library_construct.segments, label=library_construct.name,
        unpaired=tuple(segment.name + "'" for segment in library_construct if segment.is_role_token()))
    library_view.note('top', 'The copied NN is the CircLigase junction-bias probe. '
                      'The ordered PCR sample index is a separate interval.')
    b.op('pcr','SourceNEBNextUltraIIQ5master/7cycles selectedHEK293',S.PCR,geometry=geometry,inputs=((pf,R.STRUCTURAL),(pr,R.STRUCTURAL),(pol,R.CATALYST),(pnt,R.STRUCTURAL),(pbuf,R.CONDITION)),product='Source indexed amplified full/truncated cDNA library preparation',state=library_view)
    g.annotate(DetailView('pcr', 'INFERRED — indexed primer on the conditional first copy',
                          'A selected DNA copy crosses the closure junction and reaches the opposite RT-derived arm.',
                          state=first_copy_view))
    gel = g.input('agarose_gel', '2% agarose gel with ethidium bromide', K.SELECTION)
    slices = g.product('agarose_product', 'Excised 100–250 bp amplified-library region',
                       K.MOLECULAR, state=b.x.state)
    rest = g.product('agarose_remainder', 'Gel regions outside the excised window', K.WASTE)
    g.react('agarose', 'Excise the 100–250 bp amplified DNA region',
            S.SELECTION, ((b.x, R.TEMPLATE), (gel, R.SELECTION)), (slices, rest),
            source='Published library preparation Methods.')
    g.discard(rest, 'The excised gel slices supply the DNA recovery.')
    b.x = slices
    b.clean('final_extract', 'Recover DNA with QIAquick, dissolving the gel at room temperature '
            'and including the kit’s optional steps')
    b.clean('final_precipitation', 'Ethanol-precipitate the recovered library and resuspend in 10 µL water',
            inputs=(b.stock('glycoblue_final', 'Source GlycoBlue carrier'),))
    qc_source = 'Published Methods, QuantM-tRNA-seq library preparation'
    qc = g.product('final_qc_selected', 'Separate aliquot for library quantification and QC', K.QC)
    qubit_sample = g.product('qubit_library_qc', 'Library aliquot for Qubit', K.QC)
    sizing_sample = g.product('sizing_library_qc', 'Library aliquot for Bioanalyzer sizing', K.QC)
    retained = g.product('final_qc_remainder', 'Measured library stock retained for pooling',
                         K.MOLECULAR, state=b.x.state)
    g.react('final_qc', 'Withdraw analytical material from the recovered library', S.SPLIT,
            ((b.x, R.TEMPLATE),), (qc, qubit_sample, sizing_sample, retained),
            changes_molecule=False, source=qc_source)
    for name, aliquot, instrument, label in (
        ('qubit', qubit_sample, 'Qubit', 'Measure library concentration'),
        ('bioanalyzer', sizing_sample, 'DNA HS Bioanalyzer chip', 'Assess library quality'),
    ):
        condition = g.input(name+'_library_instrument', instrument, K.CONDITION, source=qc_source)
        analyzed = g.product(name+'_library_assayed', label+' aliquot after analysis', K.QC)
        g.react(name+'_library_measurement', label, S.GENERIC,
                ((aliquot,R.TEMPLATE),(condition,R.CONDITION)), (analyzed,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(analyzed.id, Disposition.QC,
                                 'Separate analytical material. Source pooling is directed by qPCR.'))
    q_assay = g.input('quantification_assay', 'Library qPCR (Methods state only “library multiplexing directed by qPCR”; kit, primers and aliquot not given)',
                      K.CONDITION, source=qc_source)
    measured = g.product('measured_aliquot', 'Analytical material outside the pool', K.QC)
    concentration = g.product('qpcr_pool_input', 'Library quantification used for multiplexing',
                              K.CONDITION)
    g.react('measure_for_pool', 'Measure library abundance for the multiplexed pool', S.GENERIC,
            ((qc, R.TEMPLATE), (q_assay, R.CONDITION)), (measured, concentration),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independently analyzed material.'))
    selected = g.product('pool_aliquot_selected', 'Library contribution selected by qPCR',
                         K.MOLECULAR, state=retained.state)
    rest = g.product('pool_aliquot_remainder', 'Library stock outside the multiplexing allocation',
                     K.MOLECULAR, state=retained.state)
    g.react('pool_aliquot', 'Select the library contribution using the qPCR result',
            S.SPLIT, ((retained,R.TEMPLATE),(concentration,R.CONDITION)), (selected,rest),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Amount and subsequent use are unassigned.'))
    other=g.input('other_library_aliquots','Other library contributions; normalization volumes unassigned',K.MOLECULAR)
    pool=g.product('library_pool','Actual multiplexed library pool, selected contribution shown',
                   K.MOLECULAR,state=selected.state)
    g.react('pool','Combine the qPCR-selected contributions',S.POOL,
            ((selected,R.TEMPLATE),(other,R.TEMPLATE)),(pool,),changes_molecule=False,source=qc_source)
    b.x=pool
    run_source = 'Published PMC7428014, QuantM-tRNA-seq library preparation, line 189'
    instrument = g.input('nextseq_550', 'Illumina NextSeq 550 (v2.5), Genomics Core Facility',
                         K.CONDITION, source=run_source)
    lib = g.product('library', 'Selected QuantM contribution to the sequencing pool',
                    K.LIBRARY, state=pool.state)
    g.react('load', 'Submit the multiplexed pool for single-end acquisition',
            S.GENERIC, ((pool, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'load', lib.id), run_source)
    g.declare_reviewed_scope(
        ('source', 'input_qc', 'input_nano_assay', 'input_nano_measure', 'input_integrity_assay',
         'input_integrity_measure', 'deacyl_conditions', 'deacylate', 'one_ug'),
        'Published PMC7428014, Fig. 1 HEK293 material and Methods line 189, input and deacylation.')
    g.declare_reviewed_scope(
        ('ad3', 'ad5_a', 'ad5_c', 'ad5_g', 'ad5_u', 'adapter_anneal', 'adapter_hyb_conditions',
         'heated_components', 'capture_ligation', 'rnl2', 'rnl2_conditions', 'glycoblue_lig',
         'lig_precip', 'lig_precip_condition'),
        'Published PMC7428014 Fig. 1, Methods line 189 and Supplementary Data 1 QuantM oligos, '
        'splint assembly, ligation and recovery. The printed U/T variant discrepancy remains open.')
    g.declare_reviewed_scope(
        ('rt_primer', 'rt_anneal', 'rt_anneal_conditions', 'rt', 'rna_hydrolyze', 'naoh',
         'glycoblue_rt', 'post_rt_precip', 'post_rt_precip_condition', 'sybr_gold', 'page_condition',
         'glycoblue_extract', 'extract_cdna', 'extract_cdna_condition'),
        'Published PMC7428014 Methods line 189 and Supplementary Data 1, RT primer, synthesis, '
        'RNA hydrolysis, PAGE and cDNA precipitation.')
    g.declare_reviewed_scope(
        ('circle', 'circligase', 'circle_conditions', 'circle_heat_stop', 'circle_stop_condition',
         'glycoblue_circle', 'circle_precip', 'circle_precip_condition',
         'q5_master', 'pcr_forward', 'pcr_reverse', 'pcr'),
        'Published PMC7428014 Methods line 189 and Supplementary Data 1, circularization, '
        'recovery and HEK293 library amplification; commercial stock internals remain open.')
    g.declare_reviewed_scope(
        ('agarose_gel', 'agarose', 'final_extract', 'final_extract_condition',
         'glycoblue_final', 'final_precipitation', 'final_precipitation_condition', 'final_qc',
         'qubit_library_instrument', 'qubit_library_measurement', 'bioanalyzer_library_instrument',
         'bioanalyzer_library_measurement', 'quantification_assay', 'measure_for_pool',
         'pool_aliquot', 'other_library_aliquots', 'pool'),
        'Published PMC7428014 Methods line 189, final gel, recovery, QC and qPCR-directed multiplexing.')
    g.annotate(SourceDiscrepancy(
        lib.id, 'QuantM Read 1 trimming descriptions differ',
        (SourceClaim('Published PMC7428014, preprocessing, JATS line 193',
                     'Trim the first two bases before removing the 5′ and 3′ adapter motifs.'),
         SourceClaim('GEO GSM4202814, Data processing',
                     'Lists successive 5′ and 3′ Cutadapt passes without the initial cut.')),
        'Use the published preprocessing for the method overview.',
        'GSM4202814 (293_tRNA_1; SRX7267135) confirms the matched preparation and NextSeq 550.',
        'The catalog description does not establish exact trim history, the index mask, or stored read length.',
    ))
    g.sequence(lib, SequencingPlan(
        library=library_construct, primers=(READ1,),
        read_lengths={'Read 1': 110},
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        limitation='Published NextSeq 550 single-end acquisition. The trimming and alignment '
                   'are post-acquisition processing. GSM4202814 links to SRX7267135 for the matched '
                   'HEK293 NextSeq 550 preparation. The RA5-derived Read 1 footprint is inferred. '
                   'The publication names neither the loaded Read 1 primer, the HEK293 sample-index member nor index cycles.',
    ))
    return g

def retained_route(graph):
    from chemdraw import MolecularState, Workflow, workflow_panel

    selected = graph.materials['heated_rna_component']
    workflow = Workflow(MolecularState('Mature tRNA component', tuple(selected.state.rows())),
                        track_graph=False)
    for endpoint, title, note in (
        ('capture_ligation_product', 'Capture both ends of a mature tRNA',
         'The representative tRNA has an inferred U discriminator matched by the rGrA adapter.'),
        ('rt_anneal_product', 'Anneal the RT primer to the 3′ adapter',
         'The primer pairs to 18 bases on the adapter. The 5′ phosphate, NN and iSp18 remain on the primer.'),
        ('extract_cdna_kept', 'Copy the ligated RNA and retain its cDNA',
         'The selected truncated class retains the copied adapter and mature CCA. Full-length '
         'cDNA can also continue after RNA hydrolysis and PAGE.'),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    circle = graph.materials['circle_product'].chemical_state
    workflow.react('Join the two ends of the retained cDNA', circle.rows(),
                   name='Representative covalently closed cDNA',
                   note='The two degenerate RT-primer bases mark the closure-junction bias assessment.')
    indexed_primer = graph.materials['pcr_reverse'].chemical_state
    index = next(part for part in indexed_primer if part.feature)
    workflow.react('Copy the circular DNA arc from the forward PCR primer',
                   indexed_pcr_contact(circle_first_copy(circle), index).rows(),
                   name='Inferred first PCR copy and indexed-primer contact',
                   note='The forward primer supplies P5. Copying continues across the closure junction '
                        'to the RT binding arm, where the indexed primer pairs.')
    workflow.react('Amplify the indexed duplex by PCR',
                   graph.materials['pcr_product'].state.rows(),
                   name='Inferred indexed PCR duplex',
                   note='The indexed primer supplies the sample index and P7. The copied arc avoids iSp18.')
    workflow.react('Select and pool the indexed library',
                   graph.materials['library'].state.rows(),
                   name='Selected contribution to the sequenced pool',
                   note='Gel recovery retains the 100–250 bp fraction. qPCR guides pooling.')
    return workflow_panel(workflow, cls='long')


def render_page():
    from page import head
    from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>' + TITLE + '</h1>',
        '<p>Profile mature tRNAs in HEK293 cells using a splint that captures both RNA ends. '
        '<a href="https://doi.org/10.1038/s41467-020-17879-x">Pinkard et al. (2020)</a>.</p>',
        AnnotationSlot.INTRO,
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full RNA preparation, cDNA recovery, library workup and QC</summary>',
        WorkflowSection('Complete molecular preparation'),
        '</details>',
        '<details><summary>Capture oligo variants and source evidence</summary>',
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library', caption='Inferred indexed duplex from the selected truncated HEK293 cDNA class',
            note='The reported NextSeq 550 single-end read fits a Read 1 entry at the RA5-derived site. '
                 'Its first two bases record the CircLigase junction bias. The PCR sample index is separate.',
            reads=(SourceRead('Read 1', 110, 'Copied junction NN, then tRNA-derived sequence. '
                              'Trim the first two bases and adapter motifs before alignment.', 'include'),),
        ),
        AnnotationSlot.SEQUENCING,
        '<p class="research-notes"><a href="01_quantm-trnaseq.html">Research notes</a></p></main>',
    ], collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from seqprimers import locate
    import zipfile,xml.etree.ElementTree as E
    c=Check();g=protocol_graph();adapter_scene()
    c('PhysicalddCnucleotideretained',len(AD3_BODY)+1,31)
    c('RT NN records its source-defined role',g.materials['rt_primer'].chemical_state['NN_purpose'],'closure-junction bias assessment')
    c('RNAactuallyheatedwithadapters',g.steps['adapter_anneal'].inputs[0].material,'one_ug_selected')
    c('LigationusesheatedRNAmixtureonce',g.steps['heated_components'].inputs[0].material,'annealed_adapters')
    c('Ligationadapterisretainedheatedcomponent',g.steps['capture_ligation'].inputs[1].material,'heated_adapter_component')
    c('ActualRTprimeronlyoneexternalinput',sum(x.id=='rt_primer' for x in g.materials.values()),1)
    c('Circligaseaftertruncatedproductselection',g.steps['circle'].inputs[0].material,'extract_cdna_kept')
    c('Multiplexinghasotherlibrarycontributor',g.steps['pool'].inputs[1].material,'other_library_aliquots')
    c('Sequencing submission receives the multiplexed pool', g.steps['load'].inputs[0].material, 'library_pool')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-020-17879-x_supp_41467_2020_17879_MOESM5_ESM.xlsx'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-020-17879-x')):
        z=zipfile.ZipFile(p);ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'};root=E.fromstring(z.read('xl/sharedStrings.xml'));strings=[''.join(x.itertext())for x in root.findall('s:si',ns)];actual={''.join(x.split())for x in strings}
        for k,v in SOURCE_ORDERS.items():c('Wholemodifiedsourceorder '+k,''.join(v.split())in actual,True)
    c('RT reuses the primer from the annealed mixture',
      g.steps['rt'].inputs[1].material, 'rt_primer_carried')
    plan = g.sequencing['library']
    read1_site = locate(plan.library, READ1)
    c('Read 1 starts at the copied closure-junction degeneracy', read1_site.reads_from,
      'Copied junction NN')
    c('Both sequencing boundaries are carried through recovered duplex',
      (plan.library.top().startswith(P5), plan.library.top().endswith(revcomp(P7))), (True, True))
    c('Recovered library retains the CCA junction from RNA capture',
      next(part.top for part in plan.library if part.name == 'mature CCA'), 'CCA')
    c('Publication graph source and material gate',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
