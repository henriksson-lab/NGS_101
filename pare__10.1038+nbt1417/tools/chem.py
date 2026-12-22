"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, Scene, Segment, complement_segments, revcomp, feature,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_model import role
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem,
                            SourceCoverage, SourceClaim, SourceDiscrepancy, AnnotationSlot, SequencingPlan,
                            Terminal, Disposition)
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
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
    if kind == S.LIGATION:
        if geometry is None:
            raise ValueError(f"{key} requires explicit adapter ligation geometry")
        kwargs['geometry'] = geometry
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
    assay = g.product(key + '_assay', 'Physically separate source analytical aliquot',
                      K.QC, state=x.state)
    kept=g.product(key+'_retained','Unassayed retained library for sequencing',K.LIBRARY,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE = ('German et al. 2008, Nat. Biotechnol. 26:941–946, doi:10.1038/nbt1417, published '
          'Methods “Construction of libraries” (p. 945–946) and published Supplementary Figure 1')

PCR_PRIMER_EXCEPTIONS = {
    'final_pcr': 'The published 2008 Methods (p. 946) state only that the adapter-ligated tags were '
                 '“amplified by PCR” for 18 cycles; neither the final paginated article nor its '
                 'Supplementary Figure 1 prints the two final primer orders. The same authors’ 2009 '
                 'detailed protocol (Materials, p. 358) prints compatible P5 and P7 primers whose 3′ ends '
                 'match the two adapters; they are drawn as a separate conditional reference, not '
                 'assigned to the native 2008 reaction.',
}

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
        Segment('RT primer 5′ adapter region', NATIVE_RT_ARM),
        Segment("Primer dT tract", "T" * 18, inferred=True),
        Segment("primer anchor V", "V", bottom="B", placeholder=True, inferred=True),
        role("variable cDNA copied toward RNA 5′ end", inferred=True),
        Segment('Copied RNA 5′ adapter', revcomp(RNA_ADAPTER_DNA), inferred=True),
    ], label="representative first-strand cDNA")
    sc.strand("other", [role("original RNA and other retained species; recovery unassigned")])
    return sc


# Defining Supplementary Figure 2 reports this Arabidopsis SBS signature.
SBS_TAG = 'TCTTCTGTCAACTACTTCGG'

RNA_ADAPTER_DNA = 'GTTCAGAGTTCTACAGTCCGAC'
DNA_ADAPTER = 'TCGTATGCCGTCTTCTGCTTG'
NATIVE_RT_ARM = 'CGAGCACAGAATTAATACGAC'

# The 2009 Materials list supplies the distinct final primer orders.
PARE_REFERENCE = 'https://doi.org/10.1038/nprot.2009.8'
READ_REFERENCE = 'https://doi.org/10.1186/s13007-019-0524-7'
REFERENCE_READ1 = 'CCACCGACAGGTTCAGAGTTCTACAGTCCGAC'
REFERENCE_P5 = 'AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'
REFERENCE_P7 = 'CAAGCAGAAGACGGCATACGA'


def later_pcr_contacts():
    sc = Scene()
    forward_contact = Segment('P5 primer 3′ contact', REFERENCE_P5[-21:])
    p5_tail = Segment('P5 primer 5′ tail', REFERENCE_P5[:-21])
    adapter_contact = Segment('First 21 bases of copied RNA adapter', RNA_ADAPTER_DNA[:21])
    p5_site = Segment('Complementary RNA-adapter copy', revcomp(adapter_contact.top))
    sc.strand('P5 template', (p5_site,), label='Reference template strand at the RNA-derived adapter')
    sc.anneal('P5 primer', (p5_tail, forward_contact), to='P5 template',
              pair=(forward_contact.name, p5_site.name), label='Later source P5 primer')
    p7_site = Segment('Reference 3′ DNA adapter body', DNA_ADAPTER)
    p7 = Segment('P7 primer 3′ contact', REFERENCE_P7)
    sc.strand('P7 template', (p7_site,), label='Separate reference strand at the DNA adapter')
    sc.blank('P7 template')
    sc.anneal('P7 primer', (p7,), to='P7 template',
              pair=(p7.name, p7_site.name), label='Later source P7 primer')
    return sc


def later_read_library(state):
    """Use the retained 2008 tag for a conditional later primer comparison."""
    return Construct([
        Segment('Added end from the later P5 PCR primer', REFERENCE_P5[:-21], inferred=True),
        *state.strands['top'].segs,
    ], name='Conditional PARE comparison library')


def _tag_precursor():
    return Scene.duplex((
        Segment("RNA-adapter-derived DNA", RNA_ADAPTER_DNA, inferred=True),
        Segment("Selected pre-cleavage tag interval", SBS_TAG, inferred=True),
        Segment("Distal transcript-derived DNA", "XXXX...XXXX", placeholder=True, inferred=True),
    ), label="INFERRED — regional duplex from the recovered short PCR class")


def _tag_daughters(precursor):
    adapter, tag, distal = precursor.strands["top"].segs
    duplex_tag = Segment("duplex part of retained tag", tag.top[:-2], inferred=True)
    tip = Segment("two-base 3′ tag overhang", tag.top[-2:], inferred=True)
    core = [adapter, duplex_tag]
    retained = Scene()
    retained.strand("tag", [*core, tip], label="5′-end tag-containing MmeI daughter")
    retained.anneal("tag_opposite", complement_segments(core), to="tag",
                    pair=(duplex_tag.name + "'", duplex_tag.name), label="opposite tag strand")
    retained.overhang("tag", tip.name, polarity="3-prime", owner="substrate",
                      text="two-base MmeI overhang")
    digest = deepcopy(retained)
    digest.strand("distal", [distal], label="distal MmeI daughter")
    digest.anneal("distal_opposite", complement_segments([tip, distal]), to="distal",
                  pair=(distal.name + "'", distal.name), label="opposite distal strand")
    digest.overhang("distal_opposite", tip.name + "'", polarity="3-prime", owner="substrate",
                    text="complementary two-base MmeI overhang")
    return retained, digest


def _tag_adapter_geometry(retained_tag):
    sc = deepcopy(retained_tag)
    recipient_tip = sc.strands["tag"].segs[-1]
    recipient_end = sc.ligation_end("tag", recipient_tip.name, kind="cohesive",
                                     polarity="3-prime", owner="substrate")
    sc.anneal("adapter", [
        Segment("Complementary 3′ DNA adapter body", revcomp(DNA_ADAPTER)),
        Segment("compatible degenerate adapter end", revcomp(recipient_tip.top), inferred=True),
    ], to="tag", pair=("compatible degenerate adapter end", recipient_tip.name),
        label="one compatible member of the 3′ DNA adapter pool")
    donor_end = sc.ligation_end("adapter", "compatible degenerate adapter end", kind="cohesive",
                                 polarity="3-prime", owner="adapter")
    return AdapterLigationGeometry.known(
        "cohesive", sc, contact_pairs=((donor_end, recipient_end),),
        statement="A compatible 3′ dinucleotide overhang from the DNA adapter pool "
                  "anneals to the inferred end of the published SBS example. The original "
                  "Methods supply the adapter body and NN pattern.")


def _ligated_tag_scene(retained_tag):
    adapter = Segment("Second DNA adapter region", DNA_ADAPTER)
    *core, overhang = retained_tag.strands['tag'].segs
    sc = Scene.duplex([*core, overhang, adapter], label="representative ligated tag")
    sc.junction("top", overhang.name, adapter.name, "3′ adapter junction")
    core_tag = core[-1]
    sc.junction("bottom", core_tag.name + "'", overhang.name + "'",
                "Opposite-strand junction at the stagger")
    return sc


def protocol_graph():
    g=ProtocolGraph('PARE — sourceSupplementaryFig1end-taglibrary',authority=SOURCE,representation='published_instance')
    x=g.input('rna','TRIzol-extracted wild-type Arabidopsis inflorescence RNA, GSM280226',
              K.MOLECULAR, primary=True)
    g.declare_reviewed_scope(('rna',), 'Author-deposited preparation GSM280226, Extraction protocol')
    decay = role('native polyadenylated RNA')
    substrate = Scene()
    substrate.strand('RNA template', [decay], mod5='p',
                     label='Selected native RNA 5′ monophosphate')
    substrate.ligation_end('RNA template', decay.name, kind='single-strand',
                           polarity='5-prime', owner='substrate')
    kept = g.product('poly_a_rna', 'Retained polyadenylated RNA containing native decay products',
                     K.MOLECULAR, state=substrate)
    other = g.product('poly_a_other', 'Nonretained isolation material; composition unassigned',
                      K.MOLECULAR)
    selection = g.input('poly_a_selection', 'Source oligo(dT) cellulose',
                        K.SELECTION)
    g.react('poly_a_isolate', 'Isolate polyadenylated RNA before native 5′ adapter ligation',
            S.SELECTION, ((x, R.TEMPLATE), (selection, R.SELECTION)), (kept, other),
            source='Published Supplementary Figure 1, step 1.')
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, 'Nonretained material outside the library route'))
    adapter = Segment('Published 5′ RNA adapter', RNA_ADAPTER_DNA.replace('T', 'U'))
    stock = Scene()
    stock.strand('adapter RNA', [adapter], mod3='OH')
    stock.ligation_end('adapter RNA', adapter.name, kind='single-strand', polarity='3-prime')
    a = g.input('five_rna_adapter', 'Source RNA adapter for the native RNA 5′ end',
                K.ADAPTER, state=stock)
    catalyst = g.input('rna_ligase', 'Source T4 RNA ligase', K.CATALYST)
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
                'single-strand', kept.state, a.state,
                statement='The selected native RNA has a ligation-competent 5′ phosphate. '
                          'The printed RNA adapter contributes a 3′ hydroxyl.'))
    x = clean(g, 'rna_adapter_recovery', y, 'Recover ligated poly(A) RNA on oligo(dT) cellulose', state=y.state)
    rt_d_t = Segment('Anchored RT primer dT region', 'T' * 18)
    primer_parts = [Segment('Published 5′ RT-primer arm', NATIVE_RT_ARM), rt_d_t,
                    Segment('Unassigned V anchor', 'V', placeholder=True)]
    primer_view = Scene()
    primer_view.strand('RT primer', primer_parts, label='Printed dT18 primer with an unassigned V member')
    rt_primer = g.input('rt_primer', 'Published anchored oligo(dT) RT primer', K.OLIGO,
                        state=primer_view, source=SOURCE)
    priming = Scene()
    tail = Segment('Selected poly(A) contact', 'A' * 18, inferred=True)
    retained_ligated = x.state.strands['Representative product'].segs
    priming.strand('mRNA', [*retained_ligated, tail,
                            role('Remaining poly(A) if present', inferred=True)],
                   label='Representative adapter-bearing poly(A) RNA')
    priming.junction('mRNA', retained_ligated[0].name, retained_ligated[1].name,
                     'Retained 5′ adapter bond')
    priming.anneal('oligo(dT)', primer_parts,
                   to='mRNA', pair=(rt_d_t.name, tail.name),
                   unpaired=('Published 5′ RT-primer arm', 'Unassigned V anchor'))
    primed = g.product('primed_rna', 'Representative oligo(dT)-primed RNA',
                        K.MOLECULAR, state=priming, inferred=True)
    retained_primer = g.product('rt_primer_carried', 'Same anchored RT primer in the RNA preparation',
                                 K.OLIGO, state=rt_primer.state, inferred=True)
    g.react('prime_poly_a', 'INFERRED — position the anchored dT18 primer on the poly(A) tract',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (rt_primer, R.STRUCTURAL)),
            (primed, retained_primer), source=SOURCE)
    rt_enzyme = g.input('rt_enzyme', 'SuperScript II', K.CATALYST)
    cdna = g.product('rt_product', 'Selected full first-strand DNA and reaction companions',
                     K.MOLECULAR, state=native_first_cdna(), inferred=True)
    g.react('rt', 'INFERRED — copy polyadenylated RNA with the anchored dT primer',
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (retained_primer, R.STRUCTURAL),
                                      (rt_enzyme, R.CATALYST)), (cdna,), source=SOURCE)
    primers = []
    for key, order in (('forward', RNA_ADAPTER_DNA), ('reverse', NATIVE_RT_ARM)):
        primer_view = Construct([Segment(key + ' primer body', order)],
                                name=f'Printed {key} short-PCR primer')
        primers.append(g.input('short_pcr_'+key, 'Printed '+key+' short PCR primer',
                               K.OLIGO, state=primer_view, source=SOURCE))
    phusion = g.input('short_pcr_phusion', 'Phusion DNA polymerase', K.CATALYST)
    # Supplementary Figures 1 and 2 place the selected tag interval within
    # a duplex before MmeI cuts. This view does not assign the PCR ends.
    tag_precursor = _tag_precursor()
    amplified = g.product('short_pcr_product', 'Pre-MmeI PCR product mixture',
                          K.MOLECULAR, state=tag_precursor, inferred=True)
    forward_primer = primers[0].state
    g.react('short_pcr', 'Generate adapter-bearing duplexes by the source short PCR', S.PCR,
            ((cdna, R.TEMPLATE), *((primer, R.STRUCTURAL) for primer in primers),
             (phusion, R.CATALYST)), (amplified,),
            geometry=StrandPCRGeometry(
                cdna.state,
                (PCRStrandContact('cDNA', primers[0].id, forward_primer, len(forward_primer)),),
                'INFERRED — the printed forward primer has a full contact on the copied '
                '5′ RNA adapter in the selected first strand. The opposite primer requires a '
                'subsequent copy. Native occupancy and whole PCR product geometry remain open.'),
            source=SOURCE)
    x = clean(g, 'pre_mme_i_gel', amplified, 'Gel-purify the short PCR products', state=amplified.state)
    tag_state, digest = _tag_daughters(x.state)
    x=op(g,'mme_i',x,'INFERRED representative — MmeI generates a staggered tag end',S.DIGESTION,reagent='Source MmeI; source Figure 1 plus native MmeI N20/N18 cut model',product='SourceMmeIreactioncontainsboth5tag-bearingDNAanddistalpolyA-endDNAproducts plusuncutDNA/othercompanions; nophysicaldistalfragmentremovalasserted',
         state=digest)
    gel_source = ('German et al. 2008 published Supplementary Fig. 1; 2009 detailed '
                  'PARE protocol (doi:10.1038/nprot.2009.8), post-MmeI PAGE recovery')
    matrix = g.input('post_mme_i_gel_condition', 'Reference PAGE selection of MmeI tag products',
                     K.SELECTION, inferred=True, source=gel_source)
    tag = g.product('post_mme_i_gel_kept', 'Retained tag-bearing DNA for DNA adapter ligation',
                    K.MOLECULAR, state=tag_state)
    excluded = g.product('post_mme_i_gel_waste', 'Other digest products outside the retained PAGE region',
                         K.WASTE)
    g.react('post_mme_i_gel', 'Select tag-bearing MmeI products by gel recovery',
            S.SELECTION, ((x,R.TEMPLATE),(matrix,R.SELECTION)), (tag,excluded),
            source=gel_source, changes_molecule=False)
    g.discard(excluded, 'Only the recovered tag region enters adapter ligation.')
    x = tag
    stock = Scene()
    body = Segment('DNA adapter body', DNA_ADAPTER)
    reciprocal_body, = complement_segments((body,))
    overhang = Segment('Degenerate adapter overhang', 'NN', placeholder=True)
    stock.strand('adapter top', (body,), mod5='p')
    stock.anneal('adapter bottom', (reciprocal_body, overhang), to='adapter top',
                 pair=(reciprocal_body.name, body.name))
    stock.overhang('adapter bottom', overhang.name, polarity='3-prime', owner='adapter')
    adapter_pool = g.input('dna_adapter_adapter', 'Printed 3′ DNA adapter pool', K.ADAPTER,
                           state=stock, source=SOURCE)
    ligase = g.input('dna_adapter_reagent', 'Source T4 DNA ligase', K.CATALYST, source=SOURCE)
    ligated = _ligated_tag_scene(tag.state)
    ligation_mix = deepcopy(ligated)
    ligation_mix.strand("other", [role("possible unligated tag, excess adapter and other ligation components")])
    adapted = g.product('dna_adapter_product', 'Adapter-ligated tag and reaction companions',
                        K.MOLECULAR, state=ligation_mix)
    g.react('dna_adapter', 'INFERRED local contact — ligate the printed 3′ DNA adapter',
            S.LIGATION, ((tag, R.TEMPLATE), (adapter_pool, R.STRUCTURAL), (ligase, R.CATALYST)),
            (adapted,), geometry=_tag_adapter_geometry(tag.state), source=SOURCE)
    x = adapted
    x = clean(g, 'adapter_gel', x, 'Gel-purify DNA after ligating the second adapter', state=ligated)
    copied_tag = deepcopy(x.state)
    copied_tag.note('top', 'The copied tag retains the selected junction. Exact final primer additions are unassigned.')
    polymerase = g.input('final_pcr_reagent', 'Historical final PCR catalyst; identity unassigned',
                         K.CATALYST, inferred=True, source=SOURCE)
    programme = g.input('final_pcr_program', '18 cycles of 94 °C, 60 °C and 72 °C, 20 s each',
                         K.CONDITION, source=SOURCE)
    forward = g.input('final_pcr_primer_f', 'Native historical forward PCR primer; order unassigned', K.OLIGO)
    reverse = g.input('final_pcr_primer_r', 'Native historical reverse PCR primer; order unassigned', K.OLIGO)
    amplified = g.product('final_pcr_product', 'Amplified tag library and reaction companions',
                          K.MOLECULAR, state=copied_tag)
    g.react('final_pcr', 'Amplify the ligated tag library for 18 cycles', S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (programme, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(x.state,
                reason='The 2008 Methods specify cycling. The exact primer orders and native '
                       'occupied contacts remain open. The later primer geometry is a separate comparison.'),
            source=SOURCE)
    x = amplified
    x=clean(g,'page',x,'Gel-purify the final tag library; recovery is unquantified', state=x.state)
    x=qc_split(g,'qc',x,'SourceFig1QCbranchwithretainedSBSproductionpreparation; exactassay/aliquotunreviewed')
    sequencing_source = 'German et al. 2008 published Supplementary Figure 1, final library preparation and SBS'
    platform_source = 'Author-deposited wild-type Arabidopsis inflorescence record GSM280226'
    instrument = g.input('sbs_instrument', 'Illumina Genome Analyzer for the wild-type PARE library',
                         K.CONDITION, source=platform_source)
    loaded = g.product('sbs_library', 'Recovered PARE tag library presented for sequencing',
                       K.LIBRARY, state=x.state)
    g.react('load_sbs_library', 'Present the retained gel-purified tag library for SBS',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (loaded,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((instrument.id,), platform_source)
    g.declare_reviewed_scope(('load_sbs_library', loaded.id), sequencing_source)
    g.sequence(loaded, SequencingPlan(
        acquisition='unspecified',
        limitation='Published Supplementary Figure 1 describes sequencing by synthesis. '
                   'The matched wild-type record GSM280226 names the Illumina Genome Analyzer '
                   'and provides processed tag counts. GEO records that the raw data were '
                   'requested but not supplied. Its linked BioSample SAMN02195358 confirms '
                   'the specimen and names project PRJNA106973. A native run has not been matched. '
                   'Supplementary Figure 2 removes adapter '
                   'sequence before matching tags to the genome or cDNA. The subsequent '
                   '30-base target signature incorporates reference-derived flanks. Exact run '
                   'cycles, index acquisition and primer geometry remain open.',
    ))
    g.declare_reviewed_scope((
        'poly_a_selection', 'poly_a_isolate', 'five_rna_adapter', 'rna_ligase', 'ligate_five',
        'rna_adapter_recovery_condition', 'rna_adapter_recovery', 'rt_primer', 'prime_poly_a', 'rt_enzyme', 'rt',
        'short_pcr_forward', 'short_pcr_reverse', 'short_pcr_phusion', 'short_pcr',
        'pre_mme_i_gel_condition', 'pre_mme_i_gel', 'post_mme_i_gel_condition', 'post_mme_i_gel',
        'adapter_gel_condition', 'adapter_gel', 'page_condition', 'page', 'qc', 'qc_retained',
    ), SOURCE)
    g.declare_reviewed_scope(
        ('mme_i', 'mme_i_reagent', 'mme_i_enzyme', 'dna_adapter', 'dna_adapter_adapter',
         'dna_adapter_reagent'),
        'German et al. 2008 published Supplementary Figures 1 and 2; native MmeI '
        'characterization PMC2582602 Figure 1. Regional register and compatible end only.')
    g.declare_reviewed_scope(('final_pcr', 'final_pcr_reagent', 'final_pcr_program', 'final_pcr_primer_f',
                              'final_pcr_primer_r'),
                             SOURCE + '; the reported final PCR supports the roles only.')
    g.add_source_item(SourceItem('pending', '2008 native library and read geometry',
        'Final paginated article (Nat. Biotechnol. 26:941–946) Methods p. 945–946 read on '
        '2026-12-20 and compared with the advance-online orders: the RNA adapter, dT18V RT primer, '
        'both short-PCR primers and both DNA-adapter strands are identical. The final PCR primers, '
        'polymerase and run cycles are not printed. The 2009 protocol (Materials p. 358) P5/P7 '
        'and the Li et al. 2019 PARE sequencing primer (PMC6859640) were verified on disk and are '
        'shown only as conditional references; GSM280226 supplies the Genome Analyzer platform.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'final_pcr'))
    g.annotate(SourceDiscrepancy(
        'rt_primer', 'Length of the anchored oligo(dT) tract',
        (SourceClaim('Published Methods, “Construction of libraries”, p. 945',
                     'RT primer 5′-CGAGCACAGAATTAATACGACT(18)V-3′'),
         SourceClaim('Published Supplementary Figure 1, step 3 drawing',
                     'The oligo(dT) adapter primer is drawn with a VT(21) tract')),
        'The diagram uses the dT18V order printed in the Methods.',
        'The Methods give an explicit oligo order; the figure is a schematic. The same authors’ '
        '2009 protocol (Materials, p. 358) prints the same 5′ arm followed by 18 T and V.',
        'Which tract length was used for the GSM280226 library is not stated elsewhere. '
        'Either length leaves the downstream tag and adapter junctions unchanged.'))
    return g

PAGE_FILE = 'pare.html'

def render_page():
    from chemdraw import panel
    from model_completeness import markup
    from protocol_views import render_annotations, sequencing_limitation
    from seqprimers import SeqPrimer, diagram, read_spec, read_spec_table

    graph = protocol_graph()
    endpoint = 'sbs_library'
    reference = later_read_library(graph.materials[endpoint].state)
    read_primer = SeqPrimer('Read 1', 'Later PARE custom primer', REFERENCE_READ1)

    publishable = graph.publishable
    completion = (' data-protocol-complete="true" data-check-reaction-output-sequence="true"'
                  if publishable else '')
    return "\n".join((
        head("PARE"), f'<main class="wrap"{completion}><h1>PARE</h1>',
        markup(graph) if publishable else '',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info('Wild-type Arabidopsis inflorescence PARE library GSM280226 (German et al. 2008). '
             'A 5′ RNA adapter marks native 5′-monophosphorylated polyadenylated RNA, including '
             'miRNA-cleaved fragments; MmeI then trims each copy to a 20-base tag next to that adapter. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the native RNA 5′ end to the PARE tag</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, endpoint, stop_steps={'poly_a_isolate'},
            omit_unchanged={'rna_adapter_recovery', 'pre_mme_i_gel', 'page', 'qc', 'load_sbs_library'}),
            caption='Selected polyadenylated RNA through MmeI tag recovery and final amplification'),
        '<details><summary>Full Arabidopsis preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info('The processed 20-base PARE tag maps the native 5′ end of a polyadenylated '
             'transcript fragment. An abundant mapped end can support a candidate cleavage site. '
             'The analysis adds reference flanks to make the 30-base target signature used to '
             'compare with separate small-RNA sequences. The library carries no sample index.'),
        panel(graph.materials[endpoint].state.rows(),
              caption='Recovered tag library between the RNA-derived and DNA adapters; '
                      'the 2008 final PCR primer additions are not printed'),
        read_spec_table((read_spec('Sequencing output', 'Instrument cycles open',
                                   'Representative 20-base RNA-end tag after adapter trimming', 'include'),),
                        'The wild-type inflorescence record names a Genome Analyzer and '
                        'provides processed counts. The underlying run and physical primer '
                        'positions remain open.'),
        sequencing_limitation(graph.sequencing[endpoint]),
        '</section>',
        '<details><summary>Cut positions and adapter overhang</summary>',
        info('N20/N18 cut positions and the compatible adapter dinucleotide are inferred for the '
             'representative tag from the native MmeI stagger and the printed NN adapter end.'),
        '</details>',
        '<details><summary>Final PCR contacts in the later PARE protocol</summary>',
        info(f'<a href="{PARE_REFERENCE}">German et al. 2009, Materials, p. 358</a> '
             'prints both primers and both adjacent adapter regions. The contacts below '
             'are inferred for that guide. The original 2008 library contacts remain open.'),
        panel(later_pcr_contacts().rows(), caption='INFERRED — two independent primer contacts from the 2009 protocol'),
        '</details>',
        '<details><summary>Later PARE sequencing-primer comparison</summary>',
        info(f'<a href="{READ_REFERENCE}">Li et al. 2019</a> prints this primer for a later PARE HiSeq method. '
             'With the compatible 2009 PCR prefix it lands immediately before the representative 20-base tag. '
             'The original 2008 instrument primer stock remains open.'),
        diagram(reference, (read_primer,), caption='INFERRED — later primer at the published tag boundary'),
        '</details>',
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
    g=protocol_graph();c('MmeI digest initially carries both daughter classes', 'distalpolyA-endDNAproducts' in g.materials['mme_i_product'].label, True)
    c('The scoped graph passes publication checks', g.publication_problems(), [])
    c('QCassaydoesnotfeedSBSproduction','qc_retained' in g.materials and g.materials['qc_assay'].kind==K.QC,True)
    precursor = g.materials['pre_mme_i_gel_kept'].state
    digest = g.materials['mme_i_product'].state
    c('Both drawn MmeI strands are conserved across the two daughter molecules',
      (digest.strands['tag'].text() + digest.strands['distal'].text(),
       digest.strands['tag_opposite'].text() + digest.strands['distal_opposite'].text()),
      (precursor.strands['top'].text(), precursor.strands['bottom'].text()))
    c('Final PCR follows the gel-selected ligated tag',
      set(g.materials['adapter_gel_kept'].state.strands), {'top', 'bottom'})
    contact, = g.steps['short_pcr'].geometry.bindings()
    c('The starting cDNA carries the full forward short-PCR site',
      contact.anneal_nt, len(RNA_ADAPTER_DNA))
    from seqprimers import SeqPrimer, locate
    primer = SeqPrimer('Read 1', 'Later PARE custom primer', REFERENCE_READ1)
    reference = later_read_library(g.materials['sbs_library'].state)
    landing = locate(reference, primer, n=len(SBS_TAG), min_anneal=len(REFERENCE_READ1))
    c('Later PARE primer matches in full and reads directly into the 20-base tag',
      landing.reads.startswith(SBS_TAG), True)
    bundle = sources_root() / 'pare__10.1038+nbt1417'
    archive = Source(bundle / 'geo-GSM280226-self-brief.txt', 'Author-deposited GSM280226')
    if have(c, archive, label='Matched wild-type GEO metadata'):
        metadata = archive.path.read_text().splitlines()
        c('Wild-type archive names the Genome Analyzer and records missing raw reads',
          all(field in metadata for field in ('^SAMPLE = GSM280226',
                                               '!Sample_instrument_model = Illumina Genome Analyzer',
                                               '!Sample_description = raw data requested but not provided')), True)
    final = Source(bundle / 'nbt1417.pdf.txt', 'Published final article PDF (MANIFEST.tsv)')
    if have(c, final, label='Published final article'):
        methods = ' '.join(final.path.read_text().split())
        c('Final Methods print the oligos drawn in the model',
          all(order in methods for order in (RNA_ADAPTER_DNA.replace('T', 'U'), RNA_ADAPTER_DNA,
                                              NATIVE_RT_ARM + 'T(18)V', DNA_ADAPTER)), True)
    p=Source(bundle/'nbt1417_41587_2008_BFnbt1417_MOESM9_ESM.pdf.txt','get_sources --slugs pare__10.1038+nbt1417; Fig1renderinspected')
    if have(c,p,label='publishedsupplement'):
        t=p.path.read_text();c('ActualcaptionestablishesMmeIthenoverhangadapterligation','digested with MmeI' in t and 'overhang region' in t,True)
    c.report()
if __name__=='__main__':selftest()
