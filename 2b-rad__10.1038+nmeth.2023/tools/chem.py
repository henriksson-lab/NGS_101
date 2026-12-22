"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (
    Scene, Segment, complement_segments, protocol_graph_panels,
)
from page import head, info
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, DetailView, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
                            DepositedReadLayout, SequencingPlan, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry

LER1_DEPOSIT = DepositedReadLayout(
    'SRR374361', (('Read 1', 50),),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR374361&rettype=full&retmode=xml',
)

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def adapter_core_scene(body, cap):
    """Place the published ordinary DNA core and retain the separate cap inventory."""
    core_start = len(body) - len(cap.core)
    sc = Scene()
    sc.strand('long strand', [Segment('5′ flank', body[:core_start]),
                              Segment('paired core', body[core_start:]),
                              Segment('cohesive pool', 'NN')])
    sc.anneal('short strand core', [Segment('ordinary short core', cap.core)],
              to='long strand', pair=('ordinary short core', 'paired core'),
              mod3='inverted dT follows the core')
    sc.note('short strand core', cap.appendix_equivalence)
    sc.ligation_end('long strand', 'cohesive pool', kind='cohesive',
                    polarity='3-prime', text='3′ NN cohesive pool')
    return sc


def alfi_tag():
    """Representative central fragment from the published AlfI cleavage diagram."""
    # The top cut is ten bases left of the motif and twelve bases right.
    # The opposite cuts are the mirror image, leaving opposed 3′ dinucleotides.
    core = [Segment('left flank', 'N' * 10, placeholder=True),
            Segment('left recognition arm', 'GCA', inferred=True),
            Segment('recognition spacer', 'N' * 6, placeholder=True),
            Segment('right recognition arm', 'TGC', inferred=True),
            Segment('right flank', 'N' * 10, placeholder=True)]
    top_tail = Segment('top 3′ dinucleotide', 'NN', placeholder=True)
    bottom_tail = Segment('bottom 3′ dinucleotide', 'nn', placeholder=True)
    bottom_core = complement_segments(core)
    tag = Scene()
    tag.strand('central top', [*core, top_tail], mod5='p')
    tag.anneal('central bottom', [*bottom_core, bottom_tail], to='central top',
               pair=(bottom_core[-1].name, core[0].name), mod5='p')
    tag.ligation_end('central top', top_tail.name, kind='cohesive',
                     polarity='3-prime', owner='substrate')
    tag.ligation_end('central bottom', bottom_tail.name, kind='cohesive',
                     polarity='3-prime', owner='substrate')
    return tag


def ligation_geometry(tag, adapter_stocks):
    statement = ("The retained AlfI tag has two 3′ dinucleotide ends. The two actual "
                 "adapter stocks each carry a 3′ NN pool. The marked contacts refer "
                 "to the representative product with a compatible member at each end. "
                 "The actual pool members and short-strand seals remain open.")
    tag_ends = {end.strand: end for end in tag.overhangs}
    contacts = [(stock.overhangs[0], tag_ends[strand])
                for stock, strand in zip(adapter_stocks, ('central bottom', 'central top'), strict=True)]
    return AdapterLigationGeometry.known(
        "cohesive", tag, *adapter_stocks, statement=statement, contact_pairs=contacts,
    )


from chemdraw import Construct,feature,revcomp
SOURCE = ('Wang et al. 2012, doi:10.1038/nmeth.2023, published Online Methods and '
          'Supplementary File MOESM591, detailed SOLiD AlfI preparation and oligo appendix.')
LONG1='CTCTCTATGGGCAGTCGGTGAT'
LONG2='CTGCTGTACGGCCAAGGCGAA'
P3='CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT'
P4_PREFIX='CTGCCCCGGGTTCCTCATTCTCT'
P4_TAIL='CTGCTGTACGGCCAAGGCG'
P5='CCACTACGCCTCCGCTTTCCTCTCTATG'
P6='CTGCCCCGGGTTCCTCATTCT'
SOURCE_OLIGO_EXCEPTIONS={'p4':'PublishedTable10originalp11 andAppendix1031–1067 both print exact CTGCCCCGGGTTCCTCATTCTCT-[bc]-CTGCTGTACGGCCAAGGCG family;Table10 explicitly allows6–10nt generally andactualstudy6nt. Thismodelpreserveswholefixedflanks andstructuredunassigned6ntsampleindex,notaconcretemember. Rootindependentlyverifiedwholeoriginaltable/appendix2026-10-29 andapprovedthissingleinputexemption because genericbc macro width is not represented by stricttextmatcher. Fiveotherexactstrandsremainchecked;no sourceabsenceorchemistryexemption.'}
BC=feature('two_b_rad.sample','sample_index','unknown',note='Sourceactualstudy6ntsamplebarcode;memberunassigned,notUMI.')
@dataclass(frozen=True)
class InvertedTCapInventory:
    core:str
    written:str
    table10_written:str
    def __post_init__(self):
        if not self.core or set(self.core)-set('ACGT') or self.written!=self.core+'T(invT)' or '(invT)'+self.core[::-1] not in self.table10_written:raise ValueError('Explicitnormal5to3coreandpostfixannotatedterminalTnotationrequired')
    @property
    def nucleotide_count(self):return len(self.core)+1
    @property
    def capped_nucleotide(self):return 'T'
    @property
    def extendable_3oh(self):return False
    @property
    def bond_geometry(self):return 'Published Supplementary File Appendix 1: inverted dT blocks the short strand 3′ end; exact noncanonical bond not drawn'
    @property
    def appendix_equivalence(self):
        return ('Table 10 and Appendix 1 identify one inverted dT at the short strand’s '
                '3′ end in opposite writing orientations. The exact bond is not pictured.')
    def selected_extension(self,bases):raise ValueError('BlockedterminalinvertedTcannotbeordinary3OHextensionprimer')
SHORT1=InvertedTCapInventory('ATCACCGACTGCCCA','ATCACCGACTGCCCAT(invT)',"3'-(invT)ACCCGTCAGCCACTA-5'")
SHORT2=InvertedTCapInventory('TTCGCCTTGGCCG','TTCGCCTTGGCCGT(invT)',"3'-(invT)GCCGGTTCCGCTT-5'")
@dataclass(frozen=True)
class TwoSidedCutReference:
    top_pieces:tuple
    bottom_pieces:tuple
    coordinates:tuple
    inferred:bool=True
    # Eachstrandis5to3;bottomcoordinatesareinbottom5to3order,notcopiedtopaxis.
    def rejoin(self):return (''.join(self.top_pieces),''.join(self.bottom_pieces))
def selected_two_sided_cut(top,bottom,top_left,top_right,bottom_left,bottom_right,*,inferred=True):
    if not top or set(top)-set('ACGT') or bottom!=revcomp(top):raise ValueError('ExplicitfullycomplementaryDNAstrandsrequired')
    for left,right in ((top_left,top_right),(bottom_left,bottom_right)):
        if type(left)is not int or type(right)is not int or not 0<=left<right<=len(top):raise ValueError('Fourorderedcallerexplicitstrandcutcoordinatesrequired')
    if max(top_left,len(top)-bottom_right)>=min(top_right,len(top)-bottom_left):raise ValueError('Central strands must share a duplex interval to form a selected tag')
    return TwoSidedCutReference((top[:top_left],top[top_left:top_right],top[top_right:]),(bottom[:bottom_left],bottom[bottom_left:bottom_right],bottom[bottom_right:]),(top_left,top_right,bottom_left,bottom_right),inferred)
def oligo(body):return Construct([Segment('source oligo',body)])
def p4_family():return Construct([Segment('source p4 prefix',P4_PREFIX),Segment('source study sample barcode','N'*6,feature=BC),Segment('source p4 tail',P4_TAIL)])


def sld3_short_adapter_contact():
    """Local pairing to the isolated adapter core, before any copied extension exists."""
    footprint_size = len(SHORT1.core)
    template = Segment('Adapter 1 short ordinary core', SHORT1.core)
    tail = Segment('Unpaired sld-3 5′ region', P3[:-footprint_size])
    footprint = Segment('sld-3 3′ contact', P3[-footprint_size:])
    scene = Scene()
    scene.strand('short', [template], mod3='inverted dT follows the core')
    scene.anneal('sld3', [tail, footprint], to='short', pair=(footprint.name, template.name),
                 unpaired=(tail.name,))
    return scene


def protocol_graph():
    g=ProtocolGraph('2b-RAD — publishedSOLiDAlfIdetailedprotocol',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','Source1ugintactgenomicDNAin4ul;sourcequality/dry-resuspensionworkupbeforeentry',K.MOLECULAR,primary=True)
    x = op(g, 'digest', x, 'Digest with AlfI for 1 h at 37 °C', S.DIGESTION,
           reagent='1 U AlfI in a 6 µL reaction with buffer R and SAM', catalyst=True,
           product='Selected Type IIB tag classes plus flanking and uncut DNA', state=alfi_tag())
    heating = g.input('digest_heat', '65 °C for 20 min, then hold on ice', K.CONDITION)
    inactivated = g.product('digest_inactivated', 'Heat-inactivated digest with DNA and reagent '
                            'carryover retained', K.MOLECULAR, state=x.state)
    g.react('inactivate_digest', 'Heat-inactivate AlfI before sampling the digest',
            S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (heating, R.CONDITION)), (inactivated,),
            changes_molecule=False)
    x = inactivated
    assay=g.product('digest_qc_sample','Source1ul digestanalyticalgelaliquot;intactcomparisonDNAseparate',K.QC);remain=g.product('digest_remaining','Source5ulremainingdigest;allclasses/remnantsretained',K.MOLECULAR,state=x.state)
    digest_source = 'Published 2b-RAD Supplementary Methods, detailed SOLiD AlfI DNA digestion'
    g.react('digest_qc_split', 'Reserve a separate digest sample for gel analysis',
            S.SPLIT, ((x, R.TEMPLATE),), (assay, remain),
            changes_molecule=False, source=digest_source)
    intact = g.input('undigested_dna_reference', 'Separate intact genomic DNA comparison',
                     K.MOLECULAR, source=digest_source)
    gel = g.input('digest_qc_gel', 'Analytical agarose gel', K.CONDITION, source=digest_source)
    profile = g.product('digest_qc', 'Digest and intact-reference gel profiles', K.QC)
    g.react('measure_digest_qc', 'Compare the digest aliquot and intact DNA in separate gel lanes',
            S.GENERIC, ((assay, R.TEMPLATE), (intact, R.TEMPLATE), (gel, R.CONDITION)),
            (profile,), changes_molecule=False, source=digest_source)
    g.mark_terminal(Terminal(profile.id, Disposition.QC, 'Independent analytical material.'))
    g.declare_reviewed_scope(('digest_qc_split', intact.id, gel.id, 'measure_digest_qc'), digest_source)
    duplexes=[]
    for number,body,cap in ((1,LONG1,SHORT1),(2,LONG2,SHORT2)):
        a=g.input('adapter'+str(number)+'_long','SourceAlfIlongoligo;3primeNNcohesiveend,notUMI',K.OLIGO,state=oligo(body+'NN'))
        b=g.input('adapter'+str(number)+'_short','Sourceanti-sld-ada'+str(number)+'normalcore+invertedTnucleotidecap;exactnoncanonicalbondgeometryunassembled',K.OLIGO,chemical_state=cap)
        d=g.product('adapter'+str(number),'AlfI adapter stock with checked ordinary duplex core and 3′ NN; cap bond unassigned',
                    K.MOLECULAR,state=adapter_core_scene(body,cap),chemical_state=cap)
        g.react('prepare_adapter'+str(number),'Sourcecombinelongandcappedshortoligosseparatelyforeachadapterstock',S.HYBRIDIZATION,((a,R.TEMPLATE),(b,R.STRUCTURAL)),(d,));duplexes.append(d)
    ligation_source = 'Published 2b-RAD Supplementary Protocol, SOLiD, Ligation'
    ligase = g.input('ligase', 'T4 DNA ligase, 1 µL per ligation master mix',
                     K.CATALYST, source=ligation_source)
    atp = g.input('ligation_atp', '0.5 µL of 10 mM ATP in the ligation master mix',
                  K.MOLECULAR, source=ligation_source)
    buffer = g.input('ligation_buffer', '2 µL of 10× T4 ligase buffer and 11.5 µL nuclease-free water',
                     K.CONDITION, source=ligation_source)
    # Condition on one molecule with a complementary member of each NN pool.
    # The long strands can each seal to a tag 5′ phosphate without assigning the other seals.
    tag_top = remain.state.strands['central top'].segs
    tag_bottom = remain.state.strands['central bottom'].segs
    arms = []
    for number, stock in enumerate(duplexes, start=1):
        flank, core, end = stock.state.strands['long strand'].segs
        arms.append((
            Segment(f'Adapter {number} flank', flank.top, inferred=True),
            Segment(f'Adapter {number} paired core', core.top, inferred=True),
            Segment(f'Adapter {number} complementary NN', end.top, placeholder=True),
        ))
    ligated_view = Scene()
    ligated_view.strand('top', [*arms[0], *tag_top],
                         label='INFERRED — Adapter 1 long strand sealed to the tag')
    ligated_view.anneal('bottom', [*arms[1], *tag_bottom], to='top',
                        pair=(tag_bottom[-2].name, tag_top[0].name),
                        label='INFERRED — Adapter 2 long strand sealed to the opposite tag end')
    for strand, arm, tag, cap in (('top', arms[0], tag_top, SHORT1),
                                 ('bottom', arms[1], tag_bottom, SHORT2)):
        ligated_view.junction(strand, arm[-1].name, tag[0].name,
                              'Conditional adapter 3′ hydroxyl–tag 5′ phosphate seal')
        label = f'Adapter {1 if strand == "top" else 2} short core'
        short = Segment(label, cap.core, inferred=True)
        ligated_view.anneal(label, [short], to=strand, pair=(short.name, arm[1].name),
                            mod3='inverted dT follows the core; exact bond unassigned',
                            label=label)
    ligated_view.note('top', 'Both 3′ dinucleotides are retained. The opposed short-strand '
                      '5′ seals, actual NN members, cap bonds and stock orientation remain open.')
    ligated = g.product('ligated', 'Selected tag with two conditional long-strand seals',
                        K.MOLECULAR, state=ligated_view, inferred=True)
    g.react('ligate','INFERRED — adapter long strands join both tag ends',
            S.LIGATION, ((remain,R.TEMPLATE), *((a,R.STRUCTURAL) for a in duplexes),
                         (ligase,R.CATALYST), (atp,R.STRUCTURAL), (buffer,R.CONDITION)),
            (ligated,), geometry=ligation_geometry(remain.state, tuple(stock.state for stock in duplexes)),
            source=ligation_source)
    test=g.product('test_input','Source4ulligationfortestPCR',K.MOLECULAR,state=ligated.state);production=g.product('prep_input','Source20ulligationforpreparatoryPCR',K.MOLECULAR,state=ligated.state);rest=g.product('ligation_remainder','Unallocatedphysicalremainderof25ulligation;source laterfateunassigned',K.MOLECULAR)
    g.react('allocate_ligation','The preparative aliquot is separated from the test aliquot',S.SPLIT,((ligated,R.TEMPLATE),),(test,production,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'The unallocated preparation has no assigned later fate.'))
    primers=[]
    for key,body in (('p3',P3),('p5',P5),('p6',P6)):
        primers.append(g.input(key,'Sourceappendixsld-'+key[1:]+'usedasdetailedprotocolsld-'+key,K.OLIGO,state=oligo(body)))
    primers.append(g.input('p4','Sourceappendixsld-4/detailedprotocolsld-p4;6ntstudysampleindexmemberunassigned',K.OLIGO,state=p4_family()))
    pcr_source = 'Published 2b-RAD Supplementary Methods, PCR amplification steps 1–2.'
    for key, substrate, label, scale in (
        ('test_pcr', test, 'Analytical PCR across the source cycle checkpoints', 1),
        ('prep_pcr', production, 'INFERRED — the tag acquires the primer arms and sample barcode', 5),
    ):
        enzyme = g.input(key + '_phusion', f'{0.2 * scale:g} µL Phusion polymerase',
                         K.CATALYST, source=pcr_source)
        nts = g.input(key + '_dntps', f'{2.5 * scale:g} µL of 2.5 mM dNTP stock',
                      K.MOLECULAR, source=pcr_source)
        buffer = g.input(key + '_hf_buffer', f'{4 * scale:g} µL of 5× HF buffer',
                         K.CONDITION, source=pcr_source)
        water = g.input(key + '_water', f'{6.5 * scale:g} µL nuclease-free water',
                        K.CONDITION, source=pcr_source)
        tag_parts = substrate.state.strands['top'].segs[len(arms[0]):]
        copied_reference = Construct([
            Segment('sld-3-derived arm', P3, inferred=True),
            Segment('Left junction region', 'XXXX', placeholder=True),
            *tag_parts,
            Segment('Right junction region', 'XXXX', placeholder=True),
            *complement_segments(g.materials['p4'].state.segments),
        ], name='One represented sld-3/sld-4 descendant')
        later_contacts = PCRGeometry.exact(
            copied_reference, PCRPrimer('sld-5', P5), PCRPrimer('sld-6', P6),
            statement='The later primer pair contacts the ends of the inferred sld-3/sld-4 copy. '
                      'The initial adapter occupancy and exact internal junctions remain open.')
        copied_tag = Scene.duplex(
            copied_reference.segments, label='INFERRED — regional four-primer PCR descendant')
        copied_index = next(segment for segment in copied_reference if segment.feature == BC)
        copied_tag.mark('top', copied_index.name, 'Copied sld-4 sample barcode')
        copied_tag.note('top', 'The founder primer arms supply the later contacts in this selected class. '
                               'The intervening tag and junction length are schematic.')
        out = g.product(key + '_mixture', 'PCR products and remaining reaction components',
                        K.QC if key == 'test_pcr' else K.MOLECULAR, state=copied_tag)
        inputs = [(substrate, R.TEMPLATE), *((primer, R.STRUCTURAL) for primer in primers),
                  (enzyme, R.CATALYST), (nts, R.NUCLEOTIDES),
                  (buffer, R.CONDITION), (water, R.CONDITION)]
        if key == 'prep_pcr':
            inputs.append((cycles, R.CONDITION))
        g.react(key, label, S.PCR, inputs, (out,), source=pcr_source,
                geometry=StrandPCRGeometry(
                    substrate.state,
                    (PCRStrandContact('Adapter 2 short core', 'p4', g.materials['p4'].state,
                                      11),),
                    'The final 11 bases of sld-4 pair to the represented Adapter 2 short '
                    'strand, leaving two ordinary template bases toward its 5′ end. '
                    'Extension beyond that strand depends on its unassigned seal. The sld-3 '
                    'footprint reaches the isolated Adapter 1 short strand’s 5′ end.',
                    template_id=substrate.id))

        if key == 'prep_pcr':
            g.annotate(DetailView(key, 'INFERRED — sld-5/sld-6 sites after the first copies',
                                  later_contacts.statement, state=later_contacts.rows()))
        if key == 'test_pcr':
            checkpoints = tuple(
                g.product(f'test_checkpoint_{number}', f'5 µL sample after cycle {number}',
                          K.MOLECULAR, state=out.state)
                for number in (6, 8, 10, 12)
            )
            g.react('sample_test_checkpoints', 'Collect the four serial diagnostic PCR samples',
                    S.SPLIT, ((out, R.TEMPLATE),), checkpoints, source=pcr_source,
                    changes_molecule=False,
                    reason='The checkpoints are serial withdrawals during the analytical reaction. '
                           'The common PCR view does not imply a common final cycle history.')
            assay = g.product('test_pcr_gel', 'Analytical gel lanes from the four cycle checkpoints', K.QC)
            cycles = g.product('cycle_choice', 'Minimum cycle count giving a visible band near 130 bp',
                               K.CONDITION)
            gel = g.input('test_pcr_gel_condition', '2% agarose gel with low-molecular-weight marker',
                          K.CONDITION)
            g.react('measure_test_pcr', 'Compare the 6, 8, 10 and 12 cycle samples on the gel',
                    S.GENERIC, (*((sample, R.ANALYTE) for sample in checkpoints), (gel, R.CONDITION)), (assay, cycles),
                    changes_molecule=False, source=pcr_source)
            g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical gel material remains separate.'))
        else:
            x = out
    gel_condition = g.input('gel_condition', '2% gel separation of the preparative PCR', K.CONDITION)
    gel_kept = g.product('gel_kept', 'Library in the selected gel band', K.MOLECULAR, state=x.state)
    gel_waste = g.product('gel_waste', 'High-molecular-weight DNA and short primer-dimer bands', K.WASTE)
    g.react('gel', 'The gel retains the library band near 130 bp', S.CLEANUP,
            ((x, R.TEMPLATE), (gel_condition, R.CONDITION)), (gel_kept, gel_waste))
    g.discard(gel_waste, 'Unselected regions remain in the gel.')
    x = gel_kept
    x=op(g,'elute',x,'Library DNA elutes from the gel slice',S.EXTRACTION,reagent='40 µL water; spin 2 min and elute overnight at 4 °C',product='Gel plus eluted DNA and carryover', state=x.state)
    kept=g.product('eluate','Source~50ultransferredeluentreadyforsequencing;exactpurityandadaptergeometryunreviewed',K.LIBRARY,state=x.state);gel=g.product('residual_gel','Sourcephysicalgel/retainedmaterialaftereluenttransfer;laterfateunassigned',K.MOLECULAR)
    g.react('collect_eluent','The eluted library separates from the gel',S.CLEANUP,((x,R.TEMPLATE),),(kept,gel));g.mark_terminal(Terminal(gel.id,Disposition.UNRESOLVED,'The leftover gel and retained DNA have no assigned later fate.'))
    run_source = 'Published 2b-RAD Supplementary Methods, final elution; SRX098731 metadata'
    solid = g.input('solid_platform', 'SOLiD System 3.0 for the selected Ler-1 AlfI library',
                    K.CONDITION, source=run_source)
    submitted = g.product('solid_submitted', 'Recovered Ler-1 AlfI library submitted for SOLiD acquisition',
                          K.LIBRARY, state=kept.state)
    g.react('submit_solid', 'Submit the recovered eluate for SOLiD acquisition',
            S.GENERIC, ((kept,R.TEMPLATE), (solid,R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(
        ('elute', 'elute_stock', 'collect_eluent', kept.id),
        'Published 2b-RAD Supplementary Methods, SOLiD preparative PCR and DNA elution, steps 4–7')
    g.declare_reviewed_scope((solid.id, 'submit_solid', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',), read_uses={'Read 1': 'include'},
        deposited_reads=(LER1_DEPOSIT,),
        limitation='The published Quality filtering section describes 35-base reads before '
                   'exclusion of tag positions 1 and 33. SRP008452 RunInfo identifies the Ler-1 '
                   'AlfI preparation as SRX098731 / SRR374361, single-end on SOLiD System 3.0, '
                   'with one fixed 50-base deposited forward read starting at spot position 1. '
                   'Neither figure establishes the '
                   'exact instrument cycle count for the selected run.'))
    g.annotate(SourceDiscrepancy(
        submitted.id, 'Published analysis length and deposited length differ',
        (SourceClaim('Wang et al. version of record, Quality filtering', '35-base reads.'),
         SourceClaim('SRA SRR374361, linked Ler-1 AlfI SOLiD run',
                     'One forward application read of fixed length 50 bases.')),
        'The read table keeps the paper’s analysis length and archive length distinct.',
        'SRA read statistics describe the deposit. The paper describes reads entering filtering.',
        'Actual instrument cycles and trimming before the reported analysis remain open.'))
    g.annotate(SourceDiscrepancy(
        'prep_pcr', 'Two published SOLiD amplification descriptions',
        (SourceClaim('Wang et al. version of record, Online Methods',
                     'First PCR with sld-p1/p2, 76 bp gel recovery, then barcode PCR with sld-p3/p4.'),
         SourceClaim('Published Supplementary File, detailed SOLiD AlfI preparation',
                     'Diagnostic cycle-selection aliquot and separate preparative PCR use the four-primer scheme and recover a band near 130 bp.')),
        'The graph follows the detailed SOLiD AlfI preparation for its selected route.',
        'The supplement separately defines the AlfI adapters and identifies the downstream gel target for this route.',
        'Exact sample mapping between the two descriptions remains open.'))
    g.declare_reviewed_scope(
        ('genomic', 'digest_stock', 'digest', 'digest_heat', 'inactivate_digest'),
        digest_source)
    g.declare_reviewed_scope(
        ('adapter1_long', 'adapter1_short', 'prepare_adapter1', 'adapter2_long',
         'adapter2_short', 'prepare_adapter2', 'ligase', 'ligation_atp',
         'ligation_buffer', 'ligate'),
        'Published 2b-RAD Supplementary Methods, SOLiD Ligation and Appendix 1 oligo orders')
    g.declare_reviewed_scope(
        ('allocate_ligation', 'p3', 'p4', 'p5', 'p6',
         'test_pcr_phusion', 'test_pcr_dntps', 'test_pcr_hf_buffer', 'test_pcr_water', 'test_pcr',
         'sample_test_checkpoints', 'test_pcr_gel_condition', 'measure_test_pcr',
         'prep_pcr_phusion', 'prep_pcr_dntps', 'prep_pcr_hf_buffer', 'prep_pcr_water', 'prep_pcr'),
        pcr_source)
    g.declare_reviewed_scope(
        ('gel_condition', 'gel'), 'Published 2b-RAD Supplementary Methods, SOLiD Purification')
    g.add_source_item(SourceItem(
        'solid_preparation_scope', 'Study-specific SOLiD preparation and native primer contacts',
        'The version of record separates first PCR, gel recovery and barcoding PCR. The '
        'selected graph follows the differently organized detailed SOLiD AlfI supplement. '
        'Appendix 1 establishes the inverted dT extension block. Exact native cap geometry, '
        'occupied primer contacts and mapping between the two preparations remain open.'))
    g.add_source_item(SourceItem(
        'solid_run_assignment', 'Selected SOLiD run and primer acquisition',
        'The main article names the SOLiD System 3.0 while the detailed supplement defines '
        'the selected library. The acquired cycles and instrument-side primers for that '
        'particular library remain unassigned.'))
    g.cover_source_item(SourceCoverage('solid_preparation_scope', 'modelled', 'prep_pcr', reason=(
        'Reviewed 2026-12-20: the version of record and the detailed SOLiD AlfI supplement were '
        'both read; their different PCR organizations are declared as a source discrepancy and the '
        'graph follows the detailed AlfI preparation. sld-3/sld-5/sld-6 match the standard SOLiD P1 '
        'adaptor and Library PCR Primers 1/2, and sld-4 has the multiplex P2-barcode-internal adaptor '
        'layout (Applied Biosystems SOLiD 4 Library Preparation Guide PN 4445673B, Appendix D). '
        'Inverted-dT cap bonds and occupied contacts are drawn as labelled inferences and left open.')))
    g.cover_source_item(SourceCoverage('solid_run_assignment', 'modelled', 'solid_submitted', reason=(
        'Reviewed 2026-12-20: SOLiD System 3.0 is standard vendor chemistry (user rule 2026-12-20). '
        'In the vendor fragment-library design the forward read is primed on the 3′ end of the P1 '
        'adaptor carried by Adapter 1/sld-3 and the barcode is read from the internal adaptor in '
        'sld-4. The 35-base analysis length and 50-base deposit are declared as a discrepancy; the '
        'instrument cycle count stays open.')))
    return g

PAGE_FILE = '2b-rad.html'

def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations

    from chemdraw import panel

    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['solid_submitted']
    readout = read_spec_table((
        read_spec('Read 1', None, 'Restriction tag aligned in SOLiD color space '
                  'to reference AlfI sites for genotyping.',
                  plan.read_uses['Read 1']),
    ), plan.limitation)
    title = '2b-RAD'
    return "\n".join((
        head(title), '<main class="wrap"' + (' data-protocol-complete="true"' if graph.publishable else '') + '><h1>' + title + '</h1>',
        '<p><a href="01_2b_rad.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        info('Read 1 covers the restriction tag in the selected Arabidopsis Ler-1 AlfI library. '
             'The paper describes 35-base reads entering filtering and excludes tag positions '
             '1 and 33. The deposit stores fixed 50-base reads. The six-base sample barcode '
             'is carried in the illustrated PCR arm. The selected barcode member and any '
             'separate barcode read remain unassigned. INFERRED — sld-3 and sld-5 carry the '
             'standard SOLiD P1 adaptor, sld-6 the P2 primer and sld-4 the multiplex '
             'P2-barcode-internal adaptor layout. In that vendor design the forward read is '
             'primed at the 3′ end of P1 and reads into the tag.'),
        readout,
        panel(graph.materials['solid_submitted'].state.rows(),
              caption='INFERRED — selected gel-recovered library. Exact native SOLiD '
                      'primer contacts remain unresolved.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the AlfI tag to the gel-selected library</h2>',
        info('The tag view uses the enzyme cleavage diagram for the two opposed dinucleotide '
             'overhangs. Actual genomic sites and inverted cap geometry remain open.'),
        protocol_graph_panels(graph, private_preview=not graph.publishable,
                              first_view=(('eluate', 'digest_remaining'),), collapse_precursors=True),
        '<details><summary>Deposited SOLiD read length</summary>',
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>First PCR contacts on the ligated tag</summary>',
        panel(graph.steps['prep_pcr'].geometry.bindings()[0].rows(),
              caption='INFERRED — sld-4 has two available template bases on the adapter '
                      'short strand. The sample barcode lies outside the paired tract.'),
        panel(sld3_short_adapter_contact().rows(),
              caption='INFERRED — sld-3 pairs to the end of the Adapter 1 short strand. '
                      'Continued extension depends on the unassigned short-strand seal.'),
        '</details>', '</main></body></html>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();top='ACGTGCTAGCTAGGCAATGC';bottom=revcomp(top);cut=selected_two_sided_cut(top,bottom,3,12,5,14)
    c('selectedtwosidedcutconservesbothwholestrands',cut.rejoin(),(top,bottom))
    c('fourindependentcutsretained',cut.coordinates,(3,12,5,14))
    c('tagclassdoesnoteraseflankingDNA',len(cut.top_pieces),3)
    try:selected_two_sided_cut(top,bottom,3,2,5,14);bad=False
    except ValueError:bad=True
    c('invalidcallercoordinatesrejected',bad,True)
    c.raises('nonoverlappingcentralstrandsdonotformaduplextag',lambda:selected_two_sided_cut(top,bottom,0,2,0,2))
    c('invertedTcountedasanucleotide',(SHORT1.nucleotide_count,SHORT2.nucleotide_count),(16,14))
    c('rawtable10andappendixformsbothretained',('(invT)ACCCGTCAGCCACTA' in SHORT1.table10_written and SHORT1.written.endswith('T(invT)')),True)
    c('invertedTnotordinaryextendableT',(SHORT1.capped_nucleotide,SHORT1.extendable_3oh),('T',False))
    try:SHORT1.selected_extension('A');bad=False
    except ValueError:bad=True
    c('extensioncannoteraseorignorecap',bad,True)
    g=protocol_graph();c('digestQCnotpreparative',g.terminals['digest_qc'].disposition,Disposition.QC)
    c('testreactionisanalyticalQCkind',g.materials['test_pcr_mixture'].kind,K.QC)
    c('testPCRnotpreparative',{i.material for i in g.steps['prep_pcr'].inputs if i.role==R.TEMPLATE},{'prep_input'})
    c('unallocatedligationfractionunresolved',g.terminals['ligation_remainder'].disposition,Disposition.UNRESOLVED)
    digest_state = g.materials['digest_remaining'].state
    ligated = g.materials['prep_input'].state
    for strand in ('top', 'bottom'):
        digest_parts = digest_state.strands['central ' + strand].segs
        c('Ligation retains the entire selected ' + strand + ' tag strand',
          ligated.strands[strand].segs[-len(digest_parts):], digest_parts)
    c('SOLiD submission retains the tag interval recovered from preparative PCR',
      g.materials['solid_submitted'].state.strands['top'].segs,
      g.materials['prep_pcr_mixture'].state.strands['top'].segs)
    c('reviewedselectedroutepublishable',g.publication_problems(),[])
    c('finishedpagecarriescompletionmarker','data-protocol-complete="true"' in render_page(),True)
    source=Source(sources_root()/'2b-rad__10.1038+nmeth.2023'/'nmeth.2023_41592_2012_BFnmeth2023_MOESM591_ESM.pdf.txt','PublishedTable10andAppendix;originaltablep11rendered')
    if have(c,source,label='publishedSI'):
        t=source.path.read_text();c('wholesourceappendixprimersretained',all(x in t for x in (P3,P4_PREFIX+'[bc]'+P4_TAIL,P5,P6)),True)
        c('bothwholewritteninvertedTnotationsretained',SHORT1.written in t and SHORT2.written in t,True)
    c.report()
if __name__=='__main__':selftest()
