from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from pcr import PCRGeometry
from protocol_model import molecule, role
from page import head
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CATALYST,reagent_role=R.CATALYST):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,));return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g,v):
    # Literal independently reviewed source scope, not graph enumeration.
    g.declare_reviewed_scope(('cells','sort_reagent','sort','freeze_reagent','freeze','proteinase_reagent','proteinase','scar_pcr1_reagent','scar_pcr1','scar_primer','scar_pcr2','other_indexed_wells','pool_wells','oil_separation_selection','oil_separation','scar_adapter_pcr_reagent','scar_adapter_pcr','scar_adapter_pcr_product'),SOURCE)
    if v=='joint':
        g.declare_reviewed_scope(('rt_primer','rt_catalyst','rt','second_strand_reagent','second_strand','allocate','ivt_reagent','ivt','rna_library_product'),SOURCE)
        g.declare_reviewed_scope(('rna_fragmentation_reagent','rna_fragmentation',
                                  'rna_fragment_cleanup_selection','rna_fragment_cleanup',
                                  'rna_rt_primer','rna_rt_enzyme','rna_rt','rna_rp1',
                                  'rna_rpix','rna_library_polymerase','rna_library',
                                  'rna_library_cleanup_selection','rna_library_cleanup'), TRANSCRIPTOME_SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g

TITLE='ScarTrace — genomic GFP scars and same-cell transcriptomes'
SOURCE='Published institutional mirror ofNature25969 Methods1385–1402,Fig1d,andpublishedSI MOESM6/7 originalworkbooks'
LIMIT='Private partial graph. The linked SORT-seq and CEL-Seq2 sources support the transcriptome RT and PCR handoffs. The detailed ScarTrace protocol, full scar primer assembly, study transcriptome settings and final read-primer geometry remain open.'
TRANSCRIPTOME_SOURCE = ('Muraro et al. SORT-seq Methods and Hashimshony et al. CEL-Seq2 '
                       'Additional file 4, Library preparation, RT reaction and PCR amplification')
RT_PREFIX='GCCGGTAATACGACTCACTATAGGCCTTGGCACCCGAGAATTCCA'
SCAR_ARM='AGGACGACGGCAACTACAAG'
def rt_primer():return Construct([Segment('source RT handle',RT_PREFIX),Segment('UMI','N'*8,placeholder=True,feature=feature('scartrace.rna_umi','umi','random')),Segment('RNA cell barcode example','CGTCTAAT',feature=feature('scartrace.rna_cell','cell_barcode','fixed')),Segment('polyT','T'*25),Segment('anchor','VN',placeholder=True)])
def recorder():
    sc=Scene();sc.strand('scar',[Segment('GFP genomic scar','[source-dependent GFP indel allele]',placeholder=True,feature=feature('scartrace.scar','lineage_barcode','unknown'))]);sc.note('scar','Histone-GFP transgene copies;multiple scar alleles percell possible;not a unique cell barcode or predicted indel.');return sc

from dataclasses import dataclass
@dataclass(frozen=True)
class ScarPrimerInventory:
    barcode:str='GTCACCGG'
    arm:str=SCAR_ARM
    def rows(self):
        sc=Scene()
        sc.strand('barcode_component',[Segment('Scar well barcode inventory',self.barcode,feature=feature('scartrace.scar_cell','cell_barcode','fixed'))],label='Component of ONE unassembled source primer;not a free oligo')
        sc.strand('arm_component',[Segment('GFP arm inventory',self.arm)],label='Same source primer inventory;order/junction not reconstructed')
        sc.note('barcode_component','Separate inventory rows do not declare independent supplied molecular species or a validated covalent junction.')
        return sc.rows()

def variant_graph(v):
    if v not in ('joint','dna_only'):raise ValueError(v)
    g=ProtocolGraph(TITLE+' / '+v,authority=SOURCE,representation='illustrative_example',example_description='One symbolic well and selected source primer inventory illustrate the joint/gDNA-only source workflow. No actual384-cell pool, sample identity or edited allele is assigned.');op,clean=operations(g)
    cells=g.input('cells','Source DAPI-negative single cells after recorder editing;one symbolic well',K.BIOLOGICAL,primary=True,state=recorder())
    x=op('sort',cells,'FACS into384well plate,mineral oil,dNTPs,spike-ins andRNase inhibitor','Actual source mineral-oil/dNTP/spike-in/RNase-inhibitor allocations; composition/stockcounts unassembled',reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL)
    x=op('freeze',x,'Spin plate,storeminus80C;source65C5minlysis','Source65C5min lysis and storage/spin programme',reagent_kind=K.CONDITION,reagent_role=R.CONDITION)
    if v=='joint':
        primer=g.input('rt_primer','PublishedCELSeq2-BC-001 member;wellassignmentnotexperimental sampleidentity',K.OLIGO,state=rt_primer())
        out=g.product('rt_product','Well mixture:RNA/cDNAhybrids,genomicDNA,freeprimers/reagents',K.MOLECULAR)
        rt=g.input('rt_catalyst','Actual source reverse-transcription catalyst allocation at42C; identity/dose require detailed original, not an imported SORT-seq recipe',K.CATALYST)
        g.react('rt','Source reverse transcription42C',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),(out,));x=op('second_strand',out,'Source second-strand synthesis16C;genomicDNAremainscopresent','Source second-strand mixture unassembled')
    x=op('proteinase',x,'ProteinaseK makesgenomicDNAaccessible;retainwellcDNAifpresent','Source proteinaseK')
    x=op('scar_pcr1',x,'FirstsourceGFP-targetedPCR;gDNAandotherwellmaterialremaincopresent','Source firstPCRprimers/enzymes unassembled')
    primer=g.input('scar_primer','One source barcode-primer reagent;Table2 component inventory,whole junction unassembled',K.OLIGO,state=ScarPrimerInventory())
    out=g.product('scar_pcr2_product','NestedGFPproductsbearingwellscarbarcodesplusotherwellmaterial',K.MOLECULAR)
    g.react('scar_pcr2','SecondnestedPCRintroducesuniquescarbarcodeperwell',S.GENERIC,((x,R.TEMPLATE),(primer,R.STRUCTURAL)),(out,))
    peers=g.input('other_indexed_wells','Other separately processed wells contributing to the aqueous pool',
                  K.MOLECULAR)
    x=g.product('pool_wells_product','Pooled well contents before oil separation',
                K.MOLECULAR,state=out.state)
    g.react('pool_wells','Combine separately processed wells',S.POOL,
            ((out,R.TEMPLATE),(peers,R.TEMPLATE)),(x,),changes_molecule=False)
    x=clean('oil_separation',x,'Separateaqueouspoolfrommineraloil;retainaqueousmaterial')
    if v=='joint':
        scar=g.product('scar_aliquot','Scar-libraryaliquotofpooledaqueousmixture',K.MOLECULAR)
        gene=g.product('rna_aliquot','Transcriptome-libraryaliquotofsamepooledmixture',K.MOLECULAR)
        g.react('allocate','Splitpooledmaterialintotwolibrarypreparations;notDNA/RNApurification',S.SPLIT,((x,R.TEMPLATE),),(scar,gene))
        gene=op('ivt',gene,'Figure 1d and SORT-seq: transcribe pooled cDNA','Source SORT-seq IVT components')
        transcript_rna = op(
            'rna_fragmentation', gene, 'Fragment amplified RNA as in CEL-Seq2',
            'CEL-Seq2 fragmentation buffer', kind=S.FRAGMENTATION,
            reagent_kind=K.CONDITION, reagent_role=R.CONDITION,
        )
        transcript_rna = clean('rna_fragment_cleanup', transcript_rna,
                                'CEL-Seq2 bead recovery of fragmented amplified RNA')
        random_rt = g.input('rna_rt_primer','CEL-Seq2 adapter-bearing random-hexamer primer',
                            K.OLIGO,source=TRANSCRIPTOME_SOURCE)
        enzyme = g.input('rna_rt_enzyme','CEL-Seq2 reverse transcriptase',
                         K.CATALYST,source=TRANSCRIPTOME_SOURCE)
        cDNA = g.product('rna_rt_product','First cDNA copied from fragmented IVT RNA',
                         K.MOLECULAR,state=molecule('First-strand cDNA',(
                             role('Random-priming end'),role('Copied transcript and cell identifiers'))))
        g.react('rna_rt','Copy the amplified RNA into first-strand cDNA',S.REVERSE_TRANSCRIPTION,
                ((transcript_rna,R.TEMPLATE),(random_rt,R.STRUCTURAL),(enzyme,R.CATALYST)),
                (cDNA,),source=TRANSCRIPTOME_SOURCE)
        forward = g.input('rna_rp1','CEL-Seq2 Illumina RP1 contribution',K.OLIGO,source=TRANSCRIPTOME_SOURCE)
        reverse = g.input('rna_rpix','CEL-Seq2 Illumina RPIX contribution; study index unassigned',
                          K.OLIGO,source=TRANSCRIPTOME_SOURCE)
        polymerase = g.input('rna_library_polymerase','CEL-Seq2 library PCR mix',
                             K.CATALYST,source=TRANSCRIPTOME_SOURCE)
        gene = g.product('rna_library_product','Source transcriptome library PCR products',K.MOLECULAR)
        g.react('rna_library','Amplify the transcriptome library with RP1 and RPIX',S.PCR,
                ((cDNA,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                 (polymerase,R.CATALYST)),(gene,),
                geometry=PCRGeometry.unavailable(cDNA.state,reason='Cited CEL-Seq2 supplies the '
                    'primer roles. ScarTrace-specific final strand and indexed primer contact remain open.'),
                source=TRANSCRIPTOME_SOURCE)
        gene = clean('rna_library_cleanup', gene, 'CEL-Seq2 amplified library bead recovery')
        end(g,gene,'PublishedPE75NextSeq;RNARead1cellbarcode/UMI,Read2transcript. Wholelibrary/readprimergeometryunassembled;computationalassociationnotphysicalfusion.')
    else:scar=x
    scar=op('scar_adapter_pcr',scar,'PCRintroducingIlluminaTruSeqadapters;noinventedintermediatepurifications','SourceadaptorPCRprimers/enzymesunassembled')
    end(g,scar,'PublishedPE75NextSeq;scarwellbarcodeandGFPscarreadout. Wholelibrary,indexcycles/readprimergeometryunassembled;scarbarcode≠inheritedscar.')
    return incomplete(g,v)
def protocol_graph():return variant_graph('joint')
def render_page():
    return "\n".join((
        head('ScarTrace'), '<main class="wrap"><h1>ScarTrace</h1>',
        '<p>The archived R1 zebrafish forebrain sample has independent transcriptome and scar '
        'libraries. The cell barcode assigns reads to the sampled well within each library.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Transcriptome library</h3>',
        read_spec_table((
            read_spec('Read 1', 75, 'Cell barcode and RNA UMI', 'extract'),
            read_spec('Read 2', 75, 'Transcript-derived sequence used for gene assignment', 'include'),
        ), 'Published 75-base mates. NextSeq 500 archives SRR6020307 and SRR6020308 store '
           'variable-length mates averaging 75.40/75.50 and 75.75/75.51 bases, respectively.'),
        '<h3>Scar library</h3>',
        read_spec_table((
            read_spec('Read 1', 75, 'Cell barcode and forward primer sequence', 'extract'),
            read_spec('Read 2', 75, 'Scar sequence and reverse primer sequence', 'include'),
        ), 'Published 75-base mates. NextSeq 500 archives SRR6020305 and SRR6020306 store '
           'variable-length mates averaging 75.98/75.83 and 75.99/75.89 bases, respectively.'),
        '<h3>How the two libraries are interpreted</h3>',
        '<p>In the transcriptome library, the barcode assigns the transcript read to a well '
        'and the UMI helps count RNA molecules. In the scar library, the barcode assigns the '
        'scar read to a well and the scar pattern supports clone assignment. '
        'The published analysis treats incomplete or ambiguous patterns separately.</p>',
        '<details><summary>R1 forebrain archive records</summary>',
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2776950">Forebrain '
        'transcriptome archive record</a> and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2776949">'
        'forebrain scar archive record</a>.</p></details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph();d=variant_graph('dna_only')
    c('Scar barcode and arm are one input reagent',tuple(i.material for i in g.steps['scar_pcr2'].inputs),('scar_pcr1_product','scar_primer'))
    c('Symbolic well is explicitly illustrative',g.representation,'illustrative_example')
    c('Original detailed and SORT-seq obligation stays uncovered','unassembled' in g.source_coverage,False)
    c('Bothroutesprivate',g.publishable or d.publishable,False)
    c('DNAgDNArouteomitsRT','rt' in d.steps,False)
    c('Proteinaseaftersecondstrand',g.steps['proteinase'].inputs[0].material,'second_strand_product')
    c('Poolbeforeoilseparation',g.steps['oil_separation'].inputs[0].material,'pool_wells_product')
    c('Splitafterphysicaloilremoval',g.steps['allocate'].inputs[0].material,'oil_separation_kept')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nature25969_41586_2018_BFnature25969_MOESM6_ESM.xlsx.txt'
    if p.exists():c('SourceRTprimerwholetranscription',''.join(seg.top for seg in rt_primer().segments) in p.read_text(),True)
    else:c.skip('RTprimertranscription','Externaloriginalabsent')
    table=sources_root()/Path(__file__).resolve().parents[1].name/'nature25969_41586_2018_BFnature25969_MOESM7_ESM.xlsx.txt'
    if table.exists():c('Published scar primer components,without joining their junction','\t'+ScarPrimerInventory().barcode+'\t'+ScarPrimerInventory().arm in table.read_text(),True)
    else:c.skip('Scar primer component transcription','External original absent')
    c.report()
