"""MSCC (Ball et al. 2009): HpaII restriction-tag library, protocol-owned graph.

The published Methods give the reaction order, end classes and adapter-matching PCR.
The same authors' patent example "Methyl Sensitive Cut Counting (MSCC) Library
Creation" (US 2010/0273164 A1) repeats that reaction on PGP1 DNA and prints the four
IDT adapter strands, the two SLXPCR primers, the unphosphorylated-adapter nick repair
and the Solexa genomic DNA sequencing primer carried by Adapter B.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, panel, revcomp
from protocol_graph import (AnnotationSlot, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
                            SequencingPlan, DepositedReadLayout, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
import illumina as il
import seqprimers as sp


def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents',product=None,state=None,catalyst=False,chemical_state=None):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label,K.MOLECULAR,state=state,chemical_state=chemical_state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out


def cleanup(g,key,x,label,*,kind=K.MOLECULAR):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Recovered DNA; recovery and carryover unquantified',kind,
                  state=x.state,chemical_state=x.chemical_state)
    waste=g.product(key+'_waste','Separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out


SOURCE = ('Ball et al., Nature Biotechnology 27:361–368 (2009), doi:10.1038/nbt.1533, '
          'final Methods p. 367, MSCC library creation and sequencing; published SI Tables S5–S8.')
PATENT = ('Ball and Church, US 2010/0273164 A1, example “Methyl Sensitive Cut Counting (MSCC) '
          'Library Creation” (same PGP1 HpaII reaction, IDT adapter orders, SLXPCR primers)')
MMEI_REFERENCE = 'NEB MmeI R0637 recognition and cleavage diagram, TCCRAC(20/18)'

# Patent example, verbatim 5'→3' IDT orders and primers.
PATENT_ADA = 'CAAGCAGAAGACGGCATACGAAGAGTCTCTATATGCATCGATGCAGATCACGATCCGA'
PATENT_ADA_RC = 'CGTCGGATCGTGATCTGCATCGATGCATATAGAGACTCTTCGTATGCCGTCTTCTGCTTG'
PATENT_ADB = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTNN'
PATENT_ADB_RC = 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT'
PATENT_PCR_A = 'CAAGCAGAAGACGGCATACGA'
PATENT_PCR_B = 'AATGATACGGCGACCACCGAG'
# The patent writes the primer 3'→5' under Adapter B; this is its 5'→3' order.
PATENT_SEQ_PRIMER_AS_WRITTEN_3_TO_5 = 'TCTAGCCTTCTCGCAGCACATCCCTTTCTCACA'
SOLEXA_SEQ_PRIMER = PATENT_SEQ_PRIMER_AS_WRITTEN_3_TO_5[::-1]
if SOLEXA_SEQ_PRIMER != il.TRUSEQ_READ1 or PATENT_ADB[:29] != il.P5:
    raise ValueError('patent Adapter B no longer matches the Illumina single-read parts')
if PATENT_ADA_RC != 'CG' + revcomp(PATENT_ADA) or PATENT_ADB_RC != revcomp(PATENT_ADB[:-2]):
    raise ValueError('patent adapter strands do not pair as printed')

HPAII_ARCHIVE = tuple(
    DepositedReadLayout(run, (('Read 1', 36),), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR014404', 'SRR014405', 'SRR014406')
)


def adapter_a_parts():
    return (Segment('Adapter A P7 bridge arm', PATENT_ADA[:21]),
            Segment('Adapter A spacer', PATENT_ADA[21:53]),
            Segment('Adapter A MmeI half-site', PATENT_ADA[53:]))


def adapter_b_parts():
    return (Segment('Adapter B P5 bridge arm', PATENT_ADB[:29]),
            Segment('Adapter B sequencing-primer site', PATENT_ADB[29:58]))


def genomic_parts():
    """Representative genomic interval downstream of one CCGG site (widths schematic)."""
    return (Segment('HpaII 5′ CG end', 'CG'),
            Segment('Paired site G', 'G'),
            Segment('Genomic tag interior', 'N' * 16, placeholder=True),
            Segment('Genomic tag 3′ end', 'NN', placeholder=True),
            Segment('Distal genomic DNA', 'XXXXXX', placeholder=True))


def site_scene():
    flank = Segment('Upstream genomic DNA', 'XXXXXX', placeholder=True)
    site = Segment('CCGG site', 'CCGG')
    cg, g_, interior, end, distal = genomic_parts()
    sc = Scene.duplex([flank, site, interior, end, distal],
                      label='Representative genomic CCGG site')
    sc.note('top', 'HpaII cuts C^CGG only when the internal C is unmethylated. Flank widths are schematic.')
    return sc


def cut_scene():
    cg, g_, interior, end, distal = genomic_parts()
    paired = (g_, interior, end, distal)
    sc = Scene()
    sc.strand('genomic top', [cg, *paired], label='Fragment downstream of the cut', mod5='p')
    sc.anneal('genomic bottom', complement_segments(paired), to='genomic top',
              pair=('Paired site G\'', 'Paired site G'))
    sc.ligation_end('genomic top', cg.name, kind='cohesive', polarity='5-prime', owner='substrate')
    return sc


def adapter_a_scene():
    parts = adapter_a_parts()
    sc = Scene()
    sc.strand('AdA', parts, label='AdA (IDT order, no 5′ phosphate)')
    sc.anneal('AdA_RC', [Segment('Adapter A 5′ CG overhang', 'CG'), *complement_segments(parts)],
              to='AdA', pair=('Adapter A P7 bridge arm\'', 'Adapter A P7 bridge arm'),
              unpaired=('Adapter A 5′ CG overhang',), label='AdA_RC (IDT order, no 5′ phosphate)')
    sc.ligation_end('AdA_RC', 'Adapter A 5′ CG overhang', kind='cohesive', polarity='5-prime')
    return sc


def ligated_a_scene():
    a = adapter_a_parts()
    cg, g_, interior, end, distal = genomic_parts()
    sc = Scene()
    sc.strand('top', [*a, cg, g_, interior, end, distal],
              label='AdA sealed to the genomic 5′ phosphate')
    sc.anneal('AdA_RC', [Segment('Adapter A 5′ CG overhang', 'CG'), *complement_segments(a)],
              to='top', pair=('Adapter A 5′ CG overhang', cg.name),
              label='Unligated AdA_RC (nick at its 5′ end)')
    sc.anneal('genomic bottom', complement_segments((g_, interior, end, distal)), to='top',
              pair=('Paired site G\'', g_.name))
    sc.junction('top', a[-1].name, cg.name, 'AdA 3′ OH–genomic 5′ P seal; TCCGAC completes the MmeI site')
    return sc


def repaired_scene():
    a = adapter_a_parts()
    cg, g_, interior, end, distal = genomic_parts()
    top = [*a, cg, g_, interior, end, distal]
    sc = Scene.duplex(top, label='INFERRED — Bst extends the genomic 3′ end through Adapter A')
    sc.strand('displaced AdA_RC',
              [Segment('Displaced AdA_RC', PATENT_ADA_RC, inferred=True)],
              label='Displaced unligated AdA_RC')
    return sc


def mmei_scene():
    a = adapter_a_parts()
    cg, g_, interior, end, distal = genomic_parts()
    paired = [*a, cg, g_, interior]
    sc = Scene()
    sc.strand('top', [*paired, end], label='Adapter A-tag product of MmeI')
    sc.anneal('bottom', complement_segments(paired), to='top',
              pair=('Adapter A P7 bridge arm\'', 'Adapter A P7 bridge arm'), mod5='p')
    sc.ligation_end('top', end.name, kind='cohesive', polarity='3-prime', owner='substrate')
    sc.note('top', 'MmeI cuts 20 bases past TCCGAC on this strand and 18 on the other. '
                   'The distal daughter fragment remains in the reaction.')
    return sc


def adapter_b_scene():
    b = adapter_b_parts()
    sc = Scene()
    sc.strand('AdB', [*b, Segment('Adapter B 3′ NN', 'NN', placeholder=True)],
              label='AdB (IDT order, no 5′ phosphate)')
    sc.anneal('AdB_RC', complement_segments(b), to='AdB',
              pair=('Adapter B P5 bridge arm\'', 'Adapter B P5 bridge arm'),
              label='AdB_RC (IDT order, no 5′ phosphate)')
    sc.ligation_end('AdB', 'Adapter B 3′ NN', kind='cohesive', polarity='3-prime')
    return sc


def library_parts():
    a = adapter_a_parts()
    cg, g_, interior, end, distal = genomic_parts()
    return (*a, cg, g_, interior, end, *complement_segments(adapter_b_parts()))


def ligated_b_scene():
    a = adapter_a_parts()
    b = adapter_b_parts()
    cg, g_, interior, end, distal = genomic_parts()
    sc = Scene()
    sc.strand('top', [*a, cg, g_, interior, end], label='AdA–tag strand')
    sc.anneal('AdB strand', [*b, Segment('Adapter B 3′ NN', 'NN', placeholder=True),
                             *complement_segments((*a, cg, g_, interior))],
              to='top', pair=('Adapter B 3′ NN', end.name),
              label='AdB sealed to the tag 5′ phosphate')
    sc.anneal('AdB_RC', complement_segments(b), to='AdB strand',
              pair=('Adapter B P5 bridge arm\'', 'Adapter B P5 bridge arm'),
              label='Unligated AdB_RC (nick at its 5′ end)')
    sc.junction('AdB strand', 'Adapter B 3′ NN', 'Genomic tag interior\'',
                'AdB 3′ OH–tag 5′ P seal')
    return sc


def library_construct():
    return Construct(library_parts(), name='MSCC HpaII library')


def library_scene():
    sc = Scene.duplex(library_parts(), label='Amplified HpaII tag library')
    return sc


def patent_adapter_b():
    """The patent's printed ordering and duplex drawing, for the polarity comparison."""
    return adapter_b_scene()


def patent_pcr_contact(adapter):
    arm, primer = {
        'AdA': (PATENT_ADA, PATENT_PCR_A),
        'AdB': (PATENT_ADB, PATENT_PCR_B),
    }[adapter]
    if not arm.startswith(primer):
        raise ValueError(f'{adapter} order does not start with the printed primer')
    site = Segment(adapter + ' template contact', revcomp(arm[:len(primer)]))
    oligo = Segment(adapter + ' patent PCR primer', primer)
    scene = Scene()
    scene.strand(adapter, [site], label=adapter + ' complementary copy interval')
    scene.anneal(adapter + ' primer', [oligo], to=adapter, pair=(oligo.name, site.name))
    return scene


@dataclass(frozen=True)
class NativeDNAEnd:
    sequence:str
    five_prime:str='P'
    methyl_c:tuple=()
    inferred:bool=True
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT') or self.five_prime not in {'P','OH'} or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' for i in self.methyl_c):raise ValueError('ExplicitDNA/endclassandactualnativecytosinemarksrequired')
    def selected_dephosphorylate(self):
        if self.five_prime!='P':raise ValueError('Selectedphosphatasesubstraterequires5P')
        return replace(self,five_prime='OH')
    def selected_unmodified_copy(self):return revcomp(self.sequence)
@dataclass(frozen=True)
class SelectedMmeIProducts:
    top_parts:tuple
    bottom_parts:tuple
    inferred:bool=True
    def rejoin(self):return (''.join(self.top_parts),''.join(self.bottom_parts))
def selected_mmei_cut(top,bottom,top_cut,bottom_cut):
    if not top or set(top)-set('ACGT') or bottom!=revcomp(top) or any(type(i)is not int or not 0<i<len(top) for i in (top_cut,bottom_cut)):raise ValueError('Explicitduplexandbothcaller-selected5to3strandcutcoordinatesrequired;noMmeIoffsetdefaults')
    return SelectedMmeIProducts((top[:top_cut],top[top_cut:]),(bottom[:bottom_cut],bottom[bottom_cut:]))


def graph_for_channel(channel='hpaii'):
    if channel not in {'hpaii','mspi','inverse'}:raise ValueError('ThreeexplicitpublishedMSCCchannelsonly')
    g=ProtocolGraph('MSCC — '+channel+' source channel',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','PGP1 lymphocyte genomic DNA; native cytosines retained (no bisulfite)',
              K.MOLECULAR, state=site_scene(), primary=True)
    if channel=='inverse':
        x=op(g,'hpa_initial',x,'HpaII 37 °C 2 h, 65 °C 20 min',S.DIGESTION,reagent='20 U HpaII in NEBuffer 1',catalyst=True,product='HpaII-cut and uncut genomic DNA')
        x=op(g,'mask',x,'Antarctic phosphatase 37 °C 1 h, 65 °C 15 min',S.DEPHOSPHORYLATION,reagent='10 U Antarctic phosphatase with buffer',catalyst=True,product='HpaII ends with 5′ OH plus uncut DNA')
        x = cleanup(g, 'mask_extraction', x, 'Recover aqueous DNA after phenol/chloroform extraction')
        x = cleanup(g, 'mask_cleanup', x, 'Recover DNA by ethanol precipitation before MspI digestion')
    enzyme = 'HpaII' if channel == 'hpaii' else 'MspI'
    x=op(g,'primary_digest',x,
         'HpaII leaves a 5′ CG end at an unmethylated CCGG' if channel == 'hpaii'
         else 'MspI leaves a 5′ CG end at CCGG',
         S.DIGESTION,
         reagent=('20 U HpaII in NEBuffer 1, 37 °C 2 h, 65 °C 20 min' if channel == 'hpaii'
                  else '40 U MspI in NEBuffer 2, 37 °C 2 h, 65 °C 20 min'),
         catalyst=True,product=f'{enzyme}-cut fragments and uncut DNA',state=cut_scene())
    adapter=g.input('adapter_a','Adapter A: annealed AdA and AdA_RC with a 5′ CG end and MmeI half-site',
                    K.ADAPTER,state=adapter_a_scene(),source=PATENT)
    lig=g.input('ligate_a_ligase','T4 DNA ligase with ATP',K.CATALYST)
    lig_cond=g.input('ligate_a_condition','16 °C 4 h, then 65 °C 15 min',K.CONDITION)
    y=g.product('ligate_a_product','Adapter A ligated to the cut end; AdA_RC unsealed',K.MOLECULAR,
                state=ligated_a_scene())
    g.react('ligate_a','AdA seals to the cut end, completing the MmeI site',S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(lig,R.CATALYST),(lig_cond,R.CONDITION)),(y,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', adapter.state, x.state,
                statement='Adapter A and the HpaII end carry complementary 5′ CG overhangs. '
                          'The adapters are unphosphorylated, so only AdA seals to the genomic '
                          '5′ phosphate (patent example).',
                contact_pairs=((adapter.state.overhangs[0], x.state.overhangs[0]),)))
    x=cleanup(g,'ethanol_a',y,'Ethanol precipitation after Adapter A ligation')
    bst=g.input('bst_stock','8 U Bst DNA polymerase large fragment, dNTPs, Thermopol buffer',K.CATALYST)
    bst_cond=g.input('bst_condition','50 °C 20 min, then 85 °C',K.CONDITION)
    y=g.product('bst_product','Nick-repaired Adapter A duplex',K.MOLECULAR,state=repaired_scene(),inferred=True)
    g.react('bst','INFERRED — Bst extends the genomic 3′ end across Adapter A',S.EXTENSION,
            ((x,R.TEMPLATE),(bst,R.CATALYST),(bst_cond,R.CONDITION)),(y,),
            source=PATENT + ': “Because the adapters were not phosphorylated … only one of the two '
                   'backbones … was ligated. To perform a nick repair …”')
    x=cleanup(g,'ethanol_bst',y,'Ethanol precipitation after nick repair')
    x=op(g,'mmei',x,'MmeI cuts 20/18 bases past TCCGAC, leaving a 3′ NN on the tag',S.DIGESTION,
         reagent='2 U MmeI, 50 µM SAM, NEBuffer 4; 37 °C 2 h, 80 °C 20 min',catalyst=True,
         product='Adapter A-tag fragment with a 3′ NN end, distal daughters and uncut DNA',
         state=mmei_scene())
    adapter_b=g.input('adapter_b','Adapter B: annealed AdB and AdB_RC with a 3′ NN end',
                      K.ADAPTER,state=adapter_b_scene(),source=PATENT)
    lig=g.input('b_ligase','T4 DNA ligase with ATP',K.CATALYST)
    lig_cond=g.input('ligate_b_condition','16 °C 4 h, then 65 °C 15 min',K.CONDITION)
    y=g.product('ligate_b_product','Adapter A–tag–Adapter B molecule; AdB_RC unsealed',K.MOLECULAR,
                state=ligated_b_scene(),chemical_state=library_construct())
    g.react('ligate_b','AdB seals to the tag, adding the P5 arm and sequencing-primer site',S.LIGATION,
            ((x,R.TEMPLATE),(adapter_b,R.STRUCTURAL),(lig,R.CATALYST),(lig_cond,R.CONDITION)),(y,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', adapter_b.state, x.state,
                statement='A matching member of the Adapter B 3′ NN pool pairs with the MmeI '
                          '3′ dinucleotide. AdB seals to the tag 5′ phosphate; AdB_RC lacks a '
                          '5′ phosphate and stays nicked until PCR.',
                contact_pairs=((adapter_b.state.overhangs[0], x.state.overhangs[0]),)))
    x=cleanup(g,'page',y,'6% non-denaturing TBE-PAGE; keep the ~140 bp band')
    if channel=='hpaii':
        selected=g.product('pcr_input','About 80% of the gel-purified DNA for PCR',K.MOLECULAR,
                           state=x.state,chemical_state=x.chemical_state)
        rest=g.product('gel_remainder','Remaining ~20% of the gel-purified DNA',K.MOLECULAR,state=x.state)
        g.react('allocate_pcr','Take about 80% of the gel-purified DNA into PCR',S.SPLIT,((x,R.TEMPLATE),),(selected,rest))
        g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Later fate not reported.'))
        f=g.input('pcr_f','SLXPCR-AdA primer',K.OLIGO,state=Construct([Segment('SLXPCR-AdA',PATENT_PCR_A)]),source=PATENT)
        r=g.input('pcr_r','SLXPCR-AdB primer',K.OLIGO,state=Construct([Segment('SLXPCR-AdB',PATENT_PCR_B)]),source=PATENT)
        cat=g.input('pcr_enzyme','2 U iProof high-fidelity DNA polymerase',K.CATALYST)
        dntps=g.input('pcr_dntps','200 µM dNTPs',K.MOLECULAR)
        buf=g.input('pcr_buffer','1× iProof HF buffer',K.CONDITION)
        prog=g.input('pcr_program','98 °C 30 s; 8 × (98 °C 10 s, 67 °C 15 s, 72 °C 15 s); 72 °C 5 min',K.CONDITION)
        amplified=g.product('pcr_product','Amplified MSCC library and reaction companions',K.MOLECULAR,
                            state=library_scene(),chemical_state=library_construct())
        g.react('pcr','The adapter-matching primers amplify the tag library',S.PCR,
                ((selected,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),
                 (dntps,R.NUCLEOTIDES),(buf,R.CONDITION),(prog,R.CONDITION)),(amplified,),source=SOURCE,
                geometry=PCRGeometry.exact(
                    library_construct(), PCRPrimer('SLXPCR-AdA', PATENT_PCR_A, len(PATENT_PCR_A)),
                    PCRPrimer('SLXPCR-AdB', PATENT_PCR_B, len(PATENT_PCR_B)),
                    statement='The patent primers are the first 21 bases of AdA and AdB. The '
                              'continuous AdB strand templates the first SLXPCR-AdA extension, '
                              'which closes the AdB_RC nick.'))
        x=cleanup(g,'qiaquick',amplified,'QIAquick PCR cleanup',kind=K.LIBRARY)
    run_source = 'Published MSCC sequencing and read placement, PMC3566772 line 165, and Table S7'
    instrument = g.input('genome_analyzer', 'Illumina Genome Analyzer', K.CONDITION, source=run_source)
    lib = g.product('library', 'Channel-specific MSCC library submitted for sequencing',
                    K.LIBRARY, state=x.state, chemical_state=library_construct(), source=run_source)
    g.react('library_identity', 'Submit the channel library to the Genome Analyzer',
            S.GENERIC, ((x,R.TEMPLATE),(instrument,R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    primer = sp.custom('Read 1', 'Solexa genomic DNA sequencing primer', SOLEXA_SEQ_PRIMER,
                       PATENT + '; printed under Adapter B')
    g.sequence(lib, SequencingPlan(
        library=library_construct(), primers=(primer,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        deposited_reads=HPAII_ARCHIVE if channel == 'hpaii' else (),
        limitation='The article reports Genome Analyzer reads with adapter sequence and an '
                   '18–19-base genomic tag. The archived HpaII runs store 36 bases per spot. '
                   'The instrument cycle count is not reported.'))
    g.declare_reviewed_scope(
        tuple(m for m in ('genomic','primary_digest_stock','primary_digest','adapter_a','ligate_a_ligase',
              'ligate_a_condition','ligate_a','ethanol_a_condition','ethanol_a','bst_stock','bst_condition',
              'bst','ethanol_bst_condition','ethanol_bst','mmei_stock','mmei','adapter_b','b_ligase',
              'ligate_b_condition','ligate_b','page_condition','page') if m in g.materials or m in g.steps),
        SOURCE + ' JATS lines 153–161; ' + PATENT + '; ' + MMEI_REFERENCE)
    if channel == 'hpaii':
        g.declare_reviewed_scope(
            ('allocate_pcr', 'pcr_f', 'pcr_r', 'pcr_enzyme', 'pcr_dntps', 'pcr_buffer', 'pcr_program',
             'pcr', 'qiaquick_condition', 'qiaquick'),
            SOURCE + ' JATS line 157; ' + PATENT + ' (SLXPCR primers).')
    elif channel == 'inverse':
        g.declare_reviewed_scope(
            ('hpa_initial_stock', 'hpa_initial', 'mask_stock', 'mask',
             'mask_extraction_condition', 'mask_extraction',
             'mask_cleanup_condition', 'mask_cleanup'),
            SOURCE + ' JATS line 161; HpaII preparation and phosphatase workup before MspI.')
    g.declare_reviewed_scope((instrument.id, 'library_identity', lib.id), run_source)
    g.annotate(SourceDiscrepancy(
        'adapter_b', 'Adapter B overhang polarity in the patent',
        (SourceClaim('Ball et al. 2009, Methods, MSCC library creation', 'Adapter B “contains a 3′ NN overhang”.'),
         SourceClaim('US 2010/0273164 A1, MSCC Library Creation, adapter description',
                     'Adapter B contains a “5′ NN overhang that matches MmeI cut ends”.'),
         SourceClaim('US 2010/0273164 A1, same example, IDT orders and adapter drawing',
                     'AdB is printed 5′-…CCGATCTNN-3′, placing NN at the 3′ end.')),
        'The model uses a 3′ NN end, as in the article and the printed oligo order.',
        'MmeI leaves a two-base 3′ overhang, which only a 3′ NN adapter end can pair with.',
        'None for the drawn polarity; the patent prose appears to be a slip.'))
    g.annotate(SourceDiscrepancy(
        'bst', 'Bst heat-inactivation time differs between article and patent',
        (SourceClaim('Ball et al. 2009, Methods, MSCC library creation', 'Bst reaction 50 °C 20 min, then 85 °C 20 min.'),
         SourceClaim('US 2010/0273164 A1, MSCC Library Creation', 'Nick repair 50 °C 20 min, then 85 °C 25 min.')),
        'The condition list gives both values; the article is the version of record.',
        'Both documents describe the same PGP1 HpaII preparation.',
        'Which time was used for the sequenced libraries is not stated.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    g.add_source_item(SourceItem(
        'native_idt_orders', 'Full custom Adapter A and B stocks and native PCR occupancy',
        'Published MSCC Methods give both end classes and the adapter-matching primer roles. '
        'Full ordered IDT strands, actual seals and the production primer contacts remain open. '
        'The separate BSPP preparation cannot determine the MSCC recipe.'))
    g.add_source_item(SourceItem(
        'genome_analyzer_run', 'Native Genome Analyzer acquisition configuration',
        'SRA008183 assigns HpaII replicate 1 to SRX003198 (SRR014404/5) and replicate 2 '
        'to SRX003202 (SRR014406), each with one fixed 36-base forward stored read. '
        'The exact cycle mask and occupied run-primer sites remain open.'))
    g.cover_source_item(SourceCoverage('native_idt_orders', 'modelled', 'ligate_b', reason=(
        'Reviewed 2026-12-22: the authors’ patent US 2010/0273164 A1 (MSCC Library Creation) '
        'repeats the published PGP1 HpaII reaction (same enzyme units, buffers, adapter volume, '
        'PAGE band and 8-cycle iProof PCR) and prints AdA, AdA_RC, AdB, AdB_RC, both SLXPCR '
        'primers and the unphosphorylated-adapter nick repair. Ends, seals and PCR contacts are '
        'computed from those orders.')))
    g.cover_source_item(SourceCoverage('genome_analyzer_run', 'modelled', 'library', reason=(
        'Reviewed 2026-12-22: the patent prints the Solexa genomic DNA sequencing primer inside '
        'Adapter B; Read 1 therefore starts at the NN/tag junction and reads the tag toward '
        'Adapter A. SRA008183 stores 36 bases per spot; the instrument cycle count is stated '
        'as not reported.')))
    return g


def protocol_graph():return graph_for_channel()


PAGE_FILE = 'mscc.html'


def render_page():
    from page import head
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    title = 'MSCC — methyl-sensitive cut counting'
    readout = SequencingReadout(
        'library',
        caption='HpaII tag library with the Solexa genomic DNA sequencing primer',
        note='Read 1 starts in the two bases paired by the Adapter B NN overhang and '
             'continues through the genomic tag, the CCG of the HpaII site and into '
             'Adapter A. Matching the 18–19-base tag to a unique hg18 CCGG site counts '
             'molecules that HpaII cut, which reports the unmethylated fraction. '
             'The drawn tag shows the 20-base MmeI register; the article also reports '
             '19-base tags.').render(graph)
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>HpaII cuts only unmethylated CCGG sites. Adapter A ligated to each cut end '
        'completes an MmeI site, MmeI clips a short genomic tag, and Adapter B adds the '
        'sequencing end. Tag counts per site report how often the site was unmethylated.</p>',
        '<p><a href="https://doi.org/10.1038/nbt.1533">Ball et al. (2009)</a> · '
        '<a href="01_chemistry.html">Research note</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the genomic CCGG site to the amplified tag library</h2>',
        '<p>The adapter strands, PCR primers and sequencing primer are the IDT orders printed '
        'in the authors’ patent example of the same PGP1 HpaII preparation. The adapters are '
        'unphosphorylated, so each ligation seals one strand only.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(('library', 'genomic'),)),
        readout,
        '<details><summary>Bst condition reported differently by article and patent</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>MspI and inverse control libraries</summary>',
        '<p>The MspI control replaces HpaII with 40 U MspI in NEBuffer 2 and is not amplified '
        'after gel purification. The inverse library first cuts with HpaII, removes the '
        '5′ phosphates with Antarctic phosphatase, and then follows the MspI route, so only '
        'sites HpaII could not cut receive Adapter A.</p></details>',
        '</main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();a=NativeDNAEnd('ACCGT','P',(1,));b=a.selected_dephosphorylate();c('PhosphataseremovesendPwithoutDNAorcytosinemarkloss',(b.sequence,b.methyl_c,b.five_prime),('ACCGT',(1,),'OH'))
    c('newunmodifiedDNAcopyiscomplementarynotnativeconversion',a.selected_unmodified_copy(),'ACGGT')
    t='ACGTGCTAACGTT';products=selected_mmei_cut(t,revcomp(t),5,9);c('selectedMmeIcutretainsbothwholestrands',products.rejoin(),(t,revcomp(t)))
    c.raises('invalidduplexreferencecannotcreateproduct',lambda:selected_mmei_cut(t,t,5,9))
    g=protocol_graph();m=graph_for_channel('mspi');i=graph_for_channel('inverse');c('MspIcontrolhasnoaftergelPCR','pcr' not in m.steps,True)
    c('inversebranchmaskingprecedesMspI',i.steps['primary_digest'].inputs[0].material,'mask_cleanup_kept')
    c('Ligation of Adapter A completes the MmeI site TCCRAC',
      'TCCGAC' in ''.join(s.top for s in g.materials['ligate_a_product'].state.strands['top'].segs), True)
    tag = g.materials['mmei_product'].state.strands['top'].segs[3:]
    c('MmeI leaves 20 top-strand bases after the site, the last two overhanging',
      (sum(len(s.top) for s in tag) - 1, tag[-1].top), (20, 'NN'))
    c('Adapter B stock and MmeI product both carry the 3′ overhang class',
      tuple(g.materials[key].state.ligation_ends[0].polarity for key in ('adapter_b', 'mmei_product')),
      ('3-prime', '3-prime'))
    c('unallocatedPCRmassretained',g.terminals['gel_remainder'].disposition,Disposition.UNRESOLVED)
    c('reviewed HpaII route publishable',g.publication_problems(),[])
    c('finished page carries completion marker','data-protocol-complete="true"' in render_page(),True)
    patent=Source(sources_root()/'mscc__10.1038+nbt.1533'/'en.html.txt','Patent US20100273164A1 MSCC example')
    if have(c,patent,label='patent'):
        text=''.join(patent.path.read_text().split())
        c('Patent IDT orders, SLXPCR primers and sequencing primer transcribed',
          all(s in text for s in (PATENT_ADA, PATENT_ADA_RC, PATENT_ADB, PATENT_ADB_RC, PATENT_PCR_A,
                                  PATENT_PCR_B, PATENT_SEQ_PRIMER_AS_WRITTEN_3_TO_5)), True)
    c.report()
if __name__=='__main__':selftest()
