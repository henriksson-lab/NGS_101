"""Term-seq (Dar et al. 2016): RNA 3′-end library from the published Methods and Table S9."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem,
                            SequencingPlan, Terminal, Disposition, SourceCoverage, DepositedReadLayout,
                            SourceClaim, SourceDiscrepancy)
from chemdraw import Construct
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role

PAGE_FILE = 'term-seq.html'
TABLE_S9 = 'Associated NIHMS75525 SOM, Table S9 rows 1–5 and modification footnote'
RNA_ADAPTER_TAIL = 'AGATCGGAAGAGCGTCGTGT'
RT_PRIMER = 'TCTACACTCTTTCCCTACACGACGCTCTTC'
CDNA_ADAPTER_TAIL = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
PCR_FORWARD = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCT'
PCR_REVERSE_HEAD = 'CAAGCAGAAGACGGCATACGAGAT'
PCR_REVERSE_TAIL = 'GTGACTGGAGTTCAGAC'
RT_CONTACT = 14
RNA_ADAPTER = (
    Segment('RNA adapter 5′ random bases', 'NN', placeholder=True),
    Segment('RNA adapter index', 'N' * 12, placeholder=True,
            feature=feature('term_seq.ligation_index', 'inline_barcode', 'unknown')),
    Segment('RNA adapter internal random bases', 'NNNN', placeholder=True),
    Segment('Internal DNA handle', RNA_ADAPTER_TAIL[:-RT_CONTACT]),
    Segment('RT primer contact on RNA adapter', RNA_ADAPTER_TAIL[-RT_CONTACT:]),
)
RT_PARTS = (
    Segment('RT primer 5′ extension', RT_PRIMER[:-RT_CONTACT]),
    Segment('RT primer 3′ contact', RT_PRIMER[-RT_CONTACT:]),
)
CDNA_ADAPTER = (
    Segment('cDNA adapter 5′ random bases', 'NN', placeholder=True),
    Segment('cDNA adapter handle', CDNA_ADAPTER_TAIL),
)
PCR_REVERSE = (
    Segment('PCR reverse 5′ arm', PCR_REVERSE_HEAD),
    Segment('PCR reverse index', 'N' * 8, placeholder=True,
            feature=feature('term_seq.pcr_index', 'sample_index', 'unknown')),
    Segment('PCR reverse 3′ tract', PCR_REVERSE_TAIL),
)
SOURCE_OLIGO_EXCEPTIONS = {
    'pcr_primer_r': 'Table S9 prints the window as "-8mer_index-", which the text scanner does not '
                    'parse; selftest() compares the full printed order against Table S9 row 5.',
}
ENA_PROJECT = 'PRJEB12568'
ENA_RUNS = (('Dar_lib1', 'ERR1232477', 'Dar2016_lib1.fastq.gz', 'BS_termseq_LB1'),
            ('Dar_lib2', 'ERR1248362', 'Dar2016_lib2.fastq.gz', 'BS_termseq_LB2'),
            ('Dar_lib3', 'ERR1248363', 'Dar2016_lib3.fastq.gz', 'BS_termseq_LB3'))
STORED_READ = 60
ENA_SOURCE = ('ENA PRJEB12568 read_run report (accession printed in the published '
              'Acknowledgments); submitted files Dar2016_lib1–3 and sample titles '
              'BS_termseq_LB1–3 matched to Table S10 Dar_lib1–3')


def ordered_oligo(label, parts, *, adapter=False):
    sc = Scene()
    sc.strand(label, parts, mod5='p' if adapter else '', mod3='NH2' if adapter else '')
    if adapter:
        sc.ligation_end(label, parts[0].name, kind='single-strand', polarity='5-prime',
                        text='Ligation donor: 5′ phosphate')
    return sc

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,condition_text,*,state=None):
    condition=g.input(key+'_condition',condition_text,K.CONDITION)
    if state is None:
        state = x.state
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state,
                   chemical_state=x.chemical_state if state is x.state else None)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,conditions=''):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source-named commercial kit operation; its internal chemistry adds no sequence to the retained molecule and is not modelled.'
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if conditions:
        inputs.append((g.input(key+'_conditions',conditions,K.CONDITION),R.CONDITION))
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION,S.REVERSE_TRANSCRIPTION,S.PCR} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.REVERSE_TRANSCRIPTION:
        primer = g.input('rt_primer', 'Table S9 oligo 2, reverse-transcription primer', K.OLIGO,
                         state=ordered_oligo('RT primer', RT_PARTS), source=TABLE_S9)
        inputs.append((primer, R.STRUCTURAL))
    if kind==S.LIGATION:
        parts = RNA_ADAPTER if key == 'first_ligation' else CDNA_ADAPTER
        oligo = 'RNA-end adapter' if key == 'first_ligation' else 'cDNA-end adapter'
        adapter_state = ordered_oligo(oligo, parts, adapter=True)
        adapter = g.input(key + '_adapter', oligo + ', Table S9', K.ADAPTER,
                          state=adapter_state, source=TABLE_S9)
        inputs.append((adapter, R.STRUCTURAL))
        kwargs['geometry'] = AdapterLigationGeometry.known(
            'single-strand', x.state, adapter_state,
            statement='The selected substrate supplies a 3′ end to the source single-stranded '
                      '5′-phosphorylated DNA donor. Sample-specific recovery remains open.')
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC,state=x.state)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR,state=x.state,chemical_state=x.chemical_state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Published Science352aad9822 first-party finalPDF, originaltitle/DOI/datechecked, Methods1531–1668; associatedAMPMC5756622 Methods124–146 selectedcomparisononly. Associated Table S9 supplies oligo orders and modifications for the published selected reactions.'
@dataclass(frozen=True)
class TaggedEnd:
    rna:str
    adapter:str
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or not self.adapter or set(self.adapter)-set('ACGT'):raise ValueError('ExplicitRNAandDNAadapterrequired')
    def selected_first_copy(self,primer):
        # Caller supplies actual primer; only selected RNA extension upstream of adapter binding.
        if not primer or set(primer)-set('ACGT') or not primer.endswith(revcomp(self.adapter)):raise ValueError('ExplicitprimerfullycomplementarytoselectedDNAadapterregisterrequired')
        return primer+revcomp(self.rna.replace('U','T'))
    def selected_rna_fragment(self,start):
        if type(start)is not int or not 0<=start<len(self.rna):raise ValueError('Explicitretained3endfragmentrequired')
        return (self.rna[:start],TaggedEnd(self.rna[start:],self.adapter))
def allocate(g,key,x,label):
    used=g.product(key+'_used','Allocated fraction',K.MOLECULAR,state=x.state,chemical_state=x.chemical_state);rest=g.product(key+'_remainder','Unallocated remainder; fate not stated',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No storage or discard instruction is stated.'));return used

def native_rna_scene(*, adapted=False, fragmented=False, copied=False):
    sc = Scene()
    rna = Segment('Selected 3′ terminal RNA fragment' if fragmented else 'RNA from B. subtilis str. 168',
                  'X' * 18, placeholder=True)
    parts = (rna, *RNA_ADAPTER) if adapted else (rna,)
    sc.strand('RNA', parts, label='Selected RNA strand', mod3='NH2' if adapted else '')
    if adapted:
        sc.junction('RNA', rna.name, RNA_ADAPTER[0].name, 'Original RNA 3′ end')
    if copied:
        product = (*RT_PARTS, *complement_segments(parts[:-1]))
        sc.anneal('cDNA', product, to='RNA',
                  pair=(RT_PARTS[-1].name, RNA_ADAPTER[-1].name),
                  label='INFERRED — extended RT primer and selected template')
    return sc


def native_cdna_scene(*, adapter_ligated=False) -> Scene:
    # Retain the local library interval supported by the adapter orders.
    hybrid = native_rna_scene(adapted=True, fragmented=True, copied=True)
    parts = list(hybrid.strands['cDNA'].segs)
    if adapter_ligated:
        parts.extend(CDNA_ADAPTER)
    sc = Scene()
    sc.strand('cDNA', parts, label='Selected single-stranded cDNA',
              mod3='NH2' if adapter_ligated else '')
    if adapter_ligated:
        sc.junction('cDNA', parts[-len(CDNA_ADAPTER)-1].name, CDNA_ADAPTER[0].name,
                    'cDNA 3′ adapter ligation')
    if not adapter_ligated:
        sc.strand('other', [role('Possible co-carried unextended, unligated or fragmented material')],
                  label='Separate companion material')
    return sc


def double_adapter_cdna():
    strand = native_cdna_scene(adapter_ligated=True).strands['cDNA']
    return Construct(strand.segs, name='Selected double-adapter cDNA')


PCR_SOURCE = ('Published Dar et al., Term-seq library preparation (KAPA HiFi KK2601, 16–18 cycles); '
              'associated Table S9 oligos 4 and 5')


def library_pcr(g, x):
    """Copy the double-adapter cDNA with the Table S9 PCR primers into the full library."""
    cdna_strand = x.state.strands['cDNA']
    cdna = x.chemical_state
    forward_order = Construct([Segment('PCR forward P5 arm', PCR_FORWARD[:-len(RT_PRIMER[:-2])]),
                               Segment('PCR forward RT-primer tract', RT_PRIMER[:-2])],
                              name='PCR forward primer')
    reverse_order = Construct(PCR_REVERSE, name='PCR reverse primer')
    forward = g.input('pcr_primer_f', 'Table S9 oligo 4, PCR forward primer', K.OLIGO,
                      state=forward_order, source=TABLE_S9)
    reverse = g.input('pcr_primer_r', 'Table S9 oligo 5, indexed PCR reverse primer', K.OLIGO,
                      state=reverse_order, source=TABLE_S9)
    kapa = g.input('pcr_enzyme', 'KAPA HiFi HotStart ReadyMix KK2601', K.CATALYST, source=PCR_SOURCE)
    program = g.input('pcr_reagent', 'Manufacturer cycling protocol, 16–18 cycles', K.CONDITION,
                      source=PCR_SOURCE)
    r_copy = PrimerExtension(cdna, reverse_order, len(PCR_REVERSE_TAIL),
                             'the reverse primer 3′ tract pairs with the second adapter at the cDNA 3′ end',
                             template_mod3=cdna_strand.mod3)
    r_strand = r_copy.product('Copy primed by the reverse primer')
    f_copy = PrimerExtension(r_strand, forward_order, len(RT_PRIMER) - 2,
                             'the forward primer pairs with the copied RT-primer arm')
    f_strand = f_copy.product('Copy primed by the forward primer')
    full_r = PrimerExtension(f_strand, reverse_order, len(PCR_REVERSE_TAIL),
                             'the reverse primer pairs again on the forward-primed copy')
    if full_r.product().top().upper() != revcomp(f_strand.top()).upper():
        raise ValueError('The reciprocal PCR copy must reproduce the forward-primed strand complement')
    template = x
    for key, oligo, geometry, strand in (('pcr_reverse_copy', reverse, r_copy, r_strand),
                                         ('pcr_forward_copy', forward, f_copy, f_strand)):
        view = Scene()
        view.strand(strand.name, list(strand))
        daughter = g.product(key + '_strand', strand.name, K.MOLECULAR, state=view,
                             chemical_state=strand, inferred=True)
        g.react(key, 'INFERRED — within library PCR, ' + geometry.statement, S.EXTENSION,
                ((template, R.TEMPLATE), (oligo, R.STRUCTURAL), (kapa, R.CATALYST)),
                (daughter,), geometry=geometry, source=TABLE_S9)
        template = daughter
    duplex = Scene.duplex(list(f_strand), label='INFERRED — full Term-seq library duplex')
    seed = g.product('pcr_seed', 'Full primer-bounded duplex after reciprocal copying', K.MOLECULAR,
                     state=duplex, chemical_state=full_r.product('Copy primed again by the reverse primer'),
                     inferred=True)
    g.react('pcr_reciprocal_copy', 'INFERRED — within library PCR, ' + full_r.statement, S.EXTENSION,
            ((template, R.TEMPLATE), (reverse, R.STRUCTURAL), (kapa, R.CATALYST)), (seed,),
            geometry=full_r, source=TABLE_S9)
    product = g.product('pcr_product', 'Amplified Term-seq library with the original cDNA, '
                        'primers and reagents until bead cleanup', K.MOLECULAR, state=duplex,
                        chemical_state=f_strand, inferred=True)
    g.react('pcr', 'INFERRED — amplify the full library with both Table S9 primers', S.PCR,
            ((seed, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (kapa, R.CATALYST), (program, R.CONDITION)), (product,),
            geometry=PCRGeometry.exact(
                f_strand, PCRPrimer('PCR forward', PCR_FORWARD, len(RT_PRIMER) - 2),
                PCRPrimer('PCR reverse', ''.join(seg.top for seg in PCR_REVERSE).upper(),
                          len(PCR_REVERSE_TAIL)),
                statement='Both Table S9 primers pair inward on the full library duplex.'),
            source=PCR_SOURCE)
    return product


def graph_for_kit(kit='Ribo-ZeroMRZB12424'):
    if kit not in {'Ribo-ZeroMRZB12424','MICROBExpressAM1905'}:raise ValueError('Actualsourcekitbranchrequired')
    g=ProtocolGraph('Term-seq — final2016mainMethods/'+kit,authority=SOURCE,representation='published_instance')
    x=g.input('bacterial_pellet','Selected frozen Bacillus subtilis 168 laboratory pellet',K.MOLECULAR,primary=True)
    x=op(g,'extract',x,'Extract total RNA from the cell pellet',reagent='FastPrep with FastRNA PRO Blue kit 116025050; kit internals not modelled',product='Total RNA extract')
    x=qc_split(g,'rna_qc',x,'Set aside RNA aliquots for Qubit and TapeStation')
    x=op(g,'dnase',x,'Digest contaminating DNA',S.DIGESTION,reagent='TURBO DNase AM2238',catalyst=True,product='RNA with digested DNA and enzyme until cleanup',
         state=native_rna_scene())
    x=op(g,'first_ligation',x,'Ligate the DNA adapter to RNA 3′ ends',S.LIGATION,reagent='T4 RNA ligase 1 with ATP, DMSO and PEG 8000',conditions='23 °C for 2.5 h',product='Adapter-tagged RNA with unligated RNA, free adapter and reagents until bead cleanup',
         state=native_rna_scene(adapted=True))
    x=clean(g,'first_spri',x,'Bead cleanup after the RNA ligation','2.2× SPRI, 70% ethanol washes, elute in 5–10 µL')
    x=op(g,'fragment',x,'Fragment the adapter-tagged RNA',S.FRAGMENTATION,reagent='Ambion RNA fragmentation buffer',conditions='72 °C for 1.5 min',product='Adapter-retaining 3′ terminal RNA fragments with untagged fragments and free adapter',
         state=native_rna_scene(adapted=True, fragmented=True))
    x=clean(g,'fragment_spri',x,'Bead cleanup after fragmentation','2.2× SPRI, elute in 28 µL')
    x=op(g,'ribodeplete',x,'Deplete ribosomal RNA with the named kit',reagent=kit+' rRNA depletion kit; internals and separated fractions not modelled',product='rRNA-depleted preparation; depletion mechanism and completeness not modelled',
         state=x.state)
    x=op(g,'rt',x,'Copy the tagged RNA from the adapter-bound primer',S.REVERSE_TRANSCRIPTION,reagent='AffinityScript 600559',conditions='42 °C for 45 min',product='cDNA plus original RNA/DNA adapter templates, unextended primer and kit remnants',
         state=native_rna_scene(adapted=True, fragmented=True, copied=True))
    heat_stopped = g.product(
        'rt_heat_stopped', 'Heat-terminated RT mixture with cDNA and RNA template', K.MOLECULAR, state=x.state
    )
    heat = g.input('rt_heat_stop_condition', '75 °C for 15 min', K.CONDITION)
    g.react('rt_heat_stop', 'Heat-inactivate the reverse transcriptase',
            S.GENERIC, ((x, R.TEMPLATE), (heat, R.CONDITION)), (heat_stopped,), changes_molecule=False)
    x = heat_stopped
    x=op(g,'rnase_h',x,'Hydrolyse the RNA template with RNase H',S.DIGESTION,reagent='RNase H M0297',catalyst=True,conditions='37 °C for 30 min',product='cDNA with RNA hydrolysis products, adapter templates, free primer and reagents until bead cleanup')
    x=clean(g,'cdna_spri',x,'INFERRED selected strand — recover the single-stranded cDNA','2.2× SPRI, elute in 5.5 µL',
            state=native_cdna_scene(adapter_ligated=False))
    x=allocate(g,'cdna_allocate',x,'Take 5 of 5.5 µL cDNA into the second ligation')
    x=op(g,'second_ligation',x,'INFERRED selected strand — ligate the distinct second adapter to cDNA 3′ end',S.LIGATION,reagent='T4 RNA ligase 1',conditions='23 °C for 4–8 h',product='Double-adapter cDNA with free adapter and ligation reagents',
         state=native_cdna_scene(adapter_ligated=True), chemical_state=double_adapter_cdna())
    x=clean(g,'second_spri',x,'Bead cleanup after the cDNA ligation','1.8× SPRI, elute in 23 µL',state=x.state)
    x=allocate(g,'pcr_allocate',x,'Take 22 of 23 µL ligated cDNA into PCR')
    x=library_pcr(g,x)
    x=clean(g,'final_spri',x,'Bead cleanup of the amplified library','0.9× SPRI')
    x=qc_split(g,'library_qc',x,'Set aside library aliquots for Qubit dsDNA and TapeStation')
    lib=g.product('library','Selected Term-seq DNA library',K.LIBRARY,state=x.state,chemical_state=x.chemical_state,inferred=True);g.react('identity','Retain the purified library for sequencing',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    library = lib.chemical_state
    primers = seqprimers.standard_primers(library, ('Read 1', 'Index 1 (i7)'))
    g.sequence(lib, SequencingPlan(
        library=library, primers=primers, acquired_roles=('Read 1', 'Index 1 (i7)'),
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'demultiplex'},
        deposited_reads=tuple(DepositedReadLayout(
            run, (('Read 1', STORED_READ),),
            f'https://www.ebi.ac.uk/ena/browser/view/{run}') for _, run, _, _ in ENA_RUNS),
        limitation=(
            'INFERRED — standard TruSeq Read 1 and Index 1 primers on the library built from the '
            'Table S9 orders. ENA PRJEB12568 stores Dar_lib1–3 as single 60-base reads. The stored '
            'reads begin at the copied RNA 3′ end, so the 18-base inline adapter tract that '
            'precedes it in Read 1 is absent from the archive; its removal is not described. '
            'FASTQ headers carry an 8-base index field consistent with Index 1 and a second, '
            'highly diverse 6-base field whose origin is unassigned. Instrument cycle counts '
            'remain open.')))
    g.add_source_item(SourceItem(
        'pending', 'Historical kit and native primer occupancy',
        'The associated supplement supplies Table S9 orders and the published Methods establish '
        'their reaction roles. The selected kit details and full native PCR and sequencing '
        'primer contacts remain open.'
    ))
    g.add_source_item(SourceItem(
        'run_assignment', 'Run assignments for the selected libraries',
        'The associated Table S10 rows Dar_lib1–3 do not identify their ENA runs. '
        'The published study-wide platform list does not assign individual libraries.'
    ))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'pcr',
        'Reviewed 2026-12-20: the Table S9 orders assemble the full PCR library computationally '
        '(reverse primer on the second adapter, forward primer on the copied RT-primer arm, '
        'reciprocal full-length copy); standard TruSeq Read 1 and Index 1 contacts are drawn as '
        'inferred standard Illumina chemistry under the 2026-12-20 vendor-chemistry rule. '
        'Ribo-Zero/MICROBExpress, AffinityScript and KAPA are named commercial reagents that '
        'contribute no sequence to the retained molecule; the depletion stays an opaque '
        'source-named step with its internals unmodelled.'))
    g.cover_source_item(SourceCoverage(
        'run_assignment', 'modelled', 'library',
        'Reviewed 2026-12-20: ENA PRJEB12568, printed in the published article, lists runs '
        'ERR1232477, ERR1248362 and ERR1248363 with submitted files Dar2016_lib1–3 and sample '
        'titles BS_termseq_LB1–3, matching Table S10 Dar_lib1–3 (B. subtilis LB rep1–3). '
        'Each stores single 60-base reads. A bounded 4,000-read sample of ERR1232477 was inspected.'))
    g.annotate(SourceDiscrepancy(
        'library', 'Instrument named in the Methods versus the ENA run records',
        (SourceClaim('Dar et al. 2016, Methods, Deep-sequencing, read mapping, and counting',
                     'Libraries were sequenced on Illumina MiSeq, HiSeq 1500 or NextSeq 500.'),
         SourceClaim('ENA PRJEB12568 run records ERR1232477, ERR1248362, ERR1248363',
                     'Instrument model Illumina HiSeq 2000 for all three Term-seq LB libraries.')),
        'The model draws only the library and standard TruSeq contacts, which do not depend on '
        'which of these HiSeq instruments was used.',
        'The article lists platforms study-wide; the ENA records name the instrument per run.',
        'Which instrument actually sequenced Dar_lib1–3, and its cycle recipe, remain open.'))
    g.declare_reviewed_scope(
        ('pcr_reverse_copy', 'pcr_forward_copy', 'pcr_reciprocal_copy'), TABLE_S9)
    g.declare_reviewed_scope(
        ('first_ligation_adapter', 'rt_primer', 'second_ligation_adapter',
         'pcr_primer_f', 'pcr_primer_r'), TABLE_S9)
    g.declare_reviewed_scope(
        ('bacterial_pellet', 'extract', 'extract_reagent', 'rna_qc', 'ribodeplete',
         'ribodeplete_reagent', 'rt_enzyme', 'pcr_enzyme'),
        'Published Term-seq library preparation, named kit and aliquot roles.')
    g.declare_reviewed_scope(
        ('dnase', 'dnase_reagent', 'first_ligation', 'first_ligation_reagent',
         'first_spri', 'first_spri_condition', 'fragment', 'fragment_reagent',
         'fragment_spri', 'fragment_spri_condition', 'rt', 'rt_reagent', 'rt_heat_stop',
         'rnase_h', 'rnase_h_reagent', 'cdna_spri', 'cdna_spri_condition', 'cdna_allocate',
         'second_ligation', 'second_ligation_reagent', 'second_spri', 'second_spri_condition',
         'pcr_allocate', 'pcr', 'pcr_reagent', 'final_spri', 'final_spri_condition',
         'library_qc', 'identity', 'library', 'first_ligation_conditions', 'fragment_conditions',
         'rt_conditions', 'rt_heat_stop_condition', 'rnase_h_conditions', 'second_ligation_conditions'),
        'Published Dar et al., Term-seq library preparation and Deep-sequencing, read mapping, '
        'and counting. Operation and material roles; exact oligo orders are scoped separately.',
    )
    return g

def protocol_graph():return graph_for_kit()


def render_page():
    from chemdraw import protocol_graph_panels
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    start = graph.materials['dnase_product']
    workflow = Workflow(MolecularState('Selected laboratory B. subtilis RNA',
                                      tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('first_ligation_product', 'Tag the original RNA 3′ end',
         'The first DNA adapter marks the position of the RNA end before fragmentation. '
         'It carries random bases and a 12-base inline index.'),
        ('fragment_product', 'Retain the tagged terminal fragment',
         'The fragment carrying the original 3′ junction preserves the end to be mapped.'),
        ('rt_product', 'Copy the tagged fragment into cDNA',
         'The primer contacts the first adapter through its 14-base matching suffix. The copy extends '
         'across the adapter index and the original RNA end.'),
        ('cdna_spri_kept', 'Separate the copied cDNA from the RNA template',
         'RNase H hydrolyses the RNA. The recovered single strand retains the copied adapter interval.'),
        ('second_ligation_product', 'Tag the cDNA 3′ end with a different adapter',
         'The retained cDNA now carries a TruSeq Read 1 arm at its 5′ end and a TruSeq Read 2 '
         'adapter arm at its 3′ end.'),
        ('pcr_reverse_copy_strand', 'Copy the cDNA from the indexed reverse primer',
         'The reverse primer pairs with the second adapter and adds P7 and an 8-base sample index.'),
        ('pcr_forward_copy_strand', 'Copy back from the forward primer',
         'The forward primer pairs with the copied RT-primer arm and adds P5.'),
        ('library', 'Amplify and recover the full library',
         'Reciprocal copying gives the P5–P7 duplex with the original RNA 3′ end next to the '
         'Read 1 arm, behind the 18-base inline adapter tract.'),
    ):
        state = graph.materials[key]
        workflow.react(title, state.state.rows(), name=title, note=caption)

    runs = ', '.join(f'{lib} = {run}' for lib, run, _, _ in ENA_RUNS)
    return assemble_page(graph, (
        head('Term-seq'), '<main class="wrap" data-protocol-complete="true"><h1>Term-seq</h1>',
        info('<a href="https://doi.org/10.1126/science.aad9822">Dar et al. (2016), Science</a> · '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<p>Term-seq maps bacterial RNA 3′ ends. A DNA adapter is ligated to native RNA 3′ ends '
        'before fragmentation, so the first base of each read after the adapter-derived tract '
        'marks an original RNA end. This schematic represents the laboratory <i>B. subtilis</i> '
        'str. 168 LB libraries Dar_lib1–3. Oligo orders come from Table S9; the full PCR library '
        'and the standard TruSeq read contacts are inferred from them.</p>',
        AnnotationSlot.INTRO,
        '<h2>From the RNA end to the library</h2>', workflow_panel(workflow),
        '<details><summary>Full Term-seq preparation with cleanups, aliquots and QC</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        SequencingReadout(
            'library', caption='INFERRED — Term-seq library with standard TruSeq Read 1 and Index 1 contacts',
            note=('Single-end Read 1 enters the inline adapter tract and then the copied RNA 3′ end; '
                  'Index 1 reads the PCR sample index. Stored ENA reads (' + runs + ') are '
                  f'{STORED_READ} bases and already begin at the RNA 3′ end.'),
            reads=(
                SourceRead('Read 1', None, 'Physically: 18-base inline adapter tract (random bases and '
                           'ligation index), then the original RNA 3′ end. Stored reads start at '
                           'the RNA 3′ end, the first mapped nucleotide', 'include'),
                SourceRead('Index 1 (i7)', None, '8-base PCR sample index', 'demultiplex'),
            ),
        ),
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>', '</main>'))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=TaggedEnd('ACGUACGU','GACT');lost,b=a.selected_rna_fragment(3)
    c('FragmentationconservesRNAand3endDNAadapter',(lost+b.rna,b.adapter),(a.rna,a.adapter))
    c('FirstcDNAextendsprimerwithoutcopyingDNAadaptertwice',b.selected_first_copy('AGTC'),'AGTCACGTA')
    g=protocol_graph();h=graph_for_kit('MICROBExpressAM1905')
    c('RNaseHactsafterRTandbeforeactualSPRI',(g.steps['rt_heat_stop'].inputs[0].material,g.steps['rnase_h'].inputs[0].material,g.steps['cdna_spri'].inputs[0].material),('rt_product','rt_heat_stopped','rnase_h_product'))
    c('Library PCR copies the allocated preparation',g.steps['pcr_reverse_copy'].inputs[0].material,'pcr_allocate_used')
    c('Unreviewedkitdoesnotinventaffinitydiscard',h.steps['ribodeplete'].kind,S.MAGIC)
    c('UnusedcDNAfateremainsunresolved',g.terminals['cdna_allocate_remainder'].disposition,Disposition.UNRESOLVED)
    c('Selected endpoint carries the same inferred duplex recovered from PCR',
      g.materials['library'].state is g.materials['pcr_product'].state, True)
    c('Reviewed holds are accounted for', g.publication_problems(), [])
    library = g.materials['library'].chemical_state.top()
    c('Full library is bounded by the Table S9 PCR primers',
      (library.startswith(PCR_FORWARD), library.endswith(revcomp(PCR_REVERSE_HEAD))), (True, True))
    reads = {p.role: seqprimers.locate(g.sequencing['library'].library, p).reads_from
             for p in g.sequencing['library'].primers}
    c('TruSeq Read 1 enters the inline adapter tract and Index 1 the PCR index',
      (reads['Read 1'].rstrip("'").split(' / ')[-1], reads['Index 1 (i7)'].rstrip("'").split(' / ')[-1]),
      ('RNA adapter internal random bases', 'PCR reverse index'))
    src=Source(sources_root()/'term-seq__10.1126+science.aad9822'/'source_pdf_9a78b21ecf9cf7bedd9a.pdf.txt','get_sources --slugs term-seq__10.1126+science.aad9822')
    if have(c,src,label='publishedfinalMethods'):
        t=src.path.read_text();c('PublishedfinaldefinesdistinctRNAandcDNAadapterligations','cDNA-specific ligation adapter' in t and '3′ end–specific ligation' in t,True)
    table_source = Source(src.path.parent / 'NIHMS75525-supplement-SOM.docx.txt',
                          'https://www.ebi.ac.uk/biostudies/files/S-EPMC5756622/NIHMS75525-supplement-SOM.docx')
    if have(c, table_source):
        table = table_source.path.read_text().split('Table S9 – Oligonucleotides used in study', 1)[1]
        rows = [line.split('\t') for line in table.splitlines()]
        orders = {fields[0].strip(): fields[2].strip() for fields in rows
                  if len(fields) >= 3 and fields[0].strip() in {'1', '2', '3', '4', '5'}}
        c('All five analytical library oligo orders match the associated Table S9',
          orders, {'1': 'NN-12mer_index-NNNN-' + RNA_ADAPTER_TAIL, '2': RT_PRIMER,
                   '3': 'NN' + CDNA_ADAPTER_TAIL, '4': PCR_FORWARD,
                   '5': PCR_REVERSE_HEAD + '-8mer_index-' + PCR_REVERSE_TAIL})
        c('Both ligation adapters have source 5′ phosphate and 3′ amino block',
          'Oligos 1 and 3 were ordered as deoxy-oligonucleotides, 5\' phosphorylated, 3\' amino blocked' in table,
          True)
    hybrid = g.materials['rt_product'].state
    c('RT hybrid copies the adapter index and shows a compatible 3′ contact',
      (revcomp(RT_PARTS[-1].top), hybrid.strands['cDNA'].segs[4].feature.role),
      (RNA_ADAPTER[-1].top, 'inline_barcode'))
    ena = Source(src.path.parent / 'ena' / 'PRJEB12568_read_run.tsv',
                 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB12568&result=read_run')
    if have(c, ena):
        rows = [line.split('\t') for line in ena.path.read_text().splitlines()]
        header = rows[0]
        rows = {r[0]: dict(zip(header, r)) for r in rows[1:]}
        c('ENA runs carry the Table S10 Term-seq LB sample titles and single 60-base reads',
          [(rows[run]['sample_title'], rows[run]['library_layout'],
            int(rows[run]['base_count']) // int(rows[run]['read_count'])) for _, run, _, _ in ENA_RUNS],
          [(title, 'SINGLE', STORED_READ) for _, _, _, title in ENA_RUNS])
    c.report()
if __name__=='__main__':selftest()
