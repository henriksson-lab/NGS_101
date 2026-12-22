"""Source-local incomplete chemistry graph; no public finished marker."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Row, Scene, Segment, YAdapterVisual, strand_row, complement_segments, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from protocol_graph import (ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,
                            SequencingPlan,SourceItem,SourceCoverage,DepositedReadLayout)
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from seqprimers import TRUSEQ, diagram, read_spec, read_spec_table

ROCHE = 'Roche NimbleGen TruSeq/SeqCap EZ technical note supplement, pp. 3–4, 2011 oligo table'
# Standard Illumina backbone primers (the 22-nt P5/P7 PCR pair; also the Roche TS-PCR oligos).
PCR_STOCKS = (P5[:22], P7[:22])
STANDARD_BACKBONE = ('INFERRED standard Illumina P5/P7 backbone PCR primers (Illumina adapter '
                     'sequences document; 2026-12-20 standard-chemistry rule). Newman et al. Methods '
                     'name only "Illumina backbone oligonucleotides".')
COORDINATE_LIMIT = ('The 2011 TruSeq/SeqCap reference supplies the shared completed arms and an '
                    'inward backbone primer pair. The sample index and exact study stock remain open.')
READ_CHECK = ('SRR1197524 (SRP040228, "100% cfDNA from healthy subject C1", HiSeq 2000 2×101), '
              'first 200,000 read pairs: 17 of 19 Read 1 adapter read-throughs show the 6-base '
              'index ACTTGA between the TruSeq indexed-adapter and P7 intervals; Read 2 '
              'read-throughs continue into the P5-side universal-adapter interval.')
TRUSEQ_UNIVERSAL = P5 + TRUSEQ_READ1[4:]          # P5-side universal adapter, 3' T
TRUSEQ_INDEXED_HEAD = revcomp(TRUSEQ_READ2)[1:]   # indexed adapter 5' part after the dA pair

def scene(label):
 s=Scene();s.strand('material',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def indexed_fragment(label, *, insert):
    """Regional library view with the fragment flanked by indexed adapter stock."""
    state = Scene()
    state.strand(
        "representative library", [
            Segment("left adapter region", "[TruSeq adapter arm]", placeholder=True),
            insert,
            Segment("right adapter region", "[TruSeq adapter arm]", placeholder=True),
        ],
        label=label,
    )
    state.note("representative library", "The model tracks the indexed library class without assigning "
               "a particular index base string or an occupied primer site.")
    return state


def index_segment():
    return Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                   feature=feature('capp.truseq.index', 'sample_index', 'fixed'),
                   note='Six bases in the TruSeq single-index adapter. ACTTGA in the matched C1 '
                        'plasma run; other pooled libraries carry other indices.')


class TruSeqLigatedFork:
    """INFERRED standard TruSeq Y-adapter product on both ends of a dA-tailed fragment.

    Each strand is universal adapter + insert strand + dA + indexed adapter. The
    13-base stems (12-base adapter stem plus the dT:dA pair) are paired; the P5 and
    indexed P7 arms diverge as single strands until the first PCR copy. Drawn with the
    shared Y-adapter visual so the unpaired arms do not share columns.
    """

    def __init__(self, insert):
        self.insert = Construct([insert])
        self.universal = TRUSEQ_UNIVERSAL                     # 5'->3', ends with dT
        self.indexed = 'A' + TRUSEQ_INDEXED_HEAD + 'N' * 6 + revcomp(P7)   # 5'->3' from dA
        self.stem = 13
        assert revcomp(self.universal[-self.stem:]) == self.indexed[:self.stem]

    @staticmethod
    def _title(name, sequence):
        return Segment(name, sequence, inferred=True).hover_text() + '; INFERRED standard TruSeq'

    def rows(self):
        gutter = len(self.indexed) + 12
        tail = ' ' * (len(self.indexed) + 12)
        top = strand_row(self.insert, 'top', prefix=' ' * gutter + "5'- ", suffix=" -3'" + tail)
        bottom = strand_row(self.insert, 'bottom', prefix=' ' * gutter + "3'- ", suffix=" -5'" + tail)
        u = ('P5 universal arm', self.universal, self._title('P5 universal adapter strand', self.universal))
        i = ('Indexed P7 arm (6-base index)', self.indexed,
             self._title('dA + indexed adapter strand (NNNNNN index)', self.indexed))
        top.visual = (top.visual,
                      YAdapterVisual(top.visual.start, 'left', *u, *i, self.stem),
                      YAdapterVisual(top.visual.end, 'right', *i, *u, self.stem))
        return [Row(), Row(), top, bottom, Row(), Row()]


def truseq_ligated_fork(insert):
    return TruSeqLigatedFork(insert)


def truseq_y_adapter():
    """INFERRED standard TruSeq single-index Y-adapter before ligation."""
    universal = [Segment('P5 universal arm', TRUSEQ_UNIVERSAL[:-13], 'p5', inferred=True),
                 Segment('universal stem', TRUSEQ_UNIVERSAL[-13:-1], 'r1', inferred=True),
                 Segment('3′ dT overhang', 'T', 'r1', inferred=True)]
    indexed = [Segment('indexed stem', TRUSEQ_INDEXED_HEAD[:12], 'r2', inferred=True),
               Segment('indexed arm', TRUSEQ_INDEXED_HEAD[12:], 'r2', inferred=True),
               index_segment(),
               Segment('P7 arm complement', revcomp(P7), 'p7', inferred=True)]
    sc = Scene()
    sc.strand('universal', universal, label='INFERRED — TruSeq universal adapter strand')
    sc.anneal('indexed', indexed, to='universal', pair=('indexed stem', 'universal stem'),
              label='INFERRED — TruSeq indexed adapter strand', mod5='p',
              unpaired=('indexed arm', 'i7 sample index', 'P7 arm complement'))
    sc.ligation_end('universal', '3′ dT overhang', kind='cohesive', polarity='3-prime',
                    owner='adapter')
    return sc


def truseq_captured_duplex(insert):
    return Construct((
        Segment('P5 and Read 1 arm', P5 + TRUSEQ_READ1[4:], inferred=True),
        insert,
        Segment('Read 2 arm complement', revcomp(TRUSEQ_READ2), inferred=True),
        index_segment(),
        Segment('P7 arm complement', revcomp(P7), inferred=True),
    ), name='INFERRED — representative TruSeq/SeqCap duplex')


def cleanup(g,key,x,label,*,kind=K.MOLECULAR,state=None,condition=None):
 st=g.input(key+'_condition',condition or label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; carryover/recovery unquantified',kind,state=x.state if state is None else state);w=g.product(key+'_waste','Actual separated cleanup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Actual source physical cleanup; no flawless partition implied.');return y

def split(g,key,x,labels,title):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,title,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def qc(g, x):
    source = VOR + ' Online Methods, library construction (pdf.txt 1918–1940)'
    assays = (
        ('purity', 'NanoDrop 2000', 'Estimate library purity'),
        ('concentration', 'KAPA qPCR assay', 'Estimate library concentration'),
        ('fragment_size', 'Agilent 2100 Bioanalyzer DNA 1000 assay', 'Measure fragment length'),
    )
    retained = g.product('library_qc_0', 'Retained indexed library for capture pooling',
                         K.MOLECULAR, state=x.state)
    aliquots = [
        g.product(key + '_sample', f'Library material for {instrument}', K.QC, state=x.state)
        for key, instrument, _ in assays
    ]
    g.react('library_qc', 'Allocate library material to the reported quality assays',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, *aliquots),
            changes_molecule=False, source=source)
    for (key, instrument, label), aliquot in zip(assays, aliquots, strict=True):
        assay = g.input(key + '_instrument', instrument, K.CONDITION, source=source)
        result = g.product(key + '_assessment', label, K.QC)
        g.react('assess_' + key, label, S.GENERIC,
                ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (result,),
                changes_molecule=False, source=source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material outside capture pooling.'))
    return retained

def pcr(g,key,x,label,pair_labels,*,condition,postcapture=False,library_state=None):
    primers = tuple(g.input(
        key + '_p' + str(i), primer, K.OLIGO, inferred=True,
        state=Construct([Segment('Reference backbone primer', PCR_STOCKS[i], inferred=True)]),
        source=ROCHE if postcapture else STANDARD_BACKBONE,
    ) for i, primer in enumerate(pair_labels))
    if postcapture:
        source = VOR + ' Online Methods, hybrid selection and post-capture PCR (pdf.txt 1949–1962)'
        stock = g.input(key+'_mix', 'Source KAPA HiFi HotStart ReadyMix', K.MOLECULAR, source=source)
        enzyme = g.product(key+'_catalyst', 'KAPA HiFi HotStart polymerase in the same stock', K.CATALYST)
        nts = g.product(key+'_nucleotides', 'Nucleotide contribution of the same stock', K.MOLECULAR)
        buffer = g.product(key+'_buffer', 'Buffer contribution of the same stock', K.CONDITION)
        g.react(key+'_mix_inventory', 'Identify the components of one ReadyMix contribution',
                S.GENERIC, ((stock,R.TEMPLATE),), (enzyme,nts,buffer), changes_molecule=False,
                source=source)
        reagents = ((enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION))
        g.declare_reviewed_scope((key+'_mix',key+'_mix_inventory'), source)
        g.declare_reviewed_scope(tuple(oligo.id for oligo in primers), ROCHE)
        geometry = PCRGeometry.exact(
            x.state,
            PCRPrimer('Reference TS-PCR oligo 1', PCR_STOCKS[0], inferred=True),
            PCRPrimer('Reference TS-PCR oligo 2', PCR_STOCKS[1], inferred=True),
            statement=COORDINATE_LIMIT,
        )
    else:
        enzyme = g.input(key+'_catalyst','KAPA HiFi library amplification catalyst',K.CATALYST)
        reagents = ((enzyme,R.CATALYST),)
        geometry = PCRGeometry.unavailable(
            x.state, reason='The study names Illumina backbone oligos; the standard P5/P7 pair is '
                            'inferred. On the forked ligation product the P7 primer can contact each '
                            'indexed arm, while the P5 site exists only after the first copy. The '
                            'first-cycle contacts are therefore not drawn as one duplex footprint.')
    product = g.product(key+'_product','New PCR DNA plus original DNA, free primers, and reagents',
                        K.MOLECULAR,state=x.state if library_state is None else library_state,
                        inferred=True)
    program = g.input(key+'_program', condition, K.CONDITION,
                      source=(VOR + ' Online Methods (pdf.txt 1955–1958)' if postcapture
                              else VOR + ' Online Methods (pdf.txt 1934–1935)'))
    reagents = (*reagents, (program, R.CONDITION))
    g.react(key,label,S.PCR,((x,R.TEMPLATE),*((primer,R.STRUCTURAL) for primer in primers),*reagents),
            (product,),geometry=geometry)
    g.declare_reviewed_scope((program.id,), program.source)
    if postcapture:
        g.declare_reviewed_scope((key,), source)
    return product


PUBLISHED = 'https://doi.org/10.1038/nm.3519'
VOR = 'Newman et al., Nat. Med. 20:548–554 (2014), version of record'
SOURCE = ('Newman et al., Nature Medicine 20:548–554 (2014), DOI 10.1038/nm.3519, version of record: '
          'Online Methods, cell-free DNA purification, library construction and hybrid selection '
          '(nm.3519.pdf.txt 1911–1962); published Supplementary Methods A3/A4, pp. 12–13. '
          'PMC4016134 author-manuscript Methods 128–146 consistent.')
def graph_for_replicates(replicates):
 if type(replicates)is not int or not 4<=replicates<=6:raise ValueError('Source4–6parallelpostcapturePCRreactions only')
 g=ProtocolGraph('CAPP-Seq — original source-qualified low-input plasmaDNA preparation',authority=SOURCE,representation='published_instance')
 extraction_source = VOR + ' Online Methods, cell-free DNA purification (pdf.txt 1911–1917)'
 plasma = g.input('plasma_dna', 'Extracted human plasma DNA', K.MOLECULAR,
                  state=scene('endogenous plasma DNA'), primary=True, source=extraction_source)
 x = g.product('plasma_library_input', 'Retained plasma DNA for library preparation (source input 7–32 ng)',
               K.MOLECULAR, state=plasma.state, source=extraction_source)
 aliquot = g.product('plasma_quant_aliquot', 'Analytical aliquot for plasma DNA qPCR',
                     K.QC, state=plasma.state)
 g.react('allocate_plasma_dna', 'Reserve plasma DNA for quantification',
         S.SPLIT, ((plasma, R.TEMPLATE),), (x, aliquot),
         changes_molecule=False, source=extraction_source)
 assay = g.input('plasma_qpcr_assay', 'SYBR Green qPCR with human genomic DNA standard curve',
                 K.CONDITION, source=extraction_source)
 measured = g.product('plasma_quant_result', 'Analytical qPCR material', K.QC)
 g.react('quantify_plasma_dna', 'Measure plasma DNA concentration',
         S.GENERIC, ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (measured,),
         changes_molecule=False, source=extraction_source)
 g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Quantification material outside library preparation.'))
 g.declare_reviewed_scope(('plasma_dna', 'allocate_plasma_dna', 'plasma_qpcr_assay',
                           'quantify_plasma_dna'), extraction_source)
 source = "CAPP-Seq Methods and Supplementary Methods A3–A4; cited Fisher 2011 Figure 2"
 insert = Segment("Plasma DNA insert", "X" * 24, placeholder=True)
 blunt = Scene.duplex([insert], label="Representative blunt plasma DNA")
 tailed = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), None, "A"),
                          label="Representative plasma DNA with opposite 3′ dA ends")
 for key, label, kind, state in (
     ("end_repair", "Blunt the plasma DNA ends", S.END_REPAIR, blunt),
     ("a_tail", "Add opposite 3′ dA ends", S.TAILING, tailed),
 ):
     mix = g.input(key + "_mix", "KAPA " + kind.value + " reagent class", K.CATALYST,
                   inferred=True, source=source)
     product = g.product(key + "_product", label, K.MOLECULAR, state=state,
                         inferred=True, source=source)
     g.react(key, "INFERRED — " + label, kind,
             ((x, R.TEMPLATE), (mix, R.CATALYST)), (product,), source=source)
     x = cleanup(g, key + "_cleanup", product,
                 "INFERRED — clean up with the retained SPRI beads")
 geometry = AdapterLigationGeometry.known(
     "cohesive", truseq_y_adapter(), x.state,
     statement="INFERRED dA/dT contact between the dA-tailed plasma DNA and the standard "
               "TruSeq single-index Y-adapter named by the Methods. The 5′ phosphate of the "
               "indexed strand seals to the insert 3′ dA.")
 ad = g.input("truseq_adapters", "Indexed Illumina TruSeq adapters (inferred standard single-index Y-adapter)",
              K.ADAPTER, state=geometry.scenes[0])
 ligase = g.input("ligase", "KAPA Library Preparation Kit DNA ligase", K.CATALYST)
 ligation_condition = g.input("ligation_condition", "16 h at 16 °C, 100-fold molar adapter excess",
                              K.CONDITION, source=source)
 y = g.product("ligated", "Ligated DNA, unligated DNA and reaction companions",
               K.MOLECULAR, state=truseq_ligated_fork(insert), inferred=True)
 g.react("ligation", "INFERRED — ligate the TruSeq Y-adapter to both dA ends",
         S.LIGATION, ((x, R.TEMPLATE), (ad, R.STRUCTURAL), (ligase, R.CATALYST),
                      (ligation_condition, R.CONDITION)),
         (y,), geometry=geometry, source=source)
 x=cleanup(g,'peg_selection',y,'Enrich adapter-ligated fragments by PEG/bead size selection',
           condition='Single-step 40 µL (0.8×) PEG buffer')
 x=pcr(g,'pre_capture_pcr',x,'Amplify the ligated plasma DNA before capture',
       ('Inferred Illumina P5 backbone primer','Inferred Illumina P7 backbone primer'),
       condition='500 nM backbone primers; 4–9 cycles depending on input DNA mass',
       library_state=truseq_captured_duplex(insert))
 x=qc(g,x)
 others=g.input('other_indexed','Other indexed libraries in the same capture (9–12 in total; members unassigned)',K.LIBRARY,primary=True);pool=g.product('capture_pool','Pool of indexed libraries for one capture',K.MOLECULAR,state=x.state);g.react('pool_capture','Pool this library with the other indexed libraries',S.POOL,((x,R.TEMPLATE),(others,R.TEMPLATE)),(pool,))
 capture_source = VOR + ' Online Methods, hybrid selection (pdf.txt 1949–1962)'
 probes = g.input('selector_probes', 'Biotinylated SeqCap EZ Choice DNA selector pool',
                  K.OLIGO, source=capture_source)
 capture_view = Scene.duplex(list(x.state), label='INFERRED — retained TruSeq/SeqCap duplex')
 capture_view.strand('selection companions', [
     Segment('capture mixture', '[selector-bound and free DNA classes]',
             placeholder=True),
 ], label='Probe identities and occupied sites unassigned')
 selected = g.product('hybrid_selection_product',
                      'Probe-associated target fragments, free probes and uncaptured DNA',
                      K.MOLECULAR, state=capture_view)
 g.react('hybrid_selection', 'Hybridize the pooled indexed libraries to the custom selector',
         S.HYBRIDIZATION, ((pool, R.TEMPLATE), (probes, R.STRUCTURAL)),
         (selected,), source=capture_source)
 g.declare_reviewed_scope((probes.id, 'hybrid_selection', selected.id), capture_source)
 x=cleanup(g,'capture_recovery',selected,
           'Keep the probe-bound library fragments and remove unbound DNA',
           condition='SeqCap EZ Choice workup per manufacturer with study modifications; exact washes unassembled',
           state=pool.state)
 branches=split(g,'post_capture_split',x,tuple('Captured library for parallel PCR '+str(i+1)+'; fraction unassigned' for i in range(replicates)),'Divide the captured library among parallel PCRs')
 ys=[pcr(g,'post_capture_'+str(i),t,'Amplify the recovered capture library',
         ('Inferred Roche/TruSeq forward backbone primer','Inferred Roche/TruSeq reverse backbone primer'),
         condition='1× KAPA HiFi HotStart ReadyMix, 2 µM backbone primers, 12–14 cycles, 50 µL',
         postcapture=True) for i,t in enumerate(branches)]
 pooled=g.product('post_capture_pool','Pooled parallel PCR products',K.MOLECULAR,state=ys[0].state);g.react('pool_post_capture','Pool the parallel PCR products',S.POOL,tuple((y,R.TEMPLATE) for y in ys),(pooled,));library=cleanup(g,'qiaquick',pooled,'Purify the pooled multiplexed library',kind=K.LIBRARY,condition='QIAquick PCR Purification Kit')
 run_source = 'Newman et al. 2014, published Online Methods, Hybrid selection and next-generation sequencing'
 instrument = g.input('hiseq2000', 'Illumina HiSeq 2000', K.CONDITION, source=run_source)
 submitted = g.product('submitted_library', 'Multiplexed library at paired-end acquisition',
                       K.LIBRARY, state=library.state)
 g.react('submit_library', 'Submit the purified multiplexed library to the HiSeq 2000',
         S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
         changes_molecule=False, source=run_source)
 g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), run_source)
 g.sequence(submitted, SequencingPlan(
     library=submitted.state, primers=(TRUSEQ['R1'], TRUSEQ['R2']),
     acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 100, 'Read 2': 100},
     read_uses={'Read 1': 'include', 'Read 2': 'include'},
     deposited_reads=(DepositedReadLayout('SRR1197524', (('Read 1', 101), ('Read 2', 101)),
                                          'https://www.ncbi.nlm.nih.gov/sra/SRR1197524'),),
     limitation='Paired 100-base HiSeq 2000 reads are reported; the C1 plasma deposit has 101-base '
                'reads. The TruSeq read-primer sites are inferred from the standard adapter and agree '
                'with adapter read-through in the matched plasma run. The sources do not report how '
                'the i7 index was acquired, and the deposit carries no index read.'))
 g.declare_reviewed_scope(('end_repair_mix', 'end_repair', 'ligation_condition', 'end_repair_cleanup_condition',
                           'end_repair_cleanup', 'a_tail_mix', 'a_tail',
                           'a_tail_cleanup_condition', 'a_tail_cleanup', 'truseq_adapters',
                           'ligase', 'ligation', 'peg_selection_condition', 'peg_selection'), source)
 g.declare_reviewed_scope(('pre_capture_pcr', 'pre_capture_pcr_p0', 'pre_capture_pcr_p1',
                           'pre_capture_pcr_catalyst', 'library_qc', 'purity_instrument',
                           'concentration_instrument', 'fragment_size_instrument', 'assess_purity',
                           'assess_concentration', 'assess_fragment_size'), SOURCE)
 g.declare_reviewed_scope(('other_indexed', 'pool_capture', 'capture_recovery_condition',
                           'capture_recovery', 'post_capture_split', 'pool_post_capture',
                           'qiaquick_condition', 'qiaquick'), capture_source)
 g.add_source_item(SourceItem('pending', 'Native historical kit and occupied library contacts',
                              'Published Online Methods name the adapter and amplification families. '
                              'Exact historical kit revisions, backbone orders, native precapture '
                              'contacts, index acquisition and the matched plasma run remain open.'))
 g.cover_source_item(SourceCoverage('pending', 'excluded', reason=(
     'Reviewed 2026-12-20: version-of-record Online Methods (nm.3519.pdf, library construction and hybrid selection), published SI A3/A4 and the SRP040228 record the Online Methods cite; the PMC4016134 author-manuscript Methods 136–146 agree in substance. '
     'The sources name only indexed Illumina TruSeq adapters, Illumina backbone oligonucleotides, '
     'KAPA and SeqCap EZ kits. Under the 2026-12-20 standard-chemistry rule the TruSeq Y-adapter, '
     'P5/P7 backbone primers and TruSeq read sites are drawn inferred without an exact historical '
     'revision. A bounded read check of the matched plasma run SRR1197524 supports the single-index '
     'TruSeq read-through structure (' + READ_CHECK + '). The first-cycle precapture contacts on the '
     'forked product, the per-library index and the index-read program remain unassigned study '
     'values and are shown as explicit limits on the page.')))
 return g


def protocol_graph():return graph_for_replicates(4)

PAGE_FILE = 'capp-seq.html'


def render_page():
    from protocol_views import SequencingReadout, SourceRead, assemble_page
    graph = protocol_graph()
    terminal = 'submitted_library'
    route = workflow_from_protocol_graph(graph, terminal, stop_steps={'a_tail_cleanup'})
    end_prep = workflow_from_protocol_graph(graph, 'a_tail_cleanup_kept',
                                            stop_steps={'allocate_plasma_dna'})
    return assemble_page(graph, [
        head('CAPP-Seq — targeted sequencing of circulating tumour DNA'),
        '<main class="wrap" data-protocol-complete="true"><h1>CAPP-Seq</h1>',
        '<p>CAPP-Seq converts a few nanograms of plasma DNA into an indexed Illumina library '
        'without further fragmentation. Nine to twelve indexed libraries are captured together '
        'with a custom selector, amplified after capture and read in pairs. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/nm.3519">Newman et al., Nature Medicine (2014)</a> '
        '· <a href="01_chem.html">Research notes and source evidence</a></p>',
        info('The adapters, backbone primers and read sites are the standard Illumina TruSeq '
             'parts that the Methods name, drawn as inferred. Adapter read-through in the matched '
             'C1 plasma run (SRR1197524) agrees with the single-index TruSeq structure. The '
             'per-library index, the first-cycle contacts on the forked ligation product and '
             'the index-read program remain open.'),
        '<h2>From plasma DNA to the captured, pooled library</h2>',
        '<p>The extracted plasma DNA is blunted and given a 3′ dA on each strand with the '
        'beads retained between steps. The route starts at that dA-tailed DNA meeting the '
        'TruSeq Y-adapter.</p>',
        workflow_panel(route),
        '<details><summary>Plasma DNA end repair and dA tailing</summary>',
        workflow_panel(end_prep, caption='INFERRED end states; plasma DNA bases are unknown'),
        '</details>',
        '<details><summary>Analytical aliquots, quality assays and pooled companion libraries</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'plasma_quant_result'),
                       caption='Plasma DNA quantification aliquot'),
        *(workflow_panel(workflow_from_protocol_graph(graph, key + '_assessment',
                                                      stop_steps={'library_qc'}),
                         caption='Separate library quality assay')
          for key in ('purity', 'concentration', 'fragment_size')),
        '</details>',
        '<details><summary>Post-capture backbone primer contacts</summary>',
        info(COORDINATE_LIMIT),
        panel(graph.steps['post_capture_0'].geometry.rows(),
              caption='INFERRED — Roche TS-PCR / Illumina backbone primers on the retained duplex'),
        f'<p><a href="{PUBLISHED}">Newman et al. (2014), Online Methods</a></p>',
        '</details>',
        SequencingReadout(
            terminal,
            caption='INFERRED — captured TruSeq library with candidate Read 1 and Read 2 sites',
            reads=(SourceRead('Read 1', 100, 'Captured plasma DNA fragment from the P5 side', 'include'),
                   SourceRead('Read 2', 100, 'Captured plasma DNA fragment from the P7 side', 'include'))),
        '</main>',
    ])


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=graph_for_replicates(4);h=graph_for_replicates(6);c('Source4and6parallelPCRsretained',(len(g.steps['pool_post_capture'].inputs),len(h.steps['pool_post_capture'].inputs)),(4,6));c('PostPCRQIAquickconsumesphysicalpool',g.steps['qiaquick'].inputs[0].material,'post_capture_pool');c('Noadditionalplasmafragmentation','shear' not in g.steps,True);c('LigationselectionbeforePCR',g.steps['pre_capture_pcr'].inputs[0].material,'peg_selection_kept');c('Publication gate accounts for every source item',g.publication_problems(),[])
 c('All post-capture reference primer contacts use the retained aliquot', all(
     h.steps[f'post_capture_{i}'].geometry.template is h.materials[f'post_capture_split_{i}'].state
     for i in range(6)))
 try:graph_for_replicates(3);bad=False
 except ValueError:bad=True
 c('Unpublishedparallelcountrejected',bad,True)
 src=Source(sources_root()/'capp-seq__10.1038+nm.3519'/'nm.3519.pdf.txt','Version-of-record Online Methods, library construction')
 if have(c,src,label='SourceAM'):
  t=' '.join(src.path.read_text().split());c('Version of record: 16 h at 16 °C with 100-fold indexed TruSeq adapters','16 h at 16 °C using 100-fold molar excess of indexed Illumina TruSeq adapters' in t,True);c('Version of record: deposit SRP040228','accession number SRP040228' in t,True)
 c.report()
if __name__=='__main__':selftest()
