"""Source-local incomplete chemistry graph; no public finished marker."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from seqprimers import TRUSEQ, diagram, read_spec, read_spec_table

ROCHE = 'Roche NimbleGen TruSeq/SeqCap EZ technical note supplement, pp. 3–4, 2011 oligo table'
PCR_STOCKS = ('AATGATACGGCGACCACCGAGA', 'CAAGCAGAAGACGGCATACGAG')
COORDINATE_LIMIT = ('The 2011 TruSeq/SeqCap reference supplies the shared completed arms and an '
                    'inward backbone primer pair. The sample index and exact study stock remain open.')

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


def truseq_captured_duplex(insert):
    return Construct((
        Segment('P5 and Read 1 arm', P5 + TRUSEQ_READ1[4:], inferred=True),
        insert,
        Segment('Read 2 arm complement', revcomp(TRUSEQ_READ2), inferred=True),
        Segment('Reference index interval', 'N' * 6, placeholder=True,
                note='Six bases in the Roche TruSeq reference. Study member unassigned.'),
        Segment('P7 arm complement', revcomp(P7), inferred=True),
    ), name='INFERRED — representative TruSeq/SeqCap duplex')


def cleanup(g,key,x,label,*,kind=K.MOLECULAR,state=None):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; carryover/recovery unquantified',kind,state=x.state if state is None else state);w=g.product(key+'_waste','Actual separated cleanup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Actual source physical cleanup; no flawless partition implied.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def qc(g, x):
    source = 'Newman et al. 2014, PMC4016134 line 138, library preparation'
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

def pcr(g,key,x,label,pair_labels,*,postcapture=False,library_state=None):
    primers = tuple(g.input(
        key + '_p' + str(i), primer, K.OLIGO, inferred=postcapture,
        state=Construct([Segment('Reference backbone primer', PCR_STOCKS[i], inferred=True)])
        if postcapture else None, source=ROCHE if postcapture else None,
    ) for i, primer in enumerate(pair_labels))
    if postcapture:
        source = 'Associated PMC4016134 Methods line 146, hybrid selection and post-capture PCR'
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
            x.state, reason='The study names Illumina backbone oligos. The first-copy contacts '
                            'on the historical ligated adapter strands remain unassigned.')
    product = g.product(key+'_product','New PCR DNA plus original DNA, free primers, and reagents',
                        K.MOLECULAR,state=x.state if library_state is None else library_state,
                        inferred=True)
    g.react(key,label,S.PCR,((x,R.TEMPLATE),*((primer,R.STRUCTURAL) for primer in primers),*reagents),
            (product,),geometry=geometry)
    if postcapture:
        g.declare_reviewed_scope((key,), source)
    return product


PUBLISHED = 'https://resource-jxq.jereh-network.com/11585/14122509523986_0.pdf#page=8'
SOURCE = ('Newman et al., Nature Medicine, DOI 10.1038/nm.3519, typeset online-first '
          'Online Methods: NGS library construction and hybrid selection; PMC4016134 '
          'accepted manuscript Methods 128–146; published Supplementary Methods A3/A4, pp. 12–13.')
def graph_for_replicates(replicates):
 if type(replicates)is not int or not 4<=replicates<=6:raise ValueError('Source4–6parallelpostcapturePCRreactions only')
 g=ProtocolGraph('CAPP-Seq — original source-qualified low-input plasmaDNA preparation',authority=SOURCE,representation='published_instance')
 extraction_source = 'Associated PMC4016134 author manuscript, Plasma DNA extraction, line 132'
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
 geometry = reported_adapter_end(
     "TruSeq reference", kind="cohesive", terminal_sequence="T", polarity="3-prime",
     inferred=True, substrate_scenes=(x.state,),
     statement="Conditional dA/dT end class based on the with-bead preparation and the "
               "TruSeq adapter reference. Exact study adapter orders and seals remain open.")
 ad = g.input("truseq_adapters", "Source indexed Illumina TruSeq adapters, 100-fold molar excess",
              K.ADAPTER, state=geometry.scenes[0])
 ligase = g.input("ligase", "Source ligase reaction formulation unreviewed", K.CATALYST)
 y = g.product("ligated", "Ligated DNA, unligated DNA and reaction companions",
               K.MOLECULAR, state=indexed_fragment("Representative adapter-flanked DNA",
                                      insert=x.state.strands['top'].segs[0]))
 g.react("ligation", "INFERRED — complementary ends for the reported TruSeq ligation (16 h at 16 °C)",
         S.LIGATION, ((x, R.TEMPLATE), (ad, R.STRUCTURAL), (ligase, R.CATALYST)),
         (y,), geometry=geometry, source=source)
 x=cleanup(g,'peg_selection',y,'Source single-step40ulPEGbuffer0.8Xsize selection')
 x=pcr(g,'pre_capture_pcr',x,'Amplify the ligated plasma DNA before capture',
       ('Illumina forward backbone primer','Illumina reverse backbone primer'),
       library_state=truseq_captured_duplex(insert))
 x=qc(g,x)
 others=g.input('other_indexed','Independent source indexedlibraries; selectedpooltotal9–12unassigned',K.LIBRARY,primary=True);pool=g.product('capture_pool','Source9–12indexedlibrarypool; exactmembers/amountsunassigned',K.MOLECULAR,state=x.state);g.react('pool_capture','Source9–12indexedlibraries co-captured',S.POOL,((x,R.TEMPLATE),(others,R.TEMPLATE)),(pool,))
 capture_source = 'CAPP-Seq associated manuscript PMC4016134, hybrid selection Methods line 146'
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
           'Source hybrid-selection physical retained/unbound separation; exact workup unassembled',
           state=pool.state)
 branches=split(g,'post_capture_split',x,tuple('Source parallel50ulPCR'+str(i+1)+' input; exactfractionunassigned' for i in range(replicates)))
 ys=[pcr(g,'post_capture_'+str(i),t,'Amplify the recovered capture library',
         ('Inferred Roche/TruSeq forward backbone primer','Inferred Roche/TruSeq reverse backbone primer'),
         postcapture=True) for i,t in enumerate(branches)]
 pooled=g.product('post_capture_pool','Pooled source parallelPCRproducts',K.MOLECULAR,state=ys[0].state);g.react('pool_post_capture','Source4–6PCRreactions physically pooled',S.POOL,tuple((y,R.TEMPLATE) for y in ys),(pooled,));library=cleanup(g,'qiaquick',pooled,'QIAquick PCR purification of multiplexed products',kind=K.LIBRARY)
 run_source = 'Newman et al. 2014, published Online Methods, Hybrid selection and next-generation sequencing'
 instrument = g.input('hiseq2000', 'Illumina HiSeq 2000', K.CONDITION, source=run_source)
 submitted = g.product('submitted_library', 'Multiplexed library at paired-end acquisition',
                       K.LIBRARY, state=library.state)
 g.react('submit_library', 'Submit the purified multiplexed library to the HiSeq 2000',
         S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
         changes_molecule=False, source=run_source)
 g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), run_source)
 g.sequence(submitted, SequencingPlan(
     acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 100, 'Read 2': 100},
     limitation='Original CAPP-seq paired-end HiSeq 2000 acquisition. '
                'Physical index reads and study stock remain unresolved.'))
 g.declare_reviewed_scope(('end_repair_mix', 'end_repair', 'end_repair_cleanup_condition',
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
 return g


def protocol_graph():return graph_for_replicates(4)

PAGE_FILE = 'capp-seq.html'


def render_page():
    graph = protocol_graph()
    terminal = 'submitted_library'
    return '\n'.join((
        head('CAPP-Seq'), '<main class="wrap"><h1>CAPP-Seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(read_spec(role, 100, 'Map the captured genomic fragment', 'include')
                              for role in ('Read 1', 'Read 2')),
                        'Published paired-end HiSeq 2000 acquisition. The reads enter the captured '
                        'genomic fragment from opposite ends. The pooled run used indexed libraries. '
                        'The native index cycle mask and exact matching plasma run remain open.'),
        panel(Scene.duplex(list(graph.materials[terminal].state)).rows(),
              caption='INFERRED — completed arms from the period TruSeq/SeqCap reference.'),
        '<h2>Capture and recover the indexed DNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'qiaquick_kept',
                                                     stop_steps={'library_qc'})),
        '<details><summary>Candidate read-primer sites and source comparison</summary>',
        info(graph.sequencing[terminal].limitation),
        f'<p><a href="{PUBLISHED}">Published Online Methods</a></p>',
        diagram(graph.materials[terminal].state, (TRUSEQ['R1'], TRUSEQ['R2']),
                caption='INFERRED — candidate TruSeq read starts'),
        '</details>',
        '<details><summary>Full plasma-DNA preparation and pooled library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)), '</details>',
        '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=graph_for_replicates(4);h=graph_for_replicates(6);c('Source4and6parallelPCRsretained',(len(g.steps['pool_post_capture'].inputs),len(h.steps['pool_post_capture'].inputs)),(4,6));c('PostPCRQIAquickconsumesphysicalpool',g.steps['qiaquick'].inputs[0].material,'post_capture_pool');c('Noadditionalplasmafragmentation','shear' not in g.steps,True);c('LigationselectionbeforePCR',g.steps['pre_capture_pcr'].inputs[0].material,'peg_selection_kept');c('Noacceptedfullgeometry',bool(g.publication_problems()),True)
 c('All post-capture reference primer contacts use the retained aliquot', all(
     h.steps[f'post_capture_{i}'].geometry.template is h.materials[f'post_capture_split_{i}'].state
     for i in range(6)))
 try:graph_for_replicates(3);bad=False
 except ValueError:bad=True
 c('Unpublishedparallelcountrejected',bad,True)
 src=Source(sources_root()/'capp-seq__10.1038+nm.3519'/'nm.3519_PMC4016134.xml.txt','SourceAMMethodsNGSlibraryconstruction')
 if have(c,src,label='SourceAM'):
  t=src.path.read_text();c('Source16h16Cplus100foldadaptersverified','16 h at 16 °C using 100-fold molar excess' in t,True)
 c.report()
if __name__=='__main__':selftest()
