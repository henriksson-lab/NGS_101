"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature
from dumbbell import Dumbbell, OpenedDumbbell
from adapter_ligation import reported_adapter_end
import seqprimers as sp
from endprep import dA_tailed_scene, repair_and_dA_tail
import illumina as il

# P5 ends in ACAC, the first four bases of TruSeq Read 1; the universal primer shares them.
READ1_AFTER_P5 = il.NEBNEXT_UNIVERSAL_PRIMER[len(il.P5):]
assert il.P5 + READ1_AFTER_P5 == il.NEBNEXT_UNIVERSAL_PRIMER and il.TRUSEQ_READ1.endswith(READ1_AFTER_P5)

from protocol_graph import (DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, Terminal, Disposition, SequencingPlan,
                            SourceItem, SourceClaim, SourceDiscrepancy, SourceCoverage)
from pcr import PCRStrandContact, StrandPCRGeometry

DCM_CONTEXT = 'CCTGG'
NATIVE_RUNS = ('SRR13921556', 'SRR13921549')
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
OPENED = il.NEBNEXT_USER_OPENED
I7_FEATURE = feature('rims_i7', 'sample_index', 'unknown')
LEFT_FLANK = Segment('Unassigned genomic flank', 'XXXX', placeholder=True)
RIGHT_FLANK = Segment('Unassigned genomic flank beyond the motif', 'XXXX', placeholder=True)
STANDARD_BASIS = ('Standard NEBNext chemistry drawn under the 2026-12-20 rule: the paper names the '
                  'regular unmethylated loop-shaped adapter, the Ultra II E7645 kit and NEBNext '
                  'Multiplex Oligos for Illumina; adapter and primer bases follow the NEB E7335 '
                  'component orders (inferred).')


def hairpin_oligo():
    """NEBNext Adaptor for Illumina (E7337A), standard vendor order, inferred."""
    p = il.NEBNEXT_HAIRPIN_DU_POS
    n = HAIRPIN.stem_len
    end = len(HAIRPIN.sequence) - HAIRPIN.overhang_3_len
    seq = HAIRPIN.sequence
    return Construct([
        Segment('5′ stem', seq[:n], 'r2', inferred=True),
        Segment('Read 2-side loop', seq[n:p], 'r2', inferred=True),
        Segment('dU', seq[p:p + 1], 'w1', inferred=True),
        Segment('Read 1-side loop', seq[p + 1:end - n], 'r1', inferred=True),
        Segment('3′ stem', seq[end - n:end], 'r1', inferred=True),
        Segment('3′ dT', HAIRPIN.overhang_3, inferred=True),
    ], name='INFERRED — NEBNext loop adapter (E7337A)')


def universal_primer():
    return Construct([Segment('P5', il.P5, 'p5', inferred=True),
                      Segment('Read 1 arm', READ1_AFTER_P5, 'r1', inferred=True)],
                     name='INFERRED — NEBNext Universal PCR Primer; terminal *T')


def index_primer():
    return Construct([Segment('P7', il.P7, 'p7', inferred=True),
                      Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                              feature=I7_FEATURE),
                      Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2', inferred=True)],
                     name='INFERRED — NEBNext Index Primer; index member unassigned; terminal *T')


def opened_strand(motif):
    return (Segment('5′ opened adapter arm', OPENED.right_arm, 'r1', inferred=True),
            LEFT_FLANK, Segment('Selected Dcm context', motif, inferred=motif != DCM_CONTEXT),
            RIGHT_FLANK, Segment('insert dA', 'A', inferred=True),
            Segment('3′ opened adapter arm', OPENED.left_arm, 'r2', inferred=True))


def selected_pcr_template():
    """Illustrated outcomes at the Dcm context after limited deamination."""
    sc = Scene()
    for key, motif, label in (
        ('unchanged', DCM_CONTEXT, 'Original strand with an unchanged Dcm site'),
        ('methylcytosine deaminated', 'CTTGG', 'Original strand with T formed from the methylated second C'),
        ('cytosine deaminated', 'UCTGG', 'Original strand with uracil formed from an unmodified C'),
    ):
        sc.strand(key, opened_strand(motif), label=label)
    return sc


def final_library(motif='CTTGG'):
    lib = Construct([
        Segment('P5', il.P5, 'p5', inferred=True),
        Segment('Read 1 arm', READ1_AFTER_P5, 'r1', inferred=True),
        LEFT_FLANK, Segment('Selected Dcm context', motif, inferred=True), RIGHT_FLANK,
        Segment('insert dA', 'A', inferred=True),
        Segment('Index 1 / Read 2 arm', il.INDEX1_PRIMER, 'r2', inferred=True),
        Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
        Segment('P7 arm complement', il.P7_RC, 'p7', inferred=True),
    ], name='INFERRED — NEBNext single-indexed RIMS-seq library (T-bearing copy)')
    problems = sp.verify(lib, sequencing_primers(), tuple(p.role for p in sequencing_primers()))
    if problems:
        raise ValueError('invalid RIMS-seq library: ' + '; '.join(problems))
    return lib


def sequencing_primers():
    return (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.DEPROTEINIZATION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,*,state=None,condition=None):
 st=g.input(key+'_condition',condition or label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def assay(g, key, template, label):
    kept = g.product(key + '_0', 'Retained preparation after assay allocation', K.MOLECULAR,
                     state=template.state)
    aliquot = g.product(key + '_aliquot', label, K.MOLECULAR, state=template.state)
    assay_source = 'Published RIMS-seq library preparation, PMC8565308 Methods line 120'
    g.react(key, 'Allocate a separate TapeStation assay aliquot', S.SPLIT,
            ((template, R.TEMPLATE),), (kept, aliquot), source=assay_source,
            changes_molecule=False)
    screen = g.input(key + '_assay', 'Agilent TapeStation High Sensitivity DNA1000',
                     K.CONDITION, source=assay_source)
    result = g.product(key + '_1', 'Amplified library size profile', K.QC)
    used = g.product(key + '_assayed', 'TapeStation analytical material',
                     K.QC, state=aliquot.state)
    g.react(key + '_measure', 'Observe the library size distribution on TapeStation',
            S.GENERIC, ((aliquot, R.ANALYTE), (screen, R.CONDITION)), (used, result),
            source=assay_source, changes_molecule=False)
    g.mark_terminal(Terminal(used.id, Disposition.QC, 'Analytical material outside the retained library.'))
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical size profile.'))
    g.declare_reviewed_scope((key, screen.id, key + '_measure'), assay_source)
    return kept

def pcr(g, key, x, label):
    source = 'Published PMC8565308 RIMS-seq library preparation; NEB E7645 v6.1 PCR Enrichment; NEB E7335 component orders'
    universal = g.input(key + '_p0', 'INFERRED — NEBNext Universal PCR Primer for Illumina', K.OLIGO,
                        state=universal_primer(), inferred=True, source=source)
    indexed = g.input(key + '_p1', 'INFERRED — NEBNext Index Primer for Illumina; index member unassigned',
                      K.OLIGO, state=index_primer(), inferred=True, source=source)
    e = g.input(key + '_enzyme', 'Ultra II Q5 Master Mix in the E7645 version 6.1 PCR reference; exact study lot unassigned',
                K.CATALYST, inferred=True, source='NEB E7645 version 6.1_5/20, PCR Enrichment of Adaptor-ligated DNA')
    y = g.product(key + '_product', 'Single-indexed library copies of T-bearing and unchanged templates; '
                  'uracil-bearing originals, free primers and reagents remain until cleanup',
                  K.MOLECULAR, state=final_library(), inferred=True)
    contact = len(OPENED.left_arm) + 1
    geom = StrandPCRGeometry(
        x.state, (PCRStrandContact('methylcytosine deaminated', indexed.id, indexed.state, contact),),
        'INFERRED — the index primer 3′ tract pairs across the opened Read 2-side arm and the insert dA '
        'of the T-bearing original strand. The universal primer pairs with the copy of the opposite '
        'opened arm. Ultra II Q5 does not copy through uracil, so uracil-bearing originals are not '
        'exponentially amplified.', template_id=x.id)
    g.react(key, label, S.PCR, ((x, R.TEMPLATE), (universal, R.STRUCTURAL), (indexed, R.STRUCTURAL),
                                (e, R.CATALYST)), (y,), geometry=geom, source=source)
    return y

def finish(g,x,limitation):
 source = ('Published RIMS-seq Methods and NCBI SRA SAMN02604091, '
           'SRX10301008 and SRX10301015, native K-12 3-hour libraries')
 instrument = g.input('illumina_instrument', 'Illumina NovaSeq 6000',
                      K.CONDITION, source=source)
 lib = g.product('library', 'Post-cleanup library from the retained production stock',
                 K.LIBRARY, state=x.state)
 g.react('library_identity', 'Present the retained library for paired-end Illumina sequencing',
         S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
         changes_molecule=False, source=source)
 g.declare_reviewed_scope((instrument.id, 'library_identity', lib.id), source)
 g.sequence(lib, SequencingPlan(library=lib.state, primers=sequencing_primers(),
                                acquired_roles=('Read 1', 'Read 2'),
                                unassigned_roles=('Index 1 (i7)',),
                                read_lengths={'Read 1': 100, 'Read 2': 100},
                                read_uses={'Read 1': 'include', 'Read 2': 'include'},
                                deposited_reads=tuple(DepositedReadLayout(
                                    run, (('Read 1', 100), ('Read 2', 100)),
                                    f'https://www.ncbi.nlm.nih.gov/sra/{run}'
                                ) for run in NATIVE_RUNS),
                                limitation=limitation))
 g.add_source_item(SourceItem('pending',
                              'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
                              'Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
 g.cover_source_item(SourceCoverage('pending', 'modelled', 'library_pcr', reason=PENDING_REVIEW))
 return g


PENDING_REVIEW = (
    'Reviewed 2026-12-21: published PMC8565308 Methods (RIMS-seq library preparation, data '
    'analysis), Figure 2 Results and published SI text 1/Fig. S1. The paper names only standard '
    'NEBNext components: the Ultra II E7645 kit, the regular unmethylated loop-shaped adapter '
    'and NEBNext Multiplex Oligos for Illumina. Under the 2026-12-20 standard-chemistry rule the '
    'NEBNext hairpin adapter, USER opening, universal and index primers and TruSeq read sites are '
    'drawn inferred from the NEB E7335 component orders without an exact historical revision. The '
    'study-specific step (alkaline deamination between USER and PCR) is modelled from the paper. '
    'The index member and native cycle mask remain stated read limitations.')

SOURCE='Published RIMS-seq main PMC8565308 Methods114–120/Results188–212 and publishedSI Supplementarytext1/FigS1caption. Selected historical unmethylated-adapter RIMS route; bisulfite/methylated-adapter/Q5U comparison is separate. Exact kit revision and molecular/read geometry unassembled.'
def protocol_graph():
 g=ProtocolGraph('RIMS-seq — source limited alkaline treatment',authority=SOURCE,representation='published_instance')
 motif = [
     Segment('Representative Dcm context', DCM_CONTEXT,
             note='The published CCWGG motif permits A or T at W. This T example shows the second-C target.'),
 ]
 x=g.input('genomic_dna','Selected isolated E. coli K-12 MG1655 genomic DNA',K.MOLECULAR,
           state=Scene.duplex(motif, label='Representative K-12 Dcm motif; genomic flanks and coordinate unresolved'),
           primary=True)
 x=op(g,'sonication',x,'Shear the genomic DNA by sonication',S.FRAGMENTATION,'Covaris S2, 100 ng in 50 µl 1× TE, 200 bp insert setting',state=x.state)
 end_source = 'NEB E7645 manual v6.1_5/20, Figure 1 and NEBNext End Prep'
 end_enzyme = g.input('end_prep_enzyme', 'Ultra II End Prep Enzyme Mix', K.CATALYST,
                      inferred=True, source=end_source)
 end_buffer = g.input('end_prep_buffer', 'Ultra II End Prep Reaction Buffer', K.CONDITION,
                      inferred=True, source=end_source)
 fragment = Construct([LEFT_FLANK, *motif, RIGHT_FLANK])
 ends = dA_tailed_scene(repair_and_dA_tail(fragment, inferred=True),
                        label='INFERRED — end-repaired, dA-tailed duplex')
 prepared = g.product('historical_preligation_product', 'Prepared genomic DNA ends',
                      K.MOLECULAR, state=ends, inferred=True, source=end_source)
 g.react('historical_preligation', 'INFERRED — repair, phosphorylate and dA-tail the fragments',
         S.END_REPAIR, ((x, R.TEMPLATE), (end_enzyme, R.CATALYST), (end_buffer, R.CONDITION)),
         (prepared,), source=end_source)
 g.declare_reviewed_scope(('end_prep_enzyme', 'end_prep_buffer', 'historical_preligation'),
                          end_source)
 x = prepared
 ligation_source = 'Published PMC8565308 RIMS-seq library preparation; NEB E7645 v6.1_5/20 §2'
 adapter_state = hairpin_oligo()
 adapter=g.input('loop_adapter', 'INFERRED — regular unmethylated NEBNext loop adapter (E7337A)', K.ADAPTER,
                 state=adapter_state, inferred=True, source=ligation_source)
 enzyme=g.input('ligation_reagents', 'NEBNext Ultra II Ligation Master Mix', K.CATALYST,
                source=ligation_source)
 enhancer=g.input('ligation_enhancer', 'NEBNext Ligation Enhancer', K.CONDITION,
                  source=ligation_source)
 *insert, tail = x.state.strands['top'].segs
 donor = adapter_state.top()
 closed = Dumbbell(Construct(insert, name='Selected K-12 fragment'), donor, donor,
                   name='INFERRED — loop adapter sealed at both dA-tailed ends',
                   left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
                   insert_overhang=tail.top, adapter_overhang=donor[-1])
 y=g.product('adapter_ligation_product','Loop-adapter-sealed fragments with unligated fragments, free adapter and reaction companions',
             K.MOLECULAR, state=closed, inferred=True)
 g.react('adapter_ligation','Seal a loop adapter to each dA-tailed end',
         S.LIGATION, ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST),
                      (enhancer,R.CONDITION)), (y,), source=ligation_source,
         geometry=reported_adapter_end(
             'NEBNext loop adapter', kind='cohesive', polarity='3-prime',
             terminal_sequence=donor[-1], body_sequence=donor[:-1], substrate_scenes=(x.state,),
             inferred=True,
             statement='The paper names the regular unmethylated NEBNext loop adapter. Its 3′ dT pairs '
                       'with the insert dA (standard NEB E7335 order, inferred).'))
 opened = OpenedDumbbell(closed, OPENED, OPENED, name='INFERRED — USER-opened adapter arms on the K-12 fragment')
 x=op(g,'user',y,'USER removes the dU and opens both adapter loops',
      S.DIGESTION,'USER Enzyme added to the ligation mixture',state=opened)
 x=op(g,'limited_deamination',x,'Alkaline heat denatures the DNA and slowly deaminates cytosines',
      S.CHEMICAL_CONVERSION,'1 M NaOH pH 13 to 0.1 M final, 60 °C for 3 h',state=selected_pcr_template())
 x=op(g,'neutralization',x,'Acid neutralization stops the deamination',S.QUENCHING,
      'Cool on ice; 1 M acetic acid to 0.1 M final',state=x.state)
 x=cleanup(g,'zymo',x,'Recover the treated DNA on an oligo column',state=x.state,condition='Zymo Oligo Clean & Concentrator D4060; elute in 20 µl 0.1× TE')
 x=pcr(g,'library_pcr',x,'Amplify with the NEBNext universal and index primers')
 g.annotate(SourceDiscrepancy(
     'library_pcr', 'E7337A component assignment in the PCR method',
     (SourceClaim('RIMS-seq, Materials and Methods, RIMS-seq library preparation',
                  'The PCR paragraph names ER7645 and NEBNext multiplex oligos E7337A.'),
      SourceClaim('NEB E7335 revision 3.1, pp. 5 and 7–9',
                  'E7337A is the adaptor. The Universal PCR Primer E6861A and index primers are separate components.')),
     'The model uses E7337A as the loop adapter and draws the NEBNext universal and index '
     'primers from the same oligo family as standard vendor chemistry.',
     'The historical component table establishes the adaptor assignment.',
     'The actual study index member remains open.'))
 x=cleanup(g,'post_pcr',x,'Recover the amplified library on purification beads',state=x.state,condition='0.9× NEBNext Sample Purification Beads E7137AA; elute in 25 µl 0.1× TE')
 x=assay(g,'tapestation',x,'Separate source TapeStationHighSensitivityDNA1000 analytical allocation; amount unassigned')
 g.declare_reviewed_scope(
     ('genomic_dna', 'sonication_stock', 'sonication', 'loop_adapter', 'ligation_reagents',
      'ligation_enhancer', 'adapter_ligation', 'user_stock', 'user',
      'limited_deamination_stock', 'limited_deamination', 'neutralization_stock', 'neutralization',
      'zymo_condition', 'zymo', 'library_pcr_p0', 'library_pcr_p1', 'library_pcr_enzyme',
      'library_pcr', 'post_pcr_condition', 'post_pcr'),
     'Published PMC8565308 Methods, native RIMS-seq preparation. The E7645 version 6.1 '
     'reference supports the named functional classes. Native ordered oligos remain open.')
 return finish(g, x, 'Native K-12 runs SRR13921556 and SRR13921549 each deposit two '
               'fixed 100-base reads on NovaSeq 6000. The instrument cycle mask and index '
               'reads remain open. The foreground combines R1 C-to-T and R2 G-to-A calls. '
               'The background uses the opposite substitutions in each read. The comparison '
               'aggregates aligned sequence contexts across the selected K-12 library.')

PAGE_FILE = 'rims-seq.html'


READOUT = ('Read 1 begins in the genomic insert next to the Read 1 adapter arm; Read 2 reads the '
           'opposite insert end. C-to-T calls in Read 1 and G-to-A calls in Read 2 are the same '
           'change on the original strand and form the foreground; the opposite substitutions in '
           'each read form the background used to find methylated motifs.')


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    title = 'RIMS-seq — native K-12 methylation readout'
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        info('RIMS-seq inserts a limited heat-alkaline treatment between USER opening of the '
             'NEBNext loop adapter and PCR. Methylcytosine deaminates to T, which the Ultra II Q5 '
             'polymerase copies; unmodified cytosine deaminates to uracil, which blocks it. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — ' + STANDARD_BASIS + ' The selected sample is E. coli K-12 MG1655 with '
             'its endogenous Dcm CCTGG context; genomic flanks are placeholders.'),
        AnnotationSlot.INTRO,
        '<h2>From the K-12 fragment to the indexed library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('library', note=READOUT,
                          caption='INFERRED — NEBNext single-indexed library and read directions'),
        '<details><summary>Matched K-12 archive records</summary>',
        info(plan.limitation), deposited_read_layouts(plan), '</details>',
        '<p class="research-notes"><a href="01_rims-seq.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();order=list(g.steps)
 c('USER precedes alkaline genomic deamination',order.index('user')<order.index('limited_deamination'),True)
 c('Acid neutralization precedes physical column',order.index('neutralization')<order.index('zymo'),True)
 c('Genomic deamination is chemical conversion',g.steps['limited_deamination'].kind,S.CHEMICAL_CONVERSION)
 c('Deaminated methylcytosine and unmodified cytosine remain distinct physical branches',
   tuple(s.segs[2].top for s in g.materials['zymo_kept'].state.strands.values()),
   ('CCTGG','CTTGG','UCTGG'))
 c('The amplified library carries the T-bearing Dcm context',
   [x.top for x in g.materials['library'].state.segments if x.name=='Selected Dcm context'], ['CTTGG'])
 c('The library PCR contact is on the T-bearing original strand',
   g.steps['library_pcr'].geometry.contacts[0].strand, 'methylcytosine deaminated')
 c('QC is a separate analytical fraction','tapestation_1'in g.terminals,True)
 c('Graph passes the publication contract',g.publication_problems(),[])
 c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
 src=Source(sources_root()/'rims-seq__10.1093+nar+gkab705'/'nar_gkab705_PMC8565308.xml.txt','PublishedmainMethods114–120 andseparatebisulfite122–130')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());rims=t.split('RIMS-seqlibrarypreparation',1)[1].split('Bisulfite-seqlibrarypreparation',1)[0]
  c('Selected source adapter is unmethylated, not methylated comparator','regularunmethylatedloop-shapedadapter'in rims,True)
  c('SourceRIMS PCR not silently borrowed Q5U from comparator','Q5U'not in rims and 'E7337A'in rims,True)
  c('Source includes USER then added alkaline treatment',rims.index('AftertheUSERtreatment')<rims.index('heatalkalinedeamination'),True)
 c.report()
if __name__=='__main__':selftest()
