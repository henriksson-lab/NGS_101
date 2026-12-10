"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments
from endprep import dA_tailed_scene, repair_and_dA_tail
import illumina as il
from protocol_graph import (DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, Terminal, Disposition, SequencingPlan,
                            SourceItem, SourceClaim, SourceDiscrepancy)
from pcr import PCRGeometry

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

DCM_CONTEXT = 'CCTGG'
NATIVE_RUNS = ('SRR13921556', 'SRR13921549')


def adapter_regions(motif):
    return (
        Segment('Adapter arm at 5′ end; occupancy unresolved', 'X' * 8, placeholder=True),
        Segment('Selected Dcm motif interval', motif, inferred=True),
        Segment('Adapter arm at 3′ end; occupancy unresolved', 'X' * 8, placeholder=True),
    )


def adapter_duplex(label):
    sc = Scene()
    parts = adapter_regions(DCM_CONTEXT)
    sc.strand('selected tagged DNA', parts, label=label)
    genomic = parts[1]
    partner, = complement_segments((genomic,))
    sc.anneal('genomic complement', (partner,), to='selected tagged DNA',
              pair=(partner.name, genomic.name), label='Paired genomic interval')
    return sc


def selected_pcr_template():
    """Illustrated outcomes at the Dcm context after limited deamination."""
    sc = Scene()
    for key, motif, label in (
        ('unchanged', DCM_CONTEXT, 'Original strand with an unchanged Dcm site'),
        ('methylcytosine deaminated', 'CTTGG', 'Original strand with T formed from the methylated second C'),
        ('cytosine deaminated', 'UCTGG', 'Original strand with uracil formed from an unmodified C'),
    ):
        sc.strand(key, adapter_regions(motif), label=label)
    return sc


def e7337a_opened_contact():
    # 2016 E7335 v3.1 p. 5 prints E7337A with one internal dU.
    retained_arm, _ = il.NEBNEXT_HAIRPIN.split('U')
    acquired_end = Segment('Insert-derived dA and opened E7337A arm', 'A' + retained_arm,
                           inferred=True)
    primer = il.TRUSEQ_READ2
    footprint = Segment('Shared indexed-primer 3′ tract', primer[-len(acquired_end.top):],
                        inferred=True, note='The terminal dT is linked by a phosphorothioate bond.')
    view = Scene()
    view.strand('conditional original', (
        Segment('Treated genomic DNA', 'XXXX', placeholder=True),
        acquired_end,
    ))
    view.anneal('indexed primer regional view', (footprint,), to='conditional original',
                pair=(footprint.name, acquired_end.name))
    view.note('indexed primer regional view', 'Primer sequence outside the local footprint, '
              'including the sample index, is outside this view.')
    return view


def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.DEPROTEINIZATION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,*,state=None):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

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

def pcr(g,key,x,label,primers):
 ps=[g.input(key+'_p'+str(i),lab,K.OLIGO,state=state) for i,(lab,state) in enumerate(primers)];e=g.input(key+'_enzyme','Ultra II Q5 Master Mix in the E7645 version 6.1 PCR reference; exact study lot unassigned',K.CATALYST, inferred=True, source='NEB E7645 version 6.1_5/20, PCR Enrichment of Adaptor-ligated DNA')
 copies = Scene()
 for lineage in ('unchanged', 'methylcytosine deaminated'):
     retained_regions = x.state.strands[lineage].segs
     motif = retained_regions[1]
     partner, = complement_segments((motif,))
     copies.strand(lineage, retained_regions, label='Representative copied strand: ' + lineage)
     copies.anneal(lineage + ' complement', (partner,), to=lineage,
                   pair=(partner.name, motif.name), label='Paired genomic copy')
 copies.strand('other source material', (
     Segment('Unassigned remnants', '[original strands and PCR companions]', placeholder=True),
 ), label='Original and other reaction material')
 y=g.product(key+'_product','New DNA copies plus original DNA/free primers/reagents',K.MOLECULAR,state=copies)
 geom=PCRGeometry.unavailable(
     x.state, reason='The selected PCR input retains the opened adapter arms on treated genomic DNA. '
     'Exact historical primer pairing and the sample-specific index remain unresolved.',symmetric_species=len(ps)==1);g.react(key,label,S.PCR,((x,R.TEMPLATE),*((p,R.STRUCTURAL) for p in ps),(e,R.CATALYST)),(y,),geometry=geom);return y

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
 g.sequence(lib, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                read_uses={
                                    'Read 1': 'C-to-T variants contribute to the foreground. G-to-A variants supply the reverse-orientation background.',
                                    'Read 2': 'G-to-A variants contribute to the foreground. C-to-T variants supply the reverse-orientation background.',
                                },
                                deposited_reads=tuple(DepositedReadLayout(
                                    run, (('Read 1', 100), ('Read 2', 100)),
                                    f'https://www.ncbi.nlm.nih.gov/sra/{run}'
                                ) for run in NATIVE_RUNS),
                                limitation=limitation))
 g.add_source_item(SourceItem('pending',
                              'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
                              'Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
 return g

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
 x=op(g,'sonication',x,'Source CovarisS2 in50ul1xTE,nominal200bp insert setting; actual distribution not predicted',S.FRAGMENTATION,'Source mechanical fragmentation conditions',state=x.state)
 end_source = 'NEB E7645 manual v6.1_5/20, Figure 1 and NEBNext End Prep'
 end_enzyme = g.input('end_prep_enzyme', 'Ultra II End Prep Enzyme Mix', K.CATALYST,
                      inferred=True, source=end_source)
 end_buffer = g.input('end_prep_buffer', 'Ultra II End Prep Reaction Buffer', K.CONDITION,
                      inferred=True, source=end_source)
 fragment = Construct([Segment('Unassigned genomic flank', 'XXXX', placeholder=True),
                       *motif,
                       Segment('Unassigned genomic flank beyond the motif', 'XXXX', placeholder=True)])
 ends = dA_tailed_scene(repair_and_dA_tail(fragment, inferred=True),
                        label='INFERRED — end-repaired, dA-tailed duplex')
 prepared = g.product('historical_preligation_product', 'Prepared genomic DNA ends',
                      K.MOLECULAR, state=ends, inferred=True, source=end_source)
 g.react('historical_preligation', 'INFERRED kit reference — repair, phosphorylate and dA-tail DNA',
         S.END_REPAIR, ((x, R.TEMPLATE), (end_enzyme, R.CATALYST), (end_buffer, R.CONDITION)),
         (prepared,), source=end_source)
 g.declare_reviewed_scope(('end_prep_enzyme', 'end_prep_buffer', 'historical_preligation'),
                          end_source)
 x = prepared
 ligation_source = 'Published PMC8565308 RIMS-seq library preparation; NEB E7645 v6.1_5/20 §2'
 adapter=g.input('loop_adapter', 'Source unmethylated loop-shaped adapter', K.ADAPTER,
                 state=unknown('native loop adapter ends unassigned'), source=ligation_source)
 enzyme=g.input('ligation_reagents', 'Guide NEBNext Ultra II Ligation Master Mix', K.CATALYST,
                source=ligation_source)
 enhancer=g.input('ligation_enhancer', 'Guide NEBNext Ligation Enhancer', K.CONDITION,
                  source=ligation_source)
 loop_bearing = adapter_duplex('Selected Dcm interval after loop adapter ligation')
 loop_bearing.strand('Other ligation material', [
     Segment('Co-present material', '[unligated fragments and free adapter]', placeholder=True),
 ])
 y=g.product('adapter_ligation_product','Source ligated/unligated DNA, free unmethylated-loop adapter and all reaction companions',
             K.MOLECULAR, state=loop_bearing)
 from adapter_ligation import AdapterLigationGeometry
 g.react('adapter_ligation','Ligate the unmethylated loop adaptor in the end-prep mixture',
         S.LIGATION, ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST),
                      (enhancer,R.CONDITION)), (y,), source=ligation_source,
         geometry=AdapterLigationGeometry.unavailable(
             'The guide specifies same-mixture ligation. Study-specific oligo orders, ends and occupied '
             'junctions remain open.', x.state, adapter.state))
 opened = adapter_duplex('Selected Dcm interval after USER opening of the adapter')
 opened.strand('Other reaction material', [
     Segment('Possible processing companions', '[cleaved adapter material and unprocessed classes]', placeholder=True),
 ])
 x=op(g,'user',y,'Add USER directly to the ligation mixture before alkaline exposure',
      S.DIGESTION,'Source kit USER reagent',state=opened)
 x=op(g,'limited_deamination',x,'Selected source add1MNaOHpH13stock to0.1Mfinal,60C3h; limitedm5C→T/C→U and other original/damaged classes retained, no perfect conversion prediction',S.CHEMICAL_CONVERSION,'Source NaOH and heat; no invented enzyme-mediated conversion',state=selected_pcr_template())
 x=op(g,'neutralization',x,'Source immediately cool onice and add1Maceticacidstock to0.1Mfinal; other0.5/1MNaOH conditions are separate source tests',S.QUENCHING,'Source acetic acid and cooling; actual final pH not assumed from nominal equal molarity',state=x.state)
 x=cleanup(g,'zymo',x,'Source ZymoOligoCleanandConcentratorD4060;20ul0.1xTE eluate. No skip-cleanup shortcut imported from an untested discussion suggestion',state=x.state)
 x=pcr(g,'library_pcr',x,'Source historicalUltraII ER7645 protocol with E7337A multiplexoligos; sample-specificPCRcycles optimized, actual study primer orders and cycle count unassigned',(('Source multiplex PCR primer 1; exact historical oligo unassembled',None),('Source multiplex PCR primer 2; exact historical oligo and sample index unassembled',None)))
 g.annotate(SourceDiscrepancy(
     'library_pcr', 'E7337A component assignment in the PCR method',
     (SourceClaim('RIMS-seq, Materials and Methods, RIMS-seq library preparation',
                  'The PCR paragraph names ER7645 and NEBNext multiplex oligos E7337A.'),
      SourceClaim('NEB E7335 revision 3.1, pp. 5 and 7–9',
                  'E7337A is the adaptor. The Universal PCR Primer E6861A and index primers are separate components.')),
     'The study PCR primer inputs remain unresolved; the vendor contact is a conditional reference.',
     'The historical component table establishes the adaptor assignment.',
     'The actual study multiplex set, index member and full primer contacts remain open.'))
 g.annotate(DetailView(
     'library_pcr', 'INFERRED — regional indexed primer contact on an opened E7337A reference',
     'The 2016 NEB E7335 v3.1 manual pp. 5 and 8 prints the E7337A hairpin and the shared '
     'indexed-primer body. Given the expected opened adapter and attached dA, the shared '
     '3′ tract pairs across the local junction. The paper names E7337A under PCR, so this '
     'vendor contact remains conditional on the study adapter and primer assignments.',
     state=e7337a_opened_contact()))
 x=cleanup(g,'post_pcr',x,'Source0.9xNEBNextSamplePurificationBeadsE7137AA,elute25ul0.1xTE; no perfect removal of every original uracil-bearing molecule',state=x.state)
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


def render_page():
    import seqprimers as sp
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['library']
    title = 'RIMS-seq — native K-12 methylation readout'
    start = graph.materials['historical_preligation_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, label, note in (
        ('adapter_ligation_product', 'Attach the unmethylated loop adapters', 'The Dcm site stays in the insert.'),
        ('user_product', 'Open the loop adapters with USER', 'The genomic C state remains unchanged in this step.'),
        ('limited_deamination_product', 'Expose the genomic DNA to limited deamination',
         'Methylcytosine can become T. Unmodified C can become uracil.'),
        ('library_pcr_product', 'Amplify the compatible template classes',
         'The source accounts for surviving T-bearing templates separately from uracil-blocked copies.'),
    ):
        output = graph.materials[key]
        retained.react(label, output.state.rows(), name=output.label, note=note)
    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="01_rims-seq.html">Research notes</a></p>',
        info('Private preview of the selected nonpathogenic E. coli K-12 MG1655 library.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(tuple(
            sp.read_spec(read, '100 stored', plan.read_uses[read], 'include')
            for read in plan.acquired_roles
        ), 'The matched K-12 deposits each store fixed paired 100-base genomic reads.'),
        info('The two reads provide opposite orientations for comparing substitution '
             'contexts across the library. C-to-T in Read 1 and G-to-A in Read 2 '
             'represent the same kind of change in opposite orientations.'),
        '<h2>From the Dcm context to the amplified library</h2>',
        workflow_panel(retained),
        '<details><summary>Matched K-12 archive records</summary>',
        info(plan.limitation), deposited_read_layouts(plan), '</details>',
        '<details><summary>Full selected preparation and separate TapeStation assay</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Historical adapter component and primer reference</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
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
   tuple(s.segs[1].top for s in g.materials['zymo_kept'].state.strands.values()),
   ('CCTGG','CTTGG','UCTGG'))
 c('The retained genome copies record the unchanged and T-bearing contexts',
   tuple(g.materials['library'].state.strands[k].segs[1].top
         for k in ('unchanged', 'methylcytosine deaminated')), ('CCTGG','CTTGG'))
 c('QC is a separate analytical fraction','tapestation_1'in g.terminals,True)
 c('Sample-specific PCR and full library geometry remain incomplete',bool(g.publication_problems()),True)
 src=Source(sources_root()/'rims-seq__10.1093+nar+gkab705'/'nar_gkab705_PMC8565308.xml.txt','PublishedmainMethods114–120 andseparatebisulfite122–130')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());rims=t.split('RIMS-seqlibrarypreparation',1)[1].split('Bisulfite-seqlibrarypreparation',1)[0]
  c('Selected source adapter is unmethylated, not methylated comparator','regularunmethylatedloop-shapedadapter'in rims,True)
  c('SourceRIMS PCR not silently borrowed Q5U from comparator','Q5U'not in rims and 'E7337A'in rims,True)
  c('Source includes USER then added alkaline treatment',rims.index('AftertheUSERtreatment')<rims.index('heatalkalinedeamination'),True)
 c.report()
if __name__=='__main__':selftest()
