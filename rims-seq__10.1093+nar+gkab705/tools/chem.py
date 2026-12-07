"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment
from endprep import dA_tailed_scene, repair_and_dA_tail
import illumina as il
from protocol_graph import DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceClaim,SourceDiscrepancy
from pcr import PCRGeometry

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def selected_pcr_template():
    """One selected strand of the cleaned, adapter-opened DNA population."""
    sc = Scene()
    sc.strand('adapter-bearing original DNA', [
        Segment('opened 5′ adapter arm', '[opened 5′ adapter arm]', placeholder=True),
        Segment('treated genomic insert', '[treated genomic DNA]', placeholder=True),
        Segment('opened 3′ adapter arm', '[opened 3′ adapter arm]', placeholder=True),
    ])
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
 retained_regions = tuple(x.state.strands['adapter-bearing original DNA'].segs)
 copies = Scene.duplex(retained_regions,
                      label='Representative library copy of the previously adapter-bearing region',
                      unpaired=tuple(part.name + "'" for part in retained_regions if part.is_role_token()))
 copies.note('top', 'Physical primer additions remain open. No particular base-conversion or '
             'amplification outcome is assigned to this window.')
 y=g.product(key+'_product','New DNA copies plus original DNA/free primers/reagents',K.MOLECULAR,state=copies)
 geom=PCRGeometry.unavailable(
     x.state, reason='The selected PCR input retains the opened adapter arms on treated genomic DNA. '
     'Exact historical primer pairing and the sample-specific index remain unresolved.',symmetric_species=len(ps)==1);g.react(key,label,S.PCR,((x,R.TEMPLATE),*((p,R.STRUCTURAL) for p in ps),(e,R.CATALYST)),(y,),geometry=geom);return y

def finish(g,x,limitation):
 source = 'Published RIMS-seq library preparation, PMC8565308 Methods line 120'
 instrument = g.input('illumina_instrument', 'Illumina paired-end sequencing instrument',
                      K.CONDITION, source=source)
 lib = g.product('library', 'Post-cleanup library from the retained production stock',
                 K.LIBRARY, state=x.state)
 g.react('library_identity', 'Present the retained library for paired-end Illumina sequencing',
         S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
         changes_molecule=False, source=source)
 g.declare_reviewed_scope((instrument.id, 'library_identity'), source)
 g.sequence(lib, SequencingPlan(acquired_roles=('Read 1', 'Read 2'), limitation=limitation))
 g.add_source_item(SourceItem('pending',
                              'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
                              'Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
 return g

SOURCE='Published RIMS-seq main PMC8565308 Methods114–120/Results188–212 and publishedSI Supplementarytext1/FigS1caption. Selected historical unmethylated-adapter RIMS route; bisulfite/methylated-adapter/Q5U comparison is separate. Exact kit revision and molecular/read geometry unassembled.'
def protocol_graph():
 g=ProtocolGraph('RIMS-seq — source limited alkaline treatment',authority=SOURCE,representation='published_instance')
 motif = [
     Segment('Representative Dcm context', 'CCTGG',
             note='The published CCWGG motif permits A or T at W. This T example shows the second-C target.'),
 ]
 x=g.input('genomic_dna','Selected isolated E. coli K-12 MG1655 genomic DNA',K.MOLECULAR,
           state=Scene.duplex(motif, label='Representative K-12 Dcm motif; genomic flanks and coordinate unresolved'),
           primary=True)
 x=op(g,'sonication',x,'Source CovarisS2 in50ul1xTE,nominal200bp insert setting; actual distribution not predicted',S.FRAGMENTATION,'Source mechanical fragmentation conditions')
 end_source = 'NEB E7645 manual v6.1_5/20, Figure 1 and NEBNext End Prep'
 end_enzyme = g.input('end_prep_enzyme', 'Ultra II End Prep Enzyme Mix', K.CATALYST,
                      inferred=True, source=end_source)
 end_buffer = g.input('end_prep_buffer', 'Ultra II End Prep Reaction Buffer', K.CONDITION,
                      inferred=True, source=end_source)
 fragment = Construct([Segment('Genomic fragment', 'N' * 12,
                               placeholder=True, inferred=True)])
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
 loop_bearing = Scene()
 loop_bearing.strand('Selected adapter-bearing DNA', [
     Segment('Ligated DNA region', '[genomic DNA with loop adapter; sealed ends unassigned]', placeholder=True),
 ])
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
 opened = Scene()
 opened.strand('Selected opened adapter-bearing DNA', [
     Segment('USER-processed material', '[native insert and opened adapter regions; ends unassigned]', placeholder=True),
 ])
 opened.strand('Other reaction material', [
     Segment('Possible processing companions', '[cleaved adapter material and unprocessed classes]', placeholder=True),
 ])
 x=op(g,'user',y,'Add USER directly to the ligation mixture before alkaline exposure',
      S.DIGESTION,'Source kit USER reagent',state=opened)
 x=op(g,'limited_deamination',x,'Selected source add1MNaOHpH13stock to0.1Mfinal,60C3h; limitedm5C→T/C→U and other original/damaged classes retained, no perfect conversion prediction',S.CHEMICAL_CONVERSION,'Source NaOH and heat; no invented enzyme-mediated conversion')
 x=op(g,'neutralization',x,'Source immediately cool onice and add1Maceticacidstock to0.1Mfinal; other0.5/1MNaOH conditions are separate source tests',S.QUENCHING,'Source acetic acid and cooling; actual final pH not assumed from nominal equal molarity')
 x=cleanup(g,'zymo',x,'Source ZymoOligoCleanandConcentratorD4060;20ul0.1xTE eluate. No skip-cleanup shortcut imported from an untested discussion suggestion',state=selected_pcr_template())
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
 return finish(g,x,'Source Illumina paired-end sequencing, actual instrument/runlength/indexcycles and complete molecular primer geometry unassembled. SourceSI attributes R1C→T versus R2G→A imbalance to limitedm5C deamination and U-intolerant amplification; this readout explanation does not prove quantitative perfect U-gating, conversion, strand origin or physical destruction of all U-containing originals. Bisulfite control uses methylatedadapter/Q5U and separate lambdaDNAspike; not inherited here. OptionalXP12validation control and8oxoG-LCMS oligo test are separate experiments, not automatic sample components. Variant/motif filtering and assembly are computational.')

PAGE_FILE = 'rims-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations, sequencing_limitation

    graph = protocol_graph()
    title = 'RIMS-seq — private source preview'
    parts = ['<!doctype html><html lang="en">', head(title),
             '<main class="wrap">', f'<h1>{title}</h1>', info('Selected native laboratory K-12 preparation. The historical vendor primer comparison is conditional. The exact study primers and index remain open.')]
    for slot in (AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW):
        parts.append(render_annotations(graph, slot))
    for endpoint, plan in graph.sequencing.items():
        parts.append(workflow_panel(workflow_from_protocol_graph(graph, endpoint)))
        parts.append(sequencing_limitation(plan))
    for slot in (AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING):
        parts.append(render_annotations(graph, slot))
    parts.append('</main></html>')
    return '\n'.join(parts)


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();order=list(g.steps)
 c('USER precedes alkaline genomic deamination',order.index('user')<order.index('limited_deamination'),True)
 c('Acid neutralization precedes physical column',order.index('neutralization')<order.index('zymo'),True)
 c('Genomic deamination is chemical conversion',g.steps['limited_deamination'].kind,S.CHEMICAL_CONVERSION)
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
