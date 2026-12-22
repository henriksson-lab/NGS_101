"""TAm-Seq plasma DNA: source-qualified chemistry graph and schematic page."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage,SourceDiscrepancy,SourceClaim,AnnotationSlot
from pcr import PCRGeometry,PCRPrimer
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry

def scene(label):
 s=Scene();s.strand('material',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; exact chemical inventory/geometry unassembled'):
 role=R.CATALYST if kind==S.DIGESTION else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; retained native/copied DNA, companion species and reaction remnants unassembled',K.MOLECULAR,state=x.state)
 kw={'changes_molecule':False} if kind is S.GENERIC else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,condition=None):
 st=g.input(key+'_condition',condition or label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; carryover/recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated cleanup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Actual source physical cleanup; no flawless partition implied.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def qc(g,key,x,label):
 retained = g.product(key+'_0', 'Retained preparation after assay allocation',
                      K.MOLECULAR, state=x.state)
 aliquot = g.product(key+'_1', label, K.QC, state=x.state)
 g.react(key, 'Allocate a separate BioAnalyzer aliquot', S.SPLIT,
         ((x, R.TEMPLATE),), (retained, aliquot), changes_molecule=False)
 g.mark_terminal(Terminal(aliquot.id, Disposition.QC, 'Separate source diagnostic material.'))
 return retained

def pcr(g,key,x,label,pair_labels,*,state=None,primers=None,primer_states=(None,None),program=''):
 if primers is None:
  geometry=PCRGeometry.unavailable(
      x.state or scene('Source-specific initial template'),
      reason='Individual target-primer sites and their reaction products remain unresolved.')
 else:
  footprint = ('The selected Table S1 EGFR exon 19 primers dock on the preamplified target.'
               if key == 'singleplex' else
               'Table S2 and Fig. S1 primers dock on the two CS handles of the singleplex product.')
  geometry=PCRGeometry.exact(
      x.state,*primers,statement=footprint + ' The selected genomic interior remains symbolic.')
 ps=[g.input(key+'_p'+str(i),lab,K.OLIGO,state=primer_state)
     for i,(lab,primer_state) in enumerate(zip(pair_labels,primer_states))]
 source = 'Forshew et al., Supplementary Methods, pp. SI 2–3'
 stock = g.input(key+'_mix', 'Stage-specific FastStart High Fidelity PCR premix',
                 K.MOLECULAR, source=source)
 enzyme = g.product(key+'_catalyst', 'FastStart High Fidelity Enzyme Blend',
                    K.CATALYST)
 buffer = g.product(key+'_buffer', 'FastStart buffer and added magnesium in the premix',
                    K.MOLECULAR)
 dntps = g.product(key+'_dntps', 'dNTPs in the premix', K.MOLECULAR)
 dmso = g.product(key+'_dmso', 'DMSO in the premix', K.MOLECULAR)
 mix = [buffer, dntps, dmso]
 if key == 'singleplex':
  mix.append(g.product(key+'_loading', 'Access Array sample loading solution in the premix',
                       K.MOLECULAR))
 g.react(key+'_inventory', 'Trace the contributions of this PCR premix', S.GENERIC,
         ((stock,R.TEMPLATE),), (enzyme,*mix), changes_molecule=False, source=source)
 product=g.product(key+'_product','New PCR DNA plus original DNA/free primers/reagents; no silent purification',K.MOLECULAR,state=state)
 cycling=g.input(key+'_program',program,K.CONDITION,source=source)
 g.react(key,label,S.PCR,((x,R.TEMPLATE),*((p,R.STRUCTURAL) for p in ps),(enzyme,R.CATALYST),*((m,R.STRUCTURAL) for m in mix),(cycling,R.CONDITION)),(product,),
         geometry=geometry, source=source)
 return product

def library(g,x,label,limitation):
 source = 'Forshew et al., published Supplementary Materials, Sequencing'
 sequencer = g.input('gaiix', 'Illumina GAIIx', K.CONDITION, source=source)
 y = g.product('library', label, K.LIBRARY, state=x.state)
 g.react('library_identity', 'Submit the recovered sequencing preparation to GAIIx', S.GENERIC,
         ((x, R.TEMPLATE), (sequencer, R.CONDITION)), (y,),
         changes_molecule=False, source=source)
 g.declare_reviewed_scope((sequencer.id, 'library_identity', y.id), source)
 g.sequence(y,SequencingPlan(acquired_roles=("Read 1", "Index 1 (i7)"),
                                          read_lengths={"Read 1": 100, "Index 1 (i7)": 10},
                                          limitation=limitation));g.add_source_item(SourceItem('pending','Historical kit/vendor/predecessor originals and full molecular/read geometry','Ordinary bounded deferred scope; no accepted absence or whole source-validation claim.'))
 g.cover_source_item(SourceCoverage('pending','modelled','library',
     'Reviewed 2026-12-20: published article (main text amplification and sequencing paragraphs) and '
     'Supplementary Methods pp. SI 2–3, Fig. S1 caption, Tables S1–S2 in the published PDF. Every '
     'reaction is specified locally; no predecessor protocol is delegated. FastStart HiFi, ExoSAP-IT, '
     'Access Array loading solution and AMPure XP are named vendor reagents at printed amounts; PE1/PE2 '
     'are printed and match standard Illumina sequences. Custom read and index primers are specified '
     'as annealing to CS1/CS2 and their reverse complements; exact primer lengths and the experiment-level '
     'PE1/PE2 placement remain open and are shown on the page.'))
 g.annotate(SourceDiscrepancy('barcode_forward','Barcode position on PE1 or PE2',
     (SourceClaim('Supplementary Methods p. SI 3, Sequencing adaptor and barcode primer addition',
                  'plate pairs are PE1-BC-CS1 + PE2-CS2 and PE1-BC-CS2 + PE2-CS1'),
      SourceClaim('Supplementary Methods p. SI 2, Table S2 header and Fig. S1',
                  'pairs are PE1-CS1 + PE2-BC-CS2 and PE1-CS2 + PE2-BC-CS1')),
     'The barcode is placed on the PE2 primer, as in Table S2, the SI p. 2 example and the Fig. S1 drawing.',
     'Three source locations agree on PE2; the index read primer anneals to the reverse complement of CS1/CS2, consistent with a PE2-side barcode read as Index 1.',
     'Which arrangement the sequenced libraries used is not stated beyond these descriptions.'))
 g.annotate(SourceDiscrepancy('barcode_reverse','Fig. S1 caption places Illumina adaptors at the 3′ end',
     (SourceClaim('Fig. S1 caption, p. SI 5','barcoding primers consist of Illumina sequencer adaptors (PE1 and PE2) at their 3′ end'),
      SourceClaim('Supplementary Methods p. SI 2 and Table S2','primers are written 5′-PE1-CS1-3′ and 5′-PE2-BC-CS2-3′; Fig. S1 drawing shows the adaptors outermost')),
     'Illumina PE1/PE2 tails are drawn at the 5′ end of each barcoding primer.',
     'The CS handle must be at the primer 3′ end to anneal to the CS-tagged amplicon; the 5′→3′ formulas say the same.',
     'None for the drawn structure; the caption wording is treated as a slip.'))
 return g

from illumina import P5,P7
CS1='ACACTGACGACATGGTTCTACA'
CS2='TACGGTAGCAGAGACTTGGTCT'
PE1=P5[:25]
PE2=P7[:24]
INDEX='GTATCGTCGT'
EGFR_FORWARD = 'TCACAATTGCCAGTTAACGTCT'
EGFR_REVERSE = 'CCACACAGCAAAGCAGAAAC'
EGFR_HG19_INTERIOR = 'TCCTTCTCTCTCTGTCATAGGGACTCTGGATCCCAGAAGGTGAGAAAGTTAAAATTCCCGTCGCTATCAAGGAATTAAGAGAAGCAACATCTCCGAAAGCCAACAAGGAAATCCTCGATGTGA'
EGFR_HG19_SOURCE = ('https://api.genome.ucsc.edu/getData/sequence?'
                   'genome=hg19;chrom=chr7;start=55242371;end=55242538')
SOURCE='Final2012paper+SI in original PTABexhibit;SIpp2–3/TableS2/FigS1 controls selected case, published discrepancies retained in note.'
_BARCODE_COMPONENT_EVIDENCE = (
    'Published SI Table S2 prints PE1 and PE2 bodies, the separate FLD0001 value, and '
    'the two PE1-CS/PE2-index-CS equations. Primer Design and Table S1 print CS1 and CS2. '
    'These 5′→3′ oligos are computed from the listed components and therefore have no '
    'continuous full-string match in the article. The local fixture verifies every printed component.'
)
SOURCE_OLIGO_EXCEPTIONS = {
    key: _BARCODE_COMPONENT_EVIDENCE
    for key in ('barcode_forward_p0','barcode_forward_p1','barcode_reverse_p0','barcode_reverse_p1')
}
SOURCE_OLIGO_EXCEPTIONS.update({
    key + '_p' + str(side): 'SI Table S1 p. 9 prints the EGFR exon 19 primer arms '
    'and the separate CS1/CS2 handles. The complete oligo is assembled from those components.'
    for key in ('preamplification', 'singleplex') for side in range(2)
})

def barcode_primer(orientation='forward',indexed=False):
 if orientation not in {'forward','reverse'}:raise ValueError('Two source read orientations only')
 cs=(CS2 if orientation=='forward' else CS1) if indexed else (CS1 if orientation=='forward' else CS2)
 s=Scene();segs=[Segment('PE2' if indexed else 'PE1',PE2 if indexed else PE1)]
 if indexed:segs.append(Segment('FLD0001 sample index',INDEX,feature=feature('tam_fld0001','sample_index','fixed')))
 segs.append(Segment('source CS handle',cs));s.strand('source TableS2 primer',[*segs]);return s

def tagged_amplicon():
 return Construct([
     Segment('CS1 tag',CS1),
     Segment('EGFR exon 19 forward primer interval', EGFR_FORWARD),
     Segment('EGFR exon 19 hg19 interior', EGFR_HG19_INTERIOR, inferred=True,
             note='Reference genomic sequence; selected sample allele remains open.'),
     Segment('EGFR exon 19 opposite primer interval', revcomp(EGFR_REVERSE)),
     Segment('opposite CS2 tag',revcomp(CS2)),
 ],name='Selected CS1/CS2-tagged EGFR exon 19 duplex')


def target_primer(handle_name, handle, primer):
    scene = Scene()
    scene.strand('EGFR exon 19 primer', (
        Segment(handle_name, handle),
        Segment('EGFR exon 19 targeting interval', primer),
    ))
    return scene

def barcode_pair(orientation):
 # Geometry is oriented with CS1 on the top strand's 5′ end in both physical reactions.
 return tuple(barcode_primer(orientation,indexed)
              for indexed in ((False,True) if orientation=='forward' else (True,False)))

def barcode_geometry_primer(primer_state):
 parts=primer_state.strands['source TableS2 primer'].segs
 name='PE2 index primer' if parts[0].name=='PE2' else 'PE1 primer'
 return PCRPrimer(name,''.join(seg.top for seg in parts),anneal_nt=len(parts[-1].top))

def indexed_reference(orientation):
    forward, reverse = barcode_pair(orientation)
    forward_parts = forward.strands["source TableS2 primer"].segs
    reverse_parts = reverse.strands["source TableS2 primer"].segs
    return Construct((
        *forward_parts,
        *tagged_amplicon().segments[1:-1],
        *complement_segments(reverse_parts),
    ), name=f"Selected Table S2 {orientation} indexed library")


def indexed_reference_primers(orientation):
    read_handle, indexed_handle = (CS1, CS2) if orientation == "forward" else (CS2, CS1)
    return (
        sp.custom("Read 1", "CS primer on the unindexed side", read_handle, SOURCE),
        sp.custom("Index 1 (i7)", "Reverse CS primer at the index",
                  revcomp(indexed_handle), SOURCE),
    )


def protocol_graph():
 g=ProtocolGraph('TAm-Seq — source SI bidirectional sample-indexed libraries',authority=SOURCE,representation='published_instance')
 target = tagged_amplicon()
 genomic = Construct(target.segments[1:-1], name='INFERRED — EGFR exon 19 target on hg19')
 primers = (
     target_primer('CS1', CS1, EGFR_FORWARD), target_primer('CS2', CS2, EGFR_REVERSE),
 )
 x=g.input('input_dna','Extracted plasma DNA with an inferred hg19 target interval',
           K.MOLECULAR, primary=True, state=genomic, inferred=True, source=EGFR_HG19_SOURCE)
 target_contacts = (PCRPrimer('CS1–EGFR exon 19 forward', CS1 + EGFR_FORWARD, len(EGFR_FORWARD)),
                    PCRPrimer('CS2–EGFR exon 19 reverse', CS2 + EGFR_REVERSE, len(EGFR_REVERSE)))
 x=pcr(g,'preamplification',x,'Preamplify the selected targets with CS1- and CS2-tagged primers',('Source CS1-tagged forward pool; EGFR exon 19 member shown','Source CS2-tagged reverse pool; EGFR exon 19 member shown'),state=target,primers=target_contacts,primer_states=primers,program='10 µL reaction, 50 nM each target primer; 95 °C 10 min, then 15 cycles of 95 °C 15 s / 60 °C 4 min')
 exo_source = 'Forshew et al., Supplementary Methods, Preamplification for TAm-Seq, p. SI 2'
 x=op(g,'exo_sap',x,'Incubate the preamplification reaction with ExoSAP-IT at 37 °C',
      S.DIGESTION,'Source 4 µL ExoSAP-IT, Affymetrix')
 heat=g.input('exo_sap_heat_condition','Source 80 °C for 15 minutes after the 37 °C incubation',
              K.CONDITION, source=exo_source)
 heated=g.product('exo_sap_heated','Heat-treated preparation with retained preamplification DNA',
                  K.MOLECULAR,state=x.state)
 g.react('heat_exo_sap','Heat the same ExoSAP-IT-treated preparation before dilution',
         S.THERMAL_TREATMENT,((x,R.TEMPLATE),(heat,R.CONDITION)),(heated,),
         changes_molecule=False,source=exo_source)
 g.declare_reviewed_scope((heat.id,'heat_exo_sap'),exo_source)
 x=heated
 x=op(g,'dilute5',x,'Dilute the treated preamplification product',S.GENERIC,'Fivefold dilution in PCR-grade water')
 used,rest=split(g,'access_input',x,('Source1ul diluted preparation plus4ul pre-sample mastermix','Unused preamplified preparation; exact amount/fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Unused source stock not silently consumed.'))
 st=g.input('ifc_conditions','Access Array IFC loaded on the IFC-AX controller with individual target primer pairs; exact chamber occupancy and unused volume unassigned',K.CONDITION)
 x=g.product('access_array_product','Partitioned source DNA; selected EGFR exon 19 chamber',K.MOLECULAR,state=used.state);rem=g.product('access_array_remainder','Unallocated IFCDNA/reagents; exact amount/fate unassigned',K.MOLECULAR);g.react('access_array','Partition the sample into Access Array chambers',S.PARTITION,((used,R.TEMPLATE),(st,R.CONDITION)),(x,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'WholeloadedIFCvolume notsilentlyassignedtoonechamber.'))
 x=pcr(g,'singleplex',x,'Amplify one tagged target per chamber',('Source single target CS1-forward primer per chamber','Source single target CS2-reverse primer per chamber'),state=x.state,primers=target_contacts,primer_states=primers,program='Biomark 35-cycle programme with staged 80 °C cycles (Supplementary Methods p. SI 3)')
 x=op(g,'harvest',x,'Harvest the chamber products from the IFC',S.EXTRACTION,'Harvesting solution, 0.05% Tween-20, on the IFC-AX controller')
 used,rest=split(g,'harvest_input',x,('Source1ul harvested product only; water added in following dilution','Remaining harvested stock; amount/fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No invented full-stock consumption.'))
 x=op(g,'dilute100',used,'Dilute the harvested product',S.GENERIC,'1 µL into 99 µL PCR-free water')
 forward,reverse,rest=split(g,'two_plate_inputs',x,('Source1ul to first orientation20ulPCR','Source1ul to second orientation20ulPCR','Remaining100fold diluted stock; amount/fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Two actual1ul transfers do not consume entire dilution.'))
 ys=[]
 for name,t in [('forward',forward),('reverse',reverse)]:
  primer_states=barcode_pair(name)
  primers=tuple(barcode_geometry_primer(primer) for primer in primer_states)
  ys.append(pcr(g,'barcode_'+name,t,'Add Illumina tails and the sample barcode ('+name+' orientation)',
                tuple('Source Table S2 '+primer.name for primer in primers),
                state=indexed_reference(name), primers=primers, primer_states=primer_states,
                program='20 µL reaction; 95 °C 10 min, 15 cycles of 95 °C 15 s / 60 °C 30 s / 72 °C 4 min, then 72 °C 3 min'))
  ys[-1]=qc(g,'bioanalyzer_'+name,ys[-1],'Source prepool Agilent2100 Bioanalyzer assay aliquot; expectedinsert~180bp')
 orientation_states = Scene()
 for orientation, product in zip(('forward', 'reverse'), ys):
  segments = product.state.segments
  anchor = segments[0].name
  label = f'Conditional {orientation} FLD0001 library duplex'
  orientation_states.strand(orientation, segments, label=label)
  orientation_states.anneal(orientation+' complement', complement_segments(segments),
                            to=orientation, pair=(anchor+"'", anchor), label=label)
 pooled=g.product('orientation_pool','Both source read orientations physically pooled',
                  K.MOLECULAR,state=orientation_states)
 g.react('pool_orientations','Pool both independently barcoded products',S.POOL,
         tuple((y,R.TEMPLATE) for y in ys),(pooled,),changes_molecule=False)
 x=cleanup(g,'ampure',pooled,'Clean up the pool with AMPure XP beads','AMPure XP at a 1.8:1 bead-to-amplicon ratio');x=qc(g,'pool_quantification',x,'Source pooled library Bioanalyzer quantification assay')
 g.declare_reviewed_scope((
     'input_dna', 'exo_sap', 'exo_sap_stock', 'dilute5', 'dilute5_stock', 'access_input',
     'ifc_conditions', 'access_array', 'harvest', 'harvest_stock',
     'harvest_input', 'dilute100', 'dilute100_stock', 'two_plate_inputs',
     'bioanalyzer_forward', 'bioanalyzer_reverse', 'pool_orientations',
     'ampure', 'ampure_condition', 'pool_quantification',
 ), 'Published TAm-Seq Supplementary Methods pp. 2–3, selected processing and aliquots.')
 for stage in ('preamplification', 'singleplex', 'barcode_forward', 'barcode_reverse'):
  g.declare_reviewed_scope((stage, stage+'_mix', stage+'_inventory', stage+'_p0', stage+'_p1', stage+'_program'),
                           'Published TAm-Seq Supplementary Methods pp. 2–3 and Tables S1–S2.')
 return library(g,x,'Source two-orientation sample-indexed library pool; whole target-specific geometry unassembled','GAIIx single-end 100-base read plus a 10-base index read. Custom primers anneal to CS1/CS2 for Read 1 and to their reverse complements for the index read. The fixed 10-base sample barcode is introduced after target PCR and is not a molecule UMI. The SI p. 3 PE1 versus Table S2/Fig. S1 PE2 barcode placement is unresolved; the Table S2 topology is drawn.')

PAGE_FILE = 'tam-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, duplex_rows, workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    title = 'TAm-Seq plasma DNA'
    plan = graph.sequencing['library']
    start = graph.materials['input_dna']
    target_length = len(start.state)
    read_length = plan.read_lengths['Read 1']
    shared_target = 2 * read_length - target_length
    workflow = Workflow(MolecularState(start.label, tuple(duplex_rows(start.state))), track_graph=False)
    for key, action, note in (
        ('preamplification_product', 'Copy selected targets and install CS1 and CS2',
         'The selected EGFR exon 19 example retains the Table S1 target-primer intervals.'),
        ('singleplex_product', 'Amplify the same tagged target in its selected chamber',
         'The target-specific primers copy the selected duplex before it is harvested and split.'),
        ('barcode_forward_product', 'Add the Illumina tails and the sample index',
         'One of two PCR arrangements is shown. Both use the same sample index on opposite genomic orientations.'),
        ('library', 'Recover a pool of both indexed orientations',
         'The two amplicon duplexes remain separate. Single-end sequencing samples both target orientations.'),
    ):
        output = graph.materials[key]
        rows = duplex_rows(output.state) if isinstance(output.state, Construct) else output.state.rows()
        workflow.react(action, rows, name=action, note=note)
    reads = sp.read_spec_table((
        sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                     'Custom CS1 or CS2 primer reads into the target. Both orientations are sampled as separate molecules.',
                     'include'),
        sp.read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'],
                     'The reverse CS primer reads the sample barcode from the indexed end. '
                     'The selected Table S2 configuration gives the reverse complement of FLD0001.',
                     'demultiplex'),
    ), note='Supplementary Methods report a GAIIx single-end run followed by one index read.')
    from protocol_views import assemble_page
    from chemdraw import panel
    return assemble_page(graph, [
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>TAm-Seq plasma DNA</h1>',
        '<p>Tagged-amplicon deep sequencing (TAm-Seq) amplifies selected cancer gene targets from '
        'plasma DNA with primers carrying the common CS1 and CS2 handles. A last PCR adds Illumina '
        'tails and a 10-base sample barcode in two arrangements, so one single-end run reads both '
        'strands of every target. The page follows the EGFR exon 19 example.</p>',
        info('<a href="https://doi.org/10.1126/scitranslmed.3003726">Forshew et al. (2012)</a>. '
             'INFERRED — the drawn genomic interior is the hg19 reference between the printed '
             'EGFR exon 19 primers; the sample allele is open. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        AnnotationSlot.INTRO,
        '<h2>From the selected plasma DNA target to both indexed orientations</h2>',
        workflow_panel(workflow),
        '<details><summary>Reverse-orientation PCR before pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'barcode_reverse_product',
                                                    stop_steps={'two_plate_inputs'})),
        '</details>',
        '<details><summary>Full plasma DNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        f'<p>Read 1 starts from the CS handle on the unbarcoded end and reads into the target. '
        f'The index read starts from the reverse complement of the CS handle on the barcoded end '
        f'and reports the sample barcode. The inferred EGFR exon 19 target spans {target_length} '
        f'bases on hg19; {read_length}-base reads from the two orientations overlap over '
        f'{shared_target} bases.</p>',
        sp.diagram(indexed_reference('forward'), indexed_reference_primers('forward'),
                   caption='Forward arrangement: PE1-CS1 and PE2-FLD0001-CS2 primers. '
                           'The reverse arrangement swaps CS1 and CS2 and reads the opposite strand.',
                   short_labels=True),
        reads,
        '</section>',
        '<p><a href="01_chem.html">Research notes and source scope</a></p></main>',
    ])


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();c('Actualtwo1ultransfersretainstock','two_plate_inputs_2' in g.terminals,True);c('ExoSAP heat treatment precedes the fivefold dilution',g.steps['dilute5'].inputs[0].material,'exo_sap_heated');c('OrientationPCRsremainindependent',g.steps['barcode_forward'].inputs[0].material!=g.steps['barcode_reverse'].inputs[0].material,True);c('Analyticalprepoolassaysseparate',all('bioanalyzer_'+n+'_1' in g.terminals for n in ('forward','reverse')),True);c('Selected source scope satisfies publication requirements',g.publication_problems(),[])
 for n in ('forward','reverse'):
  c('Actualsourceprimerbuilds '+n,bool(barcode_primer(n,True)),True)
  reference = indexed_reference(n)
  read, index = (sp.locate(reference, primer) for primer in indexed_reference_primers(n))
  c('Selected indexed library reads for '+n,
    (read.strand, index.strand, index.reads[:len(INDEX)], read.reads),
    (('bottom' if n == 'forward' else 'top'),) * 2 +
    (revcomp(INDEX), (EGFR_FORWARD if n == 'forward' else EGFR_REVERSE)[:12]))
 src=Source(sources_root()/'tam-seq__10.1126+scitranslmed.3003726'/'source_pdf_1ef17b49d5c4fba54e01.pdf.txt','ExactPTABoriginal2012paper+SI;TableS1/S2originalp26rendered')
 if have(c,src,label='PublishedSI'):
  t=src.path.read_text();c('WholeliteralCSandPEbodiesverified',all(v in t for v in (CS1,CS2,PE1,PE2,INDEX)),True);c('PublishedSIidentityverified','10.1126/scitranslmed.3003726' in t and 'Published 30 May 2012' in t,True)
  source_table = t.split('Table S1: Target-specific primers.', 1)[1]
  c('Both selected EGFR exon 19 primers occur in Table S1',
    all(value in source_table for value in ('EGFR_Exon19', EGFR_FORWARD, EGFR_REVERSE)), True)
 target = tagged_amplicon().segments[1:-1]
 for orientation in ('forward', 'reverse'):
  submitted = g.materials['library'].state.strands[orientation]
  c('Selected target intervals survive pooling for ' + orientation,
    tuple(part.top for part in submitted.segs if part.name.startswith('EGFR exon 19')),
    tuple(part.top for part in target))
 c('Both library orientations remain paired after cleanup and QC',
   tuple(g.materials['library'].state.strands),
   ('forward', 'forward complement', 'reverse', 'reverse complement'))
 c.report()
if __name__=='__main__':selftest()
