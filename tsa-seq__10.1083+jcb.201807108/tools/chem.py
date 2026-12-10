"""Chen2018 TSA-seq: native pulldown and matched-input chemistry."""
from copy import deepcopy
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      protocol_graph_panels, workflow_panel)
from protocol_model import role
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, Terminal, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            SourceItem, StepKind)
import seqprimers as sp
from illumina import TRIM_SEEN_IN_READ1
from page import head, info
from protocol_views import render_annotations
TITLE='TSA-seq — distance mapping from a nuclear compartment'
NOTES='01_tsa_seq.html'
SOURCE='<a href="https://doi.org/10.1083/jcb.201807108">Chen et al., Journal of Cell Biology2018</a>, published Methods222–260.'
SAMPLE_INDEX=feature('tsa_sample_index','sample_index','unknown',note='Source indexed adapters have6nt barcodes; native position/count/member unassigned')
INDEX_ROLE=role('source sample barcode; native position unassigned',length_bp=6,molecular_feature=SAMPLE_INDEX)
REPORTED_CYCLES=101
REPORTED_READ_NT=100
SON_ARCHIVE_RUNS = tuple(
    DepositedReadLayout(run, (('Read 1', 100),), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR3538917', 'SRR3538918', 'SRR3538919')
)
OBSERVED_READ_INTERVAL = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA'
READ_THROUGH = Segment(
    'Read 1 adapter-like interval', OBSERVED_READ_INTERVAL, inferred=True,
    note='The sequence occurs in archived short-insert reads. Its attribution to this local '
         'copied adapter-side interval is inferred.',
)
ILLUMINA_CD_REFERENCE = 'https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm'
TRIMMING_REFERENCE_NOTE = (
    f' It matches the <a href="{ILLUMINA_CD_REFERENCE}">Illumina TruSeq CD Read 1 '
    'trimming reference</a>.' if OBSERVED_READ_INTERVAL == TRIM_SEEN_IN_READ1 else ''
)
SEQUENCING_INTRO=(
    f'The paper reports {REPORTED_CYCLES} cycles on HiSeq 2000, 2500 or 4000 and '
    f'{REPORTED_READ_NT}-base reads after conversion. The Methods identify bcl2fastq demultiplexing. '
    'Pulldown and input counts supply the enrichment signal. '
    'In the first 10,000 spots from each of SRR3538917, SRR3538918 and shared input SRR3538919, three reads per run '
    f'contain the same adapter-like interval {OBSERVED_READ_INTERVAL} at varying offsets.'
    f'{TRIMMING_REFERENCE_NOTE} The complete adapter order, index and physical junction remain open.'
)
MATCHED_ARCHIVE = (
    'Both SON condition 1 pulldowns (SRR3538917 and SRR3538918) and their shared '
    'input (SRR3538919) each store one fixed 100-base read per spot on HiSeq 2000. '
    'Native primer sites, physical index acquisition and lane allocation remain open.'
)
GENOMIC_INTERVAL = Segment(
    'Selected genomic DNA interval', 'X' * 16, placeholder=True,
    note='The diagram follows a symbolic interval; the fragment sequence and length vary.',
)

def cellular(stage):
 sc=Scene()
 sc.strand('proteins',[role('nuclear proteins/antibody-localized HRP: '+stage)],label='protein assemblies; independent of DNA strand geometry')
 for label in ('nearer chromosomal DNA','farther chromosomal DNA'):
  sc.strand(label,[role(label+': sparse covalent tyramide-biotin possible' if stage=='labelled' else label)],label='independent DNA population; no protein/DNA covalent sequence concatenation')
 return sc

def dna_state(label,carrier=False):
 sc=Scene.duplex([GENOMIC_INTERVAL], label=label+' genomic DNA duplex')
 sc.note('top', 'The original DNA can carry covalent tyramide-biotin. Its position and end geometry remain unassigned.')
 if carrier:sc.strand('glycogen',[role('glycogen precipitation carrier; downstream partition unassigned')],label='independent carbohydrate polymer; never a copied DNA segment')
 return sc

def clean(g,key,template,label):
 reagent=g.input(key+'_selection',label,MaterialKind.SELECTION)
 kept=g.product(key+'_retained','source recovered '+template.label,MaterialKind.MOLECULAR,state=template.state)
 waste=g.product(key+'_waste','physical removed fraction; class composition unassigned',MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Source physical non-retained fraction; no complete molecular-class depletion claimed.')
 return kept

def allocate_library_qc(g, key, library, size_assay, concentration_assay):
    retained = g.product(key + '_for_pool', key + ' library stock for pooling',
                         MaterialKind.LIBRARY, state=library.state)
    size_sample = g.product(key + '_size_sample', key + ' library aliquot for Bioanalyzer',
                            MaterialKind.MOLECULAR, state=library.state)
    concentration_sample = g.product(key + '_concentration_sample',
                                     key + ' library aliquot for quantification',
                                     MaterialKind.MOLECULAR, state=library.state)
    g.react(key + '_qa_allocate', 'Allocate library aliquots for size and concentration assays',
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),),
            (retained, size_sample, concentration_sample))
    for assay_key, aliquot, assay in (
        ('size', size_sample, size_assay), ('concentration', concentration_sample, concentration_assay),
    ):
        result = g.product(key + '_' + assay_key + '_result', aliquot.label + ' result', MaterialKind.QC)
        g.react(key + '_' + assay_key + '_assay', assay.label, StepKind.GENERIC,
                ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (result,),
                changes_molecule=False)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material outside the library pool.'))
    return retained



def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cells=g.input('cells','fixed permeabilized cells; selected SON condition1, other staining conditions are separate variants',MaterialKind.BIOLOGICAL,state=cellular('fixed'),primary=True)
 peroxide=g.input('peroxidase_quench','1.5%H2O2/CMF-PBS1hRT',MaterialKind.CONDITION)
 quenched=g.product('quenched','endogenous-peroxidase-quenched cells',MaterialKind.MOLECULAR,state=cells.state)
 g.react('quench_peroxidase','Quench endogenous peroxidases',StepKind.QUENCHING,((cells,InputRole.TEMPLATE),(peroxide,InputRole.CONDITION)),(quenched,))
 quenched=clean(g,'wash_quench',quenched,'Three PBST centrifugation/pellet washes')
 antibody=g.input('antibody','IgG block, primary20–24h4°C, HRP-secondary20–24h4°C; no-primary control is separate',MaterialKind.SELECTION)
 stained=g.product('stained','antibody-localized HRP population; cells are not selected by staining success',MaterialKind.MOLECULAR,state=cellular('stained'))
 g.react('immunostain','Localize HRP by antibody staining',StepKind.BINDING,((quenched,InputRole.TEMPLATE),(antibody,InputRole.SELECTION)),(stained,))
 stained=clean(g,'wash_stain',stained,'Three PBST washes after secondary antibody')
 hrp=g.input('hrp','antibody-localized HRP catalyst',MaterialKind.CATALYST)
 tyramide=g.input('tyramide','BufferB:8mM tyramide-biotin stock1:5000+0.003%H2O2; mix equal volume bufferA for final reaction',MaterialKind.MOLECULAR)
 labelled=g.product('labelled','sparsely covalently biotin-labelled chromatin',MaterialKind.MOLECULAR,state=cellular('labelled'))
 g.react('label','Generate localized tyramide radicals10min; no covalent proximity-ligation junction',StepKind.CHEMICAL_CONVERSION,((stained,InputRole.TEMPLATE),(tyramide,InputRole.STRUCTURAL),(hrp,InputRole.CATALYST)),(labelled,))
 labelled=clean(g,'wash_label',labelled,'Three PBST washes after labelling')
 reversal=g.input('reversal','SDS/proteinaseK55°C8–12h,0.2MNaCl65°C20–24h',MaterialKind.CONDITION)
 released=g.product('released','released genomic DNA after deproteinization/reverse-crosslinking',MaterialKind.MOLECULAR,state=dna_state('released'))
 g.react('release','Lyse/proteolyse and reverse crosslinks',StepKind.DEPROTEINIZATION,((labelled,InputRole.TEMPLATE),(reversal,InputRole.CONDITION)),(released,))
 released=clean(g,'dna_extract',released,'Initialphenol/chloroform extractions; evaporate phenol residues55°C1h')
 rnase=g.input('rnase_a','25µg/mlRNaseA,37°C1h',MaterialKind.CATALYST)
 treated=g.product('rnase_treated','RNase-treated genomic DNA reaction',MaterialKind.MOLECULAR,state=released.state)
 hydrolysate=g.product('rna_hydrolysate','RNA hydrolysis products; physical recovery unassigned',MaterialKind.MOLECULAR)
 g.react('digest_rna','RNaseA treatment after first extraction',StepKind.DIGESTION,((released,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),(treated,hydrolysate))
 g.mark_terminal(Terminal(hydrolysate.id,Disposition.UNRESOLVED,'Chemical RNA hydrolysis doesnot itself remove products; downstream extraction/precipitation class recovery unassigned.'))
 released=clean(g,'dna_extract_again',treated,'Re-extract afterRNaseA treatment')
 released=clean(g,'dna_precipitate',released,'SourceNaAc/2volEtOH precipitation−20°C20–120min')
 shear=g.input('sonication','Branson/Bioruptor sonication200–800bp, majority~500bp',MaterialKind.CONDITION)
 fragments=g.product('fragments','random-ended sonicated genomic DNA',MaterialKind.MOLECULAR,state=dna_state('sonicated'))
 g.react('sonicate','Fragment source DNA',StepKind.FRAGMENTATION,((released,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(fragments,))
 inp=g.product('matched_input','10%matched input retained before affinity capture',MaterialKind.MOLECULAR,state=fragments.state)
 capture=g.product('capture_input','remaining90%assigned streptavidin capture',MaterialKind.MOLECULAR,state=fragments.state)
 g.react('split_input','Retain10%matched input; capture remaining DNA',StepKind.SPLIT,((fragments,InputRole.TEMPLATE),),(inp,capture),changes_molecule=False)
 beads=g.input('beads','DynabeadsM270 streptavidin in W&B; selected modified all-at-once captureRT1h/4°C8h',MaterialKind.SELECTION)
 bound=g.product('bound','bead-bound affinity-enriched DNA',MaterialKind.MOLECULAR,state=dna_state('bead-associated'))
 unbound=g.product('unbound','unbound affinity supernatant',MaterialKind.WASTE)
 g.react('capture','Physically capture biotin-bearing DNA',StepKind.AFFINITY_CAPTURE,((capture,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(bound,unbound))
 g.discard(unbound,'Physically removed affinity supernatant; capture is enrichment, not complete label-class separation.')
 bound=clean(g,'wash_capture',bound,'Modified protocol five W&B+0.05%Triton washes55°C; transfer tube each wash')
 release=g.input('capture_release','ProteinaseK+SDS+free biotin overnight55°C',MaterialKind.CONDITION)
 free=g.product('free_pulldown','released pulldown DNA; biotin adduct is not assumed removed',MaterialKind.MOLECULAR,state=dna_state('released pulldown'))
 g.react('release_pulldown','Release captured DNA before extraction',StepKind.DEPROTEINIZATION,((bound,InputRole.TEMPLATE),(release,InputRole.CONDITION)),(free,))
 solvent=g.input('pulldown_extraction_solvent','Phenol/chloroform',MaterialKind.CONDITION)
 aqueous=g.product('pulldown_aqueous','Aqueous DNA fraction after extraction',
                   MaterialKind.MOLECULAR,state=free.state)
 extraction_waste=g.product('pulldown_extraction_waste','Excluded extraction fractions',MaterialKind.WASTE)
 g.react('extract_pulldown','Recover pulldown DNA into the aqueous fraction',StepKind.EXTRACTION,
         ((free,InputRole.TEMPLATE),(solvent,InputRole.CONDITION)),(aqueous,extraction_waste),
         changes_molecule=False)
 g.discard(extraction_waste,'Excluded during aqueous DNA recovery.')
 carrier=g.input('glycogen','Glycogen precipitation carrier',MaterialKind.MOLECULAR)
 precip=g.input('pulldown_precipitation','Sodium acetate and ethanol',MaterialKind.SELECTION)
 recovered=g.product('recovered_pulldown','Recovered DNA plus possible independent carrier',
                     MaterialKind.MOLECULAR,state=dna_state('pulldown',True))
 waste=g.product('release_waste','Unretained precipitation fraction',MaterialKind.WASTE)
 g.react('recover_pulldown','Precipitate extracted pulldown DNA with glycogen',StepKind.CLEANUP,
         ((aqueous,InputRole.TEMPLATE),(carrier,InputRole.SPIKE_IN),(precip,InputRole.SELECTION)),
         (recovered,waste),changes_molecule=False)
 g.discard(waste,'Excluded during precipitation; DNA and glycogen recovery are not quantified.')
 size_assay = g.input('library_bioanalyzer', 'Determine library fragment sizes with a Bioanalyzer high-sensitivity DNA chip',
                      MaterialKind.CONDITION)
 concentration_assay = g.input('library_quantification', 'Quantify library fragment concentration by CFX Connect qPCR',
                               MaterialKind.CONDITION)
 retained_libraries = []
 guide = "KAPA Hyper Prep KR0961 v2.15, workflow and §§2–4"
 for key,template,is_carrier in (('input',inp,False),('pulldown',recovered,True)):
  erat=g.input(key+'_erat','KAPA HyperPrep end-repair/A-tailing reagents; individual enzymes unassigned',MaterialKind.CATALYST)
  erat_buffer=g.input(key+'_erat_buffer','End Repair & A-Tailing Buffer in the KAPA reference',
                       MaterialKind.CONDITION, inferred=True, source=guide)
  core = Construct(template.state.strands['top'].segs, name=key + ' genomic duplex')
  da = EndPreparedDuplex(core, five_prime_phosphate=True, three_prime_overhang='A',
                         overhang_inferred=True)
  tail_state = dA_tailed_scene(da, label='INFERRED — kit-reference 5′ phosphates and two 3′ dA tails')
  if is_carrier:tail_state.strand('glycogen',[role('independent glycogen carrier; retention through endprep/ligation unassigned')],label='carbohydrate polymer; never a DNA segment')
  tailed = g.product(key+'_tailed', 'A-tailed '+key+' DNA with kit-reference terminal geometry',
                     MaterialKind.MOLECULAR, state=tail_state, inferred=True, source=guide)
  g.react(key + '_end_repair', 'INFERRED — end repair and A-tailing in one kit reaction',
          StepKind.END_REPAIR,
          ((template, InputRole.TEMPLATE), (erat, InputRole.CATALYST), (erat_buffer, InputRole.CONDITION)),
          (tailed,), source=guide)
  g.declare_reviewed_scope((erat.id, erat_buffer.id, key + '_end_repair'), guide)
  branch_index = feature('tsa.' + key + '.sample_index', 'sample_index', 'unknown',
                         note='Six-base barcode; member, position and acquisition unassigned')
  index_role = role(key + ' adapter barcode', length_bp=INDEX_ROLE.length_bp,
                    molecular_feature=branch_index)
  stock=Scene()
  stock.strand('indexed adapter stock', [index_role],
               label='Printed barcode interval; surrounding adapter sequence unresolved')
  adapters=g.input(key+'_adapters','source6nt-indexed adapters; native strands/member/count/position unassigned',
                   MaterialKind.ADAPTER,state=stock)
  ligase=g.input(key+'_ligase','KAPA HyperPrep ligation enzymes',MaterialKind.CATALYST)
  ligation_buffer=g.input(key+'_ligation_buffer','KAPA reference Ligation Buffer',
                           MaterialKind.CONDITION, inferred=True, source=guide)
  g.declare_reviewed_scope((ligation_buffer.id,), guide)
  interior, _ = tailed.state.strands['top'].segs
  adapted_view = Scene.duplex([interior], label='Selected ligated DNA duplex interior')
  adapted_view.note('top', 'The indexed adapters lie outside this view. Their orientations '
                    'and the sealed junctions remain unassigned.')
  adapted_view.strand('adapter index', [index_role],
                      label='Source six-base adapter barcode; position unassigned')
  if is_carrier:
   carrier_strand = tailed.state.strands['glycogen']
   adapted_view.strand('glycogen', carrier_strand.segs, label=carrier_strand.label)
  adapted = g.product(key+'_adapted', 'Native adapted '+key+' precursor',
                     MaterialKind.MOLECULAR, state=adapted_view, inferred=True)
  end_reference = reported_adapter_end(
      'Indexed adapter compatible end', kind='cohesive', polarity='3-prime',
      terminal_sequence='T', inferred=True, substrate_scenes=(tailed.state,),
      statement='The named kit guide specifies an adapter 3′ dTMP overhang for dA-tailed '
                'duplexes. Actual adapter strands and the sealed junction remain open.')
  g.react(key+'_ligate','INFERRED — ligate indexed adapters with compatible dT ends',StepKind.LIGATION,
          ((tailed,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
           (ligation_buffer,InputRole.CONDITION)),
          (adapted,),geometry=end_reference,source=guide)
  cleanup_beads = g.input(key+'_ligation_beads','Guide post-ligation SPRI cleanup',
                          MaterialKind.SELECTION, inferred=True, source=guide)
  ligation_eluate = g.product(key+'_ligation_eluate','Recovered adapter-ligated '+key+' DNA',
                             MaterialKind.MOLECULAR,state=adapted.state,inferred=True)
  ligation_waste = g.product(key+'_ligation_waste','Physical post-ligation cleanup fractions',
                            MaterialKind.WASTE)
  g.react(key+'_ligation_cleanup','INFERRED — recover the ligated DNA before PCR',StepKind.CLEANUP,
          ((adapted,InputRole.TEMPLATE),(cleanup_beads,InputRole.SELECTION)),
          (ligation_eluate,ligation_waste),changes_molecule=False,source=guide)
  g.discard(ligation_waste,'Guide workup physically removes the supernatant and washes.')
  g.declare_reviewed_scope((cleanup_beads.id,key+'_ligation_cleanup'),guide)
  f=g.input(key+'_forward','native KAPA-compatible PCR primerA',MaterialKind.OLIGO)
  r=g.input(key+'_reverse','native KAPA-compatible PCR primerB',MaterialKind.OLIGO)
  pcr_guide = 'KAPA Hyper Prep KR0961 v2.15, §4 Library Amplification'
  mix = g.input(key+'_pcr_mix', 'KAPA HiFi polymerase supply; guide reference is HiFi HotStart ReadyMix',
                MaterialKind.MOLECULAR, inferred=True, source=pcr_guide)
  pol = g.product(key+'_polymerase', 'Source KAPA HiFi activity', MaterialKind.CATALYST)
  dntps = g.product(key+'_pcr_dntps', 'Nucleotides in the guide-reference PCR mix', MaterialKind.MOLECULAR)
  buffer = g.product(key+'_pcr_buffer', 'Buffer in the guide-reference PCR mix', MaterialKind.CONDITION)
  g.react(key+'_pcr_components', 'Identify the constituents of one PCR supply',
          StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (pol, dntps, buffer),
          changes_molecule=False, source=pcr_guide)
  g.declare_reviewed_scope((mix.id, key+'_pcr_components'), pcr_guide)
  copied_interior = Segment('Copied genomic DNA interior', interior.top, placeholder=True)
  left_arm = role('Left library arm with unassigned sequence and length')
  transition = Segment('Unassigned insert-to-motif span', 'XXX', placeholder=True,
                       note='Schematic span. Its physical length may be zero.')
  right_arm = role('Right library arm with unassigned sequence and length')
  product_view = Scene.duplex(
      [left_arm, copied_interior, transition, READ_THROUGH, right_arm], on=copied_interior.name,
      unpaired=(left_arm.name + "'", right_arm.name + "'"),
      label='INFERRED — short-insert amplified ' + key + ' duplex')
  product_view.mark('top', READ_THROUGH.name, 'Read 1 read-through interval')
  retained_barcode, = ligation_eluate.state.strands['adapter index'].segs
  product_view.strand('adapter index', [retained_barcode],
                      label='Copied six-base sample barcode; physical site unassigned')
  # Preserve the input duplex separately from the copies until cleanup.
  pcr_mixture = deepcopy(product_view)
  original_top = ligation_eluate.state.strands['top'].segs
  original_bottom = ligation_eluate.state.strands['bottom'].segs
  original_label = 'Original ligated template interior'
  pcr_mixture.strand('original top', original_top, label=original_label)
  pcr_mixture.anneal('original bottom', original_bottom, to='original top',
                    pair=(original_bottom[0].name, original_top[0].name),
                    label=original_label)
  pcr_mixture.strand('original adapter index', [retained_barcode],
                     label='Barcode on the co-present original; recovery unassigned')
  if is_carrier:
   carrier_strand = ligation_eluate.state.strands['glycogen']
   pcr_mixture.strand('glycogen', carrier_strand.segs, label=carrier_strand.label)
  lib = g.product(key+'_library', key + ' PCR products and co-present reaction material',
                   MaterialKind.LIBRARY, state=pcr_mixture, inferred=True)
  g.react(key+'_pcr', 'Amplify the recovered ' + key + ' ligation (8–16 cycles)', StepKind.PCR,
          ((ligation_eluate, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
           (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
           (dntps, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION)), (lib,),
          geometry=PCRGeometry.unavailable(ligation_eluate.state,
               reason='The recovered ligation eluate is the template. Original biotin remains on the original '
                      'strand. Ordered amplification primers and occupied sites remain unassigned.'),
          source=guide)
  post_pcr_source = 'KAPA Hyper Prep KR0961 v2.15, §5 Post-amplification Cleanup'
  post_pcr_beads = g.input(key+'_post_pcr_beads', 'Guide post-amplification SPRI cleanup',
                           MaterialKind.SELECTION, inferred=True, source=post_pcr_source)
  recovered_library = g.product(key+'_clean_library', 'Recovered amplified '+key+' library eluate',
                                MaterialKind.LIBRARY, state=product_view, inferred=True)
  product_view.note('top', 'Read 1 runs toward the marked interval in this short-insert example. '
                    'The exact insert boundary and complete adapter-side structure are open.')
  post_pcr_waste = g.product(key+'_post_pcr_waste', 'Removed SPRI cleanup fractions',
                            MaterialKind.WASTE)
  g.react(key+'_post_pcr_cleanup', 'INFERRED — wash beads and transfer the amplified '+key+' eluate',
          StepKind.CLEANUP, ((lib,InputRole.TEMPLATE),(post_pcr_beads,InputRole.SELECTION)),
          (recovered_library,post_pcr_waste), changes_molecule=False,source=post_pcr_source)
  g.discard(post_pcr_waste,'The guide retains the cleared eluate. Recovery and carryover of original templates remain unassigned.')
  g.declare_reviewed_scope((post_pcr_beads.id,key+'_post_pcr_cleanup'),post_pcr_source)
  retained_libraries.append(allocate_library_qc(g, key, recovered_library, size_assay, concentration_assay))
 pool_state = MolecularState(
     'Separate input and pulldown contributions to the study multiplexing',
     tuple(row for stock in retained_libraries for row in stock.state.rows()))
 pooled = g.product('pooled_library', 'Study sequencing pools containing independently prepared libraries; lane assignments open',
                    MaterialKind.LIBRARY, state=pool_state, inferred=True)
 g.react('library_pool', 'Contribute quantified input and pulldown libraries to study sequencing pools',
         StepKind.POOL, tuple((stock, InputRole.TEMPLATE) for stock in retained_libraries),
         (pooled,), changes_molecule=False)
 submitted = g.product('hiseq_library', 'TSA-seq pool submitted for HiSeq acquisition',
                       MaterialKind.LIBRARY, state=pooled.state)
 g.react('submit_hiseq', 'Submit the quantified and pooled library for HiSeq SBS',
         StepKind.GENERIC, ((pooled, InputRole.TEMPLATE),), (submitted,), changes_molecule=False,
         source='Published TSA-seq Methods, PMC6219710 JATS 260')
 g.declare_reviewed_scope(('submit_hiseq', submitted.id), 'Published TSA-seq Methods, PMC6219710 JATS 260')
 g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1',),
                                    read_lengths={'Read 1': REPORTED_CYCLES},
                                    read_uses={'Read 1': 'Map genomic sequence for each pulldown or input library'},
                                    deposited_reads=SON_ARCHIVE_RUNS,
                                    limitation=(
                                        f'The Methods report {REPORTED_CYCLES} sequencing cycles and '
                                        f'{REPORTED_READ_NT}-base reads after BCL conversion and demultiplexing. '
                                        'The manuscript gives bcl2fastq versions 1.8.2 and 2.17.1.14. '
                                        'The conversion does not establish a separate index read or its cycles. '
                                        + MATCHED_ARCHIVE)))
 g.annotate(SourceDiscrepancy(
     'pulldown_pcr', 'Reported KAPA HiFi amplification ranges',
     (SourceClaim('Published JCB Methods, library preparation', '8–16 cycles'),
      SourceClaim('GEO GSM2157131, SON condition 1 pulldown, Extraction protocol', '8–15 cycles')),
     'The graph retains the published Methods range for the study workflow.',
     'GSM2157131 describes a specific deposited library and reports a narrower preparation range.',
     'The exact cycle count for the selected preparation remains unassigned.'))
 qc_scope = (
     'library_bioanalyzer', 'library_quantification', 'library_pool', 'pooled_library',
     'input_qa_allocate', 'input_size_assay', 'input_concentration_assay',
     'pulldown_qa_allocate', 'pulldown_size_assay', 'pulldown_concentration_assay',
 )
 g.declare_reviewed_scope(REVIEWED + qc_scope,SOURCE)
 g.add_source_item(SourceItem(
     'native_indexed_library_geometry', 'Native indexed adapter and PCR contacts',
     'The published Methods identify KAPA Hyper Prep and six-base adapter barcodes. '
     'The checked guide establishes a compatible end class. The observed read-through '
     'interval does not identify the ordered adapter, occupied PCR primers, or sealed junctions. '
     'The matched SON archive group establishes single-end readout. The native sample sheet '
     'and barcode acquisition remain unassigned.'))
 return g


def render_page():
    graph = protocol_graph()
    states = graph.materials
    plan = graph.sequencing['hiseq_library']
    route = Workflow(MolecularState('SON-labelled chromatin', tuple(states['labelled'].state.rows())),
                     track_graph=False)
    for caption, material in (
        ('Shearing produces the fragments used for input and affinity enrichment', 'fragments'),
        ('Streptavidin retains DNA carrying the affinity label', 'bound'),
        ('Released pulldown DNA enters library preparation', 'recovered_pulldown'),
        ('INFERRED — end repair adds a 3′ dA tail at each duplex end', 'pulldown_tailed'),
        ('INFERRED — indexed adapters join the prepared DNA ends', 'pulldown_adapted'),
        ('INFERRED — amplification retains the genomic copy and adapter barcode', 'pulldown_clean_library'),
    ):
        state = states[material]
        route.react(caption, state.state.rows(), name=state.label)
    read, = plan.acquired_roles
    return '\n'.join((
        head(TITLE), '<main class="wrap">', f'<h1>{TITLE}</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · {SOURCE}</p>',
        info('SON-localized tyramide labelling enriches DNA near nuclear speckles. '
             'The selected condition provides pulldown and matched input libraries.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec(
            read, f'{REPORTED_READ_NT} converted', plan.read_uses[read], 'include'),),
            f'The Methods report {REPORTED_CYCLES} instrument cycles. Both SON condition 1 pulldowns '
            'and their shared input each store fixed 100-base single-end reads on HiSeq 2000. '
            'A six-base sample barcode is present on the adapters. Its position and acquisition remain open.'),
        panel(states['pulldown_clean_library'].state.rows(),
              caption='INFERRED — short-insert pulldown library with the archived Read 1 read-through '
                      'interval. The barcode position is unassigned.'),
        '<p>Mapped pulldown and input reads give the enrichment signal used to infer proximity to '
        'the SON-labelled compartment. The affinity label stays on the parental DNA. '
        'The sample-level capture variant and native primer contacts remain unassigned.</p>',
        '<h2>Selected pulldown molecular route</h2>', workflow_panel(route, cls='long'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<details><summary>Full SON pulldown and matched input preparation</summary>',
        protocol_graph_panels(graph, private_preview=True), '</details>',
        '<details><summary>Adapter-like interval seen in deposited reads</summary>',
        info(SEQUENCING_INTRO), info(MATCHED_ARCHIVE), '</details>', '</main>',
    ))


REVIEWED=('rnase_a','digest_rna','dna_extract_again_selection','dna_extract_again','dna_precipitate_selection','dna_precipitate','cells','peroxidase_quench','quench_peroxidase','wash_quench_selection','wash_quench','antibody','immunostain','wash_stain_selection','wash_stain','hrp','tyramide','label','wash_label_selection','wash_label','reversal','release','dna_extract_selection','dna_extract','sonication','sonicate','split_input','beads','capture','wash_capture_selection','wash_capture','capture_release','release_pulldown','pulldown_extraction_solvent','extract_pulldown','glycogen','pulldown_precipitation','recover_pulldown','input_adapters','input_ligase','input_ligate','input_forward','input_reverse','input_polymerase','input_pcr','input_library','pulldown_adapters','pulldown_ligase','pulldown_ligate','pulldown_forward','pulldown_reverse','pulldown_polymerase','pulldown_pcr','pulldown_library')
