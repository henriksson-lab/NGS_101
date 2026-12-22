"""Chen2018 TSA-seq: native pulldown and matched-input chemistry."""
from copy import deepcopy
from adapter_ligation import AdapterLigationGeometry
from chemdraw import complement_segments
import illumina as il
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      protocol_graph_panels, workflow_panel)
from protocol_model import role
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, Terminal, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            SourceItem, SourceCoverage, StepKind)
import seqprimers as sp
from illumina import TRIM_SEEN_IN_READ1
from page import head, info
from protocol_views import SequencingReadout, render_annotations
TITLE='TSA-seq — distance mapping from a nuclear compartment'
NOTES='01_tsa_seq.html'
SOURCE='<a href="https://doi.org/10.1083/jcb.201807108">Chen et al., Journal of Cell Biology2018</a>, published Methods222–260.'
INDEX_LENGTH=6
REPORTED_CYCLES=101
REPORTED_READ_NT=100
SON_ARCHIVE_RUNS = tuple(
    DepositedReadLayout(run, (('Read 1', 100),), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR3538917', 'SRR3538918', 'SRR3538919')
)
OBSERVED_READ_INTERVAL = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA'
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

TRUSEQ_SOURCE = ('Illumina Adapter Sequences #1000000002694, TruSeq single-index adapters; '
                 'KAPA Hyper Prep KR0961 v2.15, Adapter Design and Concentration')
TSA_INDEX = feature('tsa_sample_index', 'sample_index', 'whitelist',
                    whitelist='Illumina TruSeq single-index adapter family (six-base indexes)',
                    note='Source indexed adapters have 6-nt barcodes; the member for each library is unassigned')
P5_PRIMER = PCRPrimer('INFERRED P5 amplification primer', il.P5[:20], inferred=True)
P7_PRIMER = PCRPrimer('INFERRED P7 amplification primer', il.P7[:21], inferred=True)
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'])


def truseq_parts():
    """TruSeq single-index Y-adapter strands (vendor standard chemistry, inferred)."""
    top = (
        Segment('P5/Read 1 divergent arm', il.TRUSEQ_P5_FULL[:-13], 'r1', inferred=True),
        Segment('Universal paired core', il.TRUSEQ_P5_FULL[-13:-1], inferred=True),
        Segment('Adapter 3′ dT', il.TRUSEQ_P5_FULL[-1], inferred=True),
    )
    bottom = (
        Segment('Indexed paired core', il.CANONICAL_ARM_READ2[:12], inferred=True),
        Segment('Read 2 divergent arm', il.CANONICAL_ARM_READ2[12:], 'r2', inferred=True),
        Segment('Six-base sample index', 'N' * 6, 'i7', placeholder=True, inferred=True,
                feature=TSA_INDEX),
        Segment('P7 complement', il.P7_RC, 'p7', inferred=True),
    )
    return top, bottom


def truseq_adapter_scene():
    p5, p7 = truseq_parts()
    adapter = Scene()
    adapter.strand('universal', p5, label='INFERRED TruSeq universal adapter strand')
    adapter.anneal('indexed', p7, to='universal', pair=(p7[0].name, p5[1].name), mod5='p',
                   unpaired=tuple(part.name for part in p7[1:]),
                   label='INFERRED TruSeq indexed adapter strand')
    adapter.overhang('universal', p5[-1].name, polarity='3-prime', owner='adapter', text='3′ dT')
    return adapter


def ligated_scene(insert):
    """Sealed TruSeq-adapted duplex; each insert strand keeps its 3′ dA at the junction."""
    p5, p7 = truseq_parts()
    wings = tuple(part.name for part in p7[1:])
    top_a = Segment('Insert 3′ dA', 'A', inferred=True)
    bottom_a = Segment('Opposite insert 3′ dA', 'A', inferred=True)
    opposite, = complement_segments((insert,))
    joined = Scene()
    joined.strand('ligated top', (*p5, insert, top_a, *p7), label='INFERRED ligated strand')
    joined.anneal('ligated bottom', (*p5, opposite, bottom_a, *p7), to='ligated top',
                  pair=(opposite.name, insert.name), unpaired=(p5[0].name, *wings),
                  label='INFERRED opposite ligated strand')
    joined.junction('ligated top', p5[-1].name, insert.name, 'Adapter-to-insert bond')
    joined.junction('ligated top', top_a.name, p7[0].name, 'Insert-to-adapter bond')
    return joined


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

def clean(g,key,template,label,condition=''):
 reagent=g.input(key+'_selection',label,MaterialKind.SELECTION)
 inputs=((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION))
 if condition:
  inputs+=((g.input(key+'_condition',condition,MaterialKind.CONDITION),InputRole.CONDITION),)
 kept=g.product(key+'_retained','source recovered '+template.label,MaterialKind.MOLECULAR,state=template.state)
 waste=g.product(key+'_waste','physical removed fraction; class composition unassigned',MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,inputs,(kept,waste),changes_molecule=False)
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
 g.react('label','Generate localized tyramide radicals that label nearby DNA',StepKind.CHEMICAL_CONVERSION,((stained,InputRole.TEMPLATE),(tyramide,InputRole.STRUCTURAL),(hrp,InputRole.CATALYST),(g.input('label_time','10 min labelling reaction',MaterialKind.CONDITION),InputRole.CONDITION)),(labelled,))
 labelled=clean(g,'wash_label',labelled,'Three PBST washes after labelling')
 reversal=g.input('reversal','SDS/proteinaseK55°C8–12h,0.2MNaCl65°C20–24h',MaterialKind.CONDITION)
 released=g.product('released','released genomic DNA after deproteinization/reverse-crosslinking',MaterialKind.MOLECULAR,state=dna_state('released'))
 g.react('release','Release DNA from proteins and reverse crosslinks',StepKind.DEPROTEINIZATION,((labelled,InputRole.TEMPLATE),(reversal,InputRole.CONDITION)),(released,))
 released=clean(g,'dna_extract',released,'Extract DNA with phenol/chloroform','Evaporate phenol residues at 55 °C for 1 h')
 rnase=g.input('rnase_a','25µg/mlRNaseA,37°C1h',MaterialKind.CATALYST)
 treated=g.product('rnase_treated','RNase-treated genomic DNA reaction',MaterialKind.MOLECULAR,state=released.state)
 hydrolysate=g.product('rna_hydrolysate','RNA hydrolysis products; physical recovery unassigned',MaterialKind.MOLECULAR)
 g.react('digest_rna','Digest RNA with RNase A',StepKind.DIGESTION,((released,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),(treated,hydrolysate))
 g.mark_terminal(Terminal(hydrolysate.id,Disposition.UNRESOLVED,'Chemical RNA hydrolysis doesnot itself remove products; downstream extraction/precipitation class recovery unassigned.'))
 released=clean(g,'dna_extract_again',treated,'Re-extract DNA after RNase A treatment')
 released=clean(g,'dna_precipitate',released,'Precipitate DNA with sodium acetate and ethanol','−20 °C for 20–120 min')
 shear=g.input('sonication','Branson/Bioruptor sonication200–800bp, majority~500bp',MaterialKind.CONDITION)
 fragments=g.product('fragments','random-ended sonicated genomic DNA',MaterialKind.MOLECULAR,state=dna_state('sonicated'))
 g.react('sonicate','Fragment source DNA',StepKind.FRAGMENTATION,((released,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(fragments,))
 inp=g.product('matched_input','10%matched input retained before affinity capture',MaterialKind.MOLECULAR,state=fragments.state)
 capture=g.product('capture_input','remaining90%assigned streptavidin capture',MaterialKind.MOLECULAR,state=fragments.state)
 g.react('split_input','Retain a matched input; send the rest to capture',StepKind.SPLIT,((fragments,InputRole.TEMPLATE),),(inp,capture),changes_molecule=False)
 beads=g.input('beads','DynabeadsM270 streptavidin in W&B; selected modified all-at-once captureRT1h/4°C8h',MaterialKind.SELECTION)
 bound=g.product('bound','bead-bound affinity-enriched DNA',MaterialKind.MOLECULAR,state=dna_state('bead-associated'))
 unbound=g.product('unbound','unbound affinity supernatant',MaterialKind.WASTE)
 g.react('capture','Physically capture biotin-bearing DNA',StepKind.AFFINITY_CAPTURE,((capture,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(bound,unbound))
 g.discard(unbound,'Physically removed affinity supernatant; capture is enrichment, not complete label-class separation.')
 bound=clean(g,'wash_capture',bound,'Wash the beads stringently (modified protocol)','Five W&B + 0.05% Triton washes at 55 °C; change tube each wash')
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
  adapter_scene = truseq_adapter_scene()
  adapters=g.input(key+'_adapters','INFERRED — TruSeq single-index Y adapter with a six-base index',
                   MaterialKind.ADAPTER,state=adapter_scene,inferred=True,source=TRUSEQ_SOURCE)
  ligase=g.input(key+'_ligase','KAPA HyperPrep ligation enzymes',MaterialKind.CATALYST)
  ligation_buffer=g.input(key+'_ligation_buffer','KAPA reference Ligation Buffer',
                           MaterialKind.CONDITION, inferred=True, source=guide)
  g.declare_reviewed_scope((ligation_buffer.id,), guide)
  interior, _ = tailed.state.strands['top'].segs
  adapted_view = ligated_scene(interior)
  if is_carrier:
   carrier_strand = tailed.state.strands['glycogen']
   adapted_view.strand('glycogen', carrier_strand.segs, label=carrier_strand.label)
  adapted = g.product(key+'_adapted', 'INFERRED — TruSeq-adapted '+key+' DNA',
                     MaterialKind.MOLECULAR, state=adapted_view, inferred=True, source=TRUSEQ_SOURCE)
  g.react(key+'_ligate','INFERRED — ligate TruSeq indexed adapters by their 3′ dT',StepKind.LIGATION,
          ((tailed,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
           (ligation_buffer,InputRole.CONDITION)),
          (adapted,),geometry=AdapterLigationGeometry.known(
              'cohesive', adapter_scene, tailed.state,
              statement='The KAPA guide ligates adapters with 3′ dTMP overhangs to dA-tailed DNA and names '
                        'TruSeq single-index adapters as compatible. The six-base indexed adapters and the '
                        'TruSeq Read 1 read-through seen in the deposited reads support this inferred family.'),
          source=guide)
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
  pcr_guide = 'KAPA Hyper Prep KR0961 v2.15, §4 Library Amplification'
  f=g.input(key+'_forward','INFERRED — KAPA primer mix P5 primer',MaterialKind.OLIGO,
            state=Construct([Segment('P5 amplification primer', P5_PRIMER.sequence, 'p5', inferred=True)]),
            inferred=True,source=pcr_guide)
  r=g.input(key+'_reverse','INFERRED — KAPA primer mix P7 primer',MaterialKind.OLIGO,
            state=Construct([Segment('P7 amplification primer', P7_PRIMER.sequence, 'p7', inferred=True)]),
            inferred=True,source=pcr_guide)
  mix = g.input(key+'_pcr_mix', 'KAPA HiFi polymerase supply; guide reference is HiFi HotStart ReadyMix',
                MaterialKind.MOLECULAR, inferred=True, source=pcr_guide)
  pol = g.product(key+'_polymerase', 'Source KAPA HiFi activity', MaterialKind.CATALYST)
  dntps = g.product(key+'_pcr_dntps', 'Nucleotides in the guide-reference PCR mix', MaterialKind.MOLECULAR)
  buffer = g.product(key+'_pcr_buffer', 'Buffer in the guide-reference PCR mix', MaterialKind.CONDITION)
  g.react(key+'_pcr_components', 'Identify the constituents of one PCR supply',
          StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (pol, dntps, buffer),
          changes_molecule=False, source=pcr_guide)
  g.declare_reviewed_scope((mix.id, key+'_pcr_components'), pcr_guide)
  cycles = g.input(key+'_pcr_cycles', '8–16 KAPA HiFi cycles', MaterialKind.CONDITION)
  ligated_top = Construct(ligation_eluate.state.strands['ligated top'].segs,
                          name='Ligated TruSeq-arm strand')
  amplified = Construct(list(ligation_eluate.state.strands['ligated top'].segs),
                        name='INFERRED — amplified TruSeq single-index ' + key + ' library')
  lib = g.product(key+'_library', 'INFERRED — amplified ' + key + ' library',
                  MaterialKind.LIBRARY, state=amplified, inferred=True, source=TRUSEQ_SOURCE)
  residual = g.product(key+'_pcr_residual', 'Original ligated templates and carrier after copying',
                       MaterialKind.MOLECULAR, state=ligation_eluate.state)
  g.react(key+'_pcr', 'Amplify the recovered ' + key + ' ligation from P5 and P7', StepKind.PCR,
          ((ligation_eluate, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
           (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
           (dntps, InputRole.NUCLEOTIDES), (buffer, InputRole.CONDITION),
           (cycles, InputRole.CONDITION)), (lib, residual),
          geometry=PCRGeometry.exact(ligated_top, P5_PRIMER, P7_PRIMER, statement=(
              'INFERRED — the KAPA Library Amplification Primer Mix amplifies libraries flanked by '
              'P5 and P7. Its primers anneal to the outer ends of the TruSeq adapter arms, so '
              'fragments with an adapter at each end are copied. The kit sheet does not print '
              'the primer sequences; the drawn primers are the standard P5 and P7 outer ends.')),
          source=guide)
  g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                           'Copying does not erase original templates or carrier; their recovery after cleanup is unassigned.'))
  post_pcr_source = 'KAPA Hyper Prep KR0961 v2.15, §5 Post-amplification Cleanup'
  post_pcr_beads = g.input(key+'_post_pcr_beads', 'Guide post-amplification SPRI cleanup',
                           MaterialKind.SELECTION, inferred=True, source=post_pcr_source)
  recovered_library = g.product(key+'_clean_library', 'Recovered amplified '+key+' library eluate',
                                MaterialKind.LIBRARY, state=amplified, inferred=True)
  post_pcr_waste = g.product(key+'_post_pcr_waste', 'Removed SPRI cleanup fractions',
                            MaterialKind.WASTE)
  g.react(key+'_post_pcr_cleanup', 'INFERRED — recover the amplified '+key+' library',
          StepKind.CLEANUP, ((lib,InputRole.TEMPLATE),(post_pcr_beads,InputRole.SELECTION)),
          (recovered_library,post_pcr_waste), changes_molecule=False,source=post_pcr_source)
  g.discard(post_pcr_waste,'The guide retains the cleared eluate.')
  g.declare_reviewed_scope((post_pcr_beads.id,key+'_post_pcr_cleanup',cycles.id),post_pcr_source)
  retained_libraries.append(allocate_library_qc(g, key, recovered_library, size_assay, concentration_assay))
 pooled = g.product('pooled_library', 'Study sequencing pools containing the independently indexed libraries; lane assignments open',
                    MaterialKind.LIBRARY, state=retained_libraries[-1].state, inferred=True)
 g.react('library_pool', 'Contribute quantified input and pulldown libraries to study sequencing pools',
         StepKind.POOL, tuple((stock, InputRole.TEMPLATE) for stock in retained_libraries),
         (pooled,), changes_molecule=False)
 submitted = g.product('hiseq_library', 'TSA-seq pool submitted for HiSeq acquisition',
                       MaterialKind.LIBRARY, state=pooled.state)
 g.react('submit_hiseq', 'Submit the quantified and pooled library for HiSeq SBS',
         StepKind.GENERIC, ((pooled, InputRole.TEMPLATE),), (submitted,), changes_molecule=False,
         source='Published TSA-seq Methods, PMC6219710 JATS 260')
 g.declare_reviewed_scope(('submit_hiseq', submitted.id), 'Published TSA-seq Methods, PMC6219710 JATS 260')
 g.sequence(submitted, SequencingPlan(submitted.state, SEQ_PRIMERS, acquired_roles=('Read 1',),
                                    read_lengths={'Read 1': REPORTED_CYCLES},
                                    read_uses={'Read 1': 'include'},
                                    unassigned_roles=('Index 1 (i7)',),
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
 g.cover_source_item(SourceCoverage(
     'native_indexed_library_geometry', 'modelled', 'pulldown_ligate',
     'Reviewed 2026-12-20: published Methods (PMC6219710 JATS 260), KAPA KR0961 v2.15 '
     '(adapter design and library amplification) and the SON condition 1 archive reads. '
     'Standard Illumina TruSeq single-index adapters and P5/P7 amplification primers are drawn '
     'as inferred vendor chemistry with the KAPA kit named (user rule 2026-12-20). The archived '
     'Read 1 read-through equals the 3′ dA plus the TruSeq indexed-adapter arm. The study index '
     'members and index-read cycles remain unassigned.'))
 return g


def render_page():
    graph = protocol_graph()
    states = graph.materials
    route = Workflow(MolecularState('INFERRED — dA-tailed streptavidin-pulldown DNA',
                                    tuple(states['pulldown_tailed'].state.rows())),
                     track_graph=False)
    for caption, material in (
        ('INFERRED — TruSeq indexed adapters join the dA-tailed ends', 'pulldown_adapted'),
        ('INFERRED — P5 and P7 primers copy the adapter-flanked fragment', 'pulldown_clean_library'),
    ):
        state = states[material]
        view = state.state if not isinstance(state.state, Construct) else Scene.duplex(
            list(state.state), label=state.state.name)
        route.react(caption, view.rows(), name=state.label)
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return '\n'.join((
        head(TITLE), f'<main class="wrap"{complete}>', f'<h1>{TITLE}</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · {SOURCE}</p>',
        info('SON-localized tyramide labelling enriches DNA near nuclear speckles. '
             'The selected condition provides pulldown and matched input libraries. '
             'Mapped pulldown and input reads give the enrichment signal used to infer proximity to '
             'the SON-labelled compartment. <a href="#sequencing-readout">Sequencing readout</a>. '
             'INFERRED: the paper names KAPA Hyper Prep and six-base indexed adapters but prints no '
             'adapter or primer sequence; the TruSeq single-index adapter and P5/P7 primers are drawn '
             'as standard vendor chemistry, supported by TruSeq read-through in the deposited reads.'),
        '<h2>Selected pulldown molecular route</h2>',
        '<p>Sonicated DNA is split into a 10% matched input and a streptavidin capture. Captured '
        'DNA carrying tyramide-biotin is released, recovered, end-repaired and dA-tailed; the input '
        'follows the same library chemistry. Those steps change no drawn sequence and are shown in '
        'the full preparation below. The route starts from the dA-tailed pulldown DNA.</p>',
        workflow_panel(route, cls='long'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<details><summary>Full SON pulldown and matched input preparation</summary>',
        protocol_graph_panels(graph, private_preview=not graph.publishable), '</details>',
        '<details><summary>Adapter-like interval seen in deposited reads</summary>',
        info(SEQUENCING_INTRO), info(MATCHED_ARCHIVE), '</details>',
        SequencingReadout(
            'hiseq_library',
            caption='INFERRED — TruSeq single-index pulldown or input library',
            note=(f'The Methods report {REPORTED_CYCLES} instrument cycles. Both SON condition 1 '
                  'pulldowns and their shared input store fixed 100-base single-end reads on HiSeq 2000. '
                  'The six-base adapter index distinguishes the libraries; its member and index-read '
                  'cycles are not reported.'),
        ).render(graph),
        '</main>',
    ))


REVIEWED=('label_time','dna_extract_condition','dna_precipitate_condition','wash_capture_condition','rnase_a','digest_rna','dna_extract_again_selection','dna_extract_again','dna_precipitate_selection','dna_precipitate','cells','peroxidase_quench','quench_peroxidase','wash_quench_selection','wash_quench','antibody','immunostain','wash_stain_selection','wash_stain','hrp','tyramide','label','wash_label_selection','wash_label','reversal','release','dna_extract_selection','dna_extract','sonication','sonicate','split_input','beads','capture','wash_capture_selection','wash_capture','capture_release','release_pulldown','pulldown_extraction_solvent','extract_pulldown','glycogen','pulldown_precipitation','recover_pulldown','input_adapters','input_ligase','input_ligate','input_forward','input_reverse','input_polymerase','input_pcr','input_library','pulldown_adapters','pulldown_ligase','pulldown_ligate','pulldown_forward','pulldown_reverse','pulldown_polymerase','pulldown_pcr','pulldown_library')
