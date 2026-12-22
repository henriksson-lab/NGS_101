"""Protocol-owned, source-qualified incomplete preparation graph."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,revcomp,feature,complement_segments
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw = {}
 if kind == S.MAGIC:
  kw['reason'] = 'Known source operation; exact molecular states, ends and geometry not yet assembled.'
 if kind == S.GENERIC:
  kw['changes_molecule'] = False
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def bioanalyzer_qc(g, x, key, stage, source):
    kept = g.product(key + '_0', 'Retained library stock after assay allocation',
                     K.MOLECULAR, state=x.state)
    analytic = g.product(key + '_1', 'Separate library aliquot for Bioanalyzer QC',
                         K.QC, state=x.state)
    g.react(key, 'Reserve analytical material ' + stage, S.SPLIT,
            ((x, R.TEMPLATE),), (kept, analytic), changes_molecule=False, source=source)
    chip = g.input(key + '_chip', 'Agilent Bioanalyzer High Sensitivity DNA chip',
                   K.CONDITION, source=source)
    measured = g.product(key + '_measured', 'Analysed library aliquot', K.QC,
                         state=analytic.state)
    profile = g.product(key + '_profile', 'Measured DNA size profile', K.QC)
    assay = 'measure_' + key
    g.react(assay, 'Measure the allocated DNA size profile ' + stage,
            S.GENERIC, ((analytic, R.TEMPLATE), (chip, R.CONDITION)), (measured, profile),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Outside the production library.'))
    g.mark_terminal(Terminal(profile.id, Disposition.QC, 'Analytical size profile.'))
    g.declare_reviewed_scope((key, chip.id, assay), source)
    return kept


CONTROL_DNA = "TCACCGGGTGTAAATCAGCTTG"


def switched_reference(*, native=False):
    """Selected switched cDNA using the common oligos for the depicted preparation."""
    insert = 'N' * 20 if native else CONTROL_DNA
    copied = Segment('U2OS transcript-derived cDNA' if native else 'copied cel-miR-39',
                     revcomp(insert[:-1]), placeholder=native, inferred=True,
                     note='Schematic span. Native fragment lengths vary.' if native else '')
    return Construct([
        Segment("RT handle", DT_BODY),
        Segment("anchored RT primer poly(dT)", "T" * 30, inferred=True),
        Segment("terminal anchor", 'V' if native else revcomp(insert[-1]),
                placeholder=native, inferred=True),
        copied,
        Segment("selected switching junction", "CCC", inferred=True),
        Segment("copied TSO body", revcomp(TSO_BODY), inferred=True),
    ], "Representative switched first cDNA")


def strand_scene(reference):
    scene = Scene()
    scene.strand("cDNA", list(reference), label=reference.name)
    return scene


def pcr(g, precursor, reference, template, *, native=False):
    # Figure 2A and Methods use opposite names for the same two oligos.
    p5 = Construct([Segment("P5 arm", P5), Segment("TSO landing", TSO_BODY[:21])],
                   "P5 primer (Methods reverse)")
    p7 = indexed_forward()
    f = g.input("pcr_p0", p5.name, K.OLIGO, state=p5)
    r = g.input("pcr_p1", p7.name, K.OLIGO, state=p7)
    pcr_source = "Published CATS Materials and Methods, JATS line 162"
    mix = g.input("pcr_master_mix", "Source Qiagen Taq PCR master mix", K.MOLECULAR,
                  source=pcr_source)
    enzyme = g.product("pcr_enzyme", "Taq contribution in the master mix", K.CATALYST)
    nucleotides = g.product("pcr_mix_nucleotides", "Nucleotides in the same master mix", K.MOLECULAR)
    buffer = g.product("pcr_mix_buffer", "Buffer in the same master mix", K.CONDITION)
    g.react("pcr_mix_inventory", "Identify functions of the single PCR master-mix addition",
            S.GENERIC, ((mix,R.TEMPLATE),), (enzyme,nucleotides,buffer),
            changes_molecule=False,source=pcr_source)
    g.declare_reviewed_scope((mix.id,"pcr_mix_inventory"),pcr_source)
    for identifier, primer, stock, overlap, name in (
        ("pcr_first_copy", p5, f, len(TSO_BODY[:21]), "P5-initiated second cDNA"),
        ("pcr_index_copy", p7, r, len(DT_BODY), "P7-initiated indexed strand"),
        ("pcr_duplex_copy", p5, f, len(PCR_R), "Representative indexed duplex"),
    ):
        extension = PrimerExtension(reference, primer, overlap,
                                    "Selected copy in the same PCR using the source primer 3′ end.")
        reference = extension.product(name)
        state = reference if identifier == "pcr_duplex_copy" else strand_scene(reference)
        product = g.product(identifier + "_product", name + "; reaction companions remain",
                            K.MOLECULAR, state=state, chemical_state=reference)
        g.react(identifier, name, S.EXTENSION,
                ((precursor,R.TEMPLATE),(stock,R.STRUCTURAL),(enzyme,R.CATALYST),
                 (nucleotides,R.STRUCTURAL),(buffer,R.CONDITION)),
                (product,), geometry=extension)
        precursor = product
    geometry = PCRGeometry.exact(
        reference, PCRPrimer(p5.name, p5.top()), PCRPrimer(p7.name, p7.top()),
        statement="Both full primer sites are present in the representative derived duplex.",
    )
    product = g.product("pcr_product", "Amplified duplex class with reaction companions",
                        K.MOLECULAR, state=reference)
    inputs = ((precursor, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
              (enzyme, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION))
    if template == "RNA":
        lane = "R10" if native else "C39R"
        figure = f"Published Supplementary Figure S5A, {lane} lane"
        count = "19 PCR cycles for the R10 library" if native else "17 PCR cycles in the C39R control lane"
        cycles = g.input("pcr_cycles", count,
                         K.CONDITION, source=figure)
        inputs += ((cycles, R.CONDITION),)
        g.declare_reviewed_scope((cycles.id,), figure)
    g.react("pcr", "Accumulate indexed duplexes in the same source 100 µl PCR",
            S.PCR, inputs, (product,), geometry=geometry)
    return product


def finish(g,x,reference,limitation,template,*,native=False):
 if sp.locate(reference, CUSTOM_PRIMER, min_anneal=len(CUSTOM_PRIMER.seq)) is None:
  raise ValueError('Figure S4 custom primer does not pair across the selected library')
 acquisition_source = ("Published CATS Results and Deep Sequencing, PMC4179956 XML lines "
                       "102, 106 and 166, Figure 3A (R10), and Supplementary Figure 4 option 1")
 peer_sequence = Segment('Independent library strands', '[peer library strands]',
                         placeholder=True)
 peer_view = Scene()
 peer_view.strand('peer library', (peer_sequence,), label='Peer library identities and ends open')
 peer = g.input('miseq_peer_library',
                ('C39R synthetic control library' if native else
                 'R10 poly(A)-enriched RNA library' if template == 'RNA' else
                 'Circulating DNA library pool'),
                K.LIBRARY, state=peer_view, source=acquisition_source)
 pooled_state = deepcopy(x.state)
 pooled_state.strand('peer library', peer_view.strands['peer library'].segs,
                     label='Independent peer library in the same loading pool')
 pooled_state.blank('peer library')
 pooled = g.product('miseq_pool', 'MiSeq loading pool showing the selected library contribution',
                    K.LIBRARY, state=pooled_state, inferred=True)
 g.react('pool_miseq', 'Combine independently prepared libraries for acquisition',
         S.POOL, ((x,R.TEMPLATE),(peer,R.TEMPLATE)), (pooled,), changes_molecule=False,
         source=acquisition_source)
 lib=g.product('library','Selected contribution to the MiSeq sequencing pool',
               K.LIBRARY,state=pooled.state,inferred=True)
 custom = g.input('miseq_custom_primer', 'Figure S4 custom sequencing primer',
                  K.OLIGO, state=CUSTOM_SEQ, source=acquisition_source)
 miseq = g.input('miseq_run', 'MiSeq 50-cycle reagent kit; 77 cycles reported for the whole run',
                 K.CONDITION, source=acquisition_source)
 g.react('load_miseq','Load the denatured library and supply the custom MiSeq primer',S.GENERIC,
         ((pooled,R.TEMPLATE),(custom,R.STRUCTURAL),(miseq,R.CONDITION)),(lib,),changes_molecule=False,
         source=acquisition_source)
 # The R10 pool includes C39R. The plotted FastQC bin spans positions 70–74.
 # Its lower boundary supports a minimum, while the plot does not split the run cycles.
 minimum = {'Read 1': 70} if template == 'RNA' else {}
 if minimum:
  limitation = ('Published Figure 3A R10 shows nucleotide-content observations in the '
                '70–74 position bin for the R10 and C39R pool. This supports a '
                'lower bound of 70 bases on the custom-primed read. ' + limitation)
 g.sequence(lib, SequencingPlan(
     library=reference, primers=(CUSTOM_PRIMER,), acquired_roles=('Read 1',),
     read_lengths=minimum, read_length_basis='minimum' if minimum else '',
     unassigned_roles=('Read 2', 'Index 1 (i7)', 'Index 2 (i5)'),
     read_uses={'Read 1': 'include'},
     limitation=limitation))
 g.declare_reviewed_scope((peer.id, 'pool_miseq', custom.id, miseq.id, 'load_miseq', lib.id), acquisition_source)
 g.declare_reviewed_scope(
     ('column_condition', 'column', 'gel_condition', 'gel', 'gel_extraction_condition',
      'gel_extraction',
      'dilute_for_denaturation_stock', 'dilute_for_denaturation',
      'loading_naoh', 'denature_load', 'loading_dilution', 'dilute_to_load'),
     'Published CATS Materials and Methods, tissue/library preparation and Deep Sequencing; '
     'QIAquick Spin Handbook 03/2008 pp. 18–19 and PureLink Quick Gel Extraction March 2011.')
 g.declare_reviewed_scope(
     ('template', 'tail_stock', 'tail', 'rt_primer', 'primer_preheat', 'preincubate_primer',
      'smartscribe', 'rt_nucleotides', 'rt_mix_conditions', 'first_synthesis',
      'tso', 'switch', 'rt_stop_heat', 'rt_stop', 'rt_transfer', 'pcr_p0', 'pcr_p1',
      'pcr_first_copy', 'pcr_index_copy', 'pcr_duplex_copy', 'pcr'),
     'Published CATS Materials and Methods, optimized library preparation, Figure 2 and '
     'Supplementary Figure 4. Selected known control and conditional primer-derived copy classes.')
 if template == 'RNA':
  g.add_source_item(SourceItem(
      'control_gel_recovery', 'Preparative gel recovery of the selected RNA library',
      'Supplementary Figure S5A shows the R10 and C39R gel lanes '
      'and separate post-extraction Bioanalyzer profiles. Exact excision boundaries remain open.'))
  g.cover_source_item(SourceCoverage('control_gel_recovery', 'modelled', 'gel'))
 g.add_source_item(SourceItem(
     'miseq_custom_read', 'MiSeq custom-primed acquisition',
     'Published Deep Sequencing reports 77 run cycles. Supplementary Figure 4 identifies '
     'the custom Read 1 primer. This source item covers that priming and reported read role. '
     'The exact Read 1 length and any index or Read 2 acquisition remain unassigned.'))
 g.cover_source_item(SourceCoverage('miseq_custom_read', 'modelled', 'load_miseq'))
 return g

from illumina import P5,P7,TRUSEQ_READ2,TRUSEQ_SMALL_RNA_RA5
SOURCE='Published2014PMC4179956main68–82/154–166 and actualpublishedSI FigS1–S4/oligopatterns;twooriginals. Selected optimized5primeBiotin TSO8, not all TSO blocking controls. RNA/DNA are branches ofone method.'
DT_BODY=TRUSEQ_READ2[13:]
TSO_BODY=TRUSEQ_SMALL_RNA_RA5
PCR_F=P7+'CGTGAT'+TRUSEQ_READ2
PCR_R=P5+TSO_BODY[:21]
CUSTOM_SEQ=TSO_BODY+'GGG'
CUSTOM_PRIMER = sp.SeqPrimer('Read 1', 'Figure S4 CATS custom primer', CUSTOM_SEQ)
def dt_primer():
 s=Scene();s.strand('one-base anchoredRTprimer',[Segment('source adapter',DT_BODY),Segment('source dT30','T'*30),Segment('sourceVanchor','V',placeholder=True)]);return s

def blocked_tso():
 s=Scene();s.strand('source TSO8',[Segment('source DNA adapter body',TSO_BODY),Segment('source RNA guanosines','GGG',note='Exact source3prime rGrGrG, not three DNA dGs')],mod5='Biotin');return s

def indexed_forward():
 return Construct([
     Segment("P7 arm", P7),
     Segment("six-base sample index", "CGTGAT",
             feature=feature("cats_sample_index", "sample_index", "fixed")),
     Segment("Read 2 body", TRUSEQ_READ2),
 ], "P7 primer (Methods forward)")

def graph_for_template(template,rt_aliquot=1,*,native=False):
 if template not in {'RNA','DNA'}:raise ValueError('Explicit source RNA/DNA branch required')
 if native and template != 'RNA':raise ValueError('The selected R10 preparation is RNA.')
 if rt_aliquot not in {1,10}:raise ValueError('Source permits1ul or10ul RT aliquot; actual chosen route required')
 sample = 'R10 poly(A)-enriched U2OS RNA' if native else f'Synthetic cel-miR-39 {template}'
 g=ProtocolGraph('CATS — '+sample,authority=SOURCE,representation='published_instance')
 body = 'N' * 20 if native else CONTROL_DNA.replace('T', 'U') if template == 'RNA' else CONTROL_DNA
 insert = Segment('Fragmented U2OS RNA' if native else 'Full-length synthetic cel-miR-39 control',
                  body, placeholder=native,
                  note='Schematic span. Native fragment lengths vary.' if native else '')
 initial = Scene()
 initial.strand('template', (insert,), label=sample)
 x = g.input('template', sample, K.MOLECULAR, primary=True, state=initial)
 if native:
  pnk_source = 'Published CATS Results line 94, Methods line 162 and Supplementary Figure S5A, R10.'
  pnk = g.input('r10_pnk', 'T4 polynucleotide kinase', K.CATALYST, source=pnk_source)
  competent = Scene()
  competent.strand('template', (insert,), label='INFERRED — tail-compatible RNA fragment', mod3='OH')
  repaired = g.product('r10_end_repaired', 'R10 RNA with a tail-compatible 3′ end',
                       K.MOLECULAR, state=competent, inferred=True)
  g.react('r10_end_repair', 'Prepare a 3′ hydroxyl on the selected RNA fragment',
          S.END_REPAIR, ((x,R.TEMPLATE),(pnk,R.CATALYST)), (repaired,), source=pnk_source)
  g.declare_reviewed_scope((pnk.id,'r10_end_repair'),pnk_source)
  x = repaired
 tailed = Scene()
 tailed.strand('template', (insert, Segment('3′ tail of variable length', '[poly(A)]',
                                           placeholder=True)), label=f'Tailed {sample}')
 tail_source = 'Published CATS Materials and Methods, optimized library preparation, JATS line 162'
 enzyme = g.input('tail_stock', 'E. coli poly(A) polymerase' if template == 'RNA' else 'TdT',
                  K.CATALYST, source=tail_source)
 nucleotide = g.input('tail_nucleotide', 'ATP for the RNA tail' if template == 'RNA' else 'dATP for the DNA tail',
                      K.MOLECULAR, source=tail_source)
 condition = g.input('tail_buffer', 'PAP buffer' if template == 'RNA' else 'TdT buffer',
                     K.CONDITION, source=tail_source)
 inputs = [(x,R.TEMPLATE),(enzyme,R.CATALYST),(nucleotide,R.STRUCTURAL),(condition,R.CONDITION)]
 if template == 'RNA':
  inhibitor = g.input('tail_inhibitor','Recombinant RNase inhibitor in the RNA tailing reaction',
                      K.MOLECULAR,source=tail_source)
  inputs.append((inhibitor,R.STRUCTURAL))
  g.declare_reviewed_scope((inhibitor.id,),tail_source)
 tailed_product = g.product('tail_product','Polyadenylated template and co-present reaction material',
                            K.MOLECULAR,state=tailed)
 g.react('tail','Append a 3′ tail to the selected template',S.TAILING,inputs,
         (tailed_product,),source=tail_source)
 heat = g.input('tail_heat_stop','65 °C for 20 min' if template == 'RNA' else '70 °C for 10 min',
                K.CONDITION,source=tail_source)
 x = g.product('tail_heat_stopped','Tailed template after polymerase heat inactivation',
               K.MOLECULAR,state=tailed_product.state)
 g.react('terminate_tailing','Heat-inactivate the tailing enzyme before RT priming',
         S.THERMAL_TREATMENT,((tailed_product,R.TEMPLATE),(heat,R.CONDITION)),(x,),
         changes_molecule=False,source=tail_source)
 g.declare_reviewed_scope((nucleotide.id,condition.id,heat.id,'terminate_tailing'),tail_source)
 primer = g.input('rt_primer', 'Anchored poly(dT) primer at 100 nM for the selected 1 ng input',
                  K.OLIGO, state=dt_primer())
 preheat = g.input('primer_preheat', 'First-Strand RT buffer containing DMSO; 72 °C then 42 °C',
                   K.CONDITION)
 prepared = g.product('prepared_template', 'Tailed substrate and anchored primer after preincubation',
                      K.MOLECULAR, state=x.state)
 g.react('preincubate_primer', 'Preincubate the tailed substrate with anchored poly(dT)',
         S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (preheat, R.CONDITION)),
         (prepared,), changes_molecule=False)
 enzyme = g.input('smartscribe', 'SmartScribe RT component of the added master mix', K.CATALYST)
 nucleotides = g.input('rt_nucleotides', 'dNTPs in that RT master mix', K.MOLECULAR)
 conditions = g.input('rt_mix_conditions', 'First-Strand RT buffer, DTT and RNase inhibitor in the mix',
                      K.CONDITION)
 reference = switched_reference(native=native)
 first_strand = Construct(list(reference)[:-2], name='INFERRED — selected cDNA before template switching')
 y = g.product('first_copy', 'First-copy DNA, original templates, primers and other reaction components',
               K.MOLECULAR, state=strand_scene(first_strand), inferred=True)
 retained = g.product('retained_smartscribe', 'SmartScribe retained in the same tube after first synthesis',
                      K.CATALYST)
 g.react('first_synthesis', 'Copy the selected fragment from the anchored primer',
         S.REVERSE_TRANSCRIPTION if template == 'RNA' else S.EXTENSION,
         ((prepared, R.TEMPLATE), (enzyme, R.CATALYST), (nucleotides, R.STRUCTURAL),
          (conditions, R.CONDITION)), (y, retained))
 tso=g.input('tso','Source later1ul10uM5primeBiotinTSO8; three3primeRNAguanosines; no5primeblockedbiotintemplate added',K.OLIGO,state=blocked_tso())
 switched_state = strand_scene(reference)
 if template == 'RNA':
  switched_state.note('cDNA', 'Independent original RNA may accompany the aliquot; hybrid and persistence are unresolved.')
 x=g.product('ts_product','Template-switched and unswitched first-copy DNA plus original templates, oligos, enzyme and other products',
             K.MOLECULAR,state=switched_state,chemical_state=reference)
 g.react('switch', 'Extend the selected cDNA by copying the template-switch oligo',
         S.TEMPLATE_SWITCHING, ((y,R.TEMPLATE),(tso,R.STRUCTURAL),(retained,R.CATALYST)), (x,))
 rt_source = 'Published CATS Materials and Methods, optimized library preparation (PMC4179956 XML text line 162)'
 stop_heat = g.input('rt_stop_heat', '70 °C for 10 minutes', K.CONDITION, source=rt_source)
 stopped = g.product('stopped_rt', 'Heat-terminated first-strand synthesis mixture',
                     K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
 g.react('rt_stop', 'Heat-terminate the template-switch reaction', S.THERMAL_TREATMENT,
         ((x, R.TEMPLATE), (stop_heat, R.CONDITION)), (stopped,),
         source=rt_source, changes_molecule=False)
 aliquot_label = ('Selected R10 cDNA aliquot for PCR. The study describes 1 or 10 µL transfers.'
                  if native else f'Source {rt_aliquot} µL RT product to PCR')
 used = g.product('rt_transfer_0', aliquot_label,
                  K.MOLECULAR, state=stopped.state, chemical_state=stopped.chemical_state)
 rest = g.product('rt_transfer_1', 'Untransferred RT stock', K.MOLECULAR,
                  state=stopped.state, chemical_state=stopped.chemical_state)
 g.react('rt_transfer', 'Transfer the source RT aliquot to PCR', S.SPLIT,
         ((stopped, R.TEMPLATE),), (used, rest), changes_molecule=False, source=rt_source)
 g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                          'Untransferred RT stock volume and fate are open.'))
 x=pcr(g, used, used.chemical_state, template, native=native)
 column_source = 'CATS published Methods line 162; QIAquick Spin Handbook 03/2008, pp. 19–20'
 binding = g.input('column_buffer_pb', 'Kit-reference Buffer PB', K.CONDITION,
                   source=column_source, inferred=True)
 load_mix = g.product('column_load_mix', 'PCR products in kit-reference DNA binding buffer',
                      K.MOLECULAR, state=x.state, inferred=True)
 g.react('prepare_qiaquick_column', 'INFERRED — mix the PCR products with Buffer PB before loading',
         S.GENERIC, ((x,R.TEMPLATE),(binding,R.CONDITION)), (load_mix,),
         changes_molecule=False, source=column_source)
 g.declare_reviewed_scope((binding.id, 'prepare_qiaquick_column'), column_source)
 x=cleanup(g,'column',load_mix,'Source QIAquick PCR purification; class-specific recovery remains open')
 if not native:
  x = bioanalyzer_qc(g, x, 'column_bioanalyzer', 'after column purification',
                     'Published CATS Figure 2B, Agilent Bioanalyzer profiles of the 5 pg controls')
 gel_source = ('Published CATS Supplementary Figure S5A, R10 and C39R lanes' if template == 'RNA'
               else 'Published CATS Materials and Methods, JATS line 162')
 gel_label = ('Preparative 4% agarose gel, C39R band just below the 200 bp marker'
              if template == 'RNA' and not native else 'Preparative 4% agarose gel')
 gel = g.input('gel_condition', gel_label, K.SELECTION, source=gel_source)
 selected = g.product('gel_selected', 'Excised DNA-bearing agarose fraction',
                      K.MOLECULAR, state=x.state)
 excluded = g.product('gel_excluded', 'Other agarose fractions', K.WASTE)
 g.react('gel', 'Select library DNA from the preparative agarose gel', S.SELECTION,
         ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded),
         changes_molecule=False, source=gel_source)
 g.discard(excluded, 'Outside the gel slice selected for extraction.')
 x = cleanup(g, 'gel_extraction', selected,
             'Recover the selected DNA with the PureLink gel extraction column')
 x = bioanalyzer_qc(g, x, 'bioanalyzer', 'after preparative gel extraction', gel_source)
 reference = x.state
 x = op(g, 'dilute_for_denaturation', x, 'Dilute the library to 5 nM before denaturation',
        S.GENERIC, 'Library dilution; diluent composition unresolved', state=reference)
 alkali = g.input('loading_naoh', '0.2 N NaOH for five minutes', K.CONDITION)
 strands = []
 loading = Scene()
 for key, parts in (('forward', list(reference)),
                    ('reverse', complement_segments(list(reference)))):
  scene = Scene()
  scene.strand(key, parts, label='Representative separated library strand')
  loading.strand(key, parts, label='Representative unpaired library strand')
  strands.append(g.product('loading_'+key, 'Library '+key+' strand class', K.MOLECULAR,
                           state=scene))
 g.react('denature_load', 'Alkaline-denature the diluted library', S.STRAND_SEPARATION,
         ((x, R.TEMPLATE), (alkali, R.CONDITION)), strands)
 dilution = g.input('loading_dilution', 'Final dilution to 11 pM', K.CONDITION)
 x = g.product('loading_library', 'Diluted denatured library before MiSeq loading',
               K.MOLECULAR, state=loading)
 g.react('dilute_to_load', 'Dilute the denatured library shortly before MiSeq loading',
         S.GENERIC, (*((strand, R.TEMPLATE) for strand in strands), (dilution, R.CONDITION)), (x,),
         changes_molecule=False)
 return finish(g, x, reference,
               'The Methods report 77 run cycles and a custom Fig. S4 primer. Exact read '
               'and index cycle allocations are open. The representative switching junction '
               'can vary. CGTGAT is the sample index on the printed PCR oligo.',
               template, native=native)

def protocol_graph():
    return graph_for_template('RNA', native=True)
PAGE_FILE = 'cats.html'


def render_page():
    from protocol_views import SequencingReadout

    graph = protocol_graph().require_publishable()
    control = graph_for_template('RNA')
    readout = SequencingReadout(
        'library',
        caption='INFERRED — custom Read 1 contact on the retained R10 library',
        note='The custom Read 1 primer reads into cDNA copied from fragmented, '
             'poly(A)-enriched U2OS RNA. The study trims adapter and tail bases, '
             'then maps the remaining sequence to the human genome and transcriptome. '
             'The printed PCR primer carries a six-base sample index.',
    )
    return ''.join((
        head('CATS — endogenous R10 RNA library'),
        '<main class="wrap" data-protocol-complete="true"><h1>CATS — endogenous R10 RNA library</h1>',
        '<p><a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From fragmented U2OS RNA to the retained library</h2>',
        '<p>End repair allows poly(A) tailing of the selected fragment. The anchored '
        'primer contributes one PCR handle, and template switching adds the other. '
        'The representative molecule uses a conditional switching junction. '
        'Gel recovery retains the indexed DNA, which separates into strands for MiSeq loading.</p>',
        protocol_graph_panels(graph, first_view=(
            ('tail_product', 'template'),
            ('ts_product', 'prepared_template'),
            ('pcr_product', 'rt_transfer_0'),
            ('gel_extraction_kept', 'column_kept'),
            ('library', 'gel_extraction_kept'),
        )),
        readout.render(graph),
        '<details><summary>MiSeq settings and the R10 pool</summary>',
        '<p>The R10 acquisition also contained an independently prepared synthetic C39R '
        'control. The study reports co-acquisition and leaves the exact mixing stage open. '
        'The 50-cycle MiSeq v2 reference guide lists 75 total cycles. The study reports '
        '77 run cycles and leaves the reagent revision and allocation open.</p>',
        '</details>',
        '<details><summary>Independent synthetic C39R control</summary>',
        workflow_panel(workflow_from_protocol_graph(control, 'gel_extraction_kept',
                                                   stop_steps={'rt_transfer'}), reference=True),
        '</details>',
        '<details><summary>Sizing of the gel-recovered library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'bioanalyzer_measured',
                                                    stop_steps={'gel_extraction'})),
        '</details>',
        '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();r=protocol_graph();d=graph_for_template('DNA',10);c('RNAcopies useRT, DNAcopy usesextension', (r.steps['first_synthesis'].kind,d.steps['first_synthesis'].kind),(S.REVERSE_TRANSCRIPTION,S.EXTENSION));c('TSO followsfirstcopy',r.steps['switch'].inputs[0].material,'first_copy');c('SmartScribeexternalstockaddedonceandretainedforTS',sum(i.material=='smartscribe' for step in r.steps.values() for i in step.inputs)==1 and r.steps['switch'].inputs[2].material=='retained_smartscribe',True);c('SmallRTaliquotretainsstock','rt_transfer_1' in r.terminals,True);c('TSO8 retains5primeBiotin',blocked_tso().strands['source TSO8'].mod5,'Biotin')
 plan = r.sequencing['library']
 c('R10 positional plot sets a minimum for the pooled custom-primed read',
   (plan.read_lengths, plan.read_length_basis, plan.acquired_roles, plan.unassigned_roles),
   ({'Read 1': 70}, 'minimum', ('Read 1',), ('Read 2', 'Index 1 (i7)', 'Index 2 (i5)')))
 c('The native RNA variant models the documented custom acquisition', r.publication_problems(), [])
 from presentation_audit import sequencing_end_problems
 c('The open production endpoint supports both illustrated R10 library ends',
   sequencing_end_problems(render_page()), [])
 src=Source(sources_root()/'cats__10.4161+rna.29304'/'rna.29304_PMC4179956.xml.txt','Publishedmain162wholePCRprimerbodies')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('BothwholePCRprimerssourceexact',all(x in t for x in (PCR_F,PCR_R)),True)
 si=Source(sources_root()/'cats__10.4161+rna.29304'/'rna.29304_supp_rna-11-817-s01.pdf.txt','PublishedSI TSO8/FigS4')
 if have(c,si,label='PublishedSI'):
  t=''.join(si.path.read_text().split());c('WholeBiotinTSOwith3RNAguanosinessourceexact','Biotin-'+TSO_BODY+'rGrGrG' in t,True);c('Customprimerliteralverified',CUSTOM_SEQ.lower() in t.lower(),True)
 c.report()
if __name__=='__main__':selftest()
