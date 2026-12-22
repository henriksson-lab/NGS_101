"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, oligo, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from dumbbell import Dumbbell
import illumina as il
import seqprimers as sp
from page import head, info
from protocol_views import deposited_read_layouts

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, condition=None):
    reagent = g.input(ident + '_condition', condition or source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.LIBRARY if template.kind is K.LIBRARY else K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page
    g = protocol_graph().require_publishable()
    plan = g.sequencing['submitted_library']
    return assemble_page(g, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info('Pu-seq maps ribonucleotides that a steric-gate polymerase mutant left in fission yeast '
             'genomic DNA. Alkali cuts the backbone 3′ of each ribonucleotide, so the downstream DNA '
             'fragment starts with a 5′-OH at the base after it. A dUTP copy and a uracil-loop adapter '
             'let USER destroy everything except the original strand, whose 5′ end becomes the start '
             'of Read 1. <a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — ' + STANDARD_BASIS + ' Genomic bases are placeholders; one illustrative A '
             'follows the ribonucleotide.'),
        AnnotationSlot.INTRO,
        '<h2>From the ribonucleotide cleavage to the indexed library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'submitted_library')),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('submitted_library', note=READ_NOTE,
                          caption='INFERRED — NEBNext single-indexed Pu-seq library and read directions'),
        '<details><summary>Matched fission yeast archive records and source limits</summary>',
        info(READOUT), deposited_read_layouts(plan), info(CAVEAT), '</details>',
        '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p>',
        '</main>',
    ))

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,additional=()):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role))+tuple(additional),(product,),**kw)
    return product


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))



HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
# P5 ends in ACAC, the first four bases of TruSeq Read 1; the universal primer shares them.
READ1_AFTER_P5 = il.NEBNEXT_UNIVERSAL_PRIMER[len(il.P5):]
assert il.P5 + READ1_AFTER_P5 == il.NEBNEXT_UNIVERSAL_PRIMER and il.TRUSEQ_READ1.endswith(READ1_AFTER_P5)
OPENED = il.NEBNEXT_USER_OPENED
I7_FEATURE = feature('puseq_i7', 'sample_index', 'unknown')
STANDARD_BASIS = ('Standard NEBNext chemistry drawn under the 2026-12-20 rule: the Pu-seq Methods name '
                  'the NEBNext Ultra kit and multiplexing index primers, and the companion Nature '
                  'Protocols method names E7370S, the uracil-loop NEBNext adapter and the E7335 '
                  'multiplex oligos. Adapter and primer bases follow the NEB E7335 component orders.')
ASSEMBLY_REVIEW = (
    'Reviewed 2026-12-22: the NSMB version of record (user download) Methods match the author '
    'manuscript; the Nature Protocols companion (nprot.2015.116, user download) Fig. 3, Reagents and '
    'Steps 31–48 name E7370S, the NEBNext hairpin adapter with a uracil at its apex and E7335 '
    'universal and index primers, and show USER opening the loop and destroying the dU copy before '
    'PCR. These standard vendor parts are drawn inferred under the 2026-12-20 rule; the study index '
    'member remains a stated read limitation.')


def hairpin_oligo():
    """NEBNext Adaptor for Illumina, standard vendor order, inferred."""
    p = il.NEBNEXT_HAIRPIN_DU_POS
    n = HAIRPIN.stem_len
    seq = HAIRPIN.sequence
    end = len(seq) - HAIRPIN.overhang_3_len
    return Construct([
        Segment('5′ stem', seq[:n], 'r2', inferred=True),
        Segment('Read 2-side loop', seq[n:p], 'r2', inferred=True),
        Segment('dU', seq[p:p + 1], 'w1', inferred=True),
        Segment('Read 1-side loop', seq[p + 1:end - n], 'r1', inferred=True),
        Segment('3′ stem', seq[end - n:end], 'r1', inferred=True),
        Segment('3′ dT', HAIRPIN.overhang_3, inferred=True),
    ], name='INFERRED — NEBNext uracil-loop adapter')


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


def opened_strand(original):
    return (Segment('5′ opened adapter arm', OPENED.right_arm, 'r1', inferred=True),
            *original, Segment('insert dA', 'A', inferred=True),
            Segment('3′ opened adapter arm', OPENED.left_arm, 'r2', inferred=True))


def sequencing_primers():
    return (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


def final_library(original):
    lib = Construct([
        Segment('P5', il.P5, 'p5', inferred=True),
        Segment('Read 1 arm', READ1_AFTER_P5, 'r1', inferred=True),
        *original, Segment('insert dA', 'A', inferred=True),
        Segment('Index 1 / Read 2 arm', il.INDEX1_PRIMER, 'r2', inferred=True),
        Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
        Segment('P7 arm complement', il.P7_RC, 'p7', inferred=True),
    ], name='INFERRED — NEBNext single-indexed Pu-seq library')
    problems = sp.verify(lib, sequencing_primers(), tuple(p.role for p in sequencing_primers()))
    if problems:
        raise ValueError('invalid Pu-seq library: ' + '; '.join(problems))
    return lib


READ_NOTE = ('Read 1 starts at the 5′ end of the original strand, the base immediately 3′ of the '
             'hydrolysed ribonucleotide. Read 2 reads the opposite insert end, which was trimmed to '
             'where the random-primed copy began. The i7 index identifies the sample in the pool.')


PAGE_FILE='pu-seq.html'
TITLE='Pu-seq'
NOTES='01_pu-seq.html'
SOURCE=('Daigaku et al. NSMB 22:192 (2015), doi:10.1038/nsmb.2962, version-of-record Methods, Library '
        'production and sequencing and Analysis of polymerase usage (identical to author manuscript '
        'EMS61634); published SI MOESM16; companion Keszthelyi et al. Nat Protoc 10:1786 (2015), '
        'doi:10.1038/nprot.2015.116, Fig. 3, Reagents and Steps 18–61.')
CAVEAT=('The defining Methods name the NEBNext Ultra kit and multiplexing index primers; the companion '
        'Nature Protocols method names E7370S, the uracil-loop NEBNext adapter and E7335 multiplex oligos. '
        'Adapter and primer bases are standard NEB orders drawn as inferred, and the study index member '
        'is not reported. The BioPrime random-octamer copy follows the defining article; the later '
        'protocol instead uses T4 DNA polymerase with NEB 2.1 buffer for size-selected DNA. The 3′ end '
        'of the original strand is trimmed during end repair to where the random-primed copy began, so '
        'Read 2 starts at an arbitrary internal position. No perfect copy removal or biological '
        'polymerase assignment is implied.')
READOUT = (
    'The defining Methods report 100-base paired HiSeq 2500 or 150-base paired NextSeq 500 reads. '
    'The archived Pol-ε and Pol-δ examples (GSM1519714 and GSM1519715) store fixed '
    '100-base mates recorded as HiSeq 2000. Index read settings are not reported.'
)
PU_RUNS = ('SRR1605684', 'SRR1605685')
@dataclass(frozen=True)
class RiboseCleavage:
    reference:str
    site:int
    def __post_init__(self):
        if not self.reference or set(self.reference)-set('ACGT') or type(self.site)is not int or not 0<=self.site<len(self.reference)-1:raise ValueError('explicit embeddedrNMP and downstreamfragment required')
    @property
    def upstream(self):return self.reference[:self.site+1]
    @property
    def downstream(self):return self.reference[self.site+1:]
    @property
    def upstream_end(self):return 'rNMP2′,3′cyclicphosphate class'
    @property
    def downstream_end(self):return '5′OH'
    def selected_complement(self):return revcomp(self.downstream).replace('T','U')

def select_source_input(g,key,current,label):
    selected=g.product(key+'_selected',label,K.MOLECULAR,state=current.state)
    rest=g.product(key+'_stock','Untransferred source material, if any; amount and later use unassigned',K.MOLECULAR,state=current.state)
    g.react(key,label,S.SPLIT,((current,R.TEMPLATE),),(selected,rest))
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source input allocation; no positive remaining amount or later use inferred.'))
    return selected

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    site = Segment('Illustrative A of the selected downstream fragment', 'A', inferred=True)
    flank = Segment('Unassigned downstream genomic interval', 'X' * 24, placeholder=True)
    selected_interval = (site, flank)
    precursor_view = Scene.duplex(
        (Segment('Upstream genomic DNA', 'X' * 12, placeholder=True),
         Segment('Embedded ribonucleotide of unassigned identity', 'N', placeholder=True),
         *selected_interval),
        on=site.name, label='Representative genomic ribonucleotide boundary',
    )
    cells=g.input('cells','Individual sourceearly-logS.pombe strains, rnh201 background/polymerasemutants not pooledbiologicaldefaults',K.MOLECULAR,state=pop('source genomicDNA with embeddedrNMP sites and othercellularmaterial'),primary=True)
    preparation = 'Published Pu-seq Methods, DNA preparation and sequencing (PMC4789492, line 115)'
    harvested = cleanup(g, 'harvest_cells', 'Harvest the early-log fission yeast by centrifugation',
                        cells, cells.state)
    x = op(g, 'extract', 'Extract genomic DNA using the QIAGEN 100/G Genomic-tip',
           S.EXTRACTION, harvested,
           precursor_view,
           'QIAGEN 100/G Genomic-tip. The exact study preparation and buffer stocks remain open.')
    g.declare_reviewed_scope(('cells', 'harvest_cells_condition', 'harvest_cells_step',
                              'extract_stock', 'extract'), preparation)
    x=select_source_input(g,'hydrolysis_input',x,'Take genomic DNA for alkaline treatment')
    naoh=g.input('naoh','Sodium hydroxide',K.MOLECULAR)
    hydrolyzed = Scene()
    hydrolyzed.strand('upstream product', precursor_view.strands['top'].segs[:2],
                      mod3='2′,3′ cyclic phosphate', label='Representative upstream rNMP-bearing product')
    hydrolyzed.strand('downstream product', selected_interval, mod5='OH',
                      label='Representative downstream DNA fragment')
    x=op(g,'alkali','Alkali cleaves the backbone 3′ of each embedded ribonucleotide',S.CHEMICAL_CONVERSION,x,hydrolyzed,'0.23 M NaOH final, 55 °C for 2 h',additional=((naoh,R.STRUCTURAL),))
    x=select_source_input(g,'gel_input',x,'Load part of the alkali-treated DNA for gel selection')
    x = cleanup(g, 'gel', 'Excise the 300–500 bp single-stranded DNA region from an acridine orange-stained gel',
                x, pop('Selected gel interval containing single-stranded DNA and gel matrix'),
                condition='2% TBE gel, 100 V for 2 h; 5 µg/mL acridine orange for 2 h; destain overnight in water')
    g.annotate(SourceDiscrepancy(
        'gel_step', 'Acridine orange staining concentration',
        (SourceClaim('Daigaku et al. NSMB 2015, Methods, Library production and sequencing',
                     'Acridine orange at a final concentration of 5 µg/ml for 2 h.'),
         SourceClaim('Keszthelyi et al. Nat Protoc 2015, Step 19A(ii)',
                     '0.5 µg/ml acridine orange solution (2,000× dilution in water from 10 mg/ml stock).')),
        'The model uses 5 µg/ml from the defining article.',
        'A 2,000× dilution of a 10 mg/ml stock is 5 µg/ml, so the printed 0.5 µg/ml disagrees with '
        'the protocol\'s own dilution and with the defining article.',
        'The stain concentration does not change the drawn molecules.'))
    selected_ssdna = Scene()
    selected_ssdna.strand('recovered ssDNA', hydrolyzed.strands['downstream product'].segs,
                           mod5='OH', label='Representative downstream DNA recovered from the 300–500 bp gel region')
    selected_ssdna.strand('co-recovered species', [role('Additional recovered DNA and other carryover')])
    x = cleanup(g, 'gel_extraction', 'Recover selected single-stranded DNA with NucleoSpin',
                x, selected_ssdna)
    x=select_source_input(g,'copy_input',x,'Take purified single-stranded DNA for the copy reaction')
    supplies=g.input('copy_supplies','Actual BioPrime/dNTP inventory; packaging, number of stocks and kit internals unassembled',K.MOLECULAR)
    copy_nt=g.product('copy_nt','Actual dATP,dCTP,dGTP,dUTP contribution; dTTP substituted by dUTP in source copy reaction',K.MOLECULAR)
    copy_enzyme=g.product('copy_enzyme','BioPrime Klenow fragment (DNA polymerase I large fragment)',K.CATALYST)
    octamer = Segment('random DNA octamer', 'NNNNNNNN', placeholder=True, inferred=True, length_bp=8)
    copy_priming=g.product('copy_priming','BioPrime random octamer pool; occupied priming sites unresolved',
                           K.OLIGO, state=mixture(('random primer pool', (octamer,))))
    copy_buffer=g.product('copy_buffer','Actual DNA-copy reaction-buffer class; recipe unreviewed',K.CONDITION)
    g.react('copy_components','Separate the BioPrime and dNTP supplies by function',S.GENERIC,((supplies,R.STRUCTURAL),),(copy_nt,copy_enzyme,copy_priming,copy_buffer),changes_molecule=False)
    original = tuple(x.state.strands['recovered ssDNA'].segs)
    copy_body = (replace(original[0], bottom='U'), original[1])
    copy_view = Scene.duplex(copy_body, on=site.name,
                             label='Representative original DNA paired with a dU-bearing copy')
    copy_view.note('bottom', 'One local A is chosen to demonstrate incorporation of dU. '
                   'Its actual sequence and coordinate remain open.')
    copy_view.strand('other species', [role('incomplete products, priming oligos and reaction remnants')])
    copied=g.product('copy_product','Original ssDNA with dU-bearing complementary DNA and incompletely copied/reagent classes; exact geometry unassembled',K.MOLECULAR,state=copy_view)
    g.react('copy', 'Random octamers prime a Klenow copy that carries dU in place of T',
            S.EXTENSION, ((x, R.TEMPLATE), (copy_nt, R.STRUCTURAL), (copy_enzyme, R.CATALYST),
                          (copy_priming, R.STRUCTURAL), (copy_buffer, R.CONDITION)), (copied,))
    x=copied
    x=cleanup(g,'copy_cleanup','Purify the copied duplex with AMPure XP',x,x.state)
    pico=g.product('picogreen','Source PicoGreen analytical allocation; amount/assay internals unassembled',K.QC)
    bio=g.product('bioanalyzer','Source Bioanalyzer analytical allocation; amount/assay internals unassembled',K.QC)
    all_dna=g.product('all_library_dna','ALL source20–60ng converted DNA after analytical allocations for library preparation',K.MOLECULAR,state=x.state)
    g.react('copy_qa_allocations','Set aside PicoGreen and Bioanalyzer aliquots; the rest enters library preparation',S.SPLIT,((x,R.TEMPLATE),),(pico,bio,all_dna))
    g.mark_terminal(Terminal(pico.id,Disposition.QC,'Analytical material is not production library input.'))
    g.mark_terminal(Terminal(bio.id,Disposition.QC,'Analytical material is not production library input.'))
    x=all_dna
    prepared_view = dA_tailed_scene(
        EndPreparedDuplex(Construct(copy_body), five_prime_phosphate=True,
                          overhang_inferred=True),
        label='Representative original DNA paired with a dU-bearing copy',
    )
    prepared_view.note('bottom', 'The copied strand contains dU at unassigned positions.')
    end_prep = g.input('end_prep_mix', 'NEBNext Ultra End Prep Enzyme Mix', K.CATALYST)
    end_buffer = g.input('end_repair_buffer', 'NEBNext Ultra End Repair Reaction Buffer', K.CONDITION)
    prepared = g.product('end_clean_product', 'Selected end-prepared duplex',
                         K.MOLECULAR, state=prepared_view)
    g.react('end_clean', 'INFERRED — polish, phosphorylate and dA-tail duplex DNA',
            S.END_REPAIR,
            ((x, R.TEMPLATE), (end_prep, R.CATALYST), (end_buffer, R.CONDITION)),
            (prepared,), source='Pu-seq Methods: Library production and sequencing; '
                                'NEBNext Ultra E7370 manual, Fig. 1 stage 2 and §1.')
    x = prepared
    adapter_source = ('Keszthelyi et al. Nat Protoc 2015 (nprot.2015.116) Fig. 3, Reagents and Steps 33–35; '
                      'Pu-seq Methods, Library production and sequencing; NEB E7335 component order')
    adapter_state = hairpin_oligo()
    donor = g.input('adapter', 'INFERRED — NEBNext Adaptor for Illumina, the uracil-loop hairpin',
                    K.ADAPTER, state=adapter_state, inferred=True, source=adapter_source)
    ligase = g.input('ligase', 'NEBNext Blunt/TA Ligase Master Mix', K.CATALYST, source=adapter_source)
    enhancer = g.input('ligation_enhancer', 'Diluted adapter and water in the ligation mix', K.CONDITION,
                       source=adapter_source)
    *insert, tail = x.state.strands['top'].segs
    hairpin = adapter_state.top()
    closed = Dumbbell(Construct(insert, name='Selected original DNA with its dU-bearing copy'),
                      hairpin, hairpin,
                      name='INFERRED — loop adapter sealed at both dA-tailed ends',
                      left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
                      insert_overhang=tail.top, adapter_overhang=hairpin[-1])
    ligated = g.product('ligated', 'Loop-adapter-sealed duplex with unligated DNA, free adapter and '
                        'reaction companions', K.MOLECULAR, state=closed, inferred=True)
    g.react('ligate', 'Seal a uracil-loop hairpin adapter to each dA-tailed end',
            S.LIGATION, ((x, R.TEMPLATE), (donor, R.STRUCTURAL), (ligase, R.CATALYST),
                         (enhancer, R.CONDITION)), (ligated,), source=adapter_source,
            geometry=reported_adapter_end(
                'NEBNext loop adapter', kind='cohesive', polarity='3-prime',
                terminal_sequence=hairpin[-1], body_sequence=hairpin[:-1], substrate_scenes=(x.state,),
                inferred=True,
                statement='The Nature Protocols method ligates the NEBNext hairpin adapter with a uracil '
                          'at its apex. Its 3′ dT pairs with the insert dA (standard NEB E7335 order, '
                          'inferred). The original strand 5′ end, phosphorylated during end preparation, '
                          'joins the adapter 3′ end.'))
    library_source = 'Pu-seq Methods (NSMB version of record), Library production and sequencing'
    beads = g.input('insert_selection_condition', 'AMPure XP for the 250–600 bp insert selection',
                    K.SELECTION, source=library_source)
    x = g.product('insert_selection', 'Retained adapter-sealed duplex selected for USER',
                  K.MOLECULAR, state=closed, inferred=True)
    excluded = g.product('insert_selection_waste', 'Material outside the retained size selection', K.WASTE)
    g.react('insert_selection_step', 'Select the 250–600 bp insert interval before USER', S.SELECTION,
            ((ligated, R.TEMPLATE), (beads, R.SELECTION)), (x, excluded),
            changes_molecule=False, source=library_source)
    g.discard(excluded, 'Physical size selection workup outside the sequencing library.')
    g.annotate(SourceDiscrepancy(
        'insert_selection_step', 'Insert size range of the adapter-ligated selection',
        (SourceClaim('Daigaku et al. NSMB 2015, Methods, Library production and sequencing',
                     'Insert selection of 250–600 bp with AMPure XP beads.'),
         SourceClaim('Keszthelyi et al. Nat Protoc 2015, Steps 36–46 heading and Timing section',
                     'The step heading gives ~250–6,000 bp and the Timing section ~250 to ~5,600 bp '
                     'for the same 0.35×/0.26× AMPure selection.')),
        'The model uses the 250–600 bp insert class of the defining article.',
        'A two-sided 0.35×/0.26× bead selection retains a few-hundred-base window, and the two '
        'Nature Protocols values disagree with each other, so both look like typographic errors.',
        'The exact retained size window of the archived libraries was not measured here.'))
    user_view = Scene()
    user_view.strand('selected original strand', opened_strand(original), label=
                     'Original strand with opened adapter arms at both ends')
    user_view.strand('copy fragments', [role('USER-cleaved fragments of the dU-bearing copy')],
                     label='Fragments of the copied strand')
    x = op(g, 'user', 'USER removes uracils, fragmenting the copy and opening both adapter loops',
           S.DIGESTION, x, user_view, 'NEBNext USER enzyme', K.CATALYST, R.CATALYST)
    pcr_source = ('Pu-seq Methods, Library production and sequencing; Nat Protoc 2015 Steps 47–48; '
                  'NEB E7335 component orders')
    f = g.input('primer_forward', 'INFERRED — NEBNext Universal PCR Primer for Illumina', K.OLIGO,
                state=universal_primer(), inferred=True, source=pcr_source)
    r = g.input('primer_reverse', 'INFERRED — NEBNext Index Primer; index member unassigned', K.OLIGO,
                state=index_primer(), inferred=True, source=pcr_source)
    master = g.input('pcr_master_mix', 'NEBNext High-Fidelity 2× PCR Master Mix', K.CATALYST,
                     source='Nat Protoc 2015 Step 47; NEBNext Ultra E7370 kit component')
    program = g.input('pcr_program', '13-cycle program after USER treatment',
                      K.CONDITION, source=library_source)
    amp = g.product('amp', 'Single-indexed copies of the original strand with USER fragments, '
                    'free primers and reagents until cleanup', K.LIBRARY, state=final_library(original),
                    inferred=True)
    contact = len(OPENED.left_arm) + 1
    g.react('pcr', 'Amplify the original strand with the universal and index primers', S.PCR,
            ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (master, R.CATALYST),
             (program, R.CONDITION)), (amp,), source=pcr_source,
            geometry=StrandPCRGeometry(
                x.state, (PCRStrandContact('selected original strand', r.id, r.state, contact),),
                'INFERRED — the index primer 3′ tract pairs across the opened Read 2-side arm and '
                'the insert dA of the original strand. The universal primer pairs with the copy of '
                'the opposite arm. The copied strand was fragmented by USER.', template_id=x.id))
    g.declare_reviewed_scope((
        beads.id, 'insert_selection_step', 'end_clean', 'adapter', 'ligate', 'user_stock', 'user',
        'primer_forward', 'primer_reverse', master.id,
    ), library_source + '; Nat Protoc 2015 Reagents and Steps 31–48 name E7370S and E7335.')
    g.declare_reviewed_scope((
        'hydrolysis_input', 'naoh', 'alkali_stock', 'alkali', 'gel_input',
        'gel_condition', 'gel_step', 'gel_extraction_condition', 'gel_extraction_step',
        'copy_input', 'copy_supplies', 'copy_components', 'copy', 'copy_cleanup_condition',
        'copy_cleanup_step', 'end_prep_mix', 'end_repair_buffer', 'ligase', 'ligation_enhancer',
    ), library_source + '; associated GSM1519714/GSM1519715 sample extraction scope')
    x = cleanup(g, 'library', 'Recover the final library by AMPure XP purification',
                amp, amp.state)
    acquisition_source = 'GSE62108 original GSM1519714/GSM1519715 with SRA SRX727119/SRX727120'
    instruments = g.input('illumina_platform', 'Illumina HiSeq 2000 in the matched fission yeast archive', K.CONDITION,
                          source=acquisition_source)
    submitted = g.product('submitted_library', 'Purified Pu-seq library at sequencing submission',
                          K.LIBRARY, state=x.state, inferred=True)
    g.react('submit_library', 'Submit the purified library for paired-end sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (instruments, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope(('copy_qa_allocations', program.id, 'pcr', 'library_condition',
                              'library_step'), library_source)
    g.declare_reviewed_scope((instruments.id, 'submit_library', submitted.id), acquisition_source)
    g.annotate(SourceDiscrepancy(
        'submit_library', 'Sequencing instrument of the archived libraries',
        (SourceClaim('Daigaku et al. NSMB 2015, Methods, Library production and sequencing',
                     '100-bp paired-end reads on HiSeq 2500 or 150-bp on NextSeq 500.'),
         SourceClaim('NCBI SRA SRX727119/SRX727120 (GSM1519714/GSM1519715)',
                     'Instrument recorded as Illumina HiSeq 2000 with 100/100-base mates.')),
        'The archive record is used for the selected Pol-ε and Pol-δ runs; the read layout '
        '(paired 100-base mates) agrees with the article.',
        'Submission metadata and article name different HiSeq models for the same read length.',
        'Which instrument produced each run cannot be settled from these records.'))
    g.sequence(submitted, SequencingPlan(
        library=submitted.state, primers=sequencing_primers(),
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 100, 'Read 2': 100},
        deposited_reads=tuple(DepositedReadLayout(
            run, (('Read 1', 100), ('Read 2', 100)), f'https://www.ncbi.nlm.nih.gov/sra/{run}'
        ) for run in PU_RUNS),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation=READOUT))
    g.add_source_item(SourceItem('historical_assembly','Historical NEBNext Ultra adapter and primer assembly and final publication applicability','The Nature Protocols nprot.2015.116 PDF redirects to the subscription preview. '
                          'The preview identifies Fig. 3 library preparation, but that image did not load. '
                          'The Daigaku Methods support the selected ligated fraction and delayed USER. '
                          'NEBNext edition, adapter order and occupied primer contacts remain unresolved.'))
    g.cover_source_item(SourceCoverage('historical_assembly', 'modelled', 'pcr', reason=ASSEMBLY_REVIEW))
    return g

def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();x=RiboseCleavage('ACGATCA',2);g=protocol_graph()
    c('HydrolyzedrNMP belongsupstream,notfirstdownstreambase',(x.upstream,x.downstream),('ACG','ATCA'))
    c('Alkalineendclassesaredistinct',(x.upstream_end,x.downstream_end),('rNMP2′,3′cyclicphosphate class','5′OH'))
    c('SelecteddUTPcopyiscomplementaryandphysicalU-bearing',x.selected_complement(),'UGAU')
    c('The sealed duplex carries the dU copy into insert selection',
      g.materials['insert_selection'].state.insert.segments[0].bottom, 'U')
    lib = g.materials['submitted_library'].state
    first = [s.name for s in lib.segments].index('Illustrative A of the selected downstream fragment')
    c('Read 1 arm abuts the downstream base and the amplified copy pairs it with DNA T',
      (lib.segments[first - 1].name, lib.segments[first].top, lib.segments[first].bottom), ('Read 1 arm', 'A', None))
    c('USERconsumesphysicallysizeselectedligatedDNA',g.steps['user'].inputs[0].material,'insert_selection')
    c('USER output keeps the original strand and the copy fragments',
      tuple(g.materials['user_product'].state.strands), ('selected original strand', 'copy fragments'))
    c('PCRusespostUSERpreparation',g.steps['pcr'].inputs[0].material,'user_product')
    c('Hydrolysis feeds actual10ug gel allocation',g.steps['gel_input'].inputs[0].material,'alkali_product')
    c('DNA-copy reaction consumes selected100ng',g.steps['copy'].inputs[0].material,'copy_input_selected')
    c('ALL post-QA20–60ng DNA feeds NEBNext without another loading remainder',g.steps['end_clean'].inputs[0].material,'all_library_dna')
    c('USER is supplied as an actual enzyme catalyst',(g.materials['user_stock'].kind,g.steps['user'].inputs[1].role),(K.CATALYST,R.CATALYST))
    c('Analytical fractions have QC fates',(g.terminals['picogreen'].disposition,g.terminals['bioanalyzer'].disposition),(Disposition.QC,Disposition.QC))
    c('Graph passes the publication contract',g.publication_problems(),[])
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    root = sources_root()/'pu-seq__10.1038+nsmb.2962'
    vor = Source(root/'user_nsmb.2962.pdf.txt', 'NSMB version of record, Library production and sequencing')
    if have(c, vor, label='Version of record'):
        t = ''.join(vor.path.read_text().split())
        c('VOR: USER only after the 250–600 bp insert selection',
          t.index('withoutUSERtreatment') < t.index('size-selectionofinsert(250–600bp)') < t.index('treatedwithUSERenzyme'), True)
        c('VOR: 13 PCR cycles with multiplexing index primers', 'PCR(13cycles)withmultiplexingindexprimers' in t, True)
    prot = Source(root/'user_puseq_nprot.2015.116.pdf.txt', 'Nat Protoc 2015 Reagents and Fig. 3 legend')
    if have(c, prot, label='Nature Protocols companion'):
        t = ''.join(prot.path.read_text().split())
        c('Nat Protoc names the E7335 multiplex oligos and E7370S kit', ('NEB#E7335' in t, 'E7370S' in t), (True, True))
        c('Nat Protoc: hairpin adapters carry a uracil at the apex', 'hairpinadaptersalsocontainauracilattheapex' in t, True)
    c.report()
