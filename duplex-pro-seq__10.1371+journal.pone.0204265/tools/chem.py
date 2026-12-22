"""Duplex Pro-Seq targeted droplet route from the published PLOS ONE article and S2 Figure."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import (DetailView, DepositedReadLayout, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, SourceCoverage, SourceItem, SequencingPlan, Terminal, Disposition)
from chemdraw import MolecularState, Scene, Segment, Workflow, complement_segments, panel, revcomp
from pcr import PCRGeometry

TITLE='Duplex Proximity Sequencing — targeted droplet route'
PCR_PRIMER_EXCEPTIONS = {
    'pcr': ('PMC6168144 Methods name gene-specific Index 1 and Index 2 forward primers (25 nM each) '
            'and gene-specific reverse primers (50 nM each) for the multiplex panel. S1 Table gives '
            'only the GRCh38 target coordinates, and S2 Fig shows only their regional layout: a '
            'linking region before the target on each forward primer and the universal-reverse '
            'region on the reverse primer. No gene-specific primer sequence is printed.'),
}
AUTHORITY='Published PLOS ONE 2018 PMC6168144, Results and Methods, and the original S2 Figure (doi:10.1371/journal.pone.0204265.s005).'
INITIAL='Source non-denatured plasma cfDNA preparation, desired genomic template copies selected; never predenatured to discard duplex pairing'
READOUT=('The published custom Read 1, index and Read 2 primer sequences are not printed. '
         'S2 Fig places the index primers on the two linking regions and the Read 2 primer on '
         'the copied universal-reverse region. Sampled deposited reads start at the target '
         'bases next to these regions. No source assigns Index 1 or Index 2 to a particular '
         'printed arm. Doubly-seeded index checks and mixed-base masking are computational '
         'selections, not physical purification.')
DROPLET_COUNT_NOTE = ('The published Methods print the droplet yield as “approximately 8,000,0000” '
                      'per sample. That grouping fits neither 8,000,000 nor 80,000,000, and '
                      'no other published location gives the count. The model does not use a '
                      'droplet number, so the intended value and mean droplet volume stay open.')
DEPOSIT = 'https://www.ebi.ac.uk/biostudies/studies/S-BSST191'
DEPOSIT_RUN = '170515_M01171_0134_000000000-D2LBV'
OBSERVED_CYCLES = (('Read 1', 71), ('Index 1 (i7)', 86), ('Index 2 (i5)', 86), ('Read 2', 82))
S2_SOURCE = 'Published S2 Figure, doi:10.1371/journal.pone.0204265.s005, final product and sequencing primer regions'

from illumina import P7,P5
# The first printed arm is 3prime-to-5prime; reversal, not reverse complementation, gives ordering orientation.
LINKED_LEFT_3TO5='AGTCAACGTCGTCTTCTTCCACATCTAGAGCCACCAGCGGCATAGTAA'
LINKED_RIGHT_5TO3=P5+'TCCCTCCTATCATGGACAC'
UNIVERSAL_REVERSE=P7+'GCGACGGTTAGACGAACGGTACG'
def linked_arms_5to3():return (LINKED_LEFT_3TO5[::-1],LINKED_RIGHT_5TO3)
def inventory_chemistry(label):
    return {'linker':'Sp9 PEG','connection':'5prime-to-5prime','arms_5to3':linked_arms_5to3()} if 'two-arm5primePEG' in label else None
def inventory_state(label):
    sc=Scene()
    if 'two-arm5primePEG' in label:
        for name,seq in zip(('left arm','right arm'),linked_arms_5to3()):
            sc.strand(name,[Segment(name,seq,note='Source two-arm inventory; both5prime ends joined by nonnucleotide Sp9 PEG, not a DNA concatemer')],mod5='PEG Sp9')
        return sc
    if 'universalreverse400nM' in label:
        sc.strand('reverse',[Segment('universal reverse',UNIVERSAL_REVERSE)]);return sc
    return None

def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('geometry','[source geometry unassembled]',placeholder=True)]);return sc

def linked_product_view(*, paired=False):
    view = Scene()
    reverse_tail = UNIVERSAL_REVERSE[len(P7):]
    for arm, order in enumerate(linked_arms_5to3(), 1):
        strand = f'linked copy {arm}'
        index_side = Segment(f'Linking interval {arm}', order[len(P5):])
        read2_side = Segment(f'Reverse-primer interval {arm}', revcomp(reverse_tail), inferred=True)
        parts = [
            Segment(f'P5 from linked primer {arm}', order[:len(P5)]),
            index_side,
            Segment(f'copied target {arm}', 'X' * 16, placeholder=True),
            read2_side,
            Segment(f'Copied P7 complement {arm}', revcomp(P7), inferred=True),
        ]
        view.strand(strand, parts, mod5='shared PEG Sp9',
                    label=f'INFERRED — arm {arm} of the linked complex')
        if paired:
            partner = complement_segments(parts)
            view.anneal(f'companion {arm}', partner, to=strand,
                        pair=(partner[-1].name, parts[0].name),
                        label=f'INFERRED — complementary strand on arm {arm}')
        # S2 brackets one custom index primer on each linking region, but no source
        # assigns Index 1 or Index 2 to a particular printed arm.
        view.mark(strand, index_side.name, 'Custom Read 1 / index primer region')
        if arm == 1:
            view.mark(strand, read2_side.name, 'Custom Read 2 primer region')
    view.note('linked copy 1', 'A single non-nucleotide bridge joins the two 5′ ends.')
    return view


def linked_primer_reference_contacts():
    view = Scene()
    for arm, full_order in enumerate(linked_arms_5to3(), 1):
        template = f'candidate amplicon {arm}'
        arm_name = f'PEG arm {arm}'
        p5 = Segment(f'PEG arm {arm} 5′ P5 region', P5, inferred=True)
        binding_tail = Segment(f'PEG arm {arm} 3′ tail', full_order[len(P5):], inferred=True)
        site = Segment(f'Conditional complementary linking site {arm}',
                       revcomp(binding_tail.top), inferred=True)
        view.strand(template, (
            Segment(f'Unassigned target sequence {arm}', 'XXXX', placeholder=True),
            site,
        ), label='Conditional target copy bearing a linking sequence')
        if arm == 2:
            view.blank(before=template)
        view.anneal(arm_name, (p5, binding_tail), to=template,
                    pair=(binding_tail.name, site.name), unpaired=(p5.name,), mod5='shared PEG Sp9')
    view.note('PEG arm 2', 'Both primers share the same 5′ PEG linker. The candidate pairing '
                           'windows are derived from the two known 3′ tails.')
    return view


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,oligos=(),*,state=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PCR,S.DEPROTEINIZATION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a),chemical_state=inventory_chemistry(a));inputs.append((o,R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind == S.PCR:
            kw['geometry'] = PCRGeometry.unavailable(
                x.state or unknown_scene(),
                reason='The emulsion contributes original plasma duplexes. The universal '
                'linked primers act on tag-bearing daughter molecules after the target '
                'primers act. The native gene-specific contacts remain unassigned.')
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label,condition):
        nonlocal x
        c=g.input(key+'_condition',condition,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key, label, result_label, source):
        nonlocal x
        retained = g.product(key+'_retained','Production preparation retained after analytical allocation',
                             K.MOLECULAR,state=x.state)
        aliquot = g.product(key+'_aliquot',label,K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(retained,aliquot),
                changes_molecule=False,source=source)
        measured = g.product(key+'_assay','Measured analytical material',K.QC)
        result = g.product(key+'_result',result_label,K.CONDITION)
        g.react(key+'_measure','Record the analytical measurement',S.GENERIC,
                ((aliquot,R.ANALYTE),),(measured,result),changes_molecule=False,source=source)
        g.mark_terminal(Terminal(measured.id,Disposition.QC,'Analytical material outside production.'))
        x=retained
        return result
    clean('extract', 'Extract and clean up plasma cfDNA',
          'Plasma spun at 2,000 g for 10 min at 4 °C; QIAamp Circulating Nucleic Acid Kit, '
          'two 100 µL 0.1× TE elutions (10 min, 20,000 g for 3 min); Monarch cleanup, '
          'eluted in 15 µL 0.1× TDTE')
    copy_source = 'Published Duplex Pro-Seq Methods, PMC6168144 lines 200–204.'
    copies = qc('copy_quant','Take an aliquot for COG5/ALB qPCR copy counting',
                'Measured genomic copies for selecting the droplet input',copy_source)
    g.declare_reviewed_scope(('input', 'extract_condition', 'extract', 'copy_quant', 'copy_quant_measure'), copy_source)
    recipe_source = 'Published Duplex Pro-Seq Methods, PMC6168144 lines 204–208.'
    primer_labels = (
        'Gene-specific index1 forward primer 25 nM; sequence unassigned',
        'Gene-specific index2 forward primer 25 nM; sequence unassigned',
        'Gene-specificreverse50nM, exact sequence unassigned',
        'Source universalreverse400nM, literal in note',
        'Source200nM two-arm5primePEGSp9-linked universal primer; literal orientation in note',
    )
    primers = tuple(g.input(f'pcr_oligo_{i}', label, K.OLIGO,
                            state=inventory_state(label), chemical_state=inventory_chemistry(label),
                            source=recipe_source)
                    for i, label in enumerate(primer_labels))
    polymerase = g.input('pcr_stock', 'Q5 Hot Start polymerase, 0.02 U/µL in the reaction', K.CATALYST, source=recipe_source)
    conditions = g.input('droplet_recipe', 'Q5 buffer and RDT stabilizer, with water to 40 µL',
                         K.CONDITION, source=recipe_source)
    nucleotides = g.input('droplet_dntps', '0.2 mM dNTPs in the droplet reaction',
                          K.MOLECULAR, source=recipe_source)
    prepared = g.product('droplet_ready', 'Undenatured plasma DNA with premixed PCR reagents',
                         K.MOLECULAR, state=x.state)
    g.react('assemble_droplet_mix', 'Mix plasma DNA and PCR reagents before partitioning', S.GENERIC,
            ((x, R.TEMPLATE), (copies, R.CONDITION), (polymerase, R.CATALYST),
             (conditions, R.CONDITION), (nucleotides, R.STRUCTURAL),
             *((primer, R.STRUCTURAL) for primer in primers)),
            (prepared,), changes_molecule=False, source=recipe_source)
    partition_source = 'Published Duplex Pro-Seq Methods, PMC6168144 line 210, droplet generation.'
    dropletizer = g.input('partition_stock', 'RainDrop Source with ThunderBolts consumables',
                         K.CONDITION, source=partition_source)
    targeted = g.product('partition_targeted', 'Droplets containing target duplex DNA',
                         K.MOLECULAR)
    other = g.product('partition_other', 'Droplets without target duplex DNA; background may remain',
                      K.MOLECULAR)
    g.react('partition', 'Partition the undenatured preparation into droplets',
            S.PARTITION, ((prepared,R.TEMPLATE),(dropletizer,R.CONDITION)),
            (targeted,other), changes_molecule=False,source=partition_source)
    g.declare_reviewed_scope((dropletizer.id, 'partition'), partition_source)
    # Both classes remain in the physical emulsion and enter PCR together.
    compartment_scene = Scene.duplex(
        [Segment('original plasma DNA', 'N' * 24, placeholder=True)],
        label='Representative target-bearing duplex in one droplet',
    )
    compartment_scene.strand('other droplet', [Segment('independent non-target compartment',
                             '[background or no DNA + primers]', placeholder=True)])
    compartment_scene.blank(before='other droplet')
    x = g.product('partition_product', 'Physical emulsion of both droplet classes',
                  K.MOLECULAR, state=compartment_scene)
    carried_primers = tuple(g.product(f'emulsified_primer_{i}', primer.label, K.OLIGO,
                                      state=primer.state, chemical_state=primer.chemical_state)
                            for i, primer in enumerate(primers))
    carried_polymerase = g.product('emulsified_polymerase', 'Q5 already present in droplets', K.CATALYST)
    carried_dntps = g.product('emulsified_dntps', 'dNTPs already present in droplets', K.MOLECULAR)
    g.react('carry_emulsion', 'Keep the PCR components in both droplet classes',
            S.GENERIC, ((targeted,R.TEMPLATE),(other,R.TEMPLATE)),
            (x, carried_polymerase, carried_dntps, *carried_primers),
            changes_molecule=False, source=recipe_source)
    cycled = g.product('pcr_product', 'PEG-linked complexes, unlinked strands and co-present material',
                       K.MOLECULAR, state=linked_product_view(paired=True),
                       inferred=True, source=S2_SOURCE)
    cycling = g.input('droplet_cycling', '98 °C for 30 s; 38 cycles of 98 °C for 10 s, '
                      '60 °C for 30 s and 72 °C for 30 s; 4 °C hold',
                      K.CONDITION, source=recipe_source)
    g.react('pcr', 'Amplify targets and extend the PEG-linked primers in each droplet', S.PCR,
            ((x, R.TEMPLATE), (carried_polymerase, R.CATALYST),
             (carried_dntps, R.STRUCTURAL), (cycling, R.CONDITION),
             *((primer, R.STRUCTURAL) for primer in carried_primers)),
            (cycled,), geometry=PCRGeometry.unavailable(
                x.state, reason='Native gene-specific contacts are unassigned. The universal '
                'linked primers act on tag-bearing daughter molecules after target-specific copying.'),
            source=recipe_source)
    g.declare_reviewed_scope(('assemble_droplet_mix', 'droplet_recipe', 'droplet_dntps',
                              polymerase.id, *(primer.id for primer in primers),
                              'carry_emulsion', cycling.id, 'pcr'), recipe_source)
    x = cycled
    g.annotate(DetailView(
        'pcr', 'INFERRED — linking contacts after target-specific copying',
        'The original S2 Figure shows different linking sequences on the two target-forward primers. '
        'The gene-specific primers first create the target amplicons that carry the linking '
        'sequences. The PEG-linked universal arms then extend from candidate complementary '
        'windows on those amplicons. Native footprints, target-specific bases and the '
        'complete PEG-linked product remain unresolved.',
        state=linked_primer_reference_contacts()))
    op('break','Break the emulsion',S.EXTRACTION,'RainDance destabilizer, 62.5 µL in total','Released linked complexes/unlinked DNA and emulsion remnants',state=x.state)
    clean('post_break', 'Recover the released DNA on beads',
          'AMPure XP at 0.8:1, eluted in 20 µL 0.1× TE')
    t7 = g.input('t7_exonuclease', 'T7 exonuclease, 6.7 U', K.CATALYST)
    recj = g.input('recjf_exonuclease', 'RecJf, 41.7 U', K.CATALYST)
    digest_conditions = g.input('digest_conditions', '1× NEBuffer 4, 37 °C for one hour',
                                K.CONDITION)
    digested_view = deepcopy(x.state)
    digested_view.strand('other DNA', [
        Segment('Exonuclease products and possible residual unlinked DNA', '[DNA products]', placeholder=True),
    ], label='Co-present material before bead cleanup')
    digested_view.blank(before='other DNA')
    digest = g.product('unlinked_digest_product', 'Linked-enriched preparation with digestion products',
                       K.MOLECULAR, state=digested_view)
    g.react('unlinked_digest', 'Treat unlinked DNA with T7 exonuclease and RecJf in one reaction',
            S.DIGESTION, ((x, R.TEMPLATE), (t7, R.CATALYST), (recj, R.CATALYST),
                          (digest_conditions, R.CONDITION)), (digest,))
    x = digest
    op('digest_inactivate', 'Heat-inactivate the nucleases',
       S.THERMAL_TREATMENT, '70 °C for 20 minutes',
       'Heat-treated preparation with digestion products still present', state=x.state)
    clean('digest_clean', 'Recover the linked-enriched library on beads',
          'AMPure XP at 1.6:1, eluted in 25 µL 0.1× TE')
    cleanup_source = 'Published Duplex Pro-Seq Methods, emulsion recovery and nuclease digestion, PMC6168144 lines 214–216.'
    g.declare_reviewed_scope(('break_stock', 'break', 'post_break_condition', 'post_break', t7.id, recj.id,
                              digest_conditions.id, 'unlinked_digest', 'digest_inactivate_stock',
                              'digest_inactivate', 'digest_clean_condition', 'digest_clean'),
                             cleanup_source)
    loading_source = 'Published Duplex Pro-Seq DNA sequencing, PMC6168144 line 220.'
    quant = qc('kapa','Take an aliquot for KAPA library quantification',
               'Measured library concentration for the loading target',loading_source)
    alkali = g.input('denature_stock', '18 µL library plus 2 µL of 1 N NaOH, 5 min at room temperature',
                     K.CONDITION, source=loading_source)
    linked_strands = g.product('denature_product', 'Representative PEG-linked library complex after denaturation',
                               K.MOLECULAR, state=linked_product_view())
    other_strands = g.product('denatured_companions', 'Co-present released complementary strands and other DNA',
                              K.MOLECULAR)
    g.react('denature', 'Denature the library strands',
            S.STRAND_SEPARATION, ((x, R.TEMPLATE), (alkali, R.CONDITION)),
            (linked_strands, other_strands), source=loading_source)
    phix = g.input('phix', 'Separately denatured PhiX, at 5% of the library concentration', K.MOLECULAR, primary=True,
                   source=loading_source)
    pool_view = deepcopy(linked_strands.state)
    pool_view.strand('other DNA', [Segment('Unassigned DNA companions', '[DNA]', placeholder=True)])
    pool_view.strand('PhiX', [Segment('Independent PhiX fragments', '[PhiX]', placeholder=True)])
    pool_view.blank(before='other DNA')
    pool_view.blank(before='PhiX')
    pool = g.product('phix_pool', 'Physical loading pool containing library strands and PhiX',
                     K.MOLECULAR, state=pool_view)
    g.react('phix_add', 'Add denatured PhiX to the library preparation',
            S.POOL, ((linked_strands, R.TEMPLATE), (other_strands, R.TEMPLATE), (phix, R.TEMPLATE)),
            (pool,), source=loading_source, changes_molecule=False)
    x = pool
    op('neutralize', 'Neutralize the denatured pool', S.QUENCHING,
       '2 µL of 1 N HCl', 'Neutralized library and PhiX mixture', state=x.state)
    ht1 = g.input('ht1', 'Illumina HT1 buffer', K.CONDITION)
    diluted = g.product('loading_mix', '600 µL MiSeq loading pool at 5.5 pM library concentration',
                        K.LIBRARY, state=x.state)
    g.react('loading', 'Dilute the neutralized pool for loading', S.GENERIC,
            ((x,R.TEMPLATE),(ht1,R.CONDITION),(quant,R.CONDITION)), (diluted,),
            changes_molecule=False,source=loading_source)
    instrument = g.input('miseq', 'Illumina MiSeq', K.CONDITION, source=loading_source)
    library = g.product('library', 'Prepared Duplex Pro-Seq pool at MiSeq loading',
                        K.LIBRARY, state=diluted.state)
    g.react('submit_miseq', 'Load the pool on the MiSeq',
            S.GENERIC, ((diluted, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
            changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope(('kapa', 'kapa_measure', alkali.id, 'denature', phix.id, 'phix_add',
                              'neutralize_stock', 'neutralize', ht1.id, 'loading',
                              instrument.id, 'submit_miseq', library.id),
                             loading_source)
    g.sequence(library,SequencingPlan(
        # The study acquires Index 2 before turnaround and the Read 2 cycles.
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)', 'Read 2'),
        read_uses={
            'Read 1': 'Overlap the target interval of Read 2',
            'Index 1 (i7)': 'Check the first expected linking-sequence signal for cluster selection',
            'Index 2 (i5)': 'Check the second expected linking-sequence signal before turnaround',
            'Read 2': 'Overlap the target interval of Read 1',
        },
        limitation=READOUT,
        deposited_reads=(DepositedReadLayout(
            f'S-BSST191 run {DEPOSIT_RUN} (MolecularSensitivity MA1)', OBSERVED_CYCLES, DEPOSIT),),
    ))
    reviewed = ('Published PMC6168144 main text, S1-S3 Tables, S1-S3 Figures and the S4 Fig caption; '
                'superseded bioRxiv 163444v1 checked for identity only; BioStudies S-BSST191 run '
                'metadata and 20,000 leading reads of run ' + DEPOSIT_RUN + '.')
    g.add_source_item(SourceItem('gene_specific_primers', 'Gene-specific forward and reverse primers',
                                 reviewed))
    g.cover_source_item(SourceCoverage('gene_specific_primers', 'modelled', 'pcr'))
    g.add_source_item(SourceItem('sequencing_primer_contacts',
                                 'Custom Read 1, index and Read 2 primer regions and run cycles', reviewed))
    g.cover_source_item(SourceCoverage('sequencing_primer_contacts', 'modelled', 'submit_miseq'))
    g.add_source_item(SourceItem('linked_vendor_originals',
                                 'Predecessor methods and vendor originals for the selected route', reviewed))
    g.cover_source_item(SourceCoverage(
        'linked_vendor_originals', 'not applicable',
        reason='The Methods cite no predecessor library protocol. RainDance stabilizer and '
               'destabilizer, Q5, AMPure, T7 exonuclease, RecJf and KAPA quantification set '
               'conditions without contributing sequence. P5, P7 and the standard Read 1 primer '
               'are standard Illumina components.'))
    g.add_source_item(SourceItem('whole_genome_route', 'Whole-genome Pro-Seq (S1 Fig)',
                                 'Published S1 Figure, doi:10.1371/journal.pone.0204265.s004'))
    g.cover_source_item(SourceCoverage(
        'whole_genome_route', 'excluded',
        reason='S1 Fig describes a separate ligation and strand-displacement route. The paper '
               'reports data only from the targeted droplet route.'))
    return g


PAGE_FILE = 'duplex-pro-seq.html'


def render_page():
    from chemdraw import workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

    graph = protocol_graph()
    states = graph.materials
    route = Workflow(MolecularState('Representative plasma DNA duplex among the droplet classes',
                                    tuple(states['partition_product'].state.rows())),
                     track_graph=False)
    route.react('Copy the target and extend from both PEG-linked primers',
                states['pcr_product'].state.rows(), name='Representative linked target copies',
                note='Target-specific copying adds the two linking regions. The shared reverse primer '
                     'supplies the distal interval on successful linked copies.')
    route.react('Digest unlinked products and recover the enriched library',
                states['digest_clean_kept'].state.rows(), name='Retained PEG-linked material',
                note='The cleanup removes physically separated material. Residual DNA recovery is unassigned.')
    route.react('Denature the library and prepare the loading pool',
                states['denature_product'].state.rows(), name='Denatured PEG-linked complex',
                note='The 5′ PEG link stays covalent when the complementary strands separate.')
    cycles = dict(OBSERVED_CYCLES)
    return assemble_page(graph, (
        head('Duplex Proximity Sequencing'),
        '<main class="wrap" data-protocol-complete="true"><h1>Duplex Proximity Sequencing</h1>',
        '<p>Duplex Pro-Seq amplifies each targeted plasma DNA duplex inside a droplet with two '
        'universal primers joined at their 5′ ends by a PEG spacer. The linked copies seed one '
        'MiSeq cluster, so the sequencer compares several copies of one starting template within '
        'that cluster. <a href="#sequencing-readout">Sequencing readout</a>.</p>'
        '<p><a href="https://doi.org/10.1371/journal.pone.0204265">Pel et al. 2018, PLOS ONE</a></p>',
        info('The final structure is INFERRED from the published S2 Figure and the printed universal '
             'primer orders. Gene-specific primer and custom sequencing-primer sequences are not '
             'published, so target bases are placeholders.'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(route, cls='long'),
        '<details><summary>PEG-linked primer contacts on the target copies</summary>',
        info(f'<a href="https://doi.org/10.1371/journal.pone.0204265.s005">{S2_SOURCE}</a>.'),
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full emulsion preparation, product recovery and loading</summary>',
        WorkflowSection('Droplet PCR to MiSeq loading'),
        '<h3>Published discrepancy: droplet count</h3>', f'<p>{DROPLET_COUNT_NOTE}</p>', '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — a PEG-linked complex with its S2 primer regions, beside co-present PhiX and other DNA in the loading pool.',
            note='The deposited runs acquire Read 1, both index reads and then Read 2. Index 2 is '
                 'read before turnaround, so both index primers anneal to the same template strand.',
            reads=(
                SourceRead('Read 1', cycles['Read 1'],
                           'Target from both linked copies, read with the two custom linking-region '
                           'primers plus the standard Read 1 primer', 'include'),
                SourceRead('Index 1 (i7)', cycles['Index 1 (i7)'],
                           'Target read from one custom linking-region primer; checked for the '
                           'expected sequence to select doubly-seeded clusters', 'undetermined'),
                SourceRead('Index 2 (i5)', cycles['Index 2 (i5)'],
                           'Target read from the other custom linking-region primer, before '
                           'turnaround; checked the same way', 'undetermined'),
                SourceRead('Read 2', cycles['Read 2'],
                           'Target from the shared reverse end, read with the custom Read 2 primer',
                           'include'),
            ),
            after_html='<p>The analysis keeps clusters that give the expected sequence in both '
                       'index reads. These doubly-seeded clusters contain copies of both linking '
                       'types. Read 1 and Read 2 overlap across each short amplicon.</p>'),
        '<p class="research-notes"><a href="01_duplex-pro-seq.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Both droplet classes enter the same emulsion',
      tuple(p.material for p in g.steps['carry_emulsion'].inputs),
      ('partition_targeted','partition_other'))
    c('PCR geometry points to the actual compartment view',
      g.steps['pcr'].geometry.template is g.materials['partition_product'].state, True)
    c('The premixed reaction is partitioned before droplet PCR',
      tuple(g.steps[key].inputs[0].material for key in ('partition', 'pcr')),
      ('droplet_ready', 'partition_product'))
    c('Unlinked digestion follows emulsion removal',g.steps['unlinked_digest'].inputs[0].material,'post_break_kept')
    c('Cleanup follows nuclease heat inactivation',
      (g.steps['digest_inactivate'].inputs[0].material, g.steps['digest_clean'].inputs[0].material),
      ('unlinked_digest_product', 'digest_inactivate_product'))
    c('Loading denaturation follows separate quantification',g.steps['denature'].inputs[0].material,'kapa_retained')
    c('Printed first arm is reversed not complemented',linked_arms_5to3()[0],'AATGATACGGCGACCACCGAGATCTACACCTTCTTCTGCTGCAACTGA')
    c('Printed second arm source transcription',linked_arms_5to3()[1],'AATGATACGGCGACCACCGAGATCTACACTCCCTCCTATCATGGACAC')
    c('Universal reverse source transcription',UNIVERSAL_REVERSE,'CAAGCAGAAGACGGCATACGAGATGCGACGGTTAGACGAACGGTACG')
    joined = g.materials['denature_product'].state
    paired = g.materials['pcr_product'].state
    c('Each retained PEG arm loses its separate complement at denaturation',
      (tuple(paired.strands), tuple(joined.strands)),
      (('linked copy 1', 'companion 1', 'linked copy 2', 'companion 2'),
       ('linked copy 1', 'linked copy 2')))
    c('Each retained linked copy has the copied universal reverse interval',
      tuple(''.join(part.top for part in strand.segs[-2:]) for strand in joined.strands.values()),
      (revcomp(UNIVERSAL_REVERSE), revcomp(UNIVERSAL_REVERSE)))
    c('PhiX mixed before neutralization',g.steps['neutralize'].inputs[0].material,'phix_pool')
    from checks import Source, have
    from storage import data_root
    reads = Source(data_root() / 'reads' / 'duplex-pro-seq__10.1371+journal.pone.0204265' / DEPOSIT_RUN
                   / 'Undetermined_S0_L001_R2_001.fastq.head20000',
                   'tools/sample_biostudies_runs.py; S-BSST191 leading Read 2 records')
    if have(c, reads, label='deposited Read 2 junctions'):
        seqs = reads.path.read_text().split('\n')[1::4]
        junctions = tuple(sum(revcomp(arm) in s for s in seqs) > 1000 for arm in linked_arms_5to3())
        c('Read 2 runs through each printed linking tail into the P5 complement', junctions, (True, True))
    c.report()
if __name__=='__main__':selftest()
