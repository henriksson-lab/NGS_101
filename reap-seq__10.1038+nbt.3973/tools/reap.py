"""Bounded REAP-seq library model from the published supplement.

The graph follows the selected human-cell assay through the native SPRI split.
The finishing operations of the 10x v1 RNA branch and native PCR geometry
remain source-review obligations.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp, panel,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition, ProtocolGraph, InputRole as R, MaterialKind as K,
    StepKind as S, SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, Terminal)
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from page import head, info
from protocol_views import deposited_read_layouts, render_annotations, sequencing_limitation
from protocol_model import role

PAGE_FILE = 'reap.html'
SOURCE = 'https://doi.org/10.1038/nbt.3973; published MOESM5, Discussion/Figs. 2-3/Tables 6-7'
S517 = 'GCGTAAGA'
AB_MOD5 = '/5AmMC6/'
AB_PRIMER = nx.READ1_PRIMER
R1_PRIMER = revcomp(il.TRUSEQ_READ2)
P5_INDEX_PRIMER = il.P5 + S517 + nx.READ1_PRIMER[:20]
P7_AS_WRITTEN = il.P7_RC  # Supplementary Table 6; do not silently relabel as canonical forward P7.
P5_AS_WRITTEN = il.P5
P7_FUNCTIONAL = revcomp(P7_AS_WRITTEN)  # Table 8 prints this orientation at the RT-primer 5' end
PCR_PRIMER_EXCEPTIONS = {
    'rna_cdna_amplification': (
        'Published Online Methods run the RNA branch by the 10x v1 manufacturer protocol. '
        'CG00026 Rev B §3 names the cDNA Primer Mix but prints no oligo sequences.'),
    'rna_reference_index_pcr': (
        'CG00026 Rev B §4.7 names the SI-PCR Primer and a Single Cell 3′ Sample Index stock '
        'without printed sequences; the study does not report its selected index.'),
}

# Source Fig. 2: 25 dA, reduced to 24 when the preceding antibody barcode ends in A.
def antibody_tag(barcode):
    if len(barcode) != 8 or set(barcode)-set('ACGT'):
        raise ValueError('Antibody barcode must be eight concrete DNA bases')
    return AB_PRIMER + barcode + 'A'*(24 if barcode.endswith('A') else 25)

# Table 7 specifies order and read directions. The occupied Table 6 P7 PCR
# primer contact remains open.
# Accordingly all reconstructed strand coordinates default to inferred.
def protein_library():
    def s(name, seq, tag=None, **kw):
        return Segment(name, seq, tag, inferred=True, **kw)
    return Construct([
        s('P5', il.P5, 'p5'),
        s('S517 sample index', S517, 'i5', feature=feature('reap.sample','sample_index','fixed')),
        s('Nextera Read 1', AB_PRIMER, 'r1'),
        s('antibody barcode', 'N'*8, 'cbc', placeholder=True,
          feature=feature('reap.antibody','feature_barcode','unknown')),
        s('poly(dA)', 'A'*25),
        s('UMI', 'N'*10, 'umi', placeholder=True, feature=feature('reap.umi','umi','random')),
        s('TruSeq Read 2 reverse complement', R1_PRIMER, 'r2'),
        s('10x v1 cell barcode', 'N'*14, 'cbc', placeholder=True,
          feature=feature('reap.cell','cell_barcode','unknown')),
        s('P7 reverse complement', il.P7_RC, 'p7'),
    ], name='INFERRED — REAP protein strand coordinates from published Table 7')

def reporter_oligo():
    """Antibody DNA label as printed in published Supplementary Fig. 2 and Online Methods."""
    core = list(protein_library())
    return Construct(core[2:5], name='Antibody DNA label (65-66 nt, 5′ amine-linked to antibody)')


def bead_oligo():
    """v1 bead primer order implied by Table 7 and the study's Table 8 bulk analogue.

    10x CG00026 Rev B names P7, the Read 2 site, a 14 bp barcode, a 10 bp randomer and
    poly-dT; published Table 7 fixes their order in the final library. Bases are the
    standard Illumina P7 and TruSeq Read 2 sequences and therefore inferred.
    """
    core = list(protein_library())
    return Construct([
        Segment('P7', il.P7, 'p7', inferred=True),
        Segment('10x v1 cell barcode', 'N' * 14, 'cbc', placeholder=True, feature=core[7].feature),
        Segment('TruSeq Read 2', il.TRUSEQ_READ2, 'r2', inferred=True),
        Segment('UMI', 'N' * 10, 'umi', placeholder=True, feature=core[5].feature),
        Segment('oligo-dT', 'T' * 25, inferred=True),
    ], name='INFERRED — v1 gel-bead primer (oligo-dT drawn as the 25-base tract of Table 7)')


def reporter_capture():
    """Bead primer annealed to the reporter poly(dA) and extended through the label."""
    from dataclasses import replace
    label = list(reporter_oligo())
    copied = [replace(seg, name=name) for seg, name in zip(
        complement_segments(label[:2]), ('antibody barcode copy', 'Nextera Read 1 copy'))]
    scene = Scene()
    scene.strand('reporter', label, label='Antibody DNA label', mod5=AB_MOD5)
    scene.anneal('bead', [*bead_oligo(), *copied], to='reporter', pair=('oligo-dT', 'poly(dA)'),
                 label='INFERRED — bead primer extended through the label')
    scene.note('reporter', 'The label 3′ end is drawn unextended. The source states the bead-primer '
                           'extension through the antibody barcode and Nextera arm.')
    return scene


def rna_library():
    """Standard v1 library order (CG00026 Rev B Step 5) with inferred Illumina sites."""
    core = list(protein_library())
    return Construct([
        core[0],
        Segment('v1 sample index', 'N' * 8, 'i5', placeholder=True, inferred=True,
                feature=feature('reap.rna_sample', 'sample_index', 'unknown')),
        Segment('TruSeq Read 1', il.TRUSEQ_READ1, 'r1', inferred=True),
        Segment('mRNA-derived cDNA', 'X' * 12, placeholder=True),
        Segment('oligo-dT-derived tract', 'A' * 25, inferred=True),
        *core[5:],
    ], name='INFERRED — REAP mRNA library in the standard v1 order')


def p7_primer():
    return Construct([Segment('P7 (priming orientation)', P7_FUNCTIONAL, 'p7', inferred=True)],
                     name='INFERRED — functional P7 primer')


def indexed_protein_primer():
    return Construct([
        Segment('P5 tail', P5_AS_WRITTEN, 'p5'),
        list(protein_library())[1],
        Segment('3′ indexed P5 footprint', P5_INDEX_PRIMER[-20:], 'r1'),
    ], name='Table 6 indexed P5 primer')


PRIMERS = (
    sp.custom('Read 1','Custom TruSeq Read 2 reverse-complement primer', R1_PRIMER, SOURCE),
    sp.custom('Index 1 (i7)','Custom Nextera Read 1 primer', AB_PRIMER, SOURCE),
    sp.custom('Read 2','Standard TruSeq Read 2',il.TRUSEQ_READ2,SOURCE,
              note='Table 7 calls this standard Read 2; identity derived from the represented opposite-strand site.'),
)
RNA_PRIMERS = tuple(sp.TRUSEQ[k] for k in ('R1', 'I1', 'I2', 'R2'))
RNA_LENGTHS = {'Read 1': 98, 'Index 1 (i7)': 14, 'Index 2 (i5)': 8, 'Read 2': 10}
I5 = sp.read_spec('Index 2 (i5)',8,'Sample index; standard primer and instrument orientation not resolved in this pass','demultiplex')
LENGTHS = {'Read 1':26,'Index 1 (i7)':8,'Read 2':10}

def protocol_graph():
    g = ProtocolGraph('REAP-seq — native labeling and partial library branches', authority=SOURCE)
    assay_source = ('Peterson et al., published article and Online Methods, REAP-seq assay, '
                    'UCSF version-of-record PDF pp. 1 and 5–6; 10x v1 kit named by the study')
    cells = g.input('assay_cells', 'Human cells selected for antibody and RNA measurement',
                    K.BIOLOGICAL, primary=True)
    reporter_antibodies = g.input('reporter_antibodies', 'Study DNA-barcoded antibodies',
                                  K.MOLECULAR, state=reporter_oligo(), source=assay_source)
    label_view = Scene()
    label_view.strand('reporter', list(reporter_oligo()), label='DNA label on a bound antibody',
                      mod5=AB_MOD5)
    labeled = g.product('labeled_cells', 'Labeled cells and unbound antibody barcodes',
                        K.BIOLOGICAL, state=label_view)
    g.react('label_assay_cells', 'Label cells with DNA-barcoded antibodies',
            S.BINDING, ((cells, R.TEMPLATE), (reporter_antibodies, R.STRUCTURAL)),
            (labeled,), changes_molecule=False, source=assay_source)
    wash = g.input('staining_wash_condition', 'Wash labeled cells to remove excess AbBs',
                   K.CONDITION, source=assay_source)
    washed = g.product('washed_assay_cells', 'Washed antibody-labeled cells', K.BIOLOGICAL,
                       state=label_view)
    unbound = g.product('unbound_antibody_barcodes', 'Wash fraction containing unbound AbBs', K.WASTE)
    g.react('wash_assay_cells', 'Remove excess unbound antibody barcodes',
            S.CLEANUP, ((labeled, R.TEMPLATE), (wash, R.CONDITION)),
            (washed, unbound), source=assay_source)
    g.discard(unbound, 'Physically removed during the study washes.')
    chromium = g.input('chromium_v1_partition', 'Chromium and 10x Single Cell 3′ v1 reagent kit',
                       K.CONDITION, source=assay_source)
    gem_view = Scene()
    gem_view.strand('reporter', list(reporter_oligo()), label='DNA label on a bound antibody',
                    mod5=AB_MOD5)
    gem_view.strand('bead', list(bead_oligo()), label='INFERRED — released v1 bead primer')
    gem = g.product('assay_gems', 'Partitioned cells and their bead-primer supply', K.MOLECULAR,
                    state=gem_view, inferred=True)
    other_partitions = g.product('other_assay_partitions', 'Other partition contents', K.MOLECULAR)
    g.react('partition_assay_cells', 'Load the labeled cells on the Chromium controller',
            S.PARTITION, ((washed, R.TEMPLATE), (chromium, R.CONDITION)),
            (gem, other_partitions), changes_molecule=False, source=assay_source)
    g.mark_terminal(Terminal(other_partitions.id, Disposition.UNRESOLVED,
                             'Individual partition occupancy outside the selected assay material is unassigned.'))
    bead_input = g.input('gem_bead_oligo', 'v1 bead oligo with cell barcode and UMI',
                         K.OLIGO, state=bead_oligo(), inferred=True, source=assay_source)
    rt_reagents = g.input('gem_reverse_transcriptase', 'Source v1 GEM RT enzyme supply',
                           K.CATALYST, source=assay_source)
    copied = g.product('gem_barcoded_products',
                       'Cell-barcoded antibody reporters (~155 bp), RNA-derived cDNA and unused '
                       'single-stranded primers and labels', K.MOLECULAR, state=reporter_capture(),
                       inferred=True)
    g.react('gem_reverse_transcription', 'Extend the bead primer through the captured antibody label',
            S.REVERSE_TRANSCRIPTION, ((gem, R.TEMPLATE), (bead_input, R.STRUCTURAL),
                                      (rt_reagents, R.CATALYST)), (copied,),
            reason='Bead oligo-dT anneals to the label poly(dA). The reverse transcriptase copies '
                   'the antibody barcode and Nextera arm while it reverse-transcribes mRNA in the '
                   'same droplet. The drawn molecule is the antibody reporter; cDNA, unused bead '
                   'primers (~114 nt) and free labels (65-66 nt) are co-present.',
            source=assay_source + '; published Supplementary Discussion and Fig. 3')
    silane = g.input('gem_silane_selection', '10x v1 post-GEM silane cleanup',
                     K.SELECTION, source=assay_source)
    mixed = g.product('silane_eluate', 'Recovered DNA after silane cleanup of broken droplets',
                      K.MOLECULAR, state=copied.state, inferred=True)
    removed = g.product('silane_rejected', 'Physical cleanup fractions outside the eluate', K.WASTE)
    g.react('gem_silane_cleanup', 'Recover barcoded DNA from the broken droplets',
            S.CLEANUP, ((copied, R.TEMPLATE), (silane, R.SELECTION)), (mixed, removed),
            source=assay_source)
    g.discard(removed, 'Physically removed during cleanup.')
    g.declare_reviewed_scope((
        cells.id, reporter_antibodies.id, 'label_assay_cells', wash.id, 'wash_assay_cells',
        chromium.id, 'partition_assay_cells', bead_input.id, rt_reagents.id,
        'gem_reverse_transcription', silane.id, 'gem_silane_cleanup',
    ), assay_source)
    spri = g.input('spri_beads', 'SPRIselect for the initial 0.6× separation', K.SELECTION,
                   source=assay_source)
    protein = g.product('protein_fraction',
                        'Short antibody-derived dsDNA in supernatant (~155 bp), with free ssDNA',
                        K.MOLECULAR, state=mixed.state, inferred=True)
    retained_cdna = Scene()
    retained_cdna.strand('cdna', [*bead_oligo(), Segment('first-strand cDNA', 'X' * 12, placeholder=True),
                                  Segment('first-strand 3′ end', 'X' * 6, placeholder=True)],
                         label='INFERRED — bead-primed first-strand cDNA')
    retained_cdna.note('cdna', 'The kit chemistry at the first-strand 3′ end is not printed in the v1 guide.')
    cdna = g.product('rna_fraction', 'Bead-retained longer RNA-derived cDNA (typically >500 bp)',
                     K.MOLECULAR, state=retained_cdna)
    g.react('spri_split', 'Separate short reporters from longer cDNA by SPRI size selection', S.SELECTION,
            ((mixed, R.TEMPLATE), (spri, R.SELECTION)), (protein, cdna), source=assay_source)
    guide = '10x Genomics CG00026 Rev B, sections 3.3–3.4'
    primers = g.input('rna_cdna_primer_mix', '10x v1 cDNA Primer Mix',
                      K.MOLECULAR, source=guide)
    forward = g.product('rna_cdna_forward', 'Forward priming role of the cDNA Primer Mix', K.OLIGO)
    reverse = g.product('rna_cdna_reverse', 'Reverse priming role of the cDNA Primer Mix', K.OLIGO)
    g.react('rna_cdna_mix_inventory', 'Represent the two priming roles of the same cDNA Primer Mix',
            S.GENERIC, ((primers, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    master = g.input('rna_cdna_master', '10x v1 Amplification Master Mix', K.CATALYST, source=guide)
    additive = g.input('rna_cdna_additive', '10x v1 cDNA Additive', K.CONDITION, source=guide)
    amplified_view = Scene.duplex([
        Segment('amplification-primer end', 'X' * 6, placeholder=True), *list(rna_library())[3:]],
        label='INFERRED — amplified full-length cDNA in the v1 order')
    amplified_view.note('top', 'The cDNA Primer Mix ends are not printed in the v1 guide.')
    amplified = g.product('rna_cdna_amplified', 'Amplified cDNA from the longer SPRI fraction',
                          K.MOLECULAR, state=amplified_view, inferred=True)
    g.react('rna_cdna_amplification', 'Amplify the retained RNA-derived cDNA',
            S.PCR, ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (master, R.CATALYST), (additive, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(
                cdna.state,
                reason='The guide identifies the mix but the primer orders and occupied contacts remain open.'),
            source=guide)
    beads = g.input('rna_cdna_cleanup_beads', 'SPRIselect cleanup stock', K.SELECTION, source=guide)
    recovered = g.product('rna_cdna_recovered', 'Recovered amplified cDNA for shearing',
                          K.MOLECULAR, state=amplified.state)
    rejected = g.product('rna_cdna_rejected', 'Excluded cleanup fraction', K.WASTE)
    g.react('rna_cdna_cleanup', 'Recover amplified cDNA by SPRI cleanup',
            S.CLEANUP, ((amplified, R.TEMPLATE), (beads, R.SELECTION)), (recovered, rejected),
            source=guide)
    g.discard(rejected, 'Excluded by the documented post-amplification cleanup.')
    selection_guide = SOURCE + '; Fig. 3; 10x Genomics CG00026 Rev B, sections 4.1–4.2'
    covaris = g.input('rna_shearing_conditions', 'Covaris acoustic shearing conditions',
                       K.CONDITION, source=selection_guide)
    sheared = g.product('rna_sheared', 'Sheared cDNA; the bead-end fragment that reaches the library is drawn',
                       K.MOLECULAR, inferred=True,
                       state=Scene.duplex(list(rna_library())[3:],
                                          label='INFERRED — 3′ bead-end cDNA fragment'))

    g.react('rna_shearing', 'Shear recovered cDNA before size selection', S.FRAGMENTATION,
            ((recovered, R.TEMPLATE), (covaris, R.CONDITION)), (sheared,), source=selection_guide)
    upper_beads = g.input('rna_upper_spri_beads', 'First SPRIselect addition', K.SELECTION,
                          source=selection_guide)
    supernatant = g.product('rna_sheared_supernatant', 'Transferred first SPRI supernatant',
                            K.MOLECULAR, state=sheared.state)
    upper_excluded = g.product('rna_upper_excluded', 'Excluded first bead fraction', K.WASTE)
    g.react('rna_upper_spri', 'Remove the first bead fraction and transfer the supernatant',
            S.SELECTION, ((sheared, R.TEMPLATE), (upper_beads, R.SELECTION)),
            (supernatant, upper_excluded), source=selection_guide)
    g.discard(upper_excluded, 'First beads discarded after supernatant transfer.')
    lower_beads = g.input('rna_lower_spri_beads', 'Second SPRIselect addition', K.SELECTION,
                          source=selection_guide)
    selected = g.product('rna_size_selected', 'Bead-retained, washed and eluted cDNA fragments',
                         K.MOLECULAR, state=supernatant.state)
    lower_excluded = g.product('rna_lower_excluded', 'Excluded second supernatant and washes',
                               K.WASTE)
    g.react('rna_lower_spri', 'Retain the second bead fraction, wash and elute the cDNA',
            S.SELECTION, ((supernatant, R.TEMPLATE), (lower_beads, R.SELECTION)),
            (selected, lower_excluded), source=selection_guide)
    g.discard(lower_excluded, 'Second supernatant and ethanol washes discarded.')
    g.declare_reviewed_scope((
        'rna_shearing_conditions', 'rna_shearing', 'rna_upper_spri_beads', 'rna_upper_spri',
        'rna_lower_spri_beads', 'rna_lower_spri'), selection_guide)
    end_guide = '10x Genomics CG00026 Rev B, §4.3; conditional v1 workflow comparator'
    end_buffer = g.input('rna_end_buffer', '10x v1 End Repair and A-tailing Buffer',
                         K.CONDITION, source=end_guide, inferred=True)
    end_enzyme = g.input('rna_end_enzyme', '10x v1 End Repair and A-tailing Enzyme stock',
                         K.CATALYST, source=end_guide, inferred=True)
    reference_insert = Construct(selected.state.strands['top'].segs)
    reference_ends = EndPreparedDuplex(
        reference_insert, five_prime_phosphate=False, overhang_inferred=True)
    repaired = g.product('rna_end_repaired', 'End-repaired RNA-derived DNA in the same reaction mixture',
                         K.MOLECULAR, inferred=True,
                         state=blunt_duplex_scene(reference_insert,
                                                  label='INFERRED — reference end-repaired cDNA'))
    g.react('rna_end_repair', 'INFERRED — end-repair size-selected RNA-derived cDNA',
            S.END_REPAIR, ((selected, R.TEMPLATE), (end_buffer, R.CONDITION), (end_enzyme, R.CATALYST)),
            (repaired,), source=end_guide)
    tailed = g.product('rna_a_tailed', 'A-tailed cDNA in the same end-preparation mixture',
                       K.MOLECULAR, inferred=True,
                       state=dA_tailed_scene(reference_ends,
                                             label='INFERRED — A-tailed v1 cDNA comparator'))
    carried_enzyme = g.product('rna_carried_end_enzyme',
                              'Catalytic contribution carried in the same reaction mixture',
                              K.CATALYST, inferred=True)
    g.react('rna_end_enzyme_carryover', 'Represent the end-preparation enzyme already in the tube',
            S.GENERIC, ((repaired, R.TEMPLATE),), (carried_enzyme,), changes_molecule=False,
            source=end_guide)
    g.react('rna_a_tail', 'INFERRED — A-tail the same mixture at the second incubation',
            S.TAILING, ((repaired, R.TEMPLATE), (carried_enzyme, R.CATALYST)), (tailed,),
            source=end_guide)
    g.declare_reviewed_scope(('rna_cdna_primer_mix', 'rna_cdna_mix_inventory', 'rna_cdna_master',
                              'rna_cdna_additive', 'rna_cdna_amplification', 'rna_cdna_cleanup_beads',
                              'rna_cdna_cleanup'), guide)
    g.declare_reviewed_scope(('rna_end_buffer', 'rna_end_enzyme', 'rna_end_repair', 'rna_end_enzyme_carryover', 'rna_a_tail'), end_guide)
    ligation_guide = '10x Genomics CG00026 Rev B, §4.4 p. 33; conditional 2016 v1 comparator'
    adaptor_view = Scene()
    adaptor_view.strand('R1 adapter stock', [role('Unknown v1 adapter strands and terminal chemistry')])
    adapter_stock = g.input('rna_ligation_adaptor', 'Reference R1 Adaptor Mix', K.ADAPTER,
                            state=adaptor_view, source=ligation_guide, inferred=True)
    ligase = g.input('rna_ligation_enzyme', 'Reference DNA ligase', K.CATALYST,
                     source=ligation_guide, inferred=True)
    buffer = g.input('rna_ligation_buffer', 'Reference ligation buffer and water', K.CONDITION,
                     source=ligation_guide, inferred=True)
    *carried_interval, _ = tailed.state.strands['top'].segs
    ligated_view = Scene.duplex([
        Segment('First adapter-bearing end interval', 'XXX...XXX', placeholder=True),
        *carried_interval,
        Segment('Opposite adapter-bearing end interval', 'XXX...XXX', placeholder=True),
    ], label='Inferred adapter-bearing cDNA interior')
    ligated_view.note('top', 'Both end intervals carry unresolved bases and strand extents. '
                      'The reference route supplies the adapter-attachment step.')
    rna_ligated = g.product('rna_adapter_ligated', 'Reference ligation mixture from RNA-derived cDNA',
                           K.MOLECULAR, state=ligated_view, inferred=True)
    g.react('rna_adapter_ligation', 'INFERRED — attach the v1 reference Read 1 adapter',
            S.LIGATION, ((tailed,R.TEMPLATE),(adapter_stock,R.STRUCTURAL),
                         (ligase,R.CATALYST),(buffer,R.CONDITION)), (rna_ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                'The guide specifies the R1 Adaptor Mix. The study-selected stock, exact adapter '
                'strand and cDNA contacts remain unresolved.', tailed.state, adapter_stock.state), source=ligation_guide)
    g.declare_reviewed_scope((adapter_stock.id,ligase.id,buffer.id,'rna_adapter_ligation'), ligation_guide)
    rna_retained = rna_ligated
    for cleanup_no, section in enumerate(('4.5', '4.6'), start=1):
        cleanup_source = (f'10x Genomics CG00026 Rev B §{section}; conditional v1 comparator; '
                          'Peterson et al., published Supplementary Figure 3')
        prefix = f'rna_post_ligation_{cleanup_no}'
        cleanup_stock = g.input(prefix + '_beads', 'Reference SPRIselect reagent',
                                K.SELECTION, inferred=True, source=cleanup_source)
        recovered = g.product(prefix + '_retained', 'Recovered RNA-derived DNA',
                              K.MOLECULAR, state=rna_retained.state, inferred=True)
        excluded = g.product(prefix + '_excluded', 'Removed supernatant and washes', K.WASTE)
        g.react(prefix, f'INFERRED — reference post-ligation SPRI cleanup {cleanup_no}',
                S.CLEANUP, ((rna_retained, R.TEMPLATE), (cleanup_stock, R.SELECTION)),
                (recovered, excluded), changes_molecule=False, source=cleanup_source)
        g.discard(excluded, 'Removed during the corresponding reference bead cleanup.')
        g.declare_reviewed_scope((cleanup_stock.id, prefix), cleanup_source)
        rna_retained = recovered
    index_source = '10x Genomics CG00026 Rev B §4.7 Sample Index PCR; conditional v1 comparator'
    si_primer = g.input('rna_si_primer', 'Reference SI-PCR Primer', K.OLIGO,
                        source=index_source, inferred=True)
    index_primer = g.input('rna_sample_index', 'Reference Single Cell 3′ Sample Index',
                           K.OLIGO, source=index_source, inferred=True)
    index_mix = g.input('rna_index_mix', 'Reference Amplification Master Mix',
                        K.CATALYST, source=index_source, inferred=True)
    program = g.input('rna_index_program', 'Ten cycles in the manufacturer reference',
                      K.CONDITION, source=index_source)
    indexed_view = Scene.duplex(list(rna_library()), label='INFERRED — v1 mRNA library')
    indexed_view.note('top', 'Standard Illumina sites follow the v1 order. The study sample index is not reported.')
    indexed = g.product('rna_reference_indexed', 'Conditionally indexed v1 RNA-library DNA',
                        K.MOLECULAR, state=indexed_view, inferred=True)
    g.react('rna_reference_index_pcr', 'INFERRED — index the reference RNA-library DNA',
            S.PCR, ((rna_retained, R.TEMPLATE), (si_primer, R.STRUCTURAL),
                    (index_primer, R.STRUCTURAL), (index_mix, R.CATALYST),
                    (program, R.CONDITION)), (indexed,),
            geometry=PCRGeometry.unavailable(rna_retained.state,
                reason='The guide names the two primer supplies. Study-specific orders, native '
                       'occupancy and the selected index remain unassigned.'), source=index_source)
    g.declare_reviewed_scope((si_primer.id, index_primer.id, index_mix.id, program.id,
                              'rna_reference_index_pcr'), index_source)
    rna_retained = indexed
    for cleanup_no, section in enumerate(('4.8', '4.9'), start=1):
        cleanup_source = f'10x Genomics CG00026 Rev B §{section}; conditional v1 comparator'
        key = f'rna_post_index_{cleanup_no}'
        cleanup_stock = g.input(key + '_beads', 'Reference SPRIselect', K.SELECTION,
                                source=cleanup_source)
        recovered = g.product(key + '_retained', 'Recovered indexed RNA-library DNA',
                              K.MOLECULAR, state=rna_retained.state, inferred=True)
        excluded = g.product(key + '_excluded', 'Removed supernatant and washes', K.WASTE)
        g.react(key, 'INFERRED — recover the reference library with SPRIselect',
                S.CLEANUP, ((rna_retained, R.TEMPLATE), (cleanup_stock, R.SELECTION)),
                (recovered, excluded), changes_molecule=False, source=cleanup_source)
        g.discard(excluded, 'Physical removal in the reference cleanup.')
        g.declare_reviewed_scope((cleanup_stock.id, key), cleanup_source)
        rna_retained = recovered
    qc_source = '10x Genomics CG00026 Rev B §4.10 p. 38 and §5 p. 39; conditional 2016 v1 comparator'
    size = g.product('rna_size_aliquot', 'Separate reference aliquot for Bioanalyzer sizing',
                     K.QC, state=rna_retained.state)
    q_pcr = g.product('rna_quant_aliquot', 'Separate reference aliquot for library qPCR',
                      K.QC, state=rna_retained.state)
    retained_rna = g.product('rna_post_index_retained', 'Reference RNA library retained after QC sampling',
                             K.LIBRARY, state=rna_retained.state, inferred=True)
    g.react('rna_allocate_library_qc', 'INFERRED — sample the recovered reference RNA library for QC',
            S.SPLIT, ((rna_retained, R.TEMPLATE),), (size, q_pcr, retained_rna),
            changes_molecule=False, source=qc_source)
    analyzer = g.input('rna_bioanalyzer', 'Reference Bioanalyzer size assay', K.CONDITION,
                       source=qc_source, inferred=True)
    sized = g.product('rna_size_measured', 'Analyzed sizing aliquot', K.QC)
    estimate = g.product('rna_insert_size_estimate', 'Average fragment size used for qPCR quantification',
                         K.CONDITION)
    g.react('rna_measure_insert', 'INFERRED — measure the reference library size distribution',
            S.GENERIC, ((size, R.TEMPLATE), (analyzer, R.CONDITION)), (sized, estimate),
            changes_molecule=False, source=qc_source)
    q_pcr_assay = g.input('rna_qpcr_reference', 'Illumina-library qPCR quantification assay',
                          K.CONDITION, source=qc_source, inferred=True)
    quantified = g.product('rna_quant_measured', 'Analytical material measured by qPCR', K.QC)
    g.react('rna_quantify_library', 'INFERRED — quantify the separate aliquot using the estimated insert size',
            S.GENERIC, ((q_pcr, R.TEMPLATE), (q_pcr_assay, R.CONDITION), (estimate, R.CONDITION)),
            (quantified,), changes_molecule=False, source=qc_source)
    for measured in (sized, quantified):
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independent analytical material.'))
    g.declare_reviewed_scope(('rna_allocate_library_qc', analyzer.id, 'rna_measure_insert',
                              q_pcr_assay.id, 'rna_quantify_library'), qc_source)
    g.declare_reviewed_scope((retained_rna.id,),
                             'GSM2685238 mRNA_2_PBMCs and SRX2958327 / SRR5758365; '
                             '10x Genomics CG00026 Rev B §5.1–5.2 reference roles.')
    g.sequence(retained_rna, SequencingPlan(
        library=rna_library(), primers=RNA_PRIMERS,
        acquired_roles=tuple(RNA_LENGTHS), read_lengths=RNA_LENGTHS, read_length_basis='recommended',
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'extract', 'Index 2 (i5)': 'demultiplex',
                   'Read 2': 'extract'},
        deposited_reads=(DepositedReadLayout(
            'SRR5758365', (('Stored block', 98),), 'https://www.ncbi.nlm.nih.gov/sra/SRR5758365',
        ),),
        limitation='Cycle counts are the CG00026 Rev B §5.1 v1 requirements with standard Illumina '
                   'primers. The matched mRNA sample SRR5758365 stores one 98-base block, matching '
                   'the v1 Read 1. The study does not report its RNA run mask or selected sample index.',
    ))
    recovery_source = ('Peterson et al., published Online Methods, REAP-seq assay, PDF p. 6')
    recoveries = (
        ('protein_spri_recovery', 'Recover reporter DNA from the supernatant',
         'Reporter DNA recovered in water', '45 µL SPRI beads added to the ~80 µL supernatant'),
        ('protein_exo_cleanup', 'Recover reporter DNA after Exonuclease I',
         'Reporter DNA recovered in Buffer EB', '1.5× (60 µL) SPRI beads'),
    )

    def recover_reporter(template, spec):
        step, label, retained_label, bead_label = spec
        beads = g.input(step+'_beads', bead_label, K.SELECTION, source=recovery_source)
        retained = g.product(step+'_retained', retained_label, K.MOLECULAR, state=template.state)
        excluded = g.product(step+'_excluded', 'Removed SPRI workup fractions', K.WASTE)
        g.react(step, label, S.CLEANUP, ((template,R.TEMPLATE), (beads,R.SELECTION)),
                (retained,excluded), source=recovery_source)
        g.discard(excluded, 'Physical cleanup fractions outside the eluate.')
        g.declare_reviewed_scope((beads.id,step), recovery_source)
        return retained

    recovered = recover_reporter(protein, recoveries[0])
    exo = g.input('exonuclease', 'Exonuclease I', K.CATALYST, source=recovery_source)
    digest_hold = g.input('exonuclease_incubation', '37 °C for 60 min with Exonuclease I',
                          K.CONDITION, source=recovery_source)
    cleaned = g.product('exo_treated','dsDNA reporter and free-ssDNA digestion mixture',
                        K.MOLECULAR,state=recovered.state)
    exo_buffer = g.input('exonuclease_buffer', 'Exonuclease I reaction buffer',
                         K.CONDITION, source=recovery_source)
    g.react('exo_digest','Digest excess single-stranded DNA',S.DIGESTION,
            ((recovered,R.TEMPLATE),(exo,R.CATALYST),(exo_buffer,R.CONDITION),(digest_hold,R.CONDITION)),
            (cleaned,), source=recovery_source)
    heat = g.input('exo_inactivation_heat', '80 °C for 20 min after Exonuclease I treatment',
                   K.CONDITION, source=recovery_source)
    stopped = g.product('exo_inactivated', 'Reporter and digest mixture after nuclease inactivation',
                        K.MOLECULAR,state=cleaned.state)
    g.react('exo_inactivate','Heat-inactivate Exonuclease I',S.THERMAL_TREATMENT,
            ((cleaned,R.TEMPLATE),(heat,R.CONDITION)),(stopped,), source=recovery_source)
    g.declare_reviewed_scope((exo_buffer.id,digest_hold.id,heat.id,'exo_inactivate'), recovery_source)
    pcr_precursor = recover_reporter(stopped, recoveries[1])
    p5_index = g.input('p5_index','Indexed P5 representative primer (Table 6)',K.OLIGO,
                 state=indexed_protein_primer())
    p7 = g.input('p7', 'P7 primer in the orientation that can prime (Table 6 prints the reverse)',
                 K.OLIGO, state=p7_primer(), inferred=True, source=recovery_source)
    p5 = g.input('p5_outer', 'P5 outer primer (Table 6)', K.OLIGO,
                 state=Construct([Segment('P5', P5_AS_WRITTEN, 'p5')], name='Table 6 P5'),
                 source=recovery_source)
    polymerase = g.input('polymerase', 'KAPA HiFi HotStart polymerase', K.CATALYST,
                         source=recovery_source)
    cycling = g.input('protein_pcr_program', '95 °C 3 min; 18 cycles of 98 °C 20 s, 62 °C 30 s, '
                      '72 °C 30 s; 72 °C 4 min; each primer 0.3 µM', K.CONDITION,
                      source=recovery_source)
    amplified = g.product('protein_amplified','Indexed REAP protein library; strand reconstruction inferred',K.LIBRARY,
                    state=Scene.duplex(list(protein_library())),inferred=True,
                    source=SOURCE+'; Table 7 arrangement reconstructed; Table 6 P7 orientation still to resolve')
    g.react('protein_pcr','Amplify protein reporters with sample index and flow-cell adapters',S.PCR,
            ((pcr_precursor,R.TEMPLATE),(p5_index,R.STRUCTURAL),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),
             (polymerase,R.CATALYST),(cycling,R.CONDITION)),(amplified,),
            geometry=StrandPCRGeometry(
                pcr_precursor.state,
                (PCRStrandContact('bead', p5_index.id, p5_index.state, 20),),
                'The indexed P5 primer anneals with its 20-base Nextera Read 1 part to the '
                'copied Nextera arm on the extended bead strand. P7 and outer P5 prime the '
                'copies made in later cycles.'))
    carried_reporter = Construct(pcr_precursor.state.strands['bead'].segs,
                                 name='Extended bead strand')
    first_copy = PrimerExtension(
        carried_reporter, p5_index.state, 20,
        'Table 6 indexed P5 copies the extended bead strand. The sample index is in the '
        'primer overhang, so the copy carries P5, the index and the full Nextera arm.')
    g.annotate(DetailView('protein_pcr', 'INFERRED — indexed P5 copies the extended bead strand',
                          first_copy.statement, state=first_copy))
    p7_contact = PrimerExtension(
        first_copy.product('Indexed first copy'), p7.state, 20,
        'P7 in the CAAG… orientation anneals to the 3′ end of the indexed copy. '
        'The Table 6 orientation is identical to that end and could not prime there.')
    g.annotate(DetailView('protein_pcr', 'INFERRED — P7 primes the indexed copy',
                          p7_contact.statement, state=p7_contact))
    qc_source = "Peterson et al., published Online Methods, REAP-seq assay, PDF p. 6"
    lib = g.product('protein_library', 'Protein library retained for paired-end sequencing',
                    K.LIBRARY, state=amplified.state)
    assays = (
        ('bioanalyzer', 'Agilent Bioanalyzer High Sensitivity DNA chip', 'protein-library size profile'),
        ('qubit', 'Qubit dsDNA HS assay', 'protein-library concentration'),
    )
    aliquots = tuple(g.product(key + '_aliquot', instrument + ' analytical sample', K.QC,
                               state=amplified.state)
                     for key, instrument, _ in assays)
    g.react('allocate_protein_qc', 'Separate protein-library sizing and quantitation aliquots',
            S.SPLIT, ((amplified, R.TEMPLATE),), (lib, *aliquots), source=qc_source)
    g.declare_reviewed_scope(('allocate_protein_qc',), qc_source)
    for (key, instrument, measurement), aliquot in zip(assays, aliquots):
        device = g.input(key + '_instrument', instrument, K.CONDITION, source=qc_source)
        result = g.product(key + '_measurement', measurement + ' measured', K.QC)
        g.react(key + '_measure', 'Measure ' + measurement + ' with ' + instrument,
                S.GENERIC, ((aliquot, R.TEMPLATE), (device, R.CONDITION)),
                (result,), changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Separate analytical sample.'))
        g.declare_reviewed_scope((device.id, key + '_measure'), qc_source)
    g.sequence(lib,SequencingPlan(library=protein_library(),primers=PRIMERS,
        acquired_roles=tuple(LENGTHS),read_lengths=LENGTHS,
        read_uses={'Read 1':'extract','Index 1 (i7)':'extract','Read 2':'extract'},
        unplaced_reads=(I5,),
        deposited_reads=(DepositedReadLayout(
            'SRR5758370', (('Antibody barcode', 8),), 'https://www.ncbi.nlm.nih.gov/sra/SRR5758370',
        ),),
        limitation="Protein acquisition follows published Supplementary Methods Table 7. "
                   "Read 1 captures the 14-base cell barcode and includes 12 bases of P7 read-through that are trimmed during analysis. "
                   "The custom Nextera Read 1 primer acquires the eight-base antibody barcode in i7. "
                   "The standard Illumina i5 read acquires the eight-base sample index. "
                   "Read 2 acquires the ten-base UMI. Primer coordinates are inferred. "
                   "The deposited PBMC protein sample GSM2685243/SRR5758370 records a single 8-base "
                   "HiSeq 2500 archive read. Exact matches to the printed Table 1 barcode dictionary "
                   "identify this archive interval as the antibody-barcode read, which Table 7 assigns to i7. "
                   "Table 7 specifies the separate PhiX control read with the TruSeq Read 1 "
                   "primer during both Read 1 and i7. Those control molecules supply neither "
                   "the cell barcode nor the antibody barcode. "
                   "The i5 standard orientation and upstream PCR primer polarity remain unresolved. "
                   "This route follows the Online Methods branch that needs no BluePippin cleanup."))
    g.declare_reviewed_scope((
        'silane_eluate','spri_beads','spri_split','protein_fraction','rna_fraction',
        'exonuclease','exo_treated','exo_digest','p5_index','p7','p5_outer','protein_pcr_program',
        'polymerase','protein_library','protein_pcr'), SOURCE)
    g.add_source_item(SourceItem(
        'gem_initial_copying', 'Native GEM early copying path',
        'Peterson et al. describe concurrent copying of barcoded antibody and RNA inputs '
        'in Chromium v1 emulsions. Exact initial priming, product population and strand '
        'geometry are still unresolved.'))
    g.cover_source_item(SourceCoverage(
        'gem_initial_copying', 'modelled', 'gem_reverse_transcription',
        'Published nature.com version of record: main text, Online Methods (antibody conjugation, '
        'REAP-seq assay); Supplementary Discussion, Figs. 2-3 and Tables 7-8; CG00026 Rev B Step 2.'))
    g.add_source_item(SourceItem(
        'rna_library_finish', 'Native RNA-library stock and acquisition',
        'Supplementary Figure 3 sends retained cDNA down the standard v1 route. The matched '
        'mRNA archive supplies its 98-base stored block. The exact v1 revision, selected index, '
        'occupied contacts and complete as-run acquisition configuration remain open.'))
    g.cover_source_item(SourceCoverage(
        'rna_library_finish', 'modelled', 'rna_post_index_retained',
        'Online Methods: unmodified 10x v1 manufacturer protocol; CG00026 Rev B Steps 4-5 give '
        'library order, standard primers and required cycles (standard vendor chemistry, '
        'no exact revision required by the 2026-12-20 rule). Study sample index remains an '
        'unreported value shown as a placeholder.'))
    g.annotate(SourceDiscrepancy(
        'protein_pcr', 'Printed P7 primer orientation',
        (SourceClaim('Supplementary Table 6 (MOESM5 p. 35)', 'P7: ATCTCGTATGCCGTCTTCTGCTTG'),
         SourceClaim('Supplementary Table 8 (MOESM5 p. 36)',
                     'Bulk RT primer begins 5′-CAAGCAGAAGACGGCATACGAGAT (labelled P7 (rev comp))')),
        'Model the protein PCR with CAAGCAGAAGACGGCATACGAGAT, the orientation that can anneal '
        'to the indexed copy.',
        'The Table 6 order is identical to the 3′ end of the indexed copy and complementary only '
        'to the 5′ end of the bead strand, so it cannot prime extension on either strand.',
        'The study may have printed the primer in library orientation. The ordered oligo is not '
        'otherwise documented.'))
    g.annotate(SourceDiscrepancy(
        'gem_reverse_transcription', 'Oligo-dT tract length',
        (SourceClaim('Supplementary Discussion, REAP-seq method overview', 'bead oligo with a 30 bp oligo-dT'),
         SourceClaim('Supplementary Table 7 library diagram', 'Oligo dA (25 bp) between antibody barcode and UMI'),
         SourceClaim('Online Methods, REAP-seq assay', 'protein library of ~185 bp')),
        'Draw the 25-base tract of Table 7, which gives the reported ~185 bp library.',
        'A copied 30-base oligo-dT would make the final library 190 bp.',
        'The v1 guide gives no oligo-dT length. The actual tract length is unresolved.'))
    return g

def render_page():
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph()
    plan = graph.sequencing['protein_library']
    rna_plan = graph.sequencing['rna_post_index_retained']
    protein_readout = SequencingReadout(
        'protein_library', caption='INFERRED — protein library and sequencing primers (Table 7 order)')
    rna_readout = SequencingReadout(
        'rna_post_index_retained', caption='INFERRED — v1 mRNA library and standard primers')
    return assemble_page(graph, [
        head('REAP-seq — proteins and transcripts in single cells'),
        '<main class="wrap" data-protocol-complete="true"><h1>REAP-seq</h1>',
        '<p>REAP-seq labels cells with antibodies carrying a DNA label: a Nextera Read 1 arm, '
        'an eight-base antibody barcode and a poly(dA) tail. In each 10x v1 droplet the '
        'bead oligo-dT primes on both mRNA and the label poly(dA). Reverse transcriptase '
        'copies the antibody barcode onto the bead primer, next to the cell barcode and UMI. '
        'A size split separates the short antibody reporters from cDNA, and each fraction '
        'becomes its own library. <a href="#sequencing-readout">Jump to the readout</a>.</p>',
        info('<a href="https://doi.org/10.1038/nbt.3973">Peterson et al. (2017)</a>, PBMC '
             'preparation. Label, index-primer and sequencing-primer sequences are printed in '
             'the supplement. P7, the TruSeq Read 2 site of the bead primer and the RNA-library '
             'sites are standard Illumina sequences and are inferred. The RNA library follows '
             'the unmodified v1 kit; its study sample index is not reported.'),
        AnnotationSlot.INTRO,
        '<h2>Antibody reporter to protein library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'protein_library')),
        '<details><summary>mRNA library from the retained cDNA (unmodified v1 route)</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rna_post_index_retained')),
        '</details>',
        '<details><summary>Primer contacts in the protein PCR</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<h3>Protein library</h3>',
        '<p>Read 1 uses a custom TruSeq Read 2 primer and reads the 14-base cell barcode; its '
        'last 12 bases come from P7 and are trimmed. The i7 read uses a custom Nextera Read 1 '
        'primer and reads the antibody barcode. The standard i5 read gives the sample index '
        'and Read 2 gives the UMI. PhiX and a custom diversity oligo are co-loaded.</p>',
        protein_readout.render_library(graph),
        '<h3>mRNA library</h3>',
        '<p>Standard v1 layout: Read 1 reads the transcript 3′ end, i7 the cell barcode, i5 '
        'the sample index and Read 2 the UMI.</p>',
        rna_readout.render_library(graph),
        '</section>',
        '<details><summary>Sequencing limitations by library</summary>',
        sequencing_limitation(plan), sequencing_limitation(rna_plan),
        '</details>',
        '<p class="research-notes"><a href="01_reap_seq.html">Research notes and source scope</a></p>',
        '</main>'], collapse_detail_views=True)

def selftest():
    from checks import Check
    c = Check()
    c('Source-specific barcode-ending-A manufacturing exception', len(antibody_tag('ACGTACGA')),65)
    c('Other antibody barcodes keep 25 dA',len(antibody_tag('ACGTACGT')),66)
    c('Table 6 P7 transcription retained in printed orientation',P7_AS_WRITTEN,'ATCTCGTATGCCGTCTTCTGCTTG')
    c('Table 6 index primer transcription',P5_INDEX_PRIMER,
      'AATGATACGGCGACCACCGAGATCTACACGCGTAAGATCGTCGGCAGCGTCAGATGT')
    c('Represented sequencing sites land',sp.verify(protein_library(),PRIMERS,required_roles=tuple(p.role for p in PRIMERS)),[])
    spans = [(x.read,x.feature.role,x.cycle_start,x.cycle_end)
             for x in sp.feature_spans(protein_library(),PRIMERS,LENGTHS)]
    c('Table 7 identifier-cycle assignments',spans,[
        ('Read 1','cell_barcode',1,14),('Index 1 (i7)','feature_barcode',1,8),
        ('Read 2','umi',1,10)])
    c('Graph accounts for its source items',protocol_graph().publication_problems(),[])
    graph = protocol_graph()
    ligated = graph.materials['rna_adapter_ligated'].state
    c('Adapter-bearing end intervals stay on the retained RNA-derived construct',
      ([part.name for part in ligated.strands['top'].segs], ligated.strands['bottom'].partner),
      (['First adapter-bearing end interval', 'mRNA-derived cDNA', 'oligo-dT-derived tract',
        'UMI', 'TruSeq Read 2 reverse complement', '10x v1 cell barcode', 'P7 reverse complement',
        'Opposite adapter-bearing end interval'], 'top'))
    c('Archive lengths are separate from protein acquisition roles',
      graph.sequencing['protein_library'].deposited_reads[0].reads,
      (('Antibody barcode', 8),))
    rna_plan = graph.sequencing['rna_post_index_retained']
    c('Companion RNA archive remains distinct from the protein acquisition mask',
      (rna_plan.deposited_reads[0].accession, rna_plan.deposited_reads[0].reads,
       rna_plan.acquired_roles),
      ('SRR5758365', (('Stored block', 98),), tuple(RNA_LENGTHS)))
    c('v1 RNA identifier cycles', [(x.read, x.feature.role, x.cycle_start, x.cycle_end)
        for x in sp.feature_spans(rna_library(), RNA_PRIMERS, RNA_LENGTHS)],
      [('Index 1 (i7)', 'cell_barcode', 1, 14), ('Index 2 (i5)', 'sample_index', 1, 8),
       ('Read 2', 'umi', 1, 10)])
    from storage import sources_root
    source = sources_root()/Path(__file__).resolve().parents[1].name/'nbt.3973_41587_2017_BFnbt3973_MOESM5_ESM.pdf.txt'
    if source.exists():
        text=source.read_text()
        for seq in (AB_PRIMER,R1_PRIMER,P7_AS_WRITTEN,S517):
            c('Published supplement transcription: '+seq,seq in text)
        table8 = text.split('Supplementary Table 8', 1)[0].rsplit('Supplementary Table 7', 1)[1]
        c('Table 8 bulk RT primer prints functional P7 then the TruSeq Read 2 site',
          (P7_FUNCTIONAL + '-N70X-' + il.TRUSEQ_READ2) in table8, True)
    else:
        c.skip('Published supplement transcription','External supplement unavailable')
    vor = source.with_name('nbt.3973_published.pdf.txt')
    if vor.exists():
        methods = ' '.join(vor.read_text().split('ONLINE METHODS', 1)[1].split())
        c('Version of record pairs a poly(dA) label with the bead poly(dT)',
          'poly (dA) sequence that binds to the poly(dT) primer on the bead' in methods, True)
    else:
        c.skip('Version-of-record label tail', 'External article unavailable')
    c.report()
