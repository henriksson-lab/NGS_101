"""RGEN-seq: PCR-free adapter tagging of Cas9 cut ends in human genomic DNA.

Source: Kuzin et al., Sci Rep (2021) doi:10.1038/s41598-021-03160-8, PMC8654851 Methods and
Fig. 1; Supplementary Protocol (MOESM2) steps A-H with its adapter table; Supplementary
Table S1 (MOESM3), whole adapter orders. The route drawn is the Supplementary Protocol's
enzymatic-fragmentation reaction on human genomic DNA with the 20-base CD151 targeting
region of Table S1. The optional CIP/TdT/ddATP end-blocking pre-treatment (step 0) and the
Covaris alternative are recorded in the notes and are not on the retained molecule's route.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from page import head, info
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SequencingPlan, SourceItem, SourceCoverage, SourceDiscrepancy,
                            SourceClaim, Terminal, Disposition, AnnotationSlot)
import illumina as il
import seqprimers as sp

PAGE_FILE = 'rgen-seq.html'
TITLE = 'RGEN-seq — Cas9 cut-end tagging of human genomic DNA'
SOURCE = ('Kuzin et al., Sci Rep (2021) doi:10.1038/s41598-021-03160-8: PMC8654851 Methods and '
          'Fig. 1; Supplementary Protocol (MOESM2) steps A-H and adapter table; Table S1 (MOESM3)')

# Table S1 / Supplementary Protocol adapter orders, verbatim (modifications as written).
ORDERS = {
    'rc_p7': 'GCTCTTCCGATC*T',
    'p7_index': '/5’Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNCGATGTATCTCGTATGCCGTCTTCTGCTTG/3’AmMO/',
    'rc_p5': 'GATCGGAAGAGCGTCGTG',
    'p5_index': 'AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATC*T',
    'CD151': 'GCTGATGTAGTCACTCTTGA',
}
P7_STEM = il.STEM                                   # GATCGGAAGAGC
P7_ARM = il.INDEX1_PRIMER[len(P7_STEM):]           # ACACGTCTGAACTCCAGTCAC
P5_STEM = revcomp(ORDERS['rc_p5'])                   # CACGACGCTCTTCCGATC
P5_ARM = il.TRUSEQ_READ1[:-len(P5_STEM) - 1]         # ACACTCTTTCCCTA
assert ORDERS['p5_index'].replace('*', '') == il.P5 + 'N' * 8 + il.TRUSEQ_READ1
assert ORDERS['rc_p7'].replace('*', '') == revcomp(P7_STEM) + 'T'
P7_BODY = ORDERS['p7_index'].split('/')[2]
assert P7_BODY.startswith(P7_STEM + P7_ARM + 'N' * 6)
P7_FIXED = P7_BODY[len(P7_STEM + P7_ARM) + 6:-len(il.P7_RC)]   # CGATGT, printed after the N6 window
assert P7_BODY.endswith(il.P7_RC) and P7_FIXED == 'CGATGT'
P5_IDX = feature('rgen.p5_index', 'sample_index', 'unknown',
                 note='N8 window of the p5L adapter order; study index values are not reported. Not a UMI.')
P7_IDX = feature('rgen.p7_index', 'sample_index', 'unknown',
                 note='N6 window of the p7L adapter order; study index values are not reported. Not a UMI.')


def seg(name, seq, tag=None, **kw):
    return Segment(name, seq, tag, placeholder=kw.pop('placeholder', False), **kw)


# The sgRNA targeting region equals the protospacer of its on-target site; SpCas9 cuts the
# target about 3 nt from the PAM (main Results), i.e. after protospacer base 17.
SPACER = ORDERS['CD151']
GEN = seg('Genomic DNA upstream', 'N' * 14, 'insert', placeholder=True)
PROTO_L = seg('Protospacer bases 1-17', SPACER[:17], 'r1')
PROTO_R = seg('Protospacer bases 18-20', SPACER[17:], 'r1')
PAM = seg('PAM NGG', 'NGG', 'insert', placeholder=True)
GEN_DOWN = seg('Genomic DNA downstream', 'N' * 14, 'insert', placeholder=True)
LEFT = [GEN, PROTO_L]          # the cleaved fragment whose cut end faces the adapter
A_TAIL = seg('3′ dA overhang', 'A')


def scene(top, bottoms, label):
    """Top strand plus bottom pieces, each given 5'->3' with the top-strand segment it starts under."""
    sc = Scene()
    sc.strand('top', top, label=label)
    for name, segs, pair in bottoms:
        sc.anneal(name, segs, to='top', pair=pair, label=label)
    return sc


def uncut_gdna():
    return Scene.duplex([GEN, PROTO_L, PROTO_R, PAM, GEN_DOWN], label='Genomic DNA at the CD151 target')


def cut_gdna():
    return Scene.duplex(LEFT, label='Cas9-cut genomic end (right)')


def tailed_gdna():
    sc = scene([*LEFT, A_TAIL], [('bottom', complement_segments(LEFT), (GEN.name + "'", GEN.name))],
               'dA-tailed cut end')
    sc.overhang('top', A_TAIL.name, polarity='3-prime', owner='substrate', text='3′ dA')
    return sc


def p7_adapter():
    top = [seg('p7L stem', P7_STEM), seg('p7L Read 2 arm', P7_ARM),
           seg('p7L index N6', 'N' * 6, 'cbc', placeholder=True, feature=P7_IDX),
           seg('p7L fixed bases as printed', P7_FIXED), seg('P7 arm', il.P7_RC)]
    bot = [seg('rc_p7 stem', revcomp(P7_STEM)), seg('rc_p7 3′ T', 'T')]
    sc = Scene()
    sc.strand('p7_index', top, label='p7L adapter', mod5='P', mod3='AmMO')
    sc.anneal('rc_p7', bot, to='p7_index', pair=('rc_p7 stem', 'p7L stem'),
              unpaired=('rc_p7 3′ T',), label='p7L adapter')
    sc.ligation_end('rc_p7', 'rc_p7 3′ T', kind='cohesive', polarity='3-prime', owner='adapter',
                    text='3′ T (phosphorothioate-protected)')
    return sc


def p5_adapter():
    top = [seg('P5 arm', il.P5), seg('p5L index N8', 'N' * 8, 'cbc', placeholder=True, feature=P5_IDX),
           seg('p5L Read 1 arm', P5_ARM), seg('p5L stem', P5_STEM), seg('p5_index 3′ T', 'T')]
    sc = Scene()
    sc.strand('p5_index', top, label='p5L adapter')
    sc.anneal('rc_p5', [seg('rc_p5 stem', ORDERS['rc_p5'])], to='p5_index',
              pair=('rc_p5 stem', 'p5L stem'), mod5='OH', label='p5L adapter')
    sc.ligation_end('p5_index', 'p5_index 3′ T', kind='cohesive', polarity='3-prime',
                    owner='adapter', text='3′ T (phosphorothioate-protected)')
    return sc


def p7_ligated():
    top = [*LEFT, seg('Klenow dA', 'A', 'insert'), *p7_adapter().strands['p7_index'].segs]
    bot = [seg('rc_p7 stem', revcomp(P7_STEM)), seg('rc_p7 3′ T', 'T'), *complement_segments(LEFT)]
    sc = scene(top, [('bottom', bot, (GEN.name + "'", GEN.name))], 'p7L-ligated cut end')
    sc.junction('top', 'Klenow dA', 'p7L stem', 'ligation')
    return sc


def fs_prepared():
    """Fragmentation of the p7L-ligated DNA leaves a new, end-repaired and dA-tailed left end."""
    top = [*LEFT, seg('Klenow dA', 'A', 'insert'), *p7_adapter().strands['p7_index'].segs]
    bot = [seg('rc_p7 stem', revcomp(P7_STEM)), seg('rc_p7 3′ T', 'T'),
           *complement_segments(LEFT), seg('FS 3′ dA', 'A')]
    sc = scene(top, [('bottom', bot, (GEN.name + "'", GEN.name))], 'End-prepared fragment')
    sc.overhang('bottom', 'FS 3′ dA', polarity='3-prime', owner='substrate', text='3′ dA')
    return sc


def final_scene():
    top = [*p5_adapter().strands['p5_index'].segs, *LEFT, seg('Klenow dA', 'A', 'insert'),
           *p7_adapter().strands['p7_index'].segs]
    bot7 = [seg('rc_p7 stem', revcomp(P7_STEM)), seg('rc_p7 3′ T', 'T'),
            *complement_segments(LEFT), seg('FS 3′ dA', 'A')]
    sc = Scene()
    sc.strand('top', top, label='Final library (Y-shaped; both adapter arms single-stranded)')
    sc.anneal('bottom', bot7, to='top', pair=('FS 3′ dA', 'p5_index 3′ T'), label='Final library')
    sc.anneal('rc_p5', [seg('rc_p5 stem', ORDERS['rc_p5'])], to='top',
              pair=('rc_p5 stem', 'p5L stem'), mod5='OH', label='Final library')
    sc.junction('top', 'p5_index 3′ T', GEN.name, 'ligation')
    sc.junction('top', 'Klenow dA', 'p7L stem', 'ligation')
    sc.note('rc_p5', 'The 5′-OH rc_p5 strand leaves a nick next to the genomic 3′ dA; '
                     'the p7L end is sealed on both strands.')
    return sc


def library_construct():
    """Full-length library as a Construct for read geometry (arms drawn paired)."""
    return Construct((
        seg('P5', il.P5, 'p5'),
        seg('p5L index N8', 'N' * 8, 'cbc', placeholder=True, feature=P5_IDX),
        seg('TruSeq Read 1 site', il.TRUSEQ_READ1, 'r1'),
        GEN, PROTO_L,
        seg('Read 2 site', revcomp(il.TRUSEQ_READ2), 'r2'),
        seg('p7L index N6', 'N' * 6, 'cbc', placeholder=True, feature=P7_IDX),
        seg('p7L fixed bases as printed', P7_FIXED),
        seg('P7', il.P7_RC, 'p7'),
    ), name='INFERRED RGEN-seq library')


def guide_state():
    sc = Scene()
    sc.strand('sgRNA', [seg('CD151 targeting region (RNA)', ORDERS['CD151'].replace('T', 'U'), 'r1'),
                        seg('Guide scaffold (not printed)', '[guide scaffold]', placeholder=True)],
              label='CD151 sgRNA, 100 b')
    return sc


def oligo_state(name):
    sc = Scene()
    if name == 'p7_index':
        sc.strand(name, p7_adapter().strands['p7_index'].segs, label='p7_index', mod5='P', mod3='AmMO')
    elif name == 'rc_p7':
        sc.strand(name, [seg('rc_p7 stem', revcomp(P7_STEM)), seg('rc_p7 3′ T', 'T')], label=name)
    elif name == 'rc_p5':
        sc.strand(name, [seg('rc_p5', ORDERS['rc_p5'])], label=name, mod5='OH')
    else:
        sc.strand(name, p5_adapter().strands['p5_index'].segs, label=name)
    return sc


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')

    def cleanup(key, x, label, beads):
        sel = g.input(key + '_beads', beads, K.SELECTION)
        kept = g.product(key + '_kept', label, K.MOLECULAR, state=x.state)
        waste = g.product(key + '_waste', 'Material separated from the DNA at ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste))
        g.discard(waste, 'Physical separation only; recovery is not predicted.')
        return kept

    def treat(key, x, label, kind, reagents, state=None, conds=()):
        ins = [(x, R.TEMPLATE)]
        for rid, rl, rk, rr in reagents:
            ins.append((g.input(key + '_' + rid, rl, rk), rr))
        for cid, cl in conds:
            ins.append((g.input(key + '_' + cid, cl, K.CONDITION), R.CONDITION))
        out = g.product(key + '_product', label, K.MOLECULAR, state=state if state is not None else x.state)
        g.react(key, label, kind, tuple(ins), (out,), changes_molecule=state is not None)
        return out

    gdna = g.input('gdna', 'Human HEK293 genomic DNA', K.BIOLOGICAL, primary=True, state=uncut_gdna())

    # Cas9 RNP and cleavage
    guide = g.input('sgrna', 'CD151 sgRNA (100 b; Table S1 prints only its 20-base targeting region)',
                    K.OLIGO, state=guide_state())
    cas9 = g.input('cas9', 'S. pyogenes Cas9', K.MOLECULAR)
    rnp_buf = g.input('rnp_buffer', 'CutSmart buffer; sgRNA heated and cooled, 1.5:1 sgRNA:Cas9, room temperature', K.CONDITION)
    rnp = g.product('rnp', 'Cas9 ribonucleoprotein complex', K.CATALYST)
    g.react('rnp_assembly', 'Load the guide into Cas9', S.BINDING,
            ((guide, R.TEMPLATE), (cas9, R.STRUCTURAL), (rnp_buf, R.CONDITION)), (rnp,), changes_molecule=False)
    cut_buf = g.input('cut_buffer', 'CutSmart buffer, 37 °C', K.CONDITION)
    cut = g.product('cut_dna', 'Genomic DNA with Cas9-cleaved ends', K.MOLECULAR, state=cut_gdna())
    g.react('cleave', 'Cas9 cleaves the target and off-target sites', S.DIGESTION,
            ((gdna, R.TEMPLATE), (rnp, R.CATALYST), (cut_buf, R.CONDITION)), (cut,))
    x = treat('stop', cut, 'Heat-inactivate Cas9', S.QUENCHING, (),
              conds=(('heat', '65 °C for 10 min'),))
    x = treat('digest', x, 'Remove the guide RNA and Cas9 protein', S.DEPROTEINIZATION,
              (('rnase', 'RNase cocktail', K.CATALYST, R.CATALYST),
               ('proteinase', 'Proteinase K', K.CATALYST, R.CATALYST)),
              conds=(('cond', 'RNase 37 °C for 30 min, then Proteinase K 50 °C for 30 min'),))
    x = cleanup('cleanup1', x, 'Recover cleaved DNA', 'SPRIselect beads (0.7× sample volume)')

    # Klenow dA-tailing and p7L ligation
    tailed = treat('tail', x, 'Add a 3′ dA to the cleaved end', S.TAILING,
                   (('klenow', 'Klenow fragment (3′→5′ exo−)', K.CATALYST, R.CATALYST),
                    ('dntp', 'dNTP mix', K.MOLECULAR, R.STRUCTURAL)),
                   state=tailed_gdna(), conds=(('buffer', 'CutSmart buffer, 37 °C; heat-inactivated at 75 °C'),))

    def adapter(which, order_a, order_b, label):
        a = g.input(order_a, order_a + ' oligo (Table S1)', K.OLIGO, state=oligo_state(order_a))
        b = g.input(order_b, order_b + ' oligo (Table S1)', K.OLIGO, state=oligo_state(order_b))
        buf = g.input(which + '_duplex_buffer', 'IDT duplex buffer; 95 °C for 3 min, slow cooling', K.CONDITION)
        out = g.product(which + '_adapter', label, K.ADAPTER,
                        state=p7_adapter() if which == 'p7' else p5_adapter())
        g.react(which + '_anneal', 'Anneal the two oligos of the ' + which + 'L adapter', S.HYBRIDIZATION,
                ((a, R.TEMPLATE), (b, R.STRUCTURAL), (buf, R.CONDITION)), (out,))
        return out

    p7 = adapter('p7', 'p7_index', 'rc_p7', 'p7L adapter (Y-type, lacks the P5 site)')
    p7_geom = AdapterLigationGeometry.known(
        'cohesive', tailed_gdna(), p7_adapter(),
        statement='The 3′ dA of the Klenow-treated end pairs with the 3′ T of rc_p7; the 5′-phosphate '
                  'of p7_index joins the genomic 3′ end.')
    lig1 = g.product('p7_ligated', 'Cleaved end carrying the p7L adapter', K.MOLECULAR, state=p7_ligated())
    g.react('ligate_p7', 'Ligate the p7L adapter to the dA-tailed cut end', S.LIGATION,
            ((tailed, R.TEMPLATE), (p7, R.STRUCTURAL),
             (g.input('ligase1', 'NEBNext Quick T4 DNA ligase', K.CATALYST), R.CATALYST),
             (g.input('atp1', 'ATP', K.MOLECULAR), R.STRUCTURAL),
             (g.input('lig1_buffer', 'T4 DNA ligase buffer, room temperature', K.CONDITION), R.CONDITION)),
            (lig1,), geometry=p7_geom)
    x = cleanup('cleanup2', lig1, 'Remove free p7L adapter', 'SPRIselect beads (0.7× sample volume)')

    # FS fragmentation and p5L ligation
    fs = treat('fs', x, 'Fragment, end-repair and dA-tail the DNA', S.FRAGMENTATION,
               (('mix', 'NEBNext Ultra II FS enzyme mix', K.CATALYST, R.CATALYST),),
               state=fs_prepared(), conds=(('buffer', 'NEBNext Ultra II FS reaction buffer, 37 °C then 65 °C'),))
    p5 = adapter('p5', 'p5_index', 'rc_p5', 'p5L adapter (truncated Y-type, lacks the P7 site)')
    p5_geom = AdapterLigationGeometry.known(
        'cohesive', fs_prepared(), p5_adapter(),
        statement='The new 3′ dA of the fragmented end pairs with the 3′ T of p5_index; rc_p5 is '
                  'dephosphorylated, so only the p5_index strand is sealed.')
    lib = g.product('library_ligated', 'Library with p5L on the new end and p7L on the cut end', K.MOLECULAR,
                    state=final_scene())
    g.react('ligate_p5', 'Ligate the p5L adapter to the fragmented end', S.LIGATION,
            ((fs, R.TEMPLATE), (p5, R.STRUCTURAL),
             (g.input('ligase2', 'NEBNext Ultra II ligation master mix with ligation enhancer', K.CATALYST), R.CATALYST),
             (g.input('lig2_buffer', 'Room temperature', K.CONDITION), R.CONDITION)),
            (lib,), geometry=p5_geom)
    x = cleanup('cleanup3', lib, 'Recover the finished library', 'SPRIselect beads (0.7× sample volume)')

    qc = g.product('qc_sample', 'Aliquots for Bioanalyzer sizing and qPCR quantification', K.QC, state=x.state)
    kept = g.product('library_stock', 'Library retained for sequencing', K.MOLECULAR, state=x.state)
    g.react('qc_split', 'Take aliquots for size and concentration checks', S.SPLIT, ((x, R.TEMPLATE),),
            (kept, qc), changes_molecule=False)
    g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Bioanalyzer DNA 1000 and qPCR analytical aliquots.'))

    flow = g.input('flowcell', 'Illumina flow-cell surface (P5 and P7 oligos)', K.SELECTION)
    productive = g.product('library', 'P5/P7 library molecules clustered on the flow cell', K.LIBRARY,
                           state=final_scene(), inferred=True)
    nonprod = g.product('nonproductive', 'Molecules without both P5 and P7 (p5L/p5L ends, unligated DNA)', K.WASTE)
    g.react('clustering', 'Bind to the flow cell and cluster', S.SELECTION,
            ((kept, R.TEMPLATE), (flow, R.SELECTION)), (productive, nonprod))
    g.discard(nonprod, 'Fragments with p5L on both ends or no adapter cannot form P5/P7 clusters '
                       'and are washed away (published main text, Results).')
    lib_c = library_construct()
    g.sequence(productive, SequencingPlan(
        library=lib_c,
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 26, 'Read 2': 151},
        read_uses={'Read 1': 'technical', 'Read 2': 'include'},
        limitation='Main Methods report R1 × 26 and R2 × 151 cycles. The Supplementary Protocol '
                   'asks for 25 cycles for R1 and 100–300 for R2. Index reads are not reported. '
                   'Read 2 starts at the Cas9 cut end and is aligned to hg38; Read 1 is optional.'))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)

    g.add_source_item(SourceItem('block_to_digest_interface', 'Supplementary Protocol step 0 and 0.1',
                                 'Optional CIP/TdT/ddATP end blocking and its SPRI cleanup before step A.'))
    g.add_source_item(SourceItem('readcount_scope', 'Main Methods versus Supplementary Protocol H',
                                 'R1 × 26 / R2 × 151 against 25 and 100–300 cycles.'))
    g.add_source_item(SourceItem('physical_scope', 'Whole Supplementary Protocol, steps A-H',
                                 'Enzymatic-fragmentation route with Table S1 adapter orders.'))
    g.annotate(SourceDiscrepancy(
        'library',
        'Read cycles: 26/151 in the main Methods, 25 and 100–300 in the Supplementary Protocol',
        (SourceClaim('PMC8654851, Methods, “RGEN-seq library preparation and sequencing”',
                     'Paired-end sequencing with R1 × 26 and R2 × 151 cycles'),
         SourceClaim('Supplementary Protocol (MOESM2), step H.3',
                     'Use 25 cycles for R1 reads and 100–300 cycles for R2 reads')),
        'The readout declares the main-Methods 26 and 151 cycles and keeps the supplementary values in this note.',
        'The two statements have different scope (the run actually reported against a protocol recommendation) '
        'and may not conflict.',
        'Which setting the archived HEK293 run (SRR15018816) used is not determined here.'))
    g.cover_source_item(SourceCoverage(
        'block_to_digest_interface', 'not applicable',
        reason='Step 0 is optional and the Results (Fig. 2a) report that end-blocking was abandoned as a '
               'pre-treatment because extra clean-ups lowered the productive fraction. Blocking acts on '
               'pre-existing ends, not on the Cas9 cut end followed here, so it is not on the retained '
               'molecule’s route; steps 0 and 0.1 were read in MOESM2.'))
    g.cover_source_item(SourceCoverage('readcount_scope', 'modelled', target='library', reason=REVIEW))
    g.cover_source_item(SourceCoverage('physical_scope', 'modelled', target='ligate_p5', reason=REVIEW))
    return g


REVIEW = ('Reviewed 2026-12-21: PMC8654851 main Methods and Fig. 1 legend, Supplementary Protocol steps '
          'A-H (Cas9 cut, clean-up, Klenow dA-tailing, p7L ligation, FS fragmentation/end-repair/dA-tailing, '
          'p5L ligation, clean-up, QC, sequencing) and the whole Table S1 adapter orders.')


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, 'library',
        omit_unchanged={'stop', 'cleanup1', 'cleanup2', 'cleanup3', 'qc_split'})
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>RGEN-seq tags the ends made by Cas9 in purified genomic DNA with a p7L adapter, then '
        'fragments the DNA and ligates a p5L adapter that lacks the P7 site. Only molecules with '
        'P5 at one end and P7 at the other cluster on the flow cell, so Read 2 starts at the Cas9 cut. '
        'No PCR is used. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/s41598-021-03160-8">Kuzin et al., Sci Rep (2021)</a> · '
        '<a href="01_rgen-seq.html">Research notes and source evidence</a></p>',
        info('Genomic sequence is unknown and drawn as placeholder bases. The adapter sequences are the '
             'Table S1 orders. Index windows (N6 in p7L, N8 in p5L) are not assigned values in the paper.'),
        AnnotationSlot.INTRO,
        '<h2>From a Cas9 cut to the PCR-free library</h2>',
        workflow_panel(route),
        SequencingReadout(
            'library', caption='INFERRED — RGEN-seq library (adapter arms drawn paired for the read geometry)',
            note=('Read 2 begins in the p7L Read 2 site and reads the genomic DNA from the Cas9 cut end; the '
                  'alignment pileup stops at the cut site. Read 1 starts on the p5L side and reads the '
                  'randomly fragmented end. In this PCR-free library the two adapter arms are single-stranded.')),
        '</main>',
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    import zipfile
    import xml.etree.ElementTree as E
    c = Check(); g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('p7L ligation consumes the Klenow product', g.steps['ligate_p7'].inputs[0].material, 'tail_product')
    c('p5L ligation consumes the FS product', g.steps['ligate_p5'].inputs[0].material, 'fs_product')
    c('Library construction has no PCR', any(s.kind == S.PCR for s in g.steps.values()), False)
    c('p7 adapter keeps its 3′ amino blocker', p7_adapter().strands['p7_index'].mod3, 'AmMO')
    c('rc_p5 is dephosphorylated', p5_adapter().strands['rc_p5'].mod5, 'OH')
    c('Read 2 site sits after the genomic DNA',
      library_construct().top().index(revcomp(il.TRUSEQ_READ2)) > library_construct().top().index(SPACER[:17]), True)
    c('Cohesive ends pair', (p7_geom_ok(), p5_geom_ok()), (True, True))
    path = sources_root() / Path(__file__).resolve().parents[1].name / 's41598-021-03160-8_supp_41598_2021_3160_MOESM3_ESM.xlsx'
    if path.exists():
        ns = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
        with zipfile.ZipFile(path) as z:
            ss = [''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si', ns)]
            rows = {}
            for r in E.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:row', ns):
                vals = []
                for cell in r.findall('s:c', ns):
                    v = cell.find('s:v', ns)
                    t = v.text if v is not None else ''
                    vals.append(ss[int(t)] if cell.get('t') == 's' else t)
                if len(vals) > 1:
                    rows[vals[0]] = vals[1]
        for name, value in ORDERS.items():
            c('Original Table S1 order ' + name, rows.get(name), value)
    else:
        c.skip('Table S1 transcription', 'external original unavailable')
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


def p7_geom_ok():
    return AdapterLigationGeometry.known('cohesive', tailed_gdna(), p7_adapter(), statement='x').cohesive_end_compatibility()


def p5_geom_ok():
    return AdapterLigationGeometry.known('cohesive', fs_prepared(), p5_adapter(), statement='x').cohesive_end_compatibility()


if __name__ == '__main__':
    selftest()
