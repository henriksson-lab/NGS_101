"""TruSeq PCR-Free v00 workflow; explicitly selected v22 CD adapter reference."""
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from protocol_graph import Disposition, InputRole as R, MaterialKind as M, ProtocolGraph, SequencingPlan, StepKind as K, Terminal

TITLE = 'TruSeq DNA PCR-Free'
NOTES = '01_truseq_dna_pcr_free.html'
SOURCE = ('Illumina <a href="https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-dna-pcr-free-workflow/truseq-dna-pcr-free-workflow-reference-1000000039279-00.pdf">TruSeq DNA PCR-Free Reference Guide 1000000039279 v00 (October 2017)</a>, '
          'Repair Ends and Select Library Size through Check Libraries; '
          '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf">Illumina Adapter Sequences 1000000002694 v22</a>, TruSeq DNA and RNA CD Indexes, pp.79–80.')
SUMMARY = ("The walkthrough starts with blunt, end-repaired DNA made from Covaris-sheared "
           "input. Indexed adapter ligation produces the illustrated forked substrate "
           "without library enrichment PCR. The adapter reference assigns physical "
           "index windows. The guide prescribes no read recipe; read lengths and index cycles are chosen at sequencing.")
CAVEAT = ('The workflow is v00; the separately selected CD adapter sequence reference is v22. '
          'This reconstruction does not identify a 2017 kit lot or a sample well. '
          'The eight-base physical index windows do not specify acquired index cycles. '
          'INFERRED — the productive sealed class retains two forks from the selected CD reference. '
          'Native insert bases, exact length and 5′ end groups remain unassigned. Flow-cell copying is outside this preparation graph.')
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SEQUENCING_ENDING = ('The guide quantifies cluster-capable molecules by qPCR. Sequencing primer landing '
                     'on the forked substrate, flow-cell copying and the acquired read recipe are not reconstructed here.')
READ_SPECS = (
    sp.read_spec("Sequencing output", "unassigned",
                 "Forked library for clustering after quantification and normalization",
                 "undetermined"),
)
READ_SPECS_NOTE = ("This is a preparation guide. It does not specify a sample's "
                   "acquired layout or a read start on a cluster daughter molecule.")


# v22 prints these two arms. Canonical components supply their fixed bases.
# Role windows preserve physical length without selecting a well or its orientation on a sample sheet.
def arms(prefix=''):
    u = [Segment(prefix+'P5', il.P5),
         Segment(prefix+'i5', 'J'*8, placeholder=True, feature=feature('truseq_cd_i5', 'sample_index', 'combinatorial')),
         Segment(prefix+'read1 fork', il.TRUSEQ_READ1[:-1])]
    i = [Segment(prefix+'read2 arm', il.INDEX1_PRIMER),
         Segment(prefix+'i7', 'I'*8, placeholder=True, feature=feature('truseq_cd_i7', 'sample_index', 'combinatorial')),
         Segment(prefix+'P7 reverse complement', il.P7_RC)]
    lengths = [n for n in range(1, min(len(u[-1]), len(i[0]))+1)
               if revcomp(i[0].top[:n]) == u[-1].top[-n:]]
    n = max(lengths)  # computed antiparallel terminal overlap, not an inherited stem default
    u[-1:] = [Segment(prefix+'read1 unpaired arm', u[-1].top[:-n]),
              Segment(prefix+'universal stem', u[-1].top[-n:]), Segment(prefix+'3T', 'T')]
    i[:1] = [Segment(prefix+'indexed stem', i[0].top[:n]),
             Segment(prefix+'read2 unpaired arm', i[0].top[n:])]
    return u, i


def adapter_scene():
    u, i = arms()
    sc = Scene()
    sc.strand('universal', u, label='v22 CD i5 arm')
    sc.anneal('indexed', i, to='universal', pair=('indexed stem', 'universal stem'),
              unpaired=tuple(s.name for s in i[1:]), label='v22 CD i7 arm')
    sc.overhang('universal', '3T', polarity='3-prime', owner='adapter', text='3′ dT')
    return sc


def insert_scene(label):
    return Scene.duplex([Segment('insert', 'N'*36, placeholder=True)], label=label)


def forked_product(insert):
    u, i = arms('top ')
    bu, bi = arms('bottom ')
    body = insert.segments[0]
    other = complement_segments([body])[0]
    top = [*u, body, Segment('top insert 3A', 'A'), *i]
    bottom = [*bu, other, Segment('bottom insert 3A', 'A'), *bi]
    sc = Scene(); sc.strand('top', top, label='sealed PCR-free strand')
    # Only the two adapter stems, insert and dA/dT pairs are duplex. The platform tails remain forks.
    unpaired = tuple(s.name for s in bottom if s not in (bu[-2], bu[-1], other, bottom[len(bu)+1], bi[0]))
    sc.anneal('bottom', bottom, to='top', pair=(other.name, body.name),
              unpaired=unpaired, label='opposed sealed strand')
    for strand, uni, idx, bname, aname in (
            ('top', u, i, body.name, 'top insert 3A'),
            ('bottom', bu, bi, other.name, 'bottom insert 3A')):
        sc.junction(strand, uni[-1].name, bname, 'ligation')
        sc.junction(strand, aname, idx[0].name, 'ligation')
        sc.component(strand, uni[0].name, uni[-1].name, 'CD adapter')
        sc.component(strand, idx[0].name, idx[-1].name, 'CD adapter')
    return sc


def oligos():
    u, i = arms()
    return ['v22 CD i5 arm, 5′–'+''.join(s.top for s in u).replace('J'*8, '[i5]')+'–3′',
            'v22 CD i7 arm, 5′–'+''.join(s.top for s in i).replace('I'*8, '[i7]')+'–3′']


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input('dna', 'high-molecular-weight genomic DNA', M.BIOLOGICAL,
                  state=insert_scene('genomic DNA; drawn length schematic'), primary=True)
    def change(identifier, label, kind, before, state, reagents):
        ports = [(before, R.TEMPLATE)]
        for rid, rlabel, rkind, role in reagents:
            ports.append((g.input(rid, rlabel, rkind), role))
        out = g.product(identifier+'_product', label, M.MOLECULAR, state=state)
        g.react(identifier, label, kind, ports, (out,))
        return out
    frag = change('shear', 'Covaris-sheared DNA', K.FRAGMENTATION, dna, insert_scene('sheared DNA'),
                  [('covaris', 'Covaris shearing; 350/550-bp workflow choices', M.CONDITION, R.CONDITION)])
    # Workflow guide v00, Table 8 assigns 5′ phosphorylation to ERP2/ERP3.
    repaired_state = blunt_duplex_scene(Construct(frag.state.strands['top'].segs),
                                        label='blunt repaired DNA',
                                        five_prime_phosphates=(True, True))
    blunt = change('repair', 'ERP2/ERP3 blunt end repair and 5′ phosphorylation',
                   K.END_REPAIR, frag, repaired_state,
                   [('erp', 'End Repair Mix 2 or 3', M.CATALYST, R.CATALYST)])
    def recover(identifier, label, before, state, beadlabel, waste_label):
        bead = g.input(identifier+'_beads', beadlabel, M.SELECTION)
        kept = g.product(identifier+'_kept', label, M.MOLECULAR, state=state)
        waste = g.product(identifier+'_waste', waste_label, M.WASTE)
        g.react(identifier, label, K.SELECTION, ((before,R.TEMPLATE),(bead,R.SELECTION)), (kept,waste), changes_molecule=False)
        g.discard(waste, waste_label)
        return kept
    smaller = recover('upper_cutoff', 'Transfer diluted-SPB supernatant', blunt, blunt.state,
                       'diluted SPB', 'oversized fragments remain on discarded beads')
    selected = recover('lower_cutoff', 'Retain DNA bound to undiluted SPB; wash and elute', smaller, smaller.state,
                        'undiluted SPB', 'small fragments in discarded supernatant and wash fractions')
    prep = EndPreparedDuplex(Construct(selected.state.strands['top'].segs),
                             five_prime_phosphate=True, three_prime_overhang='A')
    control_source = 'Illumina 1000000039279 v00, Adenylate 3′ Ends and Ligate Adapters'
    tailed = change('tail', 'Add complementary 3′ dA ends', K.TAILING, selected, dA_tailed_scene(prep, label='v00 opposed 3′ dA; exact insert length unassigned'),
                    [('atl', 'ATL or ATL2 A-tailing mix', M.CATALYST, R.CATALYST),
                     ('cta', 'Optional A-Tailing Control (CTA)', M.MOLECULAR, R.SPIKE_IN)])
    adapter = g.input('adapter', 'TruSeq CD Index adapter (one D7xx i7 × D5xx i5 well per sample; v22 prints both arms)', M.ADAPTER, state=adapter_scene())
    ligase = g.input('ligase', 'LIG2 ligase mix', M.CATALYST)
    ligation_control = g.input('ctl', 'Optional Ligation Control (CTL)',
                               M.MOLECULAR)
    g.declare_reviewed_scope(('cta',ligation_control.id),control_source)
    sealed = g.product('sealed', 'INFERRED — productive double-ended ligation class retaining both forks', M.MOLECULAR, state=forked_product(prep.insert),
                       inferred=True, source=SOURCE)
    other_products = g.product('nonclustering_products', 'Other library and control DNA species in the ligation mixture', M.MOLECULAR)
    geometry = AdapterLigationGeometry.known('cohesive', tailed.state, adapter.state,
                   statement='v00 specifies complementary adapter 3′ dT and insert 3′ dA, then ligation. The inferred two-end product uses v22 CD arms as a separate reference; the eight-base index windows stand for the D7xx/D5xx well chosen per sample.')
    ligation_condition = g.input('ligation_condition', '30 °C for 10 minutes', M.CONDITION)
    g.react('ligate', 'Ligate the CD adapter 3′ dT ends to the dA-tailed fragments', K.LIGATION,
             ((tailed,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),
              (ligation_control,R.SPIKE_IN),(ligation_condition,R.CONDITION)), (sealed,other_products), geometry=geometry)
    stl = g.input('stl', 'Stop Ligation Buffer', M.CONDITION)
    stopped = g.product('stopped_ligation', 'Stopped ligation mixture containing candidate and other DNA classes',
                        M.MOLECULAR, state=sealed.state)
    g.react('stop_ligation', 'Stop ligation in the same reaction mixture', K.QUENCHING,
            ((sealed, R.TEMPLATE), (other_products, R.TEMPLATE), (stl, R.CONDITION)),
            (stopped,), changes_molecule=False)
    one = recover('postligation_round1', 'First SPB cleanup, ethanol wash and RSB elution', stopped, stopped.state,
                   '42.5 µl SPB, then 52.5 µl RSB', 'first cleanup discarded supernatant and wash fractions')
    two = recover('postligation_round2', 'Second SPB cleanup, ethanol wash and RSB elution', one, one.state,
                   '50 µl SPB, then 22.5 µl RSB', 'second cleanup discarded supernatant and wash fractions')
    check = g.product('quantification_sample', 'At least 2 µl original stock for analytical library quantification',
                      M.QC, state=two.state)
    sizing_sample = g.product('sizing_sample', 'Separate diluted library sample for qualitative sizing',
                              M.QC, state=two.state)
    stock = g.product('quantified_stock', 'Library stock outside the analytical allocation',
                      M.MOLECULAR, state=two.state)
    g.react('allocate_qpcr', 'Allocate separately for qPCR, qualitative sizing and production',
            K.SPLIT, ((two, R.TEMPLATE),), (check, sizing_sample, stock), changes_molecule=False)
    assay = g.input('kapa_quantification', 'KAPA Library Quantification Kit, Illumina/Universal',
                    M.CONDITION)
    standards = g.input('kapa_standards', 'KAPA DNA Standards 1–6 in dedicated wells', M.MOLECULAR)
    assayed_standards = g.product('assayed_standards', 'qPCR standard wells after measurement', M.QC)
    calibration = g.product('calibration_curve', 'qPCR standard curve', M.CONDITION)
    g.react('measure_standards', 'Measure DNA standards in independent qPCR wells',
            K.GENERIC, ((standards, R.TEMPLATE), (assay, R.CONDITION)),
            (assayed_standards, calibration), changes_molecule=False)
    g.mark_terminal(Terminal(assayed_standards.id, Disposition.QC, 'Separate calibration wells.'))
    assayed_sample = g.product('assayed_quantification', 'Analytical qPCR wells after measurement', M.QC)
    concentration = g.product('stock_concentration', 'Size-adjusted estimate of original library concentration',
                              M.CONDITION)
    g.react('measure_library_concentration', 'Measure the two independent library dilutions by qPCR',
            K.GENERIC, ((check, R.TEMPLATE), (assay, R.CONDITION), (calibration, R.CONDITION)),
            (assayed_sample, concentration), changes_molecule=False)
    g.mark_terminal(Terminal(assayed_sample.id, Disposition.QC, 'Analytical qPCR sample.'))
    analyzer = g.input('sizing_instrument', 'Source High Sensitivity chip or NGS kit', M.CONDITION)
    sizing = g.product('size_profile', 'Qualitative size profile of PCR-free library', M.QC)
    g.react('measure_library_size', 'Measure size distribution for qualitative QC',
            K.GENERIC, ((sizing_sample, R.TEMPLATE), (analyzer, R.CONDITION)), (sizing,),
            changes_molecule=False)
    g.mark_terminal(Terminal(sizing.id, Disposition.QC,
                             'The guide excludes this estimate from the qPCR size adjustment.'))
    normalize = g.input('normalize_buffer', 'Tris–HCl and Tween 20 normalization buffer', M.CONDITION)
    aliquot = g.product('normalization_aliquot', '5 µl library transferred to DCT plate',
                        M.MOLECULAR, state=stock.state)
    remaining = g.product('remaining_stock', 'Library remaining outside the DCT allocation',
                          M.MOLECULAR, state=stock.state)
    g.react('allocate_dct', 'Transfer the selected library allocation to the DCT plate',
            K.SPLIT, ((stock, R.TEMPLATE),), (aliquot, remaining))
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED, 'Amount unassigned after stock transfers.'))
    library = g.product('library', 'Normalized PCR-free library for clustering', M.LIBRARY,
                        state=aliquot.state)
    g.react('normalize', 'Normalize the selected allocation to 4 nM using the measured concentration',
            K.GENERIC, ((aliquot, R.TEMPLATE), (normalize, R.CONDITION), (concentration, R.CONDITION)),
            (library,), changes_molecule=False)
    g.sequence(library, SequencingPlan(limitation=SEQUENCING_ENDING, acquisition='unspecified'))
    g.declare_reviewed_scope(('repair','upper_cutoff','lower_cutoff','tail','adapter','ligate',
                              'stop_ligation','postligation_round1','postligation_round2', 'dna','covaris','shear',
                              'erp','upper_cutoff_beads','lower_cutoff_beads','atl','ligase','ligation_condition','stl',
                              'postligation_round1_beads','postligation_round2_beads','postligation_round2_kept',
                              'allocate_qpcr','kapa_quantification','kapa_standards','measure_standards',
                              'measure_library_concentration','sizing_instrument','measure_library_size',
                              'allocate_dct','normalize_buffer','normalize','library'), SOURCE)
    return g.require_publishable()
