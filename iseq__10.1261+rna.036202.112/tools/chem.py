"""Private source-qualified iSeq graph for the two mouse brain libraries."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))

from adapter_ligation import reported_adapter_end
from chemdraw import (
    Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel,
)
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from illumina import (P5, P7, P7_RC, INDEX1_PRIMER, STEM, STEM_COMPLEMENT, TRUSEQ_P5_FULL, TRUSEQ_SMALL_RNA_PCR_ARM,
                      TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5)
from adapter_ligation import AdapterLigationGeometry
from chemdraw import complement_segments
from pcr import PCRPrimer
import seqprimers as sp
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as M, ProtocolGraph, SequencingPlan,
    DetailView, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as K,
    Terminal,
)
from protocol_model import role

PAGE_FILE = 'iseq.html'
TITLE = 'iSeq'
AUTHORITY = 'Cattenoz et al., RNA (2013), Results p. 259 and Methods p. 266.'
SMALL_RNA = 'Illumina TruSeq Small RNA 15004197 Rev. A, pp. 10–11 and 17–24.'
TRUSEQ_RNA = 'Illumina TruSeq RNA 15008136 Rev. A, pp. 36–64.'
SUPP = 'Cattenoz et al., RNA (2013), Supplemental Protocol (SuppMaterialREV.pdf).'
READ_LAYOUT = {'Read 1': 65, 'Read 2': 65}
RA5 = TRUSEQ_SMALL_RNA_RA5.replace('T', 'U')
RA3 = TRUSEQ_SMALL_RNA_RA3
RTP = 'G' + revcomp(RA3)
RP1 = P5 + TRUSEQ_SMALL_RNA_RA5[:21]
RPI_INDEX = feature('iseq_i7', 'sample_index', 'unknown')
PCR_PRIMER_EXCEPTIONS = {}
ADAPTER_SOURCE = ('Illumina TruSeq indexed adapter, drawn as inferred standard vendor chemistry; '
                  'the Rev. A guide 15008136 names the AR001-AR012 family but prints no adapter orders')
PPC_P5 = PCRPrimer('PPC P5-end primer', P5[:20], anneal_nt=20, inferred=True)
PPC_P7 = PCRPrimer('PPC P7-end primer', P7[:21], anneal_nt=21, inferred=True)
PPC_NOTE = ('INFERRED — the PCR Primer Cocktail oligo orders are not printed in the guide on disk. The cocktail is '
            'drawn as the terminal 20-base P5 and 21-base P7 pair that anneals to the adapter ends; the same '
            'pair is the Illumina quantification primer pair.')
READ1_SMALL_RNA = 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC'
I_INDEX = feature('iseq_i7_index', 'sample_index', 'unknown')
B_INDEX = feature('iseq_b_index', 'sample_index', 'unknown')


def i_library():
    """I-RNA library, sense strand: RP1 end, RNA-derived insert, RA3, RPI arm, index, P7 (inferred, kit-defined)."""
    return Construct([
        Segment('P5', P5, 'p5', inferred=True),
        Segment('RA5-derived 5′ adapter', TRUSEQ_SMALL_RNA_RA5, 'r1', inferred=True),
        Segment('I-RNA insert upstream of the cleavage site', 'X' * 38, placeholder=True),
        Segment('RA3 3′ adapter', TRUSEQ_SMALL_RNA_RA3, 'r2', inferred=True),
        Segment('RPI arm', 'AACTCCAGTCAC', 'r2', inferred=True),
        Segment('RPI index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I_INDEX),
        Segment('P7 reverse complement', P7_RC, 'p7', inferred=True)], name='iSeq I-RNA library')


def b_library(insert='X' * 38):
    return Construct([
        Segment('P5 and Read 1 arm', TRUSEQ_P5_FULL, 'p5', inferred=True),
        Segment('B-RNA-derived cDNA', insert, placeholder=True),
        Segment('dA junction', 'A', inferred=True),
        Segment('Index 1 / Read 2 arm', INDEX1_PRIMER, 'r2', inferred=True),
        Segment('Adapter index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=B_INDEX),
        Segment('P7 reverse complement', P7_RC, 'p7', inferred=True)], name='iSeq B-RNA library')


def truseq_adapter_scene():
    """Forked TruSeq indexed adapter: universal strand (3′ T) paired to the indexed strand over the 12-base stem."""
    uni_arm = Segment('universal arm (P5 and Read 1)', TRUSEQ_P5_FULL[:-13], 'p5', inferred=True)
    uni_stem = Segment('universal stem', STEM_COMPLEMENT, 'r2', inferred=True)
    uni_t = Segment('universal 3′ T', 'T', 'r2', inferred=True)
    idx_stem = Segment('indexed stem', STEM, 'r2', inferred=True)
    idx_arm = [Segment('indexed Read 2 arm', INDEX1_PRIMER[len(STEM):], 'r2', inferred=True),
               Segment('adapter index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=B_INDEX),
               Segment('indexed P7 arm', P7_RC, 'p7', inferred=True)]
    sc = Scene()
    sc.strand('indexed strand', [idx_stem, *idx_arm], label='INFERRED — TruSeq indexed adapter, indexed strand', mod5='p')
    sc.anneal('universal strand', [uni_arm, uni_stem, uni_t], to='indexed strand',
              pair=('universal stem', 'indexed stem'), label='INFERRED — universal strand',
              unpaired=('universal arm (P5 and Read 1)',))
    sc.ligation_end('universal strand', 'universal 3′ T', kind='cohesive', polarity='3-prime',
                    owner='adapter', text='3′ T overhang')
    return sc


def b_ligated_scene(tailed):
    insert = list(tailed.strands['top'].segs)[:-1]
    uni_arm = Segment('universal arm (P5 and Read 1)', TRUSEQ_P5_FULL[:-13], 'p5', inferred=True)
    uni_stem = Segment('universal stem', STEM_COMPLEMENT, 'r2', inferred=True)
    uni_t = Segment('universal 3′ T', 'T', 'r2', inferred=True)
    a_base = Segment('insert 3′ dA', 'A', inferred=True)
    idx_stem = Segment('indexed stem', STEM, 'r2', inferred=True)
    idx_arm = [Segment('indexed Read 2 arm', INDEX1_PRIMER[len(STEM):], 'r2', inferred=True),
               Segment('adapter index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=B_INDEX),
               Segment('indexed P7 arm', P7_RC, 'p7', inferred=True)]
    top = [uni_arm, uni_stem, uni_t, *insert, a_base, idx_stem, *idx_arm]
    core = [uni_stem, uni_t, *insert, a_base, idx_stem]
    bottom_core = complement_segments(core)
    bottom = [Segment('universal arm (opposite end)', TRUSEQ_P5_FULL[:-13], 'p5', inferred=True), *bottom_core,
              *[Segment(x.name + ' (opposite end)', x.top, x.tag, x.placeholder, True, feature=x.feature) for x in idx_arm]]
    sc = Scene()
    sc.strand('top', top, label='INFERRED — adapter-ligated B-RNA cDNA')
    sc.anneal('bottom', bottom, to='top', pair=(bottom_core[0].name, idx_stem.name), label='INFERRED — adapter-ligated B-RNA cDNA',
              unpaired=('universal arm (opposite end)', *[x.name + ' (opposite end)' for x in idx_arm]))
    return sc, Construct(top, name='adapter-ligated B-RNA cDNA')


def strand(label, *parts, junction=None, mod5='', mod3=''):
    state = Scene()
    state.strand('molecule', parts or [role(label)], label=label, mod5=mod5, mod3=mod3)
    if junction:
        state.junction('molecule', *junction)
    return state


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY)

    def operation(key, label, kind, template, *inputs, state=None, source=None,
                  reason='', geometry=None, output_kind=M.MOLECULAR):
        output = g.product(key + '_product', label, output_kind,
                           state=state if state is not None else strand(label), source=source)
        g.react(key, label, kind, ((template, R.TEMPLATE), *inputs), (output,),
                source=source, reason=reason, geometry=geometry)
        return output

    def reagent(key, label, kind, role_, *, state=None, source=None):
        return g.input(key, label, kind, state=state, source=source), role_

    def aliquot(key, label, template):
        used = g.product(key + '_used', label, M.MOLECULAR, state=template.state)
        remainder = g.product(key + '_remainder', 'Possible remaining stock', M.MOLECULAR,
                              state=template.state)
        g.react(key, label, K.SPLIT, ((template, R.TEMPLATE),), (used, remainder))
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'Remaining stock and later handling are unassigned.'))
        return used

    total = g.input('rna', 'Mouse brain total RNA', M.BIOLOGICAL,
                    state=strand('Total RNA'), primary=True)
    figure1 = 'Cattenoz et al., published Figure 1 and Results: The iSeq protocol'
    oxidation = reagent('terminal_oxidation_reagent', 'Sodium periodate in sodium acetate, dark',
                         M.CONDITION, R.CONDITION, source=SUPP)
    oxidized = operation('oxidize_rna_end', 'Oxidize the terminal RNA ribose',
                         K.CHEMICAL_CONVERSION, total, oxidation,
                         state=strand('RNA before labeling', role('RNA backbone'),
                                      role('Oxidized terminal ribose')), source=figure1)
    tag = reagent('biotin', 'Biotin hydrazide (Sigma B7639)', M.MOLECULAR, R.STRUCTURAL,
                  source=SUPP)
    labeling = reagent('biotinylation_conditions', 'Source labeling conditions',
                       M.CONDITION, R.CONDITION, source=figure1)
    tagged = operation('tag_rna', 'Attach biotin to the oxidized RNA 3′ end',
                       K.CHEMICAL_CONVERSION, oxidized, tag, labeling,
                       state=strand('RNA before glyoxal treatment', role('RNA backbone'),
                                    role('Biotin-bearing 3′ end')), source=figure1)
    mask = reagent('glyoxal_borate', 'Glyoxal in sodium phosphate/DMSO, then sodium borate',
                   M.CONDITION, R.CONDITION, source=SUPP)
    protected = operation('protect_g', 'Protect guanosines with glyoxal and borate',
                          K.CHEMICAL_CONVERSION, tagged, mask)
    beads = reagent('streptavidin', 'Dynabeads M-270 streptavidin beads in Tris-borate',
                    M.SELECTION, R.SELECTION, source=SUPP)
    captured = operation('bind', 'Immobilize tagged RNA on streptavidin beads', K.BINDING, protected, beads)
    nuclease = reagent('rnase_t1', 'RNase T1 (Ambion AM2280)', M.CATALYST, R.CATALYST, source=SUPP)
    # Supplemental Protocol: RNase T1 cleavage leaves a phosphorylated 3' end on I-RNA.
    i_region = strand('Representative released I-RNA',
                      role('Unassigned RNA sequence'), role('3′ terminal inosine'), mod3='p')
    released = g.product('released', 'I-RNA: collected released RNA', M.MOLECULAR,
                         state=i_region)
    bead_retained = g.product('retained', 'Residual RNA on capture beads', M.MOLECULAR,
                              state=strand('Bead-retained RNA with original 3′ biotin tag'))
    g.react('cleave', 'RNase T1 cleaves accessible sites and releases the I-RNA fraction',
            K.DIGESTION, ((captured, R.TEMPLATE), nuclease), (released, bead_retained))
    precipitation = reagent('i_precipitation_conditions',
                             'MinElute column cleanup (Results: precipitation)',
                             M.CONDITION, R.CONDITION, source=SUPP)
    i_pellet = g.product('i_precipitated_rna', 'Precipitated I-RNA from the released fraction',
                         M.MOLECULAR, state=i_region)
    i_supernatant = g.product('i_precipitation_supernatant', 'Supernatant outside the RNA pellet',
                               M.WASTE)
    g.react('i_precipitate', 'Recover the released I-RNA by precipitation', K.CLEANUP,
            ((released, R.TEMPLATE), precipitation), (i_pellet, i_supernatant),
            changes_molecule=False,
            source='Cattenoz et al., Results p. 258, The iSeq protocol; ' + SUPP)
    g.discard(i_supernatant, 'Outside the recovered I-RNA fraction.')
    formamide = reagent('formamide', '95% formamide with EDTA, heated', M.CONDITION, R.CONDITION,
                        source=SUPP)
    eluted = operation('elute', 'Elute the separate B-RNA fraction with formamide',
                       K.EXTRACTION, bead_retained, formamide)
    heat = reagent('heat', 'Heat in sodium phosphate/DMSO to remove glyoxal', M.CONDITION,
                   R.CONDITION, source=SUPP)
    i_uncapped = operation('i_deprotect', 'Remove glyoxal from the I-RNA fraction',
                           K.CHEMICAL_CONVERSION, i_pellet, heat, state=i_region)
    b_input = operation('b_deprotect', 'Remove glyoxal from the B-RNA fraction',
                        K.CHEMICAL_CONVERSION, eluted, heat)
    tap = reagent('tap', 'TAP (Epicentre T19050)', M.CATALYST, R.CATALYST, source=SUPP)
    decapped = operation('decap', 'Remove cap-like 5′ modifications', K.CHEMICAL_CONVERSION,
                         i_uncapped, tap, state=i_uncapped.state)
    pnk = reagent('pnk', 'T4 PNK in ATP-containing T4 DNA ligase buffer', M.CATALYST, R.CATALYST,
                  source=SUPP)
    insert = role('I-RNA insert upstream of the cleavage site')
    terminal_i = role('Selected 3′ terminal inosine')
    i_input = operation('repair', 'Remove the 3′ phosphate and phosphorylate the 5′ end with PNK',
                        K.END_REPAIR, decapped, pnk, source=SUPP,
                        state=strand('Selected repaired I-RNA', insert, terminal_i, mod5='p'))
    i_input = aliquot('i_aliquot', 'Take an aliquot of repaired I-RNA', i_input)

    ra3 = Segment('TruSeq RA3', RA3)
    ra5 = Segment('TruSeq RA5', RA5)
    for key, adapter, end in (('ra3', ra3, '5-prime'), ('ra5', ra5, '3-prime')):
        seq = adapter.top
        tip, body = (seq[:1], seq[1:]) if end == '5-prime' else (seq[-1:], seq[:-1])
        geometry = reported_adapter_end(
            adapter.name, kind='single-strand', polarity=end, terminal_sequence=tip,
            body_sequence=body, substrate_scenes=(i_input.state,),
            statement='Kit-defined ligating end; accession-specific terminal modifications remain unassigned.')
        stock = reagent(key, adapter.name, M.ADAPTER, R.STRUCTURAL,
                        state=geometry.scenes[0], source=SMALL_RNA)
        ligase = reagent(key + '_ligase', 'TruSeq RNA ligase preparation', M.CATALYST,
                          R.CATALYST, source=SMALL_RNA)
        retained = i_input.state.strands['molecule'].segs
        if key == 'ra3':
            product = strand('Kit-defined RNA ligation product', *retained, adapter,
                             junction=(retained[-1].name, adapter.name, '3′ adapter junction'))
        else:
            product = strand('Kit-defined RNA ligation product', adapter, *retained,
                             junction=(adapter.name, retained[0].name, '5′ adapter junction'))
            product.junction('molecule', retained[-2].name, retained[-1].name,
                             'Retained 3′ adapter junction')
        i_input = operation(key + '_ligate', 'Ligate ' + adapter.name, K.LIGATION,
                            i_input, stock, ligase, source=SMALL_RNA,
                            state=product, geometry=geometry)

    rtp_contact = Segment('RTP paired 3′ portion', RTP[1:])
    rtp_overhang = Segment('RTP 5′ leader', RTP[:1])
    rt = reagent('irt', 'TruSeq RTP', M.OLIGO, R.STRUCTURAL,
                 state=strand('RTP', rtp_overhang, rtp_contact), source=SMALL_RNA)
    priming_conditions = reagent('irt_annealing', 'TruSeq RTP heating and rapid cooling',
                                 M.CONDITION, R.CONDITION, source=SMALL_RNA)
    primed_view = strand('Representative adapter-ligated I-RNA',
                         *i_input.state.strands['molecule'].segs)
    primed_view.anneal('rtp', [rtp_overhang, rtp_contact], to='molecule',
                       pair=(rtp_contact.name, ra3.name), label='RTP bound to RA3')
    primed = operation('i_prime', 'Anneal RTP to the 3′ adapter before reverse transcription',
                       K.HYBRIDIZATION, i_input, rt, priming_conditions,
                       state=primed_view, source=SMALL_RNA)
    rt_enzyme = reagent('irt_enzyme', 'Reverse transcriptase', M.CATALYST, R.CATALYST, source=SMALL_RNA)
    i_copy = operation('i_copy', 'Reverse-transcribe the adapter-ligated RNA', K.REVERSE_TRANSCRIPTION,
                       primed, (primed, R.SELF_PRIMER), rt_enzyme, source=SMALL_RNA,
                       state=strand('Representative cDNA',
                                    Segment('TruSeq RTP', RTP),
                                    Segment('DNA opposite terminal inosine', 'C', inferred=True),
                                    role('Copied I-RNA upstream of the cleavage site'),
                                    Segment('RA5-derived cDNA', revcomp(TRUSEQ_SMALL_RNA_RA5))))
    rp1 = Construct([Segment('RP1', RP1)], name='TruSeq RP1')
    rpi = strand('TruSeq RPI family', Segment('P7', P7),
                 Segment('Six-base index choice', 'NNNNNN', 'cbc', placeholder=True,
                         feature=RPI_INDEX),
                 Segment('RPI common arm', TRUSEQ_SMALL_RNA_PCR_ARM))
    first_contact = StrandPCRGeometry(
        i_copy.state, (PCRStrandContact('molecule', 'i_forward', rp1, len(RP1) - len(P5)),),
        'The kit RP1 pairs on the retained representative cDNA when reverse transcription '
        'reaches the RA5 arm. RPI acts on its reciprocal copy. Exact first-cycle occupancy '
        'and the selected index remain open.')
    first, = first_contact.bindings()
    first_copy = first.product('Conditional I-RNA first PCR copy')
    indexed_primer = Construct(rpi.strands['molecule'].segs, name='TruSeq RPI family')
    second = PrimerExtension(
        first_copy, indexed_primer, len(RTP) - 1,
        'The RPI common arm pairs on the new copy of the RA3-complementary RTP interval. '
        'The physical index member and full product distribution remain unresolved.')
    copies = Scene()
    copies.strand('RP1-founded copy', first_copy.segments,
                  label='INFERRED — RP1-founded copy reaching the RTP region')
    copies.strand('RPI-founded copy', second.product().segments,
                  label='INFERRED — reciprocal RPI copy with the index member unresolved')
    copies.strand('other species', [role('Remaining input templates and reaction products')])
    i_lib = amplify(operation, reagent, 'i', i_copy, SMALL_RNA,
                    'RP1 and an RPI member amplify cDNA and add the index', 'RP1', 'RPI family',
                    forward_state=rp1, reverse_state=indexed_primer, geometry=first_contact, state=copies)
    g.annotate(DetailView('i_pcr', 'INFERRED — RPI contact on the reciprocal copy',
                          second.statement, state=second.rows()))
    i_lib = operation('i_selection', 'I-RNA library endpoint with disputed size-selection history',
                      K.MAGIC, i_lib, output_kind=M.LIBRARY,
                      state=Scene.duplex(list(i_library()), label='INFERRED — I-RNA library (kit-defined ends)'),
                      reason='Methods report an AMPure selection for inserts over 100 nt; Results report no size selection. The stage and actual recovery are unresolved.')

    b_input = aliquot('b_aliquot', 'Take an aliquot of B-RNA', b_input)
    fragmentation = reagent('b_fragmentation', 'TruSeq RNA fragmentation conditions', M.CONDITION, R.CONDITION, source=TRUSEQ_RNA)
    fragmented = operation('b_fragment', 'Fragment B-RNA before cDNA synthesis', K.FRAGMENTATION,
                           b_input, fragmentation, source=TRUSEQ_RNA,
                           state=strand('Fragmented B-RNA; selected original tag-bearing class unassigned'))
    b_rt = reagent('brt_primer', 'TruSeq RNA random primer mix', M.OLIGO, R.STRUCTURAL, source=TRUSEQ_RNA)
    b_rt_enzyme = reagent('brt', 'Reverse transcriptase', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    b_copy = operation('b_copy', 'Copy B-RNA fragments', K.REVERSE_TRANSCRIPTION,
                       fragmented, b_rt, b_rt_enzyme, source=TRUSEQ_RNA)
    second = reagent('second_strand', 'Second-strand synthesis mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    insert_b = Segment('B-RNA-derived cDNA', 'X' * 16, placeholder=True)
    duplex = Scene.duplex([insert_b], label='B-RNA-derived duplex DNA')
    b_duplex = operation('b_second', 'Make second-strand cDNA', K.EXTENSION, b_copy, second,
                         source=TRUSEQ_RNA, state=duplex)
    end_mix = reagent('end_mix', 'End repair mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    repaired_ends = Scene()
    repaired_ends.strand('top', [insert_b], label='Blunt end-repaired cDNA', mod5='p')
    repaired_ends.anneal(
        'bottom', [Segment('Complementary cDNA', 'X' * len(insert_b.top), placeholder=True)],
        to='top', pair=('Complementary cDNA', insert_b.name), label='Blunt end-repaired cDNA',
        mod5='p',
    )
    repaired = operation('b_repair', 'Repair and phosphorylate duplex cDNA ends',
                         K.END_REPAIR, b_duplex, end_mix,
                         source=TRUSEQ_RNA, state=repaired_ends)
    tail_mix = reagent('tail_mix', 'A-tailing mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    tailed = operation('b_tail', 'Add 3′ dA to the repaired duplex', K.TAILING, repaired, tail_mix,
                       source=TRUSEQ_RNA, state=dA_tailed_scene(
                           EndPreparedDuplex(Construct([insert_b]), five_prime_phosphate=True)))
    adapter_state = truseq_adapter_scene()
    adapter_geometry = AdapterLigationGeometry.known(
        'cohesive', tailed.state, adapter_state,
        statement='Rev. A guide 15008136 describes one adapter 3′ dT complementary to the substrate 3′ dA. '
                  'The forked universal and indexed strands are the standard TruSeq adapter, drawn as inferred; '
                  'the AR member and its six-base index used by the study are not assigned.')
    adapter = reagent('b_adapter', 'TruSeq RNA AR001–AR012 indexed adapter family',
                      M.ADAPTER, R.STRUCTURAL, state=adapter_state, source=ADAPTER_SOURCE)
    ligase = reagent('b_ligase', 'TruSeq RNA DNA ligase mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    ligated_view, ligated_construct = b_ligated_scene(tailed.state)
    b_adapted = operation('b_ligate', 'Ligate a TruSeq RNA indexed adapter to dA-tailed cDNA',
                          K.LIGATION, tailed, adapter, ligase, source=TRUSEQ_RNA,
                          geometry=adapter_geometry, state=ligated_view)
    ppc_source = TRUSEQ_RNA + ' Enrich DNA Fragments, PCR Primer Cocktail.'
    cocktail, _ = reagent('b_primer_cocktail', 'TruSeq RNA PCR Primer Cocktail',
                         M.MOLECULAR, R.STRUCTURAL, source=ppc_source)
    forward = g.product('b_forward', 'P5-end oligo of the PCR Primer Cocktail (inferred)',
                        M.OLIGO, state=Construct([Segment(PPC_P5.name, PPC_P5.sequence, 'p5', inferred=True)]),
                        inferred=True, source=PPC_NOTE)
    reverse = g.product('b_reverse', 'P7-end oligo of the PCR Primer Cocktail (inferred)',
                        M.OLIGO, state=Construct([Segment(PPC_P7.name, PPC_P7.sequence, 'p7', inferred=True)]),
                        inferred=True, source=PPC_NOTE)
    g.react('b_primer_components', 'Represent oligos supplied by one primer cocktail',
            K.GENERIC, ((cocktail, R.TEMPLATE),), (forward, reverse),
            source=ppc_source, changes_molecule=False)
    master_mix = reagent('b_pcr_master_mix', 'TruSeq RNA PCR Master Mix',
                          M.CATALYST, R.CATALYST, source=ppc_source)
    b_lib = operation(
        'b_pcr', 'Enrich the already indexed cDNA by PCR', K.PCR, b_adapted,
        (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), master_mix,
        state=Scene.duplex(list(b_library()), label='INFERRED — amplified B-RNA library'),
        source=ppc_source,
        geometry=PCRGeometry.exact(
            ligated_construct, PPC_P5, PPC_P7,
            statement=PPC_NOTE + ' The P5-end primer matches the universal arm; the P7 primer pairs with the '
                      'P7 arm of the indexed strand.'))
    selection = reagent('b_selection_condition', 'Reported B-RNA size selection', M.SELECTION, R.SELECTION)
    b_lib = operation('b_selection', 'B-RNA library endpoint with reported size selection', K.MAGIC,
                      b_lib, selection, state=b_lib.state, output_kind=M.LIBRARY,
                      reason='Results report B-RNA library size selection; its placement and range remain unassigned.')

    platform = g.input('gaiix', 'Illumina Genome Analyzer IIx', M.CONDITION,
                       source=AUTHORITY)
    for prefix, output in (('i', i_lib), ('b', b_lib)):
        allocations = tuple(
            g.product(f'{prefix}_lane_{lane}_allocation', f'Library allocated to lane {lane}',
                      M.LIBRARY, state=output.state)
            for lane in (1, 2)
        )
        g.react(prefix + '_allocate_lanes', 'Allocate this prepared library to its two reported lanes',
                K.SPLIT, ((output, R.TEMPLATE),), allocations,
                source=AUTHORITY, changes_molecule=False)
        if prefix == 'i':
            read2_candidate = sp.custom(
                'Read 2', 'Candidate Read 2 primer (RPI 3′ arm)', 'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA',
                'Candidate only: the RPIx 3′ arm in the Illumina TruSeq Small RNA index-primer table; '
                'the study names no Read 2 primer')
            read1 = sp.custom(
                'Read 1', 'Small RNA sequencing primer', READ1_SMALL_RNA,
                'Illumina Small RNA sequencing primer, as used for the legacy and TruSeq Small RNA libraries; '
                'inferred, not printed in the guides on disk')
            plan_args = dict(library=i_library(), primers=(read1, read2_candidate), acquired_roles=('Read 1',),
                             unassigned_roles=('Read 2',), read_lengths={'Read 1': 65},
                             read_uses={'Read 1': 'include'},
                             limitation='The Methods report paired 65-nt reads on two lanes. The Read 1 primer is the '
                                        'vendor Small RNA sequencing primer (inferred). The study names no Read 2 primer; '
                                        'neither the PE nor the TruSeq Read 2 primer matches the Small RNA 3′ adapter, so the '
                                        'RPI arm is drawn as a labelled candidate for the mate that reads from the RNA 3′ end. '
                                        'Index reads are not reported.')
        else:
            plan_args = dict(library=b_library(), primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
                             acquired_roles=('Read 1', 'Read 2'), read_lengths=READ_LAYOUT,
                             read_uses={'Read 1': 'include', 'Read 2': 'include'},
                             limitation='The Methods report paired 65-nt reads on two lanes. The standard TruSeq Read 1 and '
                                        'Read 2 sites are drawn as inferred; the study names no primers and reports no index read.')
        for lane, allocation in enumerate(allocations, 1):
            endpoint = prefix if lane == 1 else prefix + '_lane_2'
            loading = g.product(endpoint + '_sequencing',
                                f'Genome Analyzer IIx library on lane {lane}',
                                M.LIBRARY, state=allocation.state)
            g.react(endpoint + '_load', f'Submit this library allocation on lane {lane}',
                    K.GENERIC, ((allocation, R.TEMPLATE), (platform, R.CONDITION)), (loading,),
                    source=AUTHORITY, changes_molecule=False)
            g.sequence(loading, SequencingPlan(**plan_args))
    g.annotate(SourceDiscrepancy(
        'i_selection', 'I-RNA size-selection history',
        (SourceClaim('Published Results, p. 259', 'No size selection.'),
         SourceClaim('Published Methods, p. 266', 'AMPure selection for inserts over 100 nt.')),
        'Leave the I-RNA selection history unresolved.',
        'Both descriptions refer to preparation of the same I-RNA library.',
        'Exact timing, applied selection, and recovered classes are unassigned.'))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), AUTHORITY)
    g.add_source_item(SourceItem(
        'supplemental_protocol', 'Detailed iSeq Supplemental Protocol',
        'The published Methods p. 266 delegate mouse RNA extraction and fraction preparation details. '
        'The issue PDF identifies the supplemental record at '
        'https://rnajournal.cshlp.org/content/suppl/2012/12/10/rna.036202.112.DC1. '
        'Read 2026-12-20: periodate oxidation, biotin hydrazide, glyoxal, M-270 capture, '
        'RNase T1 release, formamide elution, deglyoxalation, TAP and PNK. '
        'It contains no library-construction or size-selection step.'))
    g.cover_source_item(SourceCoverage('supplemental_protocol', 'modelled', 'cleave'))
    g.add_source_item(SourceItem(
        'i_size_history', 'I-RNA size-selection history',
        'Published Results p. 259 and Methods p. 266 give different I-RNA size-selection descriptions.'))
    g.cover_source_item(SourceCoverage('i_size_history', 'modelled', 'i_selection'))
    return g


def amplify(operation, reagent, key, template, source, label, forward, reverse,
            *, forward_state=None, reverse_state=None, geometry=None, state=None):
    f = reagent(key + '_forward', forward, M.OLIGO, R.STRUCTURAL, state=forward_state, source=source)
    r = reagent(key + '_reverse', reverse, M.OLIGO, R.STRUCTURAL, state=reverse_state, source=source)
    pol = reagent(key + '_polymerase', 'Library PCR polymerase', M.CATALYST, R.CATALYST, source=source)
    return operation(key + '_pcr', label, K.PCR, template, f, r, pol, source=source,
                     state=state,
                     geometry=geometry or PCRGeometry.unavailable(
                         template.state,
                         reason="First-cycle primer placement and exact index member remain unassigned."))


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    i_read = SequencingReadout('i_sequencing', caption='INFERRED — I-RNA library (TruSeq Small RNA ends)')
    b_read = SequencingReadout('b_sequencing', caption='INFERRED — B-RNA library (TruSeq RNA ends)')
    return '\n'.join((
        head(TITLE), '<div class="wrap"' + complete + '><h1>iSeq</h1>',
        '<p><a href="01_iseq.html">Research notes</a> · <a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('INFERRED — both library ends are standard Illumina chemistry drawn from the named kits: the '
             'TruSeq Small RNA adapters and primers for I-RNA, and a TruSeq indexed adapter with a PCR Primer '
             'Cocktail for B-RNA. The cocktail oligo orders and the Read 2 primer of the I-RNA run are not printed '
             'in the sources and are labelled where they appear.'),
        info('The I-RNA and bead-retained B-RNA fractions originate from the same mouse-brain '
             'RNA. The Supplemental Protocol gives the fraction preparation through TAP and '
             'PNK; it does not describe library construction or size selection.'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>I-RNA — RNase T1 release</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'i_sequencing', stop_steps={'bind'})),
        '<h2>B-RNA — bead-retained material</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'b_sequencing')),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info('I-RNA and B-RNA each used two Genome Analyzer IIx lanes and paired 65-base reads. The I-RNA pair '
             'locates the released RNA’s 3′ end. Reverse transcription copies terminal inosine as C in the '
             'complementary cDNA, so a G call opposite genomic A in RNA orientation is the candidate editing '
             'signal. The separate B-RNA library supplies coverage and background comparisons.'),
        '<h3>I-RNA library</h3>', i_read.render_library(g),
        '<h3>B-RNA library</h3>', b_read.render_library(g),
        render_annotations(g, AnnotationSlot.SEQUENCING),
        '</section>',
        '</div>',
    ))


def selftest():
    from checks import Check

    g = protocol_graph()
    c = Check()
    c('RNase T1 produces distinct collected and retained inputs', g.steps['cleave'].outputs,
      ('released', 'retained'))
    c('Graph is publishable', g.publishable, True)
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    i_plan = g.sequencing['i_sequencing']
    c('Neither the PE nor the TruSeq Read 2 primer lands on the Small RNA 3′ adapter',
      [sp.locate(i_plan.library, p) for p in (sp.TRUSEQ['R2'], sp.custom('Read 2', 'PE Read 2', 'CGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT', 'Illumina PE'))],
      [None, None])
    c('The candidate Read 2 primer lands on the I-RNA library RA3 end',
      sp.locate(i_plan.library, i_plan.primers[1]) is not None, True)
    c('B-RNA TruSeq Read 1 and Read 2 land',
      [sp.locate(g.sequencing['b_sequencing'].library, p) is not None for p in g.sequencing['b_sequencing'].primers],
      [True, True])
    c('I-RNA index enters at PCR', g.steps['i_pcr'].inputs[2].material, 'i_reverse')
    c('B-RNA adapter enters before PCR', g.steps['b_pcr'].inputs[0].material, 'b_ligate_product')
    c('Supplemental Protocol is accounted for after the 2026-12-20 read',
      "authoritative source item 'supplemental_protocol' is not accounted for" in g.publication_problems(), False)
    c('RNase T1 release carries a 3-prime phosphate that PNK removes',
      (g.materials['released'].state.strands['molecule'].mod3,
       g.materials['repair_product'].state.strands['molecule'].mod3,
       g.materials['repair_product'].state.strands['molecule'].mod5), ('p', '', 'p'))
    from checks import Source, have
    from storage import data_root
    supp = Source(data_root() / 'sources' / HERE.parent.name / 'SuppMaterialREV.pdf.txt',
                  'iSeq Supplemental Protocol; ref/MANIFEST.md')
    if have(c, supp, label='Supplemental Protocol original'):
        text = ' '.join(supp.path.read_text().split())
        c('Supplemental Protocol transcription: periodate, biotin hydrazide, 3-prime phosphate, PNK',
          all(phrase in text for phrase in (
              '50mM sodium periodate', 'biotin-hydrazide (Sigma B7639)',
              'RNAse T1 leave a phosphorylated 3’end', 'T4 polynucleotide kinase (NEB #M0201S)')),
          True)
    c('Conflicting I-RNA size-selection descriptions are declared on the selection step',
      (g.source_coverage['i_size_history'].target,
       any(getattr(a, 'target', '') == 'i_selection' and type(a).__name__ == 'SourceDiscrepancy'
           for a in g.annotations)), ('i_selection', True))
    c.report()
