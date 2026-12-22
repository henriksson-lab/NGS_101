"""easyCLIP (Porter et al. 2021): workbook 3′-first route from crosslinked RNA to the P6/P3 library.

Sources: published article PMC7946914 (Methods, L5 linker labelling, Fig. 1b); published
Supplementary Data 1 workbook (MOESM3: Lysis to RT, RT to libraries, L5 linkers, PCR
standards, Other oligos); Supplementary Information read processing (MOESM1); Protocol
Exchange v1 (10.21203/rs.3.pex-1333/v1), read 2026-12-21 from its protocols.io import and
the attached original PDF.
"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Segment, Scene, feature, revcomp, complement_segments
import illumina as il
import seqprimers as sp
from protocol_graph import (DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem,
                            SourceCoverage, SourceDiscrepancy, SourceClaim, AnnotationSlot)
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry

SOURCE = ('Published PMC7946914 Methods (library preparation, L5 linker labelling) and Fig. 1b; '
          'published Supplementary Data 1 (MOESM3) sheets Lysis to RT, RT to libraries, L5 linkers, '
          'PCR standards and Other oligos; Supplementary Information (MOESM1) read processing; '
          'Protocol Exchange v1, 10.21203/rs.3.pex-1333/v1.')
WORKBOOK = 'Published Supplementary Data 1 (MOESM3)'
PEX = 'Protocol Exchange v1 (10.21203/rs.3.pex-1333/v1), Library construction for sequencing'
VOR = 'https://doi.org/10.1038/s41467-021-21623-4'
PEX_URL = 'https://doi.org/10.21203/rs.3.pex-1333/v1'

# Workbook "L5 linkers" Hybrid_3_L5_IPC and "Other oligos" L3_12_CTG are the representative pair.
L5_PRECURSOR_HANDLE = 'CTTGTGTGTGTGAAGCGAAGGGTA'
L5_TAG = 'TTAGGC'
L5_MACRO = '/5AzideN/' + L5_PRECURSOR_HANDLE + L5_TAG + 'rN' * 7
L3_BARCODE = 'CTG'
L3_ARM = 'AGATCGGAAGAGCGGTTCAG'
L3_HANDLE = L3_BARCODE + L3_ARM
L3_MACRO = L3_HANDLE + 'A' * 12 + '/iAzideN/' + 'A' * 12 + '/3Bio/-3′'
P6_HANDLE = 'CTTGTGTGTGAAGCGAAGGGTA'
P6 = il.P5 + 'TCTTTCCC' + P6_HANDLE                 # workbook P6solexa, 59 nt
P3 = il.PE_PCR_PRIMER_2                             # workbook P3solexa / PE PCR Primer 2.0
RT = il.PE_READ2_PRIMER[il.PE_READ2_PRIMER.index('GGCATTCCT'):]   # P3.tall.V4 / RT primer
P6SEQ = 'CACTCTTTCCC' + P6_HANDLE                  # workbook P6seq sequencing primer
READ1 = sp.custom('Read 1', 'P6seq sequencing primer', P6SEQ,
                  WORKBOOK + ', Other oligos, Sequencing primers: P6seq')
READ2 = sp.custom('Read 2', 'PE Read 2 sequencing primer', il.PE_READ2_PRIMER,
                  WORKBOOK + ', Other oligos, Sequencing primers: PE Read 2 Sequencing Primer; '
                  'L3 adapter rows give the barcode "as it appears in read 2 reads"')


def l5_tag():
    return Segment('L5 barcode', L5_TAG,
                   feature=feature('easy_l5', 'sample_index', 'fixed'))


def l5_random():
    return Segment('L5 random RNA', 'N' * 7, placeholder=True,
                   feature=feature('easy_umi', 'umi', 'random'),
                   note='Seven rN positions in the workbook L5 linker; the analysis uses a six-base UMI')


def l3_barcode():
    return Segment('L3 barcode', L3_BARCODE,
                   feature=feature('easy_l3', 'sample_index', 'fixed'))


def rna_fragment():
    return Segment('RNA fragment', '[RNA fragment]', placeholder=True)


def l5_parts():
    return [Segment('L5 DNA handle', L5_PRECURSOR_HANDLE), l5_tag(), l5_random()]


def l3_parts():
    return [l3_barcode(), Segment('L3 arm', L3_ARM), Segment('L3 A12 tract', 'A' * 12)]


def add_l3_tail(scene, anchor, *, explain=True):
    scene.strand('L3 after dye site', [Segment('L3 second A12 tract', 'A' * 12)],
                 label='same L3 molecule after the internal dye site', mod3='biotin')
    if explain:
        scene.note(anchor, 'The two A12 tracts belong to one covalent L3 adapter, joined through '
                           'the internal azide that carries the IR800CW dye.')
    return scene


def precursor_l5():
    """As-ordered azide precursor from the workbook L5 linkers sheet."""
    s = Scene()
    s.strand('L5 precursor', l5_parts(), label='Hybrid_3 L5 precursor (DNA handle, RNA 3′ end)',
             mod5='azide', mod3='OH')
    return s


def labelled_l5():
    s = Scene()
    s.strand('L5 adapter', l5_parts(), label='IR680RD-labelled L5 adapter', mod5='IR680RD', mod3='OH')
    s.ligation_end('L5 adapter', 'L5 random RNA', kind='single-strand', polarity='3-prime',
                   owner='adapter')
    return s


def l3_adapter():
    s = Scene()
    s.strand('L3 adapter', l3_parts(), label='IR800CW-labelled L3_12 adapter; 5′ end group not printed')
    return add_l3_tail(s, 'L3 adapter')


def rna_view(*, mod5, mod3, label, end=None):
    s = Scene()
    s.strand('RNA', [rna_fragment()], label=label, mod5=mod5, mod3=mod3)
    if end:
        s.ligation_end('RNA', 'RNA fragment', kind='single-strand', polarity=end, owner='substrate')
    return s


def l3_ligated():
    s = Scene()
    s.strand('RNA–L3', [rna_fragment(), *l3_parts()], label='RNA 3′ end joined to L3', mod5='HO')
    s.junction('RNA–L3', 'RNA fragment', 'L3 barcode', 'RNA–L3 junction')
    return add_l3_tail(s, 'RNA–L3')


def l3_ligated_phosphorylated():
    s = Scene()
    s.strand('RNA–L3', [rna_fragment(), *l3_parts()], label='RNA–L3 with a 5′ phosphate', mod5='P')
    return add_l3_tail(s, 'RNA–L3', explain=False)


def dual_ligated():
    s = Scene()
    s.strand('L5–RNA–L3', [*l5_parts(), rna_fragment(), *l3_parts()],
             label='RNA carrying both adapters', mod5='IR680RD')
    s.junction('L5–RNA–L3', 'L5 random RNA', 'RNA fragment', 'L5–RNA junction')
    s.junction('L5–RNA–L3', 'RNA fragment', 'L3 barcode', 'RNA–L3 junction')
    return add_l3_tail(s, 'L5–RNA–L3', explain=False)


def rt_contact():
    """The RT primer's 20-base 3′ tract pairs with the L3 arm; the L3 barcode lies beyond it."""
    target = Segment('L3 arm', L3_ARM)
    primer = Segment('RT primer 3′ tract', RT[-len(L3_ARM):])
    extra = Segment('RT primer 5′ tract', RT[:-len(L3_ARM)])
    sc = Scene()
    sc.strand('RNA–adapter', [*l5_parts(), rna_fragment(), l3_barcode(), target,
                              Segment('L3 A12 tract', 'A' * 12)], label='Recovered dual-adapter RNA',
              mod5='IR680RD')
    sc.anneal('RT primer', [extra, primer], to='RNA–adapter', pair=(primer.name, target.name),
              unpaired=(extra.name,), label='P3.tall.V4 RT primer')
    return sc


def first_strand():
    """RT primer followed by the copy of L3 barcode, RNA and the whole L5 (5′→3′)."""
    copied = complement_segments([*l5_parts(), rna_fragment(), l3_barcode()], suffix=' copy')
    return [Segment('RT primer', RT), *copied]


def cdna_scene():
    s = Scene()
    s.strand('cDNA', first_strand(),
             label='INFERRED — first strand copied through the L5 adapter')
    return s


def p6_footprint_length():
    return max(length for length in range(1, len(P6) + 1)
               if L5_PRECURSOR_HANDLE.endswith(P6[-length:]))


def library_construct():
    """P6solexa-ended top strand (P5 side) of the amplified library."""
    return Construct([
        Segment('P5 / P6solexa', P6), l5_tag(), l5_random(),
        Segment('RNA fragment', '[RNA fragment]', placeholder=True),
        l3_barcode(), Segment('L3 arm / RT primer copy', revcomp(RT)),
        Segment('P3solexa 5′ copy', revcomp(P3[:-len(RT)])),
    ], name='easyCLIP library')


def library_duplex(library):
    return Scene.duplex(list(library), label='INFERRED — P6/P3 amplicon',
                        unpaired=tuple(s.name + "'" for s in library if s.is_role_token()))


def op(g, key, x, label, kind, reagent, conditions=None, *, state=None, role=None):
    role = role or (R.CATALYST if kind in {S.DEPROTEINIZATION, S.DEPHOSPHORYLATION,
                                          S.PHOSPHORYLATION, S.DIGESTION} else R.CONDITION)
    stock = g.input(key + '_stock', reagent, K.CATALYST if role == R.CATALYST else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, role)]
    if conditions:
        inputs.append((g.input(key + '_conditions', conditions, K.CONDITION), R.CONDITION))
    y = g.product(key + '_product', label, K.MOLECULAR, state=x.state if state is None else state)
    g.react(key, label, kind, tuple(inputs), (y,))
    return y


def clean(g, key, x, label, selection, *, retained_state=None):
    r = g.input(key + '_reagent', selection, K.SELECTION)
    y = g.product(key + '_kept', 'Retained fraction after: ' + label[0].lower() + label[1:], K.MOLECULAR,
                  state=x.state if retained_state is None else retained_state)
    w = g.product(key + '_removed', 'Separated wash or unbound fraction', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (r, R.SELECTION)), (y, w))
    g.discard(w, 'Physical separation only; no perfect selection is claimed.')
    return y


def protocol_graph():
    g = ProtocolGraph('easyCLIP — workbook 3′-first route to the P6/P3 library', authority=SOURCE,
                      representation='published_instance')
    x = g.input('cells', 'RBP-expressing cultured cells (e.g. HA-tagged protein in HEK293T)',
                K.BIOLOGICAL, primary=True)
    x = op(g, 'uv', x, 'Crosslink proteins to RNA with UV', S.CROSS_LINKING,
           '0.3 J/cm² UV on ice after a PBS wash')
    x = op(g, 'lysis', x, 'Lyse the cells and shear the lysate', S.EXTRACTION,
           'CLIP lysis buffer; freeze, thaw and sonicate 20–30 s in 7 s bursts')
    x = clean(g, 'clarify', x, 'Clear the lysate', '14,000 rcf, 10 min, 4 °C; keep the supernatant')
    x = clean(g, 'ip', x, 'Purify the protein on beads',
              'Anti-HA or antibody–protein G beads, 1 h at 4 °C; high-stringency, high-salt and low-salt washes')
    nuclease = g.input('rnase', 'RNase ONE, 0.01–0.1 U/µL', K.CATALYST)
    rnase_cond = g.input('rnase_conditions', '30 °C for 3–10 min with intermittent mixing', K.CONDITION)
    fragment = rna_view(mod5='HO', mod3='cyclic or 3′ P', label='Representative RNA fragment on the bead-bound protein')
    digest_view = rna_view(mod5='HO', mod3='cyclic or 3′ P', label='Representative RNA fragment on the bead-bound protein')
    digest_view.strand('other RNA', [Segment('Released RNA', '[released RNA fragments]', placeholder=True)],
                       label='Co-present released RNA before the wash')
    digested = g.product('digested', 'Trimmed RNA on bead-bound protein, with released fragments',
                         K.MOLECULAR, state=digest_view)
    g.react('rnase_digest', 'Trim the protein-bound RNA', S.DIGESTION,
            ((x, R.TEMPLATE), (nuclease, R.CATALYST), (rnase_cond, R.CONDITION)), (digested,))
    x = clean(g, 'rnase_wash', digested, 'Stop and wash away the nuclease',
              'Cold high-stringency buffer, then two NT2 washes', retained_state=fragment)
    x = op(g, 'pnk3', x, 'Remove the RNA 3′ phosphate', S.DEPHOSPHORYLATION,
           'T4 PNK without ATP', 'pH 6.8 3′ PNK mix with PEG400; 37 °C, 30 min',
           state=rna_view(mod5='HO', mod3='OH', label='RNA fragment with a 3′ hydroxyl'))
    x = clean(g, 'pnk3_remove', x, 'Remove the PNK solution', 'Magnetic removal; no wash before ligation')

    lig_source = WORKBOOK + ', Lysis to RT, 3′ Ligation Mix; ' + PEX + ' steps 13–15'
    l3 = g.input('lig3_adapter', 'IR800CW-labelled L3_12 adapter (barcode CTG, poly(A) tracts, 3′ biotin)',
                 K.ADAPTER, state=l3_adapter(), source=lig_source)
    l3_ligase = g.input('lig3_enzyme', 'T4 RNA ligase 1', K.CATALYST, source=lig_source)
    l3_cond = g.input('lig3_conditions', '3′ ligation mix without ATP: PEG400, DTT, SUPERase-In; 16 °C, 2 h to overnight',
                      K.CONDITION, source=lig_source)
    joined3 = g.product('lig3_product', 'RNA joined to L3 at its 3′ end', K.MOLECULAR, state=l3_ligated())
    g.react('lig3', 'Join L3 to the RNA 3′ end', S.LIGATION,
            ((x, R.TEMPLATE), (l3, R.STRUCTURAL), (l3_ligase, R.CATALYST), (l3_cond, R.CONDITION)),
            (joined3,), source=lig_source,
            geometry=AdapterLigationGeometry.unavailable(
                'The RNA 3′ hydroxyl accepts the L3 5′ end. The sources print the L3 bases, '
                'internal dye site and 3′ biotin but not the L3 5′ end group. The ATP-free 3′ '
                'ligation mix suggests a pre-activated adapter, as in irCLIP, without stating it.',
                rna_view(mod5='HO', mod3='OH', label='RNA acceptor', end='3-prime'), l3_adapter()))
    x = clean(g, 'lig3_wash', joined3, 'Wash after the 3′ ligation', 'One high-salt or high-stringency and two NT2 washes')
    x = op(g, 'pnk5', x, 'Phosphorylate the RNA 5′ end', S.PHOSPHORYLATION,
           'T4 PNK with ATP', 'pH 7.5 5′ PNK mix with PEG400; 37 °C, 15 min',
           state=l3_ligated_phosphorylated())
    x = clean(g, 'pnk5_wash', x, 'Wash after phosphorylation', 'Two NT2 washes')

    label_source = 'Published PMC7946914 Methods, L5 linker labelling; ' + WORKBOOK + ', L5 linkers'
    precursor = g.input('l5_precursor', 'Hybrid_3 L5 azide DNA–RNA precursor (IDT)', K.OLIGO,
                        state=precursor_l5(), source=label_source)
    dye = g.input('l5_dye', 'IRDye 680RD DBCO', K.MOLECULAR, source=label_source)
    label_cond = g.input('l5_label_conditions', 'PBS, 37 °C, 2 h; Zymo column purification before and after',
                         K.CONDITION, source=label_source)
    l5 = g.product('l5_adapter', 'IR680RD-labelled L5 adapter', K.ADAPTER, state=labelled_l5())
    g.react('label_l5', 'Attach the IR680RD dye to the L5 5′ azide', S.CHEMICAL_CONVERSION,
            ((precursor, R.TEMPLATE), (dye, R.STRUCTURAL), (label_cond, R.CONDITION)), (l5,),
            source=label_source)
    lig5_source = WORKBOOK + ', Lysis to RT, 5′ Ligation Mix; ' + PEX + ' steps 20–21'
    l5_ligase = g.input('lig5_enzyme', 'T4 RNA ligase 1', K.CATALYST, source=lig5_source)
    l5_cond = g.input('lig5_conditions', '5′ ligation mix with ATP, PEG400, DTT and SUPERase-In; 16 °C, 2 h',
                      K.CONDITION, source=lig5_source)
    joined5 = g.product('lig5_product', 'RNA carrying L5 and L3', K.MOLECULAR, state=dual_ligated())
    g.react('lig5', 'Join L5 to the RNA 5′ end', S.LIGATION,
            ((x, R.TEMPLATE), (l5, R.STRUCTURAL), (l5_ligase, R.CATALYST), (l5_cond, R.CONDITION)),
            (joined5,), source=lig5_source,
            geometry=AdapterLigationGeometry.known(
                'single-strand', l3_ligated_phosphorylated(), labelled_l5(),
                statement='The L5 3′-terminal RNA hydroxyl joins the 5′-phosphorylated RNA. '
                          'The workbook prints no 3′ modification on the L5 linker.'))
    x = clean(g, 'postlig_wash', joined5, 'Wash after the 5′ ligation', 'One or two NT2 washes, then NT1')
    others = g.input('other_samples', 'Other barcoded easyCLIP preparations loaded in the same lane',
                     K.MOLECULAR, primary=True)
    pooled = g.product('pooled', 'Barcoded preparations combined for one gel lane', K.MOLECULAR, state=x.state)
    g.react('sample_pool', 'Combine barcoded preparations', S.POOL,
            ((x, R.TEMPLATE), (others, R.TEMPLATE)), (pooled,))
    x = op(g, 'lds', pooled, 'Denature the complexes for electrophoresis', S.THERMAL_TREATMENT,
           '1.6× LDS sample buffer, 75 °C, 15 min')
    x = clean(g, 'membrane', x, 'Select protein–RNA complexes by size on a membrane',
              'NuPAGE gel, 180 V 30–50 min; nitrocellulose transfer 400 mA 27 min; '
              'cut the minimal region and above')
    x = op(g, 'pk', x, 'Release the RNA from the membrane', S.DEPROTEINIZATION,
           'Proteinase K in 375 µL PK buffer', '50–55 °C, 45 min')
    x = clean(g, 'dt_capture', x, 'Capture L3-bearing RNA on oligo(dT) beads',
              '20 µL oligo(dT) beads in 600 µL BIB, 4 °C, 20 min; BIB, NT2 and PBS washes')

    elution_source = WORKBOOK + ', Lysis to RT, heat elution; ' + PEX + ' steps 34–36'
    primer = g.input('rt_primer', 'P3.tall.V4 RT primer', K.OLIGO,
                     state=Construct([Segment('RT primer', RT)]), source=elution_source)
    eluted = g.product('eluted', 'Released RNA in the primer-containing supernatant', K.MOLECULAR,
                       state=rt_contact())
    carried = g.product('eluted_rt_primer', 'RT primer contribution in the transferred eluate',
                        K.OLIGO, state=primer.state, source=elution_source)
    remainder = g.product('elution_remainder', 'Beads and untransferred liquid', K.MOLECULAR)
    elution = g.input('elution_condition', '12.4 µL water and 3 µL of 1 µM primer; 95 °C for 3 min, '
                      'transfer 13.3 µL, 4 °C for 5 min', K.CONDITION, source=elution_source)
    g.react('elute', 'Release the RNA and anneal the RT primer to L3', S.STRAND_SEPARATION,
            ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (elution, R.CONDITION)),
            (eluted, carried, remainder), source=elution_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Beads and untransferred liquid stay behind; their composition is not assigned.'))
    rt_source = WORKBOOK + ', Lysis to RT, RT Master Mix; ' + PEX + ' steps 37–38'
    rt = g.input('ssiv', 'SuperScript IV RT mix', K.CATALYST, source=rt_source)
    rt_nt = g.input('rt_dntps', 'dNTPs in the RT mix', K.MOLECULAR, source=rt_source)
    rt_cond = g.input('rt_conditions', '53 °C 40 min, 55 °C 10 min, 80 °C 10 min (paragraph schedule)',
                      K.CONDITION, source=rt_source)
    cdna = g.product('rt_product', 'First-strand cDNA with RNA template and RT reagents', K.MOLECULAR,
                     state=cdna_scene(), inferred=True)
    g.react('rt', 'Copy the adapter-bearing RNA into cDNA', S.REVERSE_TRANSCRIPTION,
            ((eluted, R.TEMPLATE), (carried, R.STRUCTURAL), (rt, R.CATALYST),
             (rt_nt, R.NUCLEOTIDES), (rt_cond, R.CONDITION)), (cdna,), source=rt_source)

    pcr_source = WORKBOOK + ', RT to libraries, PCR Mix; ' + PEX + ' steps 39–41'
    branches = [g.product(f'pcr_input_{i}', 'RT product aliquot (≤3.3 µL)', K.MOLECULAR, state=cdna.state)
                for i in range(7)]
    rest = g.product('rt_remainder', 'Unallocated RT product', K.MOLECULAR)
    g.react('pcr_allocate', 'Divide the RT product among seven PCR tubes', S.SPLIT, ((cdna, R.TEMPLATE),),
            (*branches, rest), source=pcr_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'Seven ≤3.3 µL aliquots need not use all 20 µL of RT product.'))
    primer_stock = g.input('pcr_primer_stock', 'P3solexa/P6solexa primer mix, 20 µM', K.MOLECULAR, source=pcr_source)
    primers = (g.product('p6_stock', 'P6solexa', K.OLIGO, state=Construct([Segment('P6solexa', P6)])),
               g.product('p3_stock', 'P3solexa', K.OLIGO, state=Construct([Segment('P3solexa', P3)])))
    g.react('pcr_primer_stock_inventory', 'Identify the two primers in the mix', S.GENERIC,
            ((primer_stock, R.TEMPLATE),), primers, changes_molecule=False, source=pcr_source)
    polymerase_stock = g.input('pcr_2x_stock', 'PrimeSTAR Max DNA polymerase 2× premix', K.CATALYST, source=pcr_source)
    sybr_stock = g.input('sybr_stock', 'SYBR Green I', K.MOLECULAR, source=pcr_source)
    water = g.input('pcr_water', 'Water', K.CONDITION, source=pcr_source)
    master = g.product('pcr_mastermix', 'Eight-reaction PCR master mix', K.MOLECULAR)
    g.react('assemble_mastermix', 'Assemble the PCR master mix', S.GENERIC,
            ((polymerase_stock, R.CATALYST), (sybr_stock, R.STRUCTURAL), (water, R.CONDITION),
             *((p, R.STRUCTURAL) for p in primers)), (master,), changes_molecule=False, source=pcr_source)
    aliquots = [g.product(f'pcr_mix_{i}', '47 µL PCR mix', K.MOLECULAR) for i in range(len(branches))]
    spare = g.product('unused_mastermix', 'Undistributed master mix', K.MOLECULAR)
    g.react('distribute_mastermix', 'Distribute the master mix to seven tubes', S.SPLIT,
            ((master, R.TEMPLATE),), (*aliquots, spare), changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(spare.id, Disposition.UNRESOLVED, 'The eighth reaction volume stays unused.'))
    cycling = g.input('pcr_program', '98 °C 10 s; 12–18 cycles of 98 °C 5 s, 65 °C 5 s, 72 °C 45 s; '
                      'stop early in the exponential phase', K.CONDITION, source=pcr_source)
    library = library_construct()
    products = []
    for i, (template, aliquot) in enumerate(zip(branches, aliquots)):
        f, r = (g.product(f'{name}_{i}', stock.label, K.OLIGO, state=stock.state)
                for name, stock in zip(('p6', 'p3'), primers))
        enzyme = g.product(f'pcr_enzyme_{i}', 'PrimeSTAR Max in this tube', K.CATALYST)
        dye_i = g.product(f'pcr_dye_{i}', 'SYBR Green I in this tube', K.MOLECULAR)
        g.react(f'pcr_inventory_{i}', 'Identify primer, enzyme and dye in the tube', S.GENERIC,
                ((aliquot, R.TEMPLATE),), (f, r, enzyme, dye_i), changes_molecule=False, source=pcr_source)
        founding = StrandPCRGeometry(
            template.state, (PCRStrandContact('cDNA', f.id, f.state, p6_footprint_length()),),
            'P6solexa pairs with the copied L5 handle on the full-length first strand. '
            'P3solexa then pairs with the copy of the RT primer on the P6 daughter.')
        first, = founding.bindings()
        reciprocal = PrimerExtension(first.product('P6 daughter'), r.state, len(RT),
                                     'P3solexa extends on the RT-primer copy at the P6 daughter 3′ end.')
        product = g.product(f'pcr_{i}', 'Amplified P6/P3 library DNA', K.MOLECULAR,
                            state=library_duplex(library), inferred=True)
        g.react(f'amplify_{i}', 'Amplify the cDNA with P6solexa and P3solexa', S.PCR,
                ((template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                 (enzyme, R.CATALYST), (dye_i, R.STRUCTURAL), (cycling, R.CONDITION)), (product,),
                geometry=founding, source=pcr_source)
        if i == 0:
            g.annotate(DetailView(f'amplify_{i}', 'P3solexa contact on the P6 daughter',
                                  reciprocal.statement, state=reciprocal.rows()))
        products.append(product)
    cleanup_source = (WORKBOOK + ', RT to libraries; ' + PEX + ' step 43; '
                      'NucleoSpin Gel and PCR Clean-up user manual, PCR clean-up protocol')
    column = g.input('pcr_cleanup_column', 'NucleoSpin silica column with NTI binding buffer', K.SELECTION,
                     source=cleanup_source)
    representative, *other_tubes = products
    for other in other_tubes:
        g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 'Another PCR tube; whether tubes are combined before or after clean-up is not stated.'))
    bound = g.product('column_bound_pcr', 'PCR DNA bound to the membrane', K.MOLECULAR, state=representative.state)
    flow = g.product('column_flow_through', 'Binding flow-through', K.WASTE)
    g.react('bind_pcr_cleanup', 'Bind the PCR DNA to the column', S.CLEANUP,
            ((representative, R.TEMPLATE), (column, R.SELECTION)), (bound, flow),
            changes_molecule=False, source=cleanup_source)
    g.discard(flow, 'Separated flow-through.')
    wash = g.input('pcr_cleanup_stock', 'Freshly prepared 85% ethanol in place of the kit wash buffer',
                   K.SELECTION, source=cleanup_source)
    washed = g.product('column_washed_pcr', 'Washed PCR DNA on the membrane', K.MOLECULAR, state=bound.state)
    removed = g.product('pcr_cleanup_removed', 'Ethanol wash fraction', K.WASTE)
    g.react('wash_pcr_cleanup', 'Wash the bound DNA', S.CLEANUP,
            ((bound, R.TEMPLATE), (wash, R.SELECTION)), (washed, removed),
            changes_molecule=False, source=cleanup_source)
    g.discard(removed, 'Separated wash fraction.')
    lib = g.product('library', 'Cleaned easyCLIP library', K.LIBRARY, state=washed.state, inferred=True)
    eluent = g.input('pcr_elution_buffer', 'Kit elution buffer (NE)', K.CONDITION, source=cleanup_source)
    spent = g.product('pcr_cleanup_spent_column', 'Spent column', K.WASTE)
    g.react('library_boundary', 'Elute the cleaned library', S.EXTRACTION,
            ((washed, R.TEMPLATE), (eluent, R.CONDITION)), (lib, spent),
            changes_molecule=False, source=cleanup_source)
    g.discard(spent, 'Separated membrane after elution.')
    g.sequence(lib, SequencingPlan(
        library=library, primers=(READ1, READ2), acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'},
        limitation='The workbook names P6seq and the PE Read 2 primer and gives each L3 barcode as it '
                   'appears in Read 2. Cycle numbers are not stated; the endogenous hnRNP C deposit '
                   'SRR9054559 is a paired HiSeq 2500 run with variable mate lengths.'))

    # Published discrepancies (also in catalogue/published_discrepancies.md).
    g.annotate(SourceDiscrepancy(
        'library', 'L5 random positions: seven in the linker, six in the analysis',
        (SourceClaim(WORKBOOK + ', L5 linkers and Other oligos',
                     'Every L5 linker ends in seven rN; Other oligos says "random rN L5 (7 nt)".'),
         SourceClaim('Supplementary Information (MOESM1), CLIP analysis: read processing',
                     'PCR duplicates were removed "using the random hexamer UMI on the L5 adapter".')),
        'The library carries the seven random positions printed in the linker order.',
        'The two values come from the same published supplement set and are not reconciled there.',
        'Whether the analysis used six of the seven positions or another linker version is not stated.'))
    g.annotate(SourceDiscrepancy(
        'rt', 'Two reverse-transcription schedules in the workbook',
        (SourceClaim(WORKBOOK + ', Lysis to RT, written step; ' + PEX + ' step 38',
                     '53 °C for 40 min, 55 °C for 10 min, 80 °C for 10 min.'),
         SourceClaim(WORKBOOK + ', Lysis to RT, SSIV RT Program table',
                     '53 °C for 50 min, 55 °C for 10 min, 80 °C for 5 min.')),
        'The model lists the written schedule, which the Protocol Exchange protocol repeats.',
        'The adjacent table gives different times; neither source marks one as a correction.',
        'The schedule actually used for the published libraries is not stated. It does not change '
        'the drawn molecules.', slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy(
        'amplify_0', 'L5 handle and P6solexa differ by one TG repeat',
        (SourceClaim(WORKBOOK + ', L5 linkers',
                     'All L5 linkers start CTTGTGTGTGTGAAGCGAAGGGTA (five TG repeats).'),
         SourceClaim(WORKBOOK + ', Other oligos',
                     'P6solexa, P6.tall.V4 and P6seq end CTTGTGTGTGAAGCGAAGGGTA (four TG repeats).')),
        f'P6solexa is drawn pairing over its {p6_footprint_length()} 3′ bases, which match the copied '
        'L5 handle exactly. After the first cycles the library carries the P6solexa sequence.',
        'The 120-nt P3/P6 primer-dimer length in Other oligos implies the four-repeat P6 handle in '
        'the final library.',
        'Which handle version was paired with which primer stock in the published libraries is not stated.'))

    g.add_source_item(SourceItem(
        'protocol_exchange', 'Directly cited detailed protocol, Protocol Exchange v1', PEX_URL))
    g.cover_source_item(SourceCoverage('protocol_exchange', 'modelled', 'lig3',
        'Read 2026-12-21 (protocols.io import of 10.21203/rs.3.pex-1333/v1 and its attached original '
        'PDF). Library steps 1–43 and buffer recipes match the workbook route modelled here; the '
        'document adds no adapter sequence, end group or read layout.'))
    g.add_source_item(SourceItem(
        'adapter_end_groups', 'L3 5′ end group and dye-conjugate structure',
        'Article Methods (L5 labelling), Fig. 1b, workbook L3/L5 rows and Protocol Exchange v1'))
    g.cover_source_item(SourceCoverage('adapter_end_groups', 'modelled', 'lig3',
        'L5 labelling (5′ azide + IRDye 680RD DBCO) and the unmodified L5 3′ end are modelled. '
        'No reviewed source prints the L3 5′ end group or how its internal azide was labelled; '
        'the L3 ligation keeps an explicit unavailable end geometry.'))
    g.add_source_item(SourceItem(
        'run_settings', 'Sequencing cycles and tube pooling', 'Workbook, article and GSE131210/SRX5830803'))
    g.cover_source_item(SourceCoverage('run_settings', 'modelled', 'library',
        'Read 1 and Read 2 primers come from the workbook. Cycle counts and the pooling of the seven '
        'PCR tubes are not stated and stay open in the sequencing plan and terminal notes.'))

    g.declare_reviewed_scope(('cells', 'uv', 'uv_stock', 'lysis', 'lysis_stock', 'clarify',
                              'clarify_reagent', 'ip', 'ip_reagent'),
                             WORKBOOK + ', Lysis to RT, UV crosslinking and library generation; ' + PEX + ' steps 1–9')
    g.declare_reviewed_scope(('rnase', 'rnase_conditions', 'rnase_digest', 'rnase_wash',
                              'rnase_wash_reagent', 'pnk3', 'pnk3_stock', 'pnk3_conditions',
                              'pnk3_remove', 'pnk3_remove_reagent'),
                             WORKBOOK + ', Lysis to RT, nuclease and 3′ PNK; ' + PEX + ' steps 10–14')
    g.declare_reviewed_scope(('lig3_adapter', 'lig3_enzyme', 'lig3_conditions', 'lig3', 'lig3_wash',
                              'lig3_wash_reagent', 'pnk5', 'pnk5_stock', 'pnk5_conditions', 'pnk5_wash',
                              'pnk5_wash_reagent'),
                             WORKBOOK + ', Lysis to RT and Other oligos (L3 adapters); ' + PEX + ' steps 15–19')
    g.declare_reviewed_scope(('l5_precursor', 'l5_dye', 'l5_label_conditions', 'label_l5'), label_source)
    g.declare_reviewed_scope(('lig5_enzyme', 'lig5_conditions', 'lig5', 'postlig_wash',
                              'postlig_wash_reagent', 'other_samples', 'sample_pool', 'lds', 'lds_stock',
                              'membrane', 'membrane_reagent', 'pk', 'pk_stock', 'pk_conditions',
                              'dt_capture', 'dt_capture_reagent'),
                             WORKBOOK + ', Lysis to RT, 5′ ligation and RNA capture; article Results '
                             '(pooled lanes); ' + PEX + ' steps 20–33')
    g.declare_reviewed_scope(('rt_primer', 'elution_condition', 'elute', 'ssiv', 'rt_dntps',
                              'rt_conditions', 'rt'), elution_source + '; ' + rt_source)
    g.declare_reviewed_scope(('pcr_allocate', 'pcr_primer_stock', 'pcr_primer_stock_inventory',
                              'pcr_2x_stock', 'sybr_stock', 'pcr_water', 'assemble_mastermix',
                              'distribute_mastermix', 'pcr_program',
                              *(f'pcr_inventory_{i}' for i in range(7)),
                              *(f'amplify_{i}' for i in range(7))), pcr_source)
    g.declare_reviewed_scope(('pcr_cleanup_column', 'bind_pcr_cleanup', 'pcr_cleanup_stock',
                              'wash_pcr_cleanup', 'pcr_elution_buffer', 'library_boundary', 'library'),
                             cleanup_source)
    return g


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('RT remainder explicitly unresolved', 'rt_remainder' in g.terminals, True)
    c('Seven PCR inputs plus remainder', len(g.steps['pcr_allocate'].outputs), 8)
    c('Elution residue retained', 'elution_remainder' in g.terminals, True)
    lib = g.sequencing['library'].library
    c('Library identifiers survive PCR', [s.feature.id for s in lib if s.feature],
      ['easy_l5', 'easy_umi', 'easy_l3'])
    known = len(P6) + len(L5_TAG) + len(L3_BARCODE) + len(P3)
    c('Primer-dimer arithmetic in Other oligos (120 nt + 9 barcode + 7 random)',
      known + 7, 136)
    c('L3 barcode reads as CAG in Read 2', revcomp(L3_BARCODE), 'CAG')
    root = sources_root() / 'easyclip__10.1038+s41467-021-21623-4'
    src = Source(root / 's41467-021-21623-4_supp_41467_2021_21623_MOESM3_ESM.xlsx.txt',
                 'get_sources --slugs easyclip__10.1038+s41467-021-21623-4; published Supplementary Data 1')
    if have(c, src, label='Published workbook'):
        text = src.path.read_text()
        c('P3, P6, RT primer and P6seq transcription', all(s in text for s in (P3, P6, RT, P6SEQ)), True)
        c('Whole modified L5 precursor row', L5_MACRO in text, True)
        c('Whole modified L3 precursor row', L3_MACRO in text, True)
        c('L3_12 barcode as it appears in read 2', 'CAG' in text.split('L3_12_CTG')[1].split('\n')[0], True)
    pex = Source(root / 'protocolsio_easyclip-analysis-of-rna-protein-interactions-inco-dm6gp9nm1vzp_v1_attachment_1_s2vkcicn7.pdf.txt',
                 'get_sources --slugs easyclip__10.1038+s41467-021-21623-4; Protocol Exchange v1 attachment')
    if have(c, pex, label='Protocol Exchange v1'):
        text = pex.path.read_text()
        c('Protocol Exchange identity', 'rs.3.pex-1333/v1' in text, True)
        c('Protocol Exchange written RT schedule', 'Incubate 53° for 40 min, 55° for 10 min, 80° for 10 min' in text, True)
    c.report()


if __name__ == '__main__':
    selftest()


PAGE_FILE = 'easyclip.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
    start = graph.materials['pnk3_remove_kept']
    retained = Workflow(MolecularState('Protein-bound RNA fragment with a 3′ hydroxyl',
                                       tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('lig3_product', 'Join L3 to the RNA 3′ end',
         'L3 adds its three-base barcode, the RT-primer site and a poly(A) tract. Its internal '
         'IR800CW dye makes the ligated complex visible on the membrane.'),
        ('pnk5_product', 'Phosphorylate the RNA 5′ end',
         'The 5′ phosphate makes the RNA a donor end for the L5 ligation.'),
        ('lig5_product', 'Join L5 to the RNA 5′ end',
         'The IR680RD-labelled L5 adds its handle, six-base barcode and seven random positions.'),
        ('eluted', 'Release the RNA and anneal the RT primer',
         'After membrane size selection, proteinase K release and oligo(dT) capture through the L3 '
         'A tract, heating releases the RNA. The RT primer pairs with 20 bases of the L3 arm.'),
        ('rt_product', 'Copy the RNA into cDNA',
         'INFERRED — a first strand that reaches the L5 end carries copies of both barcodes, '
         'the random positions and the RNA fragment.'),
        ('library', 'Amplify the cDNA and clean up the library',
         'P6solexa pairs with the copied L5 handle and P3solexa with the RT-primer copy. One '
         'representative tube is followed through the column clean-up.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    readout = SequencingReadout(
        'library',
        caption='INFERRED — easyCLIP library with the P6seq and Read 2 primers',
        note='Read 1 starts from P6seq and reads the L5 barcode, the seven random positions and then '
             'the RNA fragment. Read 2 starts from the PE Read 2 primer and reads the L3 barcode '
             '(CAG for L3_12) and then the RNA fragment from its 3′ end. The analysis separates '
             'samples by the L5 and L3 barcodes and removes PCR duplicates with the L5 random '
             'positions.')
    return '\n'.join((
        head('easyCLIP'), '<main class="wrap" data-protocol-complete="true"><h1>easyCLIP</h1>',
        '<p>easyCLIP joins two fluorescent adapters to RNA fragments crosslinked to a purified '
        'protein. The dyes let each step be checked on the membrane, and the sequencing library '
        'reports where the protein bound RNA.</p>',
        info(f'<a href="{VOR}">Porter et al. 2021</a>, published Supplementary Data 1 workbook and '
             f'<a href="{PEX_URL}">Protocol Exchange protocol</a>. The diagrams follow the workbook '
             'L3_12 (CTG) and Hybrid_3 L5 (TTAGGC) adapters. The cDNA and amplified library are '
             'INFERRED from the printed adapter, RT-primer and PCR-primer sequences; the sources '
             'do not draw them.'),
        '<p><a href="01_easyclip.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From protein-bound RNA to the amplified library</h2>',
        workflow_panel(retained),
        '<details><summary>Full route: crosslinking, adapter ligations and membrane recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'postlig_wash_kept')),
        '</details>',
        '<details><summary>L5 dye labelling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'l5_adapter')),
        '</details>',
        '<details><summary>Full route: RNA recovery, reverse transcription, PCR and clean-up</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'postlig_wash'})),
        '</details>',
        '<details><summary>PCR primer contact and the two RT schedules</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        readout.render(graph),
        '</main>',
    ))
