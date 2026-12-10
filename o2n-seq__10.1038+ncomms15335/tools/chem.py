"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,
                            MaterialKind as K, InputRole as R, StepKind as S, SourceCoverage,
                            SourceItem, SequencingPlan, Terminal, Disposition)
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp
import illumina as il
from endprep import EndPreparedDuplex, dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from circular import CircularizationGeometry, circularize_ssdna

TITLE='o2n-seq — nick-controlled single-strand circle copying'
AUTHORITY=('Published PMC5458117 Methods lines 121–151, Results lines 65–101 and '
           'analysis lines 165–172; published Supplementary Figure 1, original step 6.')
INITIAL='Human HCC tumour T1 genomic DNA entering the published o2n library route'
READOUT=('The human T1 library was targeted after NEXTflex preparation. Matched SRR4063361 '
         'has fixed 125-base mates on HiSeq 2500. The analysis trims the first five bases '
         'and the internal adapter from both mates, then aligns the mates to each other '
         'to obtain a consensus for copies derived from one original DNA strand.')
DEFERRED=('Exact circle-copy primer contact, historical NEXTflex 514102 stocks and '
          'occupied primer and index geometry. The exact Roche capture-kit revision '
          'and blocking oligo order remain open.')

NEXTFLEX_COMPARATOR = (
    'Bioo Scientific NEXTflex DNA Sequencing Kit 5140-02, Appendix A and related products'
)
# Appendix A reports one 5140-02 reference adapter, without study assignment.
NEXTFLEX_REFERENCE_ARMS = (
    il.TRUSEQ_P5_FULL,
    'GATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATGTATCTCGTATGCCGTCTTCTGCTTG',
)


def nextflex_reference_contacts():
    """Regional contacts in the printed vendor comparator, independent of study lot."""
    p5_arm, p7_arm = NEXTFLEX_REFERENCE_ARMS
    view = Scene()
    copied_p5 = Segment('Site on a complete copy of the P5 arm', revcomp(p5_arm[:len(il.P5)]),
                        inferred=True)
    view.strand('copied P5 reference', (copied_p5,))
    view.anneal('NEXTflex reference primer 1', (Segment('Primer 1 order', il.P5, inferred=True),),
                to='copied P5 reference', pair=('Primer 1 order', copied_p5.name))
    p7_site = Segment('Terminal site on the vendor P7 arm', p7_arm[-len(il.P7):], inferred=True)
    view.strand('P7-arm reference', (p7_site,))
    view.blank(before='P7-arm reference')
    view.anneal('NEXTflex reference primer 2', (Segment('Primer 2 order', il.P7, inferred=True),),
                to='P7-arm reference', pair=('Primer 2 order', p7_site.name))
    return view


FIRST_ADAPTER=('GATCAGTCGTACGTGCTTACTCTCAATAGCAGCTT','GTGGGCAGTCGGTGAACGACTGAUCT')
TANDEM_ADAPTER = revcomp('A' + FIRST_ADAPTER[0] + FIRST_ADAPTER[1])
def inventory_chemistry(label):
    for seq in FIRST_ADAPTER:
        if seq in label:return {'sequence':seq,'five_prime':'P','deoxy_u_positions':tuple(i for i,b in enumerate(seq) if b=='U')}
    return None
def inventory_state(label):
    for seq in FIRST_ADAPTER:
        if seq in label:
            sc=Scene();sc.strand('source adapter',[Segment('DNA adapter',seq,note='Source DNA with internal deoxyU where printed; Y/end geometry unassembled')],mod5='P');return sc
    return None

def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('geometry','[source geometry unassembled]',placeholder=True)]);return sc

def first_endprep():
    return dA_tailed_scene(repair_and_dA_tail(Construct([
        Segment("selected genomic duplex", "X" * 36, placeholder=True),
    ])))


def first_adapter_geometry(substrate):
    first, nicking = FIRST_ADAPTER
    stem_nt = 10
    sc = Scene()
    sc.strand("first oligo", [
        Segment("stem 5′ arm", first[:stem_nt]),
        Segment("first fork arm", first[stem_nt:]),
    ], mod5="phosphate", label="first published adapter strand")
    sc.anneal("nicking oligo", [
        Segment("second fork arm", nicking[:-(stem_nt + 1)]),
        Segment("dU-bearing stem", nicking[-(stem_nt + 1):-1], note="U is DNA deoxyuridine"),
        Segment("terminal T", nicking[-1]),
    ], to="first oligo", pair=("dU-bearing stem", "stem 5′ arm"),
       unpaired=("first fork arm", "second fork arm"), mod5="phosphate",
       label="second published adapter strand")
    sc.overhang("nicking oligo", "terminal T", polarity="3-prime", owner="adapter")
    return AdapterLigationGeometry.known("cohesive", substrate, sc,
        statement="The published strands pair over ten bases and leave the dU-bearing strand's 3′ T to pair with the prepared insert dA.")


def representative_ligated_strand():
    first, nicking = FIRST_ADAPTER
    return Construct([
        Segment("dU-bearing adapter", nicking, note="U is DNA deoxyuridine", inferred=True),
        Segment("genomic interval", "X" * 36, placeholder=True),
        Segment("insert dA", "A", inferred=True),
        Segment("opposite adapter strand", first, inferred=True),
    ], name="Representative ligated original DNA strand")


def ligated_strand_view(strand):
    sc = Scene()
    sc.strand("ligated reference", list(strand), label="INFERRED — continuous ligated strand",
              mod5="phosphate", mod3="OH")
    sc.junction("ligated reference", "dU-bearing adapter", "genomic interval")
    sc.junction("ligated reference", "insert dA", "opposite adapter strand")
    return sc


def nicking_site(*, opened):
    # Regional original-adapter interval. The rest of the circular template is outside the view.
    before, after = FIRST_ADAPTER[1].split('U')
    left = Segment('Original 5′ side of the dU site', before, inferred=True)
    right = Segment('Original 3′ side of the dU site', after, inferred=True)
    copied_left = Segment('Copy opposite the original 5′ side', revcomp(before), inferred=True)
    copied_right = Segment('Copy opposite the original 3′ side', revcomp(after), inferred=True)
    copied_base = Segment('Copied base across original dU', 'A', inferred=True)
    view = Scene()
    if opened:
        view.strand('New strand', (copied_right, copied_base, copied_left),
                    label='INFERRED — local complementary copy remains paired')
        view.anneal('Original left', (left,), to='New strand', pair=(left.name, copied_left.name),
                    label='One local side of the opened original')
        view.anneal('Original right', (right,), to='New strand', pair=(right.name, copied_right.name),
                    label='Other local side of the same original')
        view.note('New strand', 'The original dU site is opened. Exact physical end chemistry '
                  'and the length of the newly synthesized strand remain open.')
    else:
        original_base = Segment('Original deoxyuridine', 'U', inferred=True)
        view.strand('Original adapter window', (left, original_base, right))
        view.anneal('New strand', (copied_right, copied_base, copied_left),
                    to='Original adapter window', pair=(copied_left.name, left.name))
    return view


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,oligos=(),*,geometry=None,drawing=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.CIRCULARIZATION,S.LIGATION,S.PCR,S.DEPROTEINIZATION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a),chemical_state=inventory_chemistry(a));inputs.append((o,R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind==S.PCR:kw['geometry']=PCRGeometry.unavailable(unknown_scene(),reason='Source primer inventories/whole amplicon geometry not assembled in this selected model.')
        if geometry is not None: kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=drawing);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label,*,drawing=None):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=drawing);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR,state=x.state);q=g.product(key+'_assay',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    op('shear','CovarisS220130ulAE;600s4C; source selected gel route',S.FRAGMENTATION,'Duty10percent/intensity5/100cyclesburst','Source approximately100bpDNA fragments and other sizes')
    clean('size','OligoCleanConcentrator then4percentagarose80V70min/60–120bp bands/MinEluteGelExtraction6xQG;900sno-gel alternative not merged')
    op('endprep','65ul20C30min/65C30min',S.END_REPAIR,'NEBNextUltraE7442S EnzymeMix3ul/buffer6.5ul/DNA55.5ul','Source repaired/dA-tailed DNA mixture',drawing=first_endprep())
    representative = representative_ligated_strand()
    ligated_view = ligated_strand_view(representative)
    circle = circularize_ssdna(representative, five_prime_phosphate=True, three_prime_oh=True)
    op('adapter','Ligate the published Y adapter to prepared DNA',S.LIGATION,'NEBNextUltraLigationE7445S',
       'Selected ligated DNA reference and unligated companions',
       tuple('5P-' + strand for strand in FIRST_ADAPTER),
       geometry=first_adapter_geometry(x.state),drawing=ligated_view)
    clean('lig_clean','MinEluteReactionCleanup;65C5min/ice;1.8xAMPure',drawing=ligated_view)
    qc('dsquant','Qubit2dsDNAHS assay')
    denature_source = 'Published PMC5458117 Methods, Single-strand DNA circularization, line 133'
    heat = g.input('denature_stock', 'Thermal denaturation and chilling before circularization',
                   K.CONDITION, source=denature_source)
    separated = ligated_strand_view(representative)
    separated.strand('other strand population', [
        Segment('Companion strand material', '[other DNA strands]', placeholder=True),
    ], label='Other separated strands in the preparation')
    separated.note('other strand population', 'Exact companion ends and fraction remaining '
                   'separated after chilling are unassigned.')
    denatured = g.product('denature_product', 'Denatured adapter-bearing DNA preparation',
                          K.MOLECULAR, state=separated)
    g.react('denature', 'Denature the recovered adapter-bearing DNA and chill',
            S.THERMAL_TREATMENT, ((x,R.TEMPLATE),(heat,R.CONDITION)), (denatured,),
            source=denature_source)
    x = denatured
    op('circle','INFERRED — close the original adapter-bearing strand with CircLigase II',
       S.CIRCULARIZATION,'CircLigase II and cofactors','Selected closed ssDNA and unclosed companions',
       geometry=CircularizationGeometry.known("single-strand intramolecular ligation",
           statement="Fig. 1a shows circularization of denatured adapter-bearing DNA. The original 5′ phosphate and 3′ hydroxyl permit closure."),
       drawing=circle)
    op('linear_digest','37C1h',S.DIGESTION,'ExonucleaseI1ul/ExonucleaseIII1ul/Fpg1ul',
       'Source circles and processed/unprocessed linear/damaged strands plus fragments',drawing=circle)
    clean('circle_clean','MinEluteReactionCleanup3xERC',drawing=circle)
    qc('ssquant','SourceQubitssDNA assay')
    op('primer_anneal','DNA15.8ul/primer1ul/NEBuffer4 2ul;95C3min/45C5min/ice3min',S.HYBRIDIZATION,'Thermalannealing', 'Source primer-associated circle mixture; exact source primer identity not assigned',('Source second-strand primer1ul, exact sequence unassembled',),drawing=x.state)
    copied_site = nicking_site(opened=False)
    opened_site = nicking_site(opened=True)
    op('second_strand','25C30min/75C20min',S.EXTENSION,'T4DNApolymerase0.5ul/dNTP0.5ul2.5mM/BSA0.2ul100x',
       'INFERRED — local adapter duplex in the circle-directed copy', drawing=copied_site)
    op('nick','USER1ul37C30min/50C4min/ice',S.DIGESTION,'USERenzyme',
       'INFERRED — opened original dU interval and retained complementary copy', drawing=opened_site)
    clean('nick_clean','1.5xAMPure', drawing=x.state)
    displaced_interval = Construct([
        Segment('First-adapter-derived 5′ fragment illustrated in step 6', TANDEM_ADAPTER[-5:]),
        Segment('First copy of selected original-strand genomic interval', 'X' * 12,
                placeholder=True, inferred=True),
        Segment('Intervening first-adapter-derived interval', TANDEM_ADAPTER),
        Segment('Second copy of the same original-strand genomic interval', 'X' * 12,
                placeholder=True, inferred=True),
        Segment('First-adapter-derived 3′ fragment illustrated in step 6', TANDEM_ADAPTER[:2]),
    ])
    displaced = Scene.duplex(displaced_interval.segments,
                             label='INFERRED — tandem-copy interior in a selected displacement product')
    displaced.note('top', 'Supplementary Figure 1 step 6 shows a 62-base internal adapter interval '
                   'and short outer remnants. The genomic coordinates, the orientation to the '
                   'sequencing ends and the distribution of product classes remain open.')
    op('displace','20ul60C1h',S.EXTENSION,'DNA16ul/Isothermalbuffer2ul/dNTP1ul2.5mM/Bst2WarmStart1ul',
       'Source displacement products; full termini and copy distribution remain open', drawing=displaced)
    clean('displace_clean','1xAMPure', drawing=x.state)
    g.declare_reviewed_scope((
        'input', 'shear', 'shear_stock', 'size', 'size_condition', 'endprep', 'endprep_stock',
        'adapter', 'adapter_oligo_0', 'adapter_oligo_1', 'adapter_stock', 'lig_clean',
        'lig_clean_condition', 'dsquant',
    ), 'Published PMC5458117 Methods lines 121–131; human input from Results line 101')
    g.declare_reviewed_scope((
        'denature', 'denature_stock', 'circle', 'circle_stock', 'linear_digest',
        'linear_digest_stock', 'circle_clean', 'circle_clean_condition', 'ssquant',
    ), 'Published PMC5458117 Methods, Single-strand DNA circularization')
    g.declare_reviewed_scope((
        'primer_anneal', 'primer_anneal_oligo_0', 'primer_anneal_stock', 'second_strand',
        'second_strand_stock', 'nick', 'nick_stock', 'nick_clean', 'nick_clean_condition',
        'displace', 'displace_stock', 'displace_clean', 'displace_clean_condition',
    ), 'Published PMC5458117 Methods, second-strand synthesis and strand displacement; '
       'Supplementary Figure 1 steps 5–6')
    processed_insert = Construct(x.state.strands['top'].segs)
    tail_view = dA_tailed_scene(EndPreparedDuplex(processed_insert, five_prime_phosphate=None),
                               label='Selected end-prepared displacement-derived duplex')
    op('endprep2', 'Repair and A-tail recovered displacement product', S.END_REPAIR,
       'RecoveredDNA18.5ul/buffer2.17ul/EnzymeMix1ul; source20C30min/65C30min',
       'Source repaired/dA-tailed displacement product mixture', drawing=tail_view)
    adapted = Scene.duplex(processed_insert.segments,
                           label='Representative NEXTflex-ligated DNA interior')
    adapted.note('top', 'Adapter bodies, junctions and strand ends are outside this view.')
    ligation_source = 'Published PMC5458117 Methods, Standard NGS library preparation, line 141'
    adapter_stock = Scene()
    adapter_stock.strand('NEXTflex adaptor', (
        Segment('Barcode adaptor stock', '[member and ends unassigned]', placeholder=True),
    ))
    adapter = g.input('adapter2_oligo_0', '0.17 µL NEXTflex DNA Barcodes stock 514102',
                      K.ADAPTER, state=adapter_stock, source=ligation_source)
    ligase = g.input('adapter2_stock', '5 µL Blunt/TA Ligase Master Mix', K.CATALYST,
                     source=ligation_source)
    enhancer = g.input('adapter2_enhancer', '0.33 µL NEBNext Ligation Enhancer',
                       K.CONDITION, source=ligation_source)
    ligated = g.product('adapter2_product', 'NEXTflex-ligated and unligated DNA',
                        K.MOLECULAR, state=adapted)
    g.react('adapter2', 'Add ligation reagents directly to the end-prepared DNA and incubate at 20 °C for 30 minutes',
            S.LIGATION, ((x, R.TEMPLATE), (ligase, R.CATALYST), (adapter, R.STRUCTURAL),
                         (enhancer, R.CONDITION)), (ligated,), source=ligation_source,
            geometry=AdapterLigationGeometry.unavailable(
                'The prepared displacement-product duplex enters ligation in the same mixture. '
                'The exact NEXTflex member, its physical ends and the joined ends remain open.',
                x.state, adapter.state))
    x = ligated
    clean('adapter2_clean', 'Recover ligated DNA with 0.8× AMPure', drawing=adapted)
    primer_mix = g.input('nextflex_primer_mix', '1 µL NEXTflex 514102 Primer Mix',
                         K.MOLECULAR, source=ligation_source)
    forward = g.product('nextflex_forward', 'Forward component of the primer mix', K.OLIGO)
    reverse = g.product('nextflex_reverse', 'Reverse component of the primer mix', K.OLIGO)
    g.react('nextflex_mix_components', 'Identify the co-present primers in one stock',
            S.GENERIC, ((primer_mix, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    pcr_source = 'Published PMC5458117 Methods, Standard NGS library preparation, line 141'
    pcr_template = g.product('pcr_template', '24 µL of recovered ligated DNA for PCR',
                             K.MOLECULAR, state=x.state, source=pcr_source)
    remaining = g.product('ligated_dna_remaining', 'Any recovered ligated DNA outside the 24 µL transfer',
                          K.MOLECULAR, state=x.state)
    g.react('allocate_pcr_template', 'Allocate recovered ligated DNA to the production PCR',
            S.SPLIT, ((x, R.TEMPLATE),), (pcr_template, remaining),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                             'Recovered stock volume and any untransferred fraction are unassigned.'))
    ready_mix = g.input('pcr_stock', '25 µL KAPA HiFi HotStart ReadyMix (2×)',
                        K.MOLECULAR, source=pcr_source)
    polymerase = g.product('pcr_polymerase', 'Polymerase in the same ReadyMix', K.CATALYST)
    mix_components = g.product('pcr_mix_components', 'Other co-present ReadyMix components',
                               K.MOLECULAR)
    g.react('pcr_stock_inventory', 'Identify the contributions from the supplied ReadyMix',
            S.GENERIC, ((ready_mix, R.TEMPLATE),), (polymerase, mix_components),
            changes_molecule=False, source=pcr_source)
    amplified_view = Scene.duplex(processed_insert.segments,
                                  label='Representative paired insert in the amplified NEXTflex library')
    amplified_view.note('top', 'The occupied library arms and exact insert length remain open.')
    amplified = g.product('pcr_product', 'Amplified sequencing library mixture',
                          K.MOLECULAR, state=amplified_view)
    g.react('pcr', 'Amplify the recovered NEXTflex library: 98 °C 45 s; 5–11 cycles '
            'of 98 °C 15 s, 65 °C 30 s, and 72 °C 1 min; 72 °C 4 min', S.PCR,
            ((pcr_template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (mix_components, R.STRUCTURAL)), (amplified,), source=pcr_source,
            geometry=PCRGeometry.unavailable(
                pcr_template.state, reason='The study 514102 stock identities and occupied sites remain unresolved. '
                                'The 5140-02 manual supports a vendor comparator only.'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — two contacts on the NEXTflex vendor comparator',
        NEXTFLEX_COMPARATOR + ' prints the comparator adapter and primer orders. '
        'Primer 1 pairs with the complement of the printed P5 arm prefix if copied completely. '
        'Primer 2 pairs with the suffix of the printed P7 arm. The study selected catalogue '
        '514102, the 12-member catalogue set. Its occupied contacts and sample index remain open.',
        state=nextflex_reference_contacts()))
    x = amplified
    clean('final_clean_first','Recover the library by the first 0.8× AMPure pass in the bead route', drawing=x.state)
    clean('final_clean_second','Repeat 0.8× AMPure recovery on the first eluate', drawing=x.state)
    g.add_source_item(SourceItem(
        'alternative_final_selection', 'Alternative 2% agarose size selection',
        'The defining Methods also permit 2% agarose size selection instead of the two AMPure '
        'passes. This graph follows the published bead option. The choice for individual libraries '
        'remains unassigned.'))
    g.cover_source_item(SourceCoverage(
        'alternative_final_selection', 'excluded',
        reason='The selected graph uses the alternative two-pass AMPure workup. The study '
               'does not assign agarose selection to this modeled library.'))
    g.declare_reviewed_scope((
        'endprep2_stock', 'endprep2', 'adapter2_oligo_0', 'adapter2_stock', 'adapter2_enhancer',
        'adapter2', 'adapter2_clean_condition', 'adapter2_clean', primer_mix.id, 'nextflex_mix_components',
        'allocate_pcr_template', ready_mix.id, 'pcr_stock_inventory', 'pcr',
        'final_clean_first_condition', 'final_clean_first', 'final_clean_second_condition',
        'final_clean_second',
    ), pcr_source)
    capture_source = 'Published PMC5458117 Results line 101 and Targeted capture Methods lines 147–151'
    panel_stock = g.input('hcc_capture_panel', 'Roche NimbleGen HCC target-probe panel',
                          K.SELECTION, source=capture_source)
    blocker = g.input('hcc_capture_blocker', 'Study-specific o2n blocking oligo; exact order open',
                      K.OLIGO, source=capture_source)
    captured = g.product('hcc_capture_retained', 'Selected targeted-library molecules for human HCC T1',
                         K.MOLECULAR, state=x.state, source=capture_source)
    nonselected = g.product('hcc_capture_other', 'Material outside the retained target-capture output',
                            K.MOLECULAR)
    g.react('hcc_capture', 'Enrich the human HCC library on the target panel',
            S.AFFINITY_CAPTURE,
            ((x,R.TEMPLATE), (panel_stock,R.SELECTION), (blocker,R.STRUCTURAL)),
            (captured,nonselected), source=capture_source)
    g.mark_terminal(Terminal(nonselected.id, Disposition.UNRESOLVED,
                             'Exact recovery and downstream disposition are open.'))
    g.declare_reviewed_scope((panel_stock.id, blocker.id, 'hcc_capture'), capture_source)
    sequencing_source = 'Published PMC5458117 Results lines 67 and 101; SRX2052439 / SRR4063361 human HCC15-T1'
    platform = g.input('hiseq2500', 'Illumina HiSeq 2500', K.CONDITION, source=sequencing_source)
    library=g.product('library','Source sequencing preparation; exact full-library geometry remains unassembled',
                      K.LIBRARY,state=captured.state)
    g.react('loading','Submit the recovered bead-cleaned library for sequencing',S.GENERIC,
            ((captured,R.TEMPLATE),(platform,R.CONDITION)),(library,),changes_molecule=False,source=sequencing_source)
    g.declare_reviewed_scope((platform.id, 'loading', library.id), sequencing_source)
    pair_processing = ('Trim adapters and filter low-quality pairs, then align mates to '
                       'each other for consensus before reference alignment.')
    g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                     read_lengths={'Read 1': 125, 'Read 2': 125},
                                     read_uses={'Read 1': pair_processing, 'Read 2': pair_processing},
                                     deposited_reads=(DepositedReadLayout(
                                         'SRR4063361', (('Read 1', 125), ('Read 2', 125)),
                                         'https://www.ncbi.nlm.nih.gov/sra/SRR4063361',
                                     ),),
                                     limitation=READOUT))
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected original sections read; linked-source/whole molecular geometry review incomplete. No accepted absence claim.'))
    return g


PAGE_FILE = 'o2n-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    terminal = "library"
    plan = graph.sequencing[terminal]
    start = graph.materials['endprep_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('adapter_product', 'Attach the nickable adapter to the prepared DNA',
         'The selected original strand carries the adapter dU.'),
        ('circle_product', 'Denature the DNA and circularize one original strand',
         'Each circle represents a single original strand.'),
        ('second_strand_product', 'Copy across the nickable site',
         'The local duplex window is shown. Full primer identity remains open.'),
        ('nick_product', 'Open the dU-bearing adapter site',
         'USER leaves a nicked template for displacement.'),
        ('displace_product', 'Displace DNA with tandem copies of the original strand',
         'Supplementary Figure 1 shows two genomic copies joined through a 62-base adapter interval.'),
        ('library', 'Add sequencing adapters, amplify and capture the human target library',
         'The two copied genomic intervals persist in the selected library.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return "\n".join((
        head('o2n-seq'), '<main class="wrap"><h1>o2n-seq</h1>',
        '<p><a href="01_o2n-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(READOUT),
        '<h2>From the nickable circle to the human HCC library</h2>',
        workflow_panel(retained),
        '<details><summary>Read assignments and matched human archive</summary>',
        read_spec_table(tuple(read_spec(role, '125 deposited', plan.read_uses[role], 'include')
                              for role in plan.acquired_roles), plan.limitation),
        deposited_read_layouts(plan), '</details>',
        '<details><summary>Full circle preparation, library recovery and target capture</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        '</details>',
        '<details><summary>Historical NEXTflex guide reference</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        "</main>",
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Linear digest immediately follows ss circularization',g.steps['linear_digest'].inputs[0].material,'circle_product')
    c('Second strand follows annealing',g.steps['second_strand'].inputs[0].material,'primer_anneal_product')
    c('USER nicking precedes strand displacement',g.steps['displace'].inputs[0].material,'nick_clean_kept')
    c('Historical second adapter separate from first',g.steps['adapter2'].inputs[0].material,'endprep2_product')
    c('The captured human library retains the two displayed genomic copies',
      tuple(part.name for part in g.materials['library'].state.strands['top'].segs),
      ('First-adapter-derived 5′ fragment illustrated in step 6',
       'First copy of selected original-strand genomic interval', 'Intervening first-adapter-derived interval',
       'Second copy of the same original-strand genomic interval',
       'First-adapter-derived 3′ fragment illustrated in step 6'))
    c('The adapter copy agrees with the 62-base region in Supplementary Figure 1 step 6',
      TANDEM_ADAPTER, 'AGATCAGTCGTTCACCGACTGCCCACAAGCTGCTATTGAGAGTAAGCACGTACGACTGATCT')
    c('The matched human run follows physical target capture', g.steps['loading'].inputs[0].material,
      'hcc_capture_retained')
    c('First adapter source DNA sequence',FIRST_ADAPTER[0],'GATCAGTCGTACGTGCTTACTCTCAATAGCAGCTT')
    c('Nicking arm retains DNA uracil',FIRST_ADAPTER[1],'GTGGGCAGTCGGTGAACGACTGAUCT')
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
