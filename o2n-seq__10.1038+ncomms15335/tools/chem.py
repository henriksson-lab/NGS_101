"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, SourceCoverage,
                            MaterialKind as K, InputRole as R, StepKind as S, SourceCoverage,
                            SourceItem, SequencingPlan, Terminal, Disposition)
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp
import illumina as il
from endprep import EndPreparedDuplex, dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from chemdraw import complement_segments, feature
import seqprimers as sp
from circular import CircularizationGeometry, circularize_ssdna

TITLE='o2n-seq — nick-controlled single-strand circle copying'
AUTHORITY=('Published PMC5458117 Methods lines 121–141, Results lines 65–95 for the '
           'laboratory K-12 comparison, and analysis lines 165–172; Supplementary Fig. 1 step 6.')
INITIAL='Laboratory E. coli K-12 benchmark DNA entering the published o2n library route'
READOUT=('Laboratory K-12 benchmark run SRR4053715 stores fixed 125-base mates on '
         'HiSeq 2500. The analysis trims the first five bases and internal adapter '
         'from both mates, then aligns them for a consensus of the two copies '
         'derived from one original DNA strand.')
DEFERRED=('Exact circle-copy primer contact, historical NEXTflex 514102 stocks, '
          'occupied primer and index geometry, and the library-specific size selection.')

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
# Read check 2026-12-23 (SRR4053715, first 20,000 spots): one mate of each pair starts with
# GATCT and continues straight into the copied insert; the other starts with CT, the two bases
# after the adapter dU. GATCT pairs with the insert dA plus the first four first-adapter bases,
# so the second-strand primer's 3' end sits on that junction. Supplementary Fig. 1 step 5 leaves
# a 12-nt gap between the new strand's 5' GATCT and its 3' end; a primer that also covers those
# 12 adapter bases, with that 5' portion removed before library preparation, fits both. The
# removal chemistry is not reported.
SECOND_STRAND_ANCHOR = revcomp('A' + FIRST_ADAPTER[0][:4])           # GATCT, observed read start
SECOND_STRAND_GAP = revcomp(FIRST_ADAPTER[0][4:16])                  # 12 nt, inferred from Fig. 1
SECOND_STRAND_PRIMER = SECOND_STRAND_GAP + SECOND_STRAND_ANCHOR
SECOND_STRAND_LABEL = ('INFERRED second-strand primer ' + SECOND_STRAND_PRIMER +
                       '; 3′ GATCT from read starts, 5′ 12 nt from the Supplementary Fig. 1 gap')
READ_CHECK_SOURCE = ('Bounded read check of SRR4053715 (first 20,000 spots, 2026-12-23): '
                     'mate starts GATCT / CT and internal adapter assignment')

def primer_parts():
    return (Segment('Removed 5′ portion (12 nt, inferred)', SECOND_STRAND_GAP, inferred=True,
                    note='Complementary to the 12 first-adapter bases left as a gap in Supplementary Fig. 1 step 5'),
            Segment('Primer 3′ anchor GATCT', SECOND_STRAND_ANCHOR, inferred=True,
                    note='Seen as the first five bases of the new-strand mate'))

def circle_primer_window():
    return (Segment('Circle insert 3′ end', 'X' * 8, placeholder=True),
            Segment('Insert dA and first four adapter bases', 'A' + FIRST_ADAPTER[0][:4]),
            Segment('First-adapter bases 5–16', FIRST_ADAPTER[0][4:16]),
            Segment('First-adapter remainder', FIRST_ADAPTER[0][16:]))

def primer_contact(*, removed):
    view = Scene()
    view.strand('Closed original strand', circle_primer_window(),
                label='Local window of the closed original strand')
    if not removed:
        view.anneal('Second-strand primer', primer_parts(), to='Closed original strand',
                    pair=('Primer 3′ anchor GATCT', 'Insert dA and first four adapter bases'),
                    label='INFERRED — primer 3′ end on the insert–adapter junction')
        return view
    _, anchor = primer_parts()
    view.anneal('New strand', (anchor, Segment('Copied insert end', 'x' * 8, placeholder=True,
                                               inferred=True)),
                to='Closed original strand',
                pair=('Primer 3′ anchor GATCT', 'Insert dA and first four adapter bases'),
                label='INFERRED — new strand now begins at GATCT')
    view.note('New strand', 'The 12 adapter bases opposite the removed primer portion are '
              'single-stranded until displacement synthesis fills them.')
    removed_part, _ = primer_parts()
    view.strand('Released primer portion', (removed_part,),
                label='INFERRED — released 12-nt primer portion; removal chemistry unassigned')
    return view

def inventory_chemistry(label):
    if SECOND_STRAND_PRIMER in label:
        return {'sequence': SECOND_STRAND_PRIMER, 'five_prime': None, 'inferred': True}
    for seq in FIRST_ADAPTER:
        if seq in label:return {'sequence':seq,'five_prime':'P','deoxy_u_positions':tuple(i for i,b in enumerate(seq) if b=='U')}
    return None
def inventory_state(label):
    if SECOND_STRAND_PRIMER in label:
        sc = Scene(); sc.strand('second-strand primer', primer_parts()); return sc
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


NEXTFLEX_SOURCE = ('Bioo Scientific NEXTflex DNA Sequencing Kit 5140-02, Appendix A (reference adapter '
                   'and primer orders); study barcode set 514102, member unassigned')
NEXTFLEX_INDEX = feature('o2n.nextflex.index', 'sample_index', 'unknown',
                         note='Six-base NEXTflex barcode; the study member is not reported')
_P7_ARM = NEXTFLEX_REFERENCE_ARMS[1]
_P7_STEM, _P7_FORK = _P7_ARM[:12], _P7_ARM[12:33]
_P7_END = _P7_ARM[39:]
if _P7_ARM[33:39] != 'CGATGT' or _P7_END != il.P7_RC or NEXTFLEX_REFERENCE_ARMS[0][-13:-1] != revcomp(_P7_STEM):
    raise ValueError('NEXTflex reference arm layout changed')

def nextflex_adapter():
    """INFERRED NEXTflex Y adapter from the 5140-02 reference arms; barcode member open."""
    p5_arm = NEXTFLEX_REFERENCE_ARMS[0]
    sc = Scene()
    sc.strand('long', (
        Segment('NEXTflex P5 arm', p5_arm[:-13], 'p5', inferred=True),
        Segment('NEXTflex adapter stem', p5_arm[-13:-1], inferred=True),
        Segment('NEXTflex adapter dT', 'T', inferred=True),
    ), label='INFERRED — NEXTflex barcoded Y adapter')
    sc.anneal('short', (
        Segment('NEXTflex stem complement', _P7_STEM, inferred=True),
        Segment('NEXTflex P7 arm', _P7_FORK, inferred=True),
        Segment('NEXTflex barcode', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                feature=NEXTFLEX_INDEX),
        Segment('NEXTflex P7 end', _P7_END, 'p7', inferred=True),
    ), to='long', pair=('NEXTflex stem complement', 'NEXTflex adapter stem'), mod5='P',
       unpaired=('NEXTflex P7 arm', 'NEXTflex barcode', 'NEXTflex P7 end'))
    sc.overhang('long', 'NEXTflex adapter dT', polarity='3-prime', owner='adapter')
    return sc

def nextflex_ligated(adapter, insert):
    long_parts, short_parts = adapter.strands['long'].segs, adapter.strands['short'].segs
    dA = Segment('Insert 3′ dA', 'A', inferred=True)
    sc = Scene()
    sc.strand('top', (*long_parts, *insert, dA, *short_parts),
              label='INFERRED — NEXTflex-ligated tandem-copy DNA')
    sc.anneal('bottom', (*long_parts, *complement_segments(insert), dA, *short_parts), to='top',
              pair=('Intervening first-adapter-derived interval\'',
                    'Intervening first-adapter-derived interval'),
              unpaired=('NEXTflex P5 arm', 'NEXTflex P7 arm', 'NEXTflex barcode', 'NEXTflex P7 end'),
              label='INFERRED — opposite strand')
    return sc

def nextflex_primers():
    return (Construct((Segment('NEXTflex primer 1 (P5)', il.P5, inferred=True),), name='NEXTflex primer 1'),
            Construct((Segment('NEXTflex primer 2 (P7)', il.P7, inferred=True),), name='NEXTflex primer 2'))

def nextflex_products(ligated, p5_primer, p7_primer):
    top = Construct(ligated.strands['top'].segs, name='INFERRED NEXTflex-ligated top strand')
    first = PrimerExtension(top, p7_primer, len(il.P7), NEXTFLEX_SOURCE)
    daughter = first.product('Copy after NEXTflex primer 2 extends')
    second = PrimerExtension(daughter, p5_primer, len(il.P5), NEXTFLEX_SOURCE)
    sense = second.product('Amplified sense strand')
    if sense.top().upper().replace('X', 'N') != top.top().upper().replace('X', 'N'):
        raise ValueError('The reciprocal NEXTflex products must restore the ligated top strand')
    if not NEXTFLEX_REFERENCE_ARMS[0].startswith(il.P5):
        raise ValueError('NEXTflex P5 arm no longer starts with P5')
    parts = [Segment('P5', il.P5, 'p5', inferred=True),
             Segment('Read 1 site after the shared ACAC', NEXTFLEX_REFERENCE_ARMS[0][len(il.P5):],
                     inferred=True)]
    names = [s.name for s in top]
    first_insert = names.index('New-strand 5′ end (GATCT)')
    last = names.index('Insert 3′ dA')
    parts += list(top.segments[first_insert:last + 1])
    parts += [Segment('TruSeq Read 2 site (reverse complement)', _P7_STEM + _P7_FORK, inferred=True),
              Segment('NEXTflex barcode', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                      feature=NEXTFLEX_INDEX),
              Segment('P7', _P7_END, 'p7', inferred=True)]
    library = Construct(parts, name='INFERRED — o2n-seq NEXTflex library, one orientation')
    if library.top().upper() != top.top().upper():
        raise ValueError('final library must keep the ligated sequence')
    return second, library

READ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['R2'])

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
    op('primer_anneal','DNA15.8ul/primer1ul/NEBuffer4 2ul;95C3min/45C5min/ice3min',S.HYBRIDIZATION,'Thermalannealing',
       'INFERRED — second-strand primer annealed at the insert–adapter junction of the circle',
       (SECOND_STRAND_LABEL,), drawing=primer_contact(removed=False))
    copied_site = nicking_site(opened=False)
    opened_site = nicking_site(opened=True)
    op('second_strand','25C30min/75C20min',S.EXTENSION,'T4DNApolymerase0.5ul/dNTP0.5ul2.5mM/BSA0.2ul100x',
       'INFERRED — local adapter duplex in the circle-directed copy', drawing=copied_site)
    removed_view = primer_contact(removed=True)
    op('nick','USER1ul37C30min/50C4min/ice',S.DIGESTION,'USERenzyme',
       'INFERRED — opened original dU interval; new strand begins at GATCT', drawing=opened_site)
    g.annotate(DetailView(
        'nick', 'INFERRED — the new strand begins at GATCT on the insert–adapter junction',
        'Read starts show that the new strand begins at GATCT next to the copied insert. The '
        'primer 5′ portion that Supplementary Fig. 1 leaves as a 12-nt gap is absent from the '
        'library. Its removal chemistry is not reported; the gap lets displacement synthesis start.',
        state=removed_view))
    clean('nick_clean','1.5xAMPure', drawing=x.state)
    displaced_interval = Construct([
        Segment('New-strand 5′ end (GATCT)', TANDEM_ADAPTER[-5:]),
        Segment('First copy of selected original-strand genomic interval', 'X' * 12,
                placeholder=True, inferred=True),
        Segment('Intervening first-adapter-derived interval', TANDEM_ADAPTER),
        Segment('Second copy of the same original-strand genomic interval', 'X' * 12,
                placeholder=True, inferred=True),
        Segment('Complement of the post-dU CT', TANDEM_ADAPTER[:2]),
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
    ), 'Published PMC5458117 Methods lines 121–131; laboratory K-12 input from Results lines 81–89')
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
    adapter_scene = nextflex_adapter()
    adapted = nextflex_ligated(adapter_scene, processed_insert.segments)
    adapted.note('top', 'One of the two orientations; read pairs show both (GATCT in Read 1 '
                 'for 7,934 and in Read 2 for 6,888 of 20,000 spots).')
    ligation_source = 'Published PMC5458117 Methods, Standard NGS library preparation, line 141'
    adapter = g.input('adapter2_oligo_0', '0.17 µL NEXTflex DNA Barcodes stock 514102 (inferred reference arms)',
                      K.ADAPTER, state=adapter_scene, source=ligation_source, inferred=True)
    ligase = g.input('adapter2_stock', '5 µL Blunt/TA Ligase Master Mix', K.CATALYST,
                     source=ligation_source)
    enhancer = g.input('adapter2_enhancer', '0.33 µL NEBNext Ligation Enhancer',
                       K.CONDITION, source=ligation_source)
    ligated = g.product('adapter2_product', 'NEXTflex-ligated and unligated DNA',
                        K.MOLECULAR, state=adapted, inferred=True)
    g.react('adapter2', 'Add ligation reagents directly to the end-prepared DNA and incubate at 20 °C for 30 minutes',
            S.LIGATION, ((x, R.TEMPLATE), (ligase, R.CATALYST), (adapter, R.STRUCTURAL),
                         (enhancer, R.CONDITION)), (ligated,), source=ligation_source,
            geometry=AdapterLigationGeometry.known(
                'cohesive', x.state, adapter_scene,
                statement='INFERRED — the NEXTflex adapter dT pairs with the insert dA added by '
                          'end preparation. Adapter arms are the 5140-02 reference orders; the '
                          '514102 barcode member is unassigned.'))
    x = ligated
    clean('adapter2_clean', 'Recover ligated DNA with 0.8× AMPure', drawing=adapted)
    primer_mix = g.input('nextflex_primer_mix', '1 µL NEXTflex 514102 Primer Mix',
                         K.MOLECULAR, source=ligation_source)
    # Standard vendor chemistry (user rule 2026-12-20): the NEXTflex primer mix orders are
    # printed in Bioo 5140-02 Appendix A as the P5 and P7 PCR primers; drawn as inferred.
    p5_order, p7_order = nextflex_primers()
    forward = g.product('nextflex_forward', 'Forward component of the primer mix (P5 PCR primer, inferred)',
                        K.OLIGO, state=p5_order)
    reverse = g.product('nextflex_reverse', 'Reverse component of the primer mix (P7 PCR primer, inferred)',
                        K.OLIGO, state=p7_order)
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
    p5_view, final_library = nextflex_products(adapted, p5_order, p7_order)
    amplified_view = Scene.duplex(final_library.segments,
                                  label='INFERRED — amplified NEXTflex library, one orientation')
    amplified = g.product('pcr_product', 'Amplified sequencing library mixture',
                          K.MOLECULAR, state=amplified_view, inferred=True)
    g.react('pcr', 'Amplify the recovered NEXTflex library: 98 °C 45 s; 5–11 cycles '
            'of 98 °C 15 s, 65 °C 30 s, and 72 °C 1 min; 72 °C 4 min', S.PCR,
            ((pcr_template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (mix_components, R.STRUCTURAL)), (amplified,), source=pcr_source,
            geometry=StrandPCRGeometry(
                pcr_template.state,
                (PCRStrandContact('top', reverse.id, p7_order, len(il.P7)),),
                'INFERRED — NEXTflex primer 2 (P7) pairs with the 3′ end of the ligated top strand; '
                'primer 1 (P5) pairs with the resulting copy (closed view).'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — NEXTflex primer 1 (P5) on the primer-2 copy',
        'The copy made from primer 2 ends in the complement of the P5 arm, where primer 1 pairs. '
        'Orders from ' + NEXTFLEX_COMPARATOR + '; the study barcode member is unassigned.',
        state=p5_view))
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
    sequencing_source = ('Published PMC5458117 Results lines 67 and 81–89; '
                         'standard NGS finishing Methods line 141; K-12 SRX2043271 / SRR4053715')
    platform = g.input('hiseq2500', 'Illumina HiSeq 2500', K.CONDITION, source=sequencing_source)
    library=g.product('library','INFERRED — o2n-seq NEXTflex library',
                      K.LIBRARY,state=x.state,inferred=True)
    g.react('loading','Submit the recovered bead-cleaned library for sequencing',S.GENERIC,
            ((x,R.TEMPLATE),(platform,R.CONDITION)),(library,),changes_molecule=False,source=sequencing_source)
    g.declare_reviewed_scope((platform.id, 'loading', library.id), sequencing_source)
    pair_processing = ('Trim adapters and filter low-quality pairs, then align mates to '
                       'each other for consensus before reference alignment.')
    g.sequence(library, SequencingPlan(library=final_library, primers=READ_PRIMERS,
                                     acquired_roles=('Read 1', 'Read 2'),
                                     read_lengths={'Read 1': 125, 'Read 2': 125},
                                     read_uses={'Read 1': 'include', 'Read 2': 'include'},
                                     deposited_reads=(DepositedReadLayout(
                                         'SRR4053715', (('Read 1', 125), ('Read 2', 125)),
                                         'https://www.ncbi.nlm.nih.gov/sra/SRR4053715',
                                     ),),
                                     limitation=READOUT))
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected original sections read; linked-source/whole molecular geometry review incomplete. No accepted absence claim.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', target='primer_anneal',
        reason='Read starts of SRR4053715 (2026-12-23) place the second-strand primer 3′ GATCT on '
               'the insert–adapter junction and show both tandem-copy library ends; the 5′ portion is '
               'inferred from the Supplementary Fig. 1 gap. NEXTflex adapter and primers are drawn '
               'from the 5140-02 reference orders (standard chemistry); the 514102 barcode member '
               'stays a placeholder. The bead size-selection option is covered separately.'))
    return g


PAGE_FILE = 'o2n-seq.html'


def render_page():
    from chemdraw import workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, WorkflowSection, assemble_page

    graph = protocol_graph()
    start = graph.materials['endprep_product']
    retained = Workflow(MolecularState('End-prepared K-12 genomic DNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, note in (
        ('adapter_product', 'Attach the nickable adapter to the prepared DNA',
         'The selected original strand carries the adapter dU.'),
        ('circle_product', 'Denature the DNA and circularize one original strand',
         'Each circle holds a single original strand.'),
        ('primer_anneal_product', 'Anneal the second-strand primer at the insert–adapter junction',
         'INFERRED — the primer 3′ end GATCT pairs with the insert dA and the first adapter bases.'),
        ('second_strand_product', 'Copy the circle from the primer',
         'The new strand runs through the insert and across the dU site; the local dU window is shown.'),
        ('nick_product', 'Open the dU-bearing adapter site',
         'USER opens the original strand at dU. In the library the new strand begins at GATCT.'),
        ('displace_product', 'Displace DNA with tandem copies of the original strand',
         'Two copies of one original strand flank a 62-base adapter interval. Reads confirm both ends.'),
        ('adapter2_product', 'Ligate the NEXTflex adapter',
         'INFERRED — the dT-tailed Y adapter joins both dA-tailed ends, in either orientation.'),
        ('pcr_product', 'Amplify with the NEXTflex primers',
         'INFERRED — primers 1 and 2 pair with the P5 and P7 arms.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    readout = SequencingReadout(
        'library', caption='INFERRED — K-12 o2n-seq library in one of its two orientations')
    return assemble_page(graph, (
        head('o2n-seq'), '<main class="wrap" data-protocol-complete="true"><h1>o2n-seq</h1>',
        '<p>o2n-seq copies each original DNA strand twice. One strand is closed into a circle '
        'through a nickable adapter, copied, opened at the adapter and displaced, so one molecule '
        'carries two tandem copies of the same original strand. A mutation present in both copies '
        'is called from a single read pair. This page follows the laboratory E. coli K-12 '
        'benchmark library.</p>',
        '<p><a href="https://doi.org/10.1038/ncomms15335">Published article</a> · '
        '<a href="01_o2n-seq.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the second-strand primer is not printed. Read starts fix its 3′ end; its '
             '5′ portion follows the gap drawn in Supplementary Fig. 1. The NEXTflex adapter and '
             'primers are drawn from the vendor reference orders; the study barcode is not reported.'),
        '<h2>From prepared DNA to the tandem-copy library</h2>',
        workflow_panel(retained),
        '<details><summary>Primer removal and NEXTflex primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full circle preparation and library recovery</summary>',
        WorkflowSection('Circle preparation, copying and library recovery'), '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>One mate starts with GATCT, the 5′ end of the new strand, and reads the first copy. The '
        'other starts with CT, the bases after the adapter dU, and reads the second copy from the '
        'other end. Which mate is which depends on the adapter orientation. The analysis trims the '
        'first five bases and the internal adapter, then builds a consensus of the two copies.</p>',
        readout.render_library(graph), '</section></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Linear digest immediately follows ss circularization',g.steps['linear_digest'].inputs[0].material,'circle_product')
    c('Second strand follows annealing',g.steps['second_strand'].inputs[0].material,'primer_anneal_product')
    c('USER nicking precedes strand displacement',g.steps['displace'].inputs[0].material,'nick_clean_kept')
    c('Historical second adapter separate from first',g.steps['adapter2'].inputs[0].material,'endprep2_product')
    c('The recovered K-12 library retains the two displayed genomic copies',
      tuple(part.name for part in g.materials['library'].state.strands['top'].segs)[2:7],
      ('New-strand 5′ end (GATCT)',
       'First copy of selected original-strand genomic interval', 'Intervening first-adapter-derived interval',
       'Second copy of the same original-strand genomic interval',
       'Complement of the post-dU CT'))
    c('The adapter copy agrees with the 62-base region in Supplementary Figure 1 step 6',
      TANDEM_ADAPTER, 'AGATCAGTCGTTCACCGACTGCCCACAAGCTGCTATTGAGAGTAAGCACGTACGACTGATCT')
    c('The selected library runs after the final bead recovery in the modeled route',
      g.steps['loading'].inputs[0].material, 'final_clean_second_kept')
    c('First adapter source DNA sequence',FIRST_ADAPTER[0],'GATCAGTCGTACGTGCTTACTCTCAATAGCAGCTT')
    c('Nicking arm retains DNA uracil',FIRST_ADAPTER[1],'GTGGGCAGTCGGTGAACGACTGAUCT')
    c('Publishable graph',g.publication_problems(),[])
    # Read observations of 2026-12-23 (SRR4053715): the new-strand mate starts GATCT, then the
    # copied insert, then AGATCAGTCGTTCACC (reverse complement of the dU adapter strand); the
    # opposite mate starts CT, then the insert, then AGATCAGTCGTACGTG (first adapter strand).
    lib = g.sequencing['library'].library.top()
    a = lib.index('GATCT' + 'X')
    c('Read 1 orientation starts with the observed GATCT and reaches the dU-strand copy',
      (lib[a:a + 5], lib[a + 17:a + 33]), ('GATCT', 'AGATCAGTCGTTCACC'))
    opposite = revcomp(lib)
    o = opposite.index('CT' + 'X' * 12)
    c('Opposite mate starts with the observed CT and reaches the first adapter strand',
      opposite[o + 14:o + 30], 'AGATCAGTCGTACGTG')
    c('Primer 3′ anchor equals the observed new-strand start', SECOND_STRAND_ANCHOR, 'GATCT')
    c.report()
if __name__=='__main__':selftest()
