"""Source-local MethylRAD standard-library preparation, with unassembled products."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina
from chemdraw import Scene, Segment, Construct, revcomp, feature, complement_segments, MolecularState, Workflow, workflow_panel
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer
from protocol_model import role
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition as D,
                            SequencingPlan, SourceItem, SourceCoverage, SourceDiscrepancy, SourceClaim, AnnotationSlot)

AUTHORITY = ('Wang et al., published Open Biology2015 DOI10.1098/rsob.150130; '
             'PMC4680569 Methods5.1–5.3/XML368–382 and overview2.1/Fig1; '
             'published rsob150130supp1.pdf TableS5 actualp6. '
             'Selected standard NNNN library; full occupied genomic products unassembled.')
CORE = illumina.TRUSEQ_READ1[-13:]
ANTI_CORE = revcomp(CORE)
P1 = illumina.TRUSEQ_READ1[:23]
P2 = illumina.TRUSEQ_READ2[:24]
P3 = illumina.P5 + P1[4:]
INDEX_TAIL = illumina.TRUSEQ_READ2[:21]
INDEX_WIDTH = 6
INDEX_ORDER = illumina.P7 + 'X' * INDEX_WIDTH + INDEX_TAIL
READ_LENGTH = 36
POLARITY_TEXT = 'Published overview2.1: arbitrary four-base 5′ overhangs; Figure1 caption: four-base 3′ overhangs.'
FSPEI_SOURCE = 'https://www.neb.com/en-us/products/r0662-fspei'
# Independent whole-ordering fixtures transcribed from rendered TableS5, not a kit recipe.
SOURCE_ORDERS = {
    'adap1': 'ACACTCTTTCCCTACACGACGCTCTTCCGATCT',
    'adap2': 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT',
    'anti_std': 'NNNNAGATCGGAAGAGC(AminoC6)',
    'anti_rtr1': 'TNNNAGATCGGAAGAGC(AminoC6)',
    'anti_rtr2': 'CNNNAGATCGGAAGAGC(AminoC6)',
    'p1': 'ACACTCTTTCCCTACACGACGCT',
    'p2': 'GTGACTGGAGTTCAGACGTGTGCT',
    'p3': 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCT',
    'index': 'CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCAGACGTGT',
}

def adapter_scene(which, *, selective=False):
    """Computed terminal pairing of the independently source-written oligos.

    The declared pairing is a narrow relation, not a preferred-fold prediction or
    evidence that every source reagent molecule was annealed. No 5′ phosphate is
    added to an order that does not print one.
    """
    if which not in (1, 2):
        raise ValueError('adapter must be 1 or 2')
    sense = illumina.TRUSEQ_READ1 if which == 1 else illumina.TRUSEQ_READ2
    end = ('TNNN' if which == 1 else 'CNNN') if selective else 'NNNN'
    sc = Scene()
    sc.strand('sense', [Segment('outer arm', sense[:-len(CORE)]), Segment('paired core', CORE)])
    sc.anneal('antisense', [Segment('cohesive synthesis pattern', end),
                           Segment('paired core complement', ANTI_CORE)],
              to='sense', pair=('paired core complement', 'paired core'), mod3='AminoC6')
    sc.overhang('antisense', 'cohesive synthesis pattern', polarity='5-prime',
                text='Source ordering: four-base 5′ end; not a UMI')
    return sc

def ligation_geometry():
    return AdapterLigationGeometry.known(
        'cohesive', adapter_scene(1), adapter_scene(2),
        statement=('TableS5 source adapter orders and overview2.1 support the four-base '
                   '5′ adapter ends. Figure1 caption instead says3′; both are recorded. '
                   'Genomic junction identities, terminal phosphorylation and complete '
                   'sealed products remain unassembled.'))

def primer_scene(name):
    sc = Scene()
    if name == 'index':
        sc.strand(name, [Segment('P7', illumina.P7),
                        Segment('sample index', 'X' * INDEX_WIDTH, placeholder=True,
                                feature=feature('methylrad.sample', 'sample_index', 'unknown',
                                                note='Six source X positions; study-specific value unassigned.')),
                        Segment('source primer binding tail', INDEX_TAIL)])
    else:
        sc.strand(name, [Segment(name, {'p1': P1, 'p2': P2, 'p3': P3}[name])])
    return sc

def protocol_graph():
    g = ProtocolGraph('MethylRAD standard FspEI library: partial preparation',
                      authority=AUTHORITY, representation='published_instance')
    x = g.input('genomic_dna', 'Actual Col-0 aerial-tissue CTAB-extracted genomic DNA stock',
                K.BIOLOGICAL, primary=True, chemical_state={
                    'scope': 'Prepared DNA starting boundary; plant growth/CTAB recipe not reconstructed.',
                    'input': 'Source1–200ng range; chosen aliquot quantity unassigned.',
                    'modification': 'FspEI-dependent modified-cytosine enrichment; no separate5mC/5hmC resolution.'})
    def stock(key, label, kind=K.CATALYST, role=R.CATALYST, **kw):
        return g.input(key, label, kind, **kw), role
    def condition(key, label):
        return stock(key, label, K.CONDITION, R.CONDITION)
    def operate(key, label, kind, extra=(), *, reason=None, geometry=None, state=None):
        nonlocal x
        y = g.product(key + '_product', label + '; occupied substrates/products and yield unassembled', K.MOLECULAR, state=state)
        kw = {}
        if kind == S.MAGIC:
            kw['reason'] = reason or ('Positive published operation; complete occupied molecular products, '
                                      'historical formulation and recovery remain unassembled.')
        elif reason:
            kw['reason'] = reason
        if kind == S.GENERIC:
            kw['changes_molecule'] = False
        if geometry is not None:
            kw['geometry'] = geometry
        g.react(key, label, kind, ((x, R.TEMPLATE),) + tuple(extra), (y,), **kw)
        x = y
    def split(key, selected, remainder):
        nonlocal x
        y = g.product(key + '_selected', selected, K.MOLECULAR, state=x.state)
        r = g.product(key + '_remainder', remainder, K.MOLECULAR, state=x.state)
        g.react(key, selected, S.SPLIT, ((x, R.TEMPLATE),), (y, r))
        g.mark_terminal(Terminal(r.id, D.UNRESOLVED, remainder))
        x = y
    def cleanup(key, label, extra=()):
        nonlocal x
        y = g.product(key + '_retained', label + ': actual retained fraction; recovery/carryover unassigned', K.MOLECULAR, state=x.state)
        waste = g.product(key + '_waste', 'Actual separated workup fractions', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), condition(key + '_condition', label)) + tuple(extra), (y, waste))
        g.discard(waste, 'Source workup fractions excluded without a claim of perfect molecular selection.')
        x = y
    def pcr(key, label, first, second, programme):
        # Methods names separate enzyme/NT/buffer additions, not an invented premix.
        supplies = (stock(key + '_enzyme', 'Actual0.4U Phusion high-fidelity DNA polymerase'),
                    stock(key + '_nt', 'Actual0.3mM dNTP preparation in20ul PCR', K.MOLECULAR, R.STRUCTURAL),
                    condition(key + '_buffer', 'Actual1x Phusion HF buffer; formulation unassembled'),
                    stock(key + '_forward', first + ': source0.2uM primer', K.OLIGO, R.STRUCTURAL, state=primer_scene(first)),
                    stock(key + '_reverse', second + ': source0.2uM primer', K.OLIGO, R.STRUCTURAL, state=primer_scene(second)),
                    condition(key + '_programme', programme))
        product, geometry = reference('pcr1' if key == 'pcr1' else 'indexed')
        operate(key, label, S.PCR, supplies, geometry=geometry, state=product)

    split('dna_allocation', 'Actual DNA aliquot for15ul digest; mass within source1–200ng range unassigned',
          'Untransferred extracted genomic DNA stock')
    operate('digest', 'FspEI digestion37C4h in15ul', S.DIGESTION,
            (stock('fspei', 'Actual4U FspEI NEB'), condition('digest_conditions', 'Source37C4h; complete buffer/activator allocation unassembled')),
            reason='The selected paired cut class coexists with other genomic products. '
                   'Genomic occupancy and historical activator and buffer allocations remain open.',
            state=fspei_tag_scene())
    digest_sample = g.product('digest_qc_selected', '5 µL analytical digest aliquot', K.QC, state=x.state)
    digest_stock = g.product('digest_qc_remainder', '10 µL of digest retained for ligation',
                             K.MOLECULAR, state=x.state)
    g.react('digest_qc', 'Withdraw the analytical digest aliquot', S.SPLIT,
            ((x, R.TEMPLATE),), (digest_sample, digest_stock), changes_molecule=False)
    gel_assay = g.input('digest_qc_gel', '1% agarose gel for the digest check', K.CONDITION)
    digest_result = g.product('digest_qc_result', 'Analytical digestion gel observation', K.QC)
    g.react('inspect_digest', 'Inspect the analytical digest aliquot on the gel', S.GENERIC,
            ((digest_sample, R.TEMPLATE), (gel_assay, R.CONDITION)), (digest_result,),
            changes_molecule=False)
    g.mark_terminal(Terminal(digest_result.id, D.QC, 'Source check of digestion.'))
    x = digest_stock
    master = g.input('ligation_master', 'Actual10ul source ligation master added to remaining digest', K.MOLECULAR,
                     chemical_state={'stock': 'One actual added master; component quantities not extra fresh additions.',
                                     'concentrations': 'Source0.2uM each adapter/1mM ATP/800U ligase; master-versus-final concentration convention unassigned.'})
    a1 = g.product('adap1', 'Standard Adap-1 duplex components from actual ligation master', K.OLIGO, state=adapter_scene(1))
    a2 = g.product('adap2', 'Standard Adap-2 duplex components from actual ligation master', K.OLIGO, state=adapter_scene(2))
    atp = g.product('ligation_atp', 'ATP component from actual10ul ligation master', K.MOLECULAR)
    ligase = g.product('ligase', 'Actual800U T4 DNA ligase NEB in same10ul master', K.CATALYST)
    g.react('master_components', 'Copresent source master components; not physical separation or extra doses',
            S.GENERIC, ((master, R.TEMPLATE),), (a1, a2, atp, ligase), changes_molecule=False)
    operate('ligate', 'Source cohesive adapter ligation4C6–12h', S.LIGATION,
            ((a1, R.STRUCTURAL), (a2, R.STRUCTURAL), (atp, R.STRUCTURAL), (ligase, R.CATALYST),
             condition('ligation_temperature', '4C6–12h; annealing/end phosphorylation not added by assumption')),
            geometry=ligation_geometry())
    split('pcr1_allocation', 'Actual7ul ligation mixture selected for20ul PCR1',
          'Untransferred ligation mixture; calculated13ul if source15−5+10ul allocations are exhaustive')
    programme = '98C5s/60C20s/72C10s cycles; final72C5min'
    pcr('pcr1', 'First amplification source16–22cycles', 'p1', 'p2', programme + ';16–22cycles')
    split('gel_loading', 'Actual PCR product gel-loading allocation, quantity unassigned', 'Untransferred PCR1 stock')
    cleanup('gel', '8percent PAGE approximately100bp target-band excision',
            (stock('page_reagents', 'Actual PAGE workup reagent allocation; formulation unassembled', K.SELECTION, R.SELECTION),))
    cleanup('diffusion', 'Source nuclease-free-water diffusion6–12h4C',
            (stock('diffusion_water', 'Actual nuclease-free water allocation, volume unassigned', K.MOLECULAR, R.STRUCTURAL),))
    split('index_template', 'Actual25ng gel-recovered DNA for20ul indexPCR', 'Untransferred gel-recovered DNA stock')
    pcr('index_pcr', 'Second amplification/index introduction source5–7cycles', 'p3', 'index', programme + ';5–7cycles')
    qiaquick = ('QIAGEN QIAquick Spin Handbook, April 2015, pp. 18–21, '
                'PCR purification by microcentrifuge or vacuum; MethylRAD Methods §5.2.')
    pb = g.input('column_pb', 'QIAquick Buffer PB binding solution', K.CONDITION,
                 source=qiaquick)
    membrane = g.input('column_membrane', 'QIAquick silica spin column', K.SELECTION,
                       source=qiaquick)
    bound = g.product('column_bound', 'Membrane-retained indexed PCR DNA',
                      K.MOLECULAR, state=x.state, inferred=True, source=qiaquick)
    flow = g.product('column_flowthrough', 'Separated column load flow-through',
                     K.WASTE, inferred=True, source=qiaquick)
    g.react('column_bind', 'Bind indexed PCR DNA to the QIAquick membrane',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (pb, R.CONDITION),
                                 (membrane, R.SELECTION)), (bound, flow), source=qiaquick)
    g.discard(flow, 'The manufacturer’s workup removes the column load flow-through.')
    pe = g.input('column_pe', 'QIAquick Buffer PE wash solution', K.CONDITION,
                 source=qiaquick)
    washed = g.product('column_washed', 'Indexed PCR DNA retained on washed membrane',
                       K.MOLECULAR, state=bound.state, inferred=True, source=qiaquick)
    wash_liquid = g.product('column_wash_liquid', 'Separated wash and residual buffer',
                            K.WASTE, inferred=True, source=qiaquick)
    g.react('column_wash', 'Wash the DNA-loaded QIAquick membrane and clear residual wash buffer',
            S.CLEANUP, ((bound, R.TEMPLATE), (pe, R.CONDITION)), (washed, wash_liquid),
            source=qiaquick)
    g.discard(wash_liquid, 'The manufacturer’s workup removes this liquid before elution.')
    eluent = g.input('column_eluent', 'QIAquick elution solution; actual choice unresolved',
                     K.CONDITION, source=qiaquick)
    eluate = g.product('column_eluate', 'Recovered indexed PCR DNA for sample allocation',
                       K.MOLECULAR, state=washed.state, inferred=True, source=qiaquick)
    spent = g.product('column_spent', 'Used membrane and potential residual DNA',
                      K.MOLECULAR, inferred=True, source=qiaquick)
    g.react('column_elute', 'Recover indexed PCR DNA in the QIAquick eluate',
            S.EXTRACTION, ((washed, R.TEMPLATE), (eluent, R.CONDITION)), (eluate, spent),
            source=qiaquick)
    g.mark_terminal(Terminal(spent.id, D.UNRESOLVED,
                             'Spent membrane lies outside the recovered library.'))
    g.declare_reviewed_scope(('column_pb', 'column_membrane', 'column_bind', 'column_pe',
                             'column_wash', 'column_eluent', 'column_elute'), qiaquick)
    x = eluate
    split('sample_contribution', 'Actual selected indexed sample contribution to sequencing pool, quantity unassigned', 'Untransferred indexed sample library')
    other = g.input('other_indexed_samples', 'Other actual indexed sample contributions perFig1; amounts/bodies unassembled', K.MOLECULAR)
    pool = g.product('sequencing_pool', 'Actual pooled indexed sample libraries', K.MOLECULAR,
                     state=x.state, inferred=True)
    g.react('pool', 'Figure1 physical pooling after sample indexing', S.POOL, ((x, R.TEMPLATE), (other, R.TEMPLATE)), (pool,))
    x = pool
    split('load_allocation', 'Actual pooled loading aliquot, quantity unassigned', 'Untransferred prepared sequencing pool')
    acquisition_source = 'Wang et al. 2015, published Methods §5.2, PMC4680569 JATS line 376'
    platform = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION, source=acquisition_source)
    lib = g.product('library', 'Selected indexed MethylRAD pool presented for acquisition',
                    K.LIBRARY, state=x.state, inferred=True)
    g.react('load', 'Present the selected pool for single-end 36-base acquisition',
            S.GENERIC, ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((platform.id,), acquisition_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': READ_LENGTH},
        limitation='The published HiSeq 2000 run acquired one 36-base biological read. '
                   'The index primer has six variable positions. Index acquisition cycles, '
                   'orientation and occupied primer sites remain open.'))
    g.add_source_item(SourceItem('main', 'PMC4680569 Methods5.1–5.3/overview2.1/Fig1', 'Source-positive preparation; no missing-information claim.'))
    g.add_source_item(SourceItem('s5', 'Published rsob150130supp1.pdf TableS5 actualp6', 'Nine unique whole ordering envelopes including alternative RTR pair; selected graph standardNNNN only.'))
    g.cover_source_item(SourceCoverage('main', 'modelled', 'digest'))
    g.cover_source_item(SourceCoverage('s5', 'modelled', 'adap1'))
    # Literal inventory from the independently reread Methods5.1–5.3 and Fig1,
    # not generated from graph nodes. Molecular unknowns remain explicit above.
    g.declare_reviewed_scope((
        'genomic_dna', 'dna_allocation', 'fspei', 'digest_conditions', 'digest',
        'digest_qc', 'digest_qc_gel', 'inspect_digest', 'ligation_master', 'master_components', 'ligation_temperature',
        'ligate', 'pcr1_allocation', 'pcr1_enzyme', 'pcr1_nt', 'pcr1_buffer',
        'pcr1_forward', 'pcr1_reverse', 'pcr1_programme', 'pcr1', 'gel_loading',
        'gel_condition', 'page_reagents', 'gel', 'diffusion_condition',
        'diffusion_water', 'diffusion', 'index_template', 'index_pcr_enzyme',
        'index_pcr_nt', 'index_pcr_buffer', 'index_pcr_forward', 'index_pcr_reverse',
        'index_pcr_programme', 'index_pcr', 'sample_contribution', 'other_indexed_samples', 'pool',
        'load_allocation', 'load', 'library',
    ), AUTHORITY)
    g.annotate(SourceDiscrepancy('ligate', 'Published overhang polarity wording',
        (SourceClaim('Published overview2.1/XML70', 'Four-base5prime overhangs'),
         SourceClaim('Published Figure1 caption/XML74/PDFp3', 'Four-base3prime overhangs'),
         SourceClaim('NEB R0662 Product Information', 'Four-base 5′ overhangs')),
        'The selected FspEI digest class uses opposing four-base 5′ overhangs.',
        'The NEB cut geometry corroborates §2.1. Table S5 orders the adapter overhang at the antisense 5′ end.',
        'Occupied genomic termini, exact sequence and adapter seals remain unresolved.'))
    return g

def reference(stage='pcr1'):
    """Conditional differently adapted tag class, never an occupied source molecule."""
    if stage not in ('pcr1','indexed'):raise ValueError('unknown MethylRAD reference stage')
    tag=role('FspEI tag',length_bp=32,inferred=True)
    first=Construct([Segment('Read1 adapter',illumina.TRUSEQ_READ1,'r1',inferred=True),tag,
                     Segment('copied Read2 adapter',revcomp(illumina.TRUSEQ_READ2),'r2',inferred=True)])
    geometry=PCRGeometry.exact(first,PCRPrimer('P1',P1,len(P1)),PCRPrimer('P2',P2,len(P2)),
        statement='Conditional source-handle reference only; no genomic cleavage/ligation occupancy or source product validation.')
    if stage=='pcr1':return first,geometry
    # PCRGeometry requires IUPAC: N here represents the unassigned selected
    # sample index, not evidence of a mixed synthesis. The whole binding foot
    # lies downstream of that window; no chosen index bases are manufactured.
    geometry=PCRGeometry.exact(first,PCRPrimer('P3',P3,len(P1)),PCRPrimer('Index',INDEX_ORDER.replace('X','N'),len(INDEX_TAIL)),
        statement='Conditional second-round primer footprints on the source-derived first-PCR reference; selected genomic/index values remain unassigned.')
    index=list(primer_scene('index').strands['index'].segs)
    reverse=[*index[:-1],Segment('full Read2 handle',illumina.TRUSEQ_READ2,'r2',inferred=True)]
    result=Construct([Segment('P5 / Read1 arm',P3+illumina.TRUSEQ_READ1[len(P1):],'p5',inferred=True),
                      tag,*complement_segments(reverse)])
    result=Construct([replace(seg,inferred=True) for seg in result])
    expected=geometry.forward.sequence+first.top()[geometry.forward_hit.end:geometry.reverse_hit.start]+revcomp(geometry.reverse.sequence)
    if result.top().replace('x','N')!=expected:raise ValueError('MethylRAD index reference loses a primer or template contribution')
    return result,geometry


def reference_scene(stage):
    con,_=reference(stage)
    sc=Scene.duplex(list(con),unpaired=tuple(seg.name+"'" for seg in con if seg.is_role_token()),
                    label='INFERRED — '+('P1/P2 tag reference' if stage=='pcr1' else 'indexed tag reference'))
    sc.labels('top')
    return sc


def fspei_tag_scene():
    """Selected bidirectional cut around a fully methylated CCGG site."""
    near, far = 12, 16  # Cuts measured from each modified C toward its 3′ end.
    flank = Segment('unknown paired genomic flank', 'X' * (near - 2), placeholder=True)
    opposite_flank = replace(flank, name='opposite paired genomic flank')
    site = Segment('symmetrically methylated CCGG motif', 'CCGG')
    core = [flank, site, opposite_flank]
    top_tail = Segment('top 5′ overhang sequence unassigned', 'X' * (far - near), placeholder=True)
    bottom_tail = replace(top_tail, name='bottom 5′ overhang sequence unassigned')
    sc = Scene()
    sc.strand('top', [top_tail, *core], label='Selected FspEI digest tag')
    sc.anneal('bottom', [bottom_tail, *complement_segments(core)], to='top',
              pair=(site.name + "'", site.name), label='Selected FspEI digest tag',
              unpaired=(bottom_tail.name,))
    sc.overhang('top', top_tail.name, polarity='5-prime', owner='substrate', text='4-base 5′ overhang')
    sc.overhang('bottom', bottom_tail.name, polarity='5-prime', owner='substrate', text='4-base 5′ overhang')
    return sc


def walkthrough():
    initial=Scene();initial.strand('dna',[role('extracted Col-0 genomic DNA; modification map unassigned')],label='Genomic input')
    w=Workflow(MolecularState('0 · CTAB-extracted genomic DNA, source input range 1–200 ng',tuple(initial.rows())),track_graph=False)
    def add(action,scene,name,note):w.react(action,scene.rows(),name=name,note=note)
    add('1 · FspEI digestion: 4 U, 37°C for 4 h in 15 µl', fspei_tag_scene(),
        'Selected tag class spanning 32 reference bases',
        'Bidirectional N12/N16 cleavage around the illustrated fully methylated CCGG site gives '
        'two 4-base 5′ overhangs and a paired interior. Site occupancy and other digest products '
        'remain open. The assay does not separately resolve 5mC and 5hmC.')
    ready=adapter_scene(1)
    add('2 · Remove a 5 µl digest QC aliquot; supply the standard adapters',ready,
        'Adap-1 component; Adap-2 has a different outer handle and the same paired core',
        'The remaining 10 µl digest receives one 10 µl ligation master containing both adapter types, ATP and T4 DNA ligase. The component view shows actual source ordering and computed core pairing. The four N positions supply cohesive-end degeneracy, not a UMI. Each antisense strand has a 3′AminoC6 block; no missing 5′phosphate is invented. Both actual adapter duplexes are shown below.')
    ligated=Scene();ligated.strand('reference',[role('Adap-1-derived end; occupied junction unresolved',inferred=True),role('captured tag',inferred=True),role('opposite Adap-2-derived end; occupied junction unresolved',inferred=True)],label='INFERRED — possible two-different-adapter product class')
    add('3 · Cohesive adapter ligation at 4°C for 6–12 h',ligated,
        'INFERRED — reference orientation only; exact sealed strands unassembled',
        'The source master names 0.2 µM each adapter, 1 mM ATP and 800 U T4 DNA ligase; master-versus-final concentration wording is not normalized here. Differently adapted fragments support the reference below; same-adapter, unligated and other species are not asserted absent. The publication’s 5′ versus 3′ overhang wording conflict remains explicit below.')
    w.pcr('4 · P1/P2 PCR: select 7 µl ligation product; 16–22 cycles', reference('pcr1')[1],
        reference_scene('pcr1').rows(), name='INFERRED — conditional tag class after both ends are copied', note=
        'Each 20 µl reaction uses 0.2 µM each P1/P2, 0.3 mM dNTPs, 1× Phusion HF buffer and 0.4 U Phusion. Source cycling: 98°C5 s / 60°C20 s / 72°C10 s; 72°C5 min final. P1 and P2 bind the adapter-derived arms rather than the genomic tag. Both footprints are computed for this conditional reference; they do not establish the occupied source ligation products.')
    add('5 · Excise the approximately 100 bp band from 8% PAGE',reference_scene('pcr1'),
        'INFERRED — selected first-PCR reference retained through physical size selection',
        'Diffuse gel-recovered DNA in nuclease-free water for 6–12 h at 4°C. This is a physical size-selection/recovery step; it adds no new sequence, does not identify each genomic tag and does not guarantee complete removal of all off-products.')
    w.pcr('6 · Select 25 ng; P3/index PCR for 5–7 cycles', reference('indexed')[1],
        reference_scene('indexed').rows(), name='INFERRED — source primer-derived P5 / index / P7 reference', note=
        'Use a 20 µl reaction with 0.2 µM each P3/index primer and the same Phusion/dNTP/buffer recipe and cycle profile. P3 extends the Read1 side to P5; the index primer contributes P7 and six selected sample-index bases before its 3′Read2-binding portion. Their copied opposite strand is derived by complementing the actual primer components. The particular sample index is not assigned.')
    add('7 · QIAquick purify, pool selected indexed contributions and load',reference_scene('indexed'),
        'INFERRED — same reference class; stock and pool fractions remain distinct',
        'Column purification and physical pooling occur after indexing. The full reaction graph keeps untransferred sample and pool stocks and the selected loading aliquot explicit; this focused reference does not replace them with a claim that the whole library is consumed.')
    add('8 · HiSeq2000 single-end 36-base sequencing',reference_scene('indexed'),
        'INFERRED — molecular arms known conditionally; loaded read/index masks unassigned',
        'The source reports 1×36 acquisition. It removes adapter sequence and terminal two-base site sequence computationally to reduce ligation artifacts; this is read processing, not physical trimming of the library. Exact loaded sequencing primers, index acquisition/orientation and the observed genomic tag distribution remain unassembled.')
    return w


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    actual = {'adap1': illumina.TRUSEQ_READ1, 'adap2': illumina.TRUSEQ_READ2,
              'anti_std': 'NNNN' + ANTI_CORE + '(AminoC6)',
              'anti_rtr1': 'TNNN' + ANTI_CORE + '(AminoC6)',
              'anti_rtr2': 'CNNN' + ANTI_CORE + '(AminoC6)',
              'p1': P1, 'p2': P2, 'p3': P3, 'index': INDEX_ORDER}
    source = sources_root() / Path(__file__).resolve().parents[1].name / 'rsob.150130_supp_rsob150130supp1.pdf.txt'
    if have(c, Source(source, 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4680569/')):
        text = source.read_text()
        for name, written in SOURCE_ORDERS.items():
            c('TableS5 whole transcription ' + name, actual[name], written)
            c('Actual source contains whole ordering ' + name, written in text, True)
    reference('pcr1');reference('indexed')  # Constructor checks conditional primer/template contributions.
    g = protocol_graph()
    c('Analytical5ul does not rejoin production', g.steps['ligate'].inputs[0].material, 'digest_qc_remainder')
    c('Ligation master allocated once', tuple(x.material for x in g.steps['master_components'].inputs), ('ligation_master',))
    c('FirstPCR uses real7ul allocation', g.steps['pcr1'].inputs[0].material, 'pcr1_allocation_selected')
    c('IndexPCR uses separate25ng gel product', g.steps['index_pcr'].inputs[0].material, 'index_template_selected')
    c('Only selected pooled aliquot enters sequencer', g.steps['load'].inputs[0].material, 'load_allocation_selected')
    c('Index X positions are sample identifier, not UMI', primer_scene('index').strands['index'].segs[1].feature.role, 'sample_index')
    c('Index acquisition not inferred from primer width',
      g.sequencing['library'].acquired_roles, ('Read 1',))
    c('Loading retains the inferred indexed pool reference',
      (g.materials['library'].state is g.materials['load_allocation_selected'].state,
       g.materials['library'].inferred), (True, True))
    c.report()

PAGE_FILE = 'methylrad.html'

def render_page():
    from page import head, info, caveat, table
    from chemdraw import panel
    from protocol_views import assemble_page, WorkflowSection, PlanLimitationSection
    from chemistry_validation import check_graph, Status
    g = protocol_graph()
    g.require_publishable()
    intro = '<div class="wrap" data-protocol-complete="true"><h1>MethylRAD</h1><p>Enrich short methylation-dependent FspEI tags, ligate adapters and add sample indexes by PCR.</p>'
    intro += info('Source: <a href="https://doi.org/10.1098/rsob.150130">Wang et al., Open Biology (2015)</a>, overview §2.1, Figure1, Methods §§5.1–5.3 and published Supplementary TableS5. This page selects the standard NNNN-adapter preparation from extracted Col-0 genomic DNA. The selective RTR branch is separate.')
    intro += caveat('This is a source-qualified preparation with known adapter components. Occupied genomic substrates, cleavage distributions, terminal phosphorylation, sealed ligation/PCR products, sample-index assignments and complete sequencing-primer landings remain unassembled in the physical graph. Conditional copied-end references below are explicitly labelled. The workflow records these limits; it does not establish complete reaction validation or confirmed missing disclosure.')
    intro += caveat('Published polarity discrepancy: overview §2.1 says four-base 5′ overhangs; Figure 1 caption says four-base 3′ overhangs. The selected digest diagram follows §2.1 and the <a href="' + FSPEI_SOURCE + '">NEB FspEI cut specification</a>. The cited <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3131316/">Cohen-Karni enzyme characterization</a> also supports the staggered family cut offsets. Table S5 places the compatible NNNN at the antisense 5′ end. Actual fragment sequences and ligation occupancy remain open.')
    intro += caveat('INFERRED — the visible walkthrough includes a conditional 32-nt symmetrically methylated tag with different adapters at its ends. Genomic bases, occupied junctions, complete end chemistry and sample-index values remain unassigned. Known primer footprints validate only this reference; they do not complete the physical reaction graph.')
    intro += '<h2 id="preparation">Preparation, molecule by molecule</h2>'+workflow_panel(walkthrough())
    intro += '<h2>Primer design and copied arms</h2>'+table(('Source primer','5′→3′ ordering pattern','Binding / contributed sequence'),(
        ('P1', '<code>'+P1+'</code>', 'First-PCR forward primer; binds the Read1 adapter arm.'),
        ('P2', '<code>'+P2+'</code>', 'First-PCR reverse primer; binds the opposite Read2 adapter arm.'),
        ('P3', '<code>'+P3+'</code>', 'Second-PCR forward primer; retains the P1 footprint and contributes the P5 extension.'),
        ('Index primer','<code>'+INDEX_ORDER+'</code>','P7 + six selected sample-index bases + the source Read2 binding tail. XXXXXX is a selected member, not an N-mixed oligo or UMI.')))
    intro += '<h2>Source adapter components</h2>'
    intro += panel(adapter_scene(1).rows(), caption='Standard Adap-1: source orderings and terminal paired core')
    intro += panel(adapter_scene(2).rows(), caption='Standard Adap-2: source orderings and terminal paired core')
    intro += info('AminoC6 is a physical3′ amine block. NNNN is the degenerate cohesive synthesis pattern, not a UMI. No5′ phosphate or sealed genomic junction is added by assumption. The index primer contains six unassigned sample-index positions.')
    claims = check_graph(g)
    intro += '<h2>Validation scope</h2>' + table(('Molecular claim', 'Count'), tuple((status.value, str(sum(c.status == status for c in claims))) for status in Status))
    return assemble_page(g, [head('MethylRAD'), intro, AnnotationSlot.INTRO,
        '<details><summary>Complete preparation and unresolved transitions</summary>',
        WorkflowSection('Physical preparation, inputs and fractions'), PlanLimitationSection('library'),
        '</details><p><a href="01_methylrad.html">Research note and source differences</a></p></div>'])

if __name__ == '__main__':
    selftest()
