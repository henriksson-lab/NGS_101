"""Source-qualified bisDRIP operations, private and incomplete."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ2
import seqprimers as sp
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceItem, SourceClaim, SourceCoverage, SourceDiscrepancy,
                            SequencingPlan, DepositedReadLayout, Terminal, Disposition)

FIGURE_INTERVAL = 'CTACTCGAAGGGAGGCGGG'
FIGURE_ALIGNED_READ = 'TTATTTGAAGGGAGGTGGG'
FIGURE_SOURCE = 'Published eLife v2 Figure 1—figure supplement 1A, RPPH1 reference and example read'
PICO_END_SOURCE = ('Published eLife v2 Methods, DNA library preparation, line 588: random priming adds '
                   'indexes compatible with Illumina TruSeq. Zymo D5455/D5456 manual v1.2.0, '
                   'Specifications (TruSeq compatibility) and Appendix items 6–8 (non-directional '
                   'library, leading-base trimming, six TruSeq i7 index motifs). Standard TruSeq '
                   'ends from Illumina Adapter Sequences.')
PCR_PRIMER_EXCEPTIONS = dict.fromkeys(('libraryamp', 'index_pcr'),
    'Zymo manual v1.2.0 §§4–5 name the LibraryAmp Primers and the single Index Primer stock used here. '
    'Its appendix lists six TruSeq i7 index motifs, and the study states the indexes are TruSeq-compatible. '
    'The product ends are inferred from that interface. The proprietary primer bodies, the study-selected '
    'index and the exact annealing registers are not disclosed.')


def pico_library():
    """INFERRED TruSeq-compatible single-index library carrying the RPPH1 example interval."""
    return Construct([
        Segment('P5 and TruSeq Read 1 site', TRUSEQ_P5_FULL, inferred=True),
        Segment('Random-primer-derived bases', 'N' * 6, placeholder=True, inferred=True),
        Segment('Copied RPPH1 interval in reference orientation', FIGURE_ALIGNED_READ, inferred=True),
        Segment('Random-primer-derived bases ', 'N' * 6, placeholder=True, inferred=True),
        Segment('TruSeq Read 2 and index-read site', revcomp(TRUSEQ_READ2), inferred=True),
        Segment('Kit i7 sample index', 'NNNNNN', placeholder=True, inferred=True,
                feature=feature('bisdrip.sample_index', 'sample_index', 'unknown')),
        Segment('P7', P7_RC, inferred=True),
    ], name='INFERRED — TruSeq-compatible Pico Methyl-Seq library')

@dataclass(frozen=True)
class SelectedDeamination:
    """Selected final DNA conversion witness, not reactivity prediction."""
    dna:str
    positions:tuple
    inferred:bool=True
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or len(set(self.positions))!=len(self.positions) or any(type(i)is not int or not 0<=i<len(self.dna) or self.dna[i]!='C' for i in self.positions):raise ValueError('Concrete DNA and explicit distinct cytosine coordinates required')
    def dna_product(self):return ''.join('U' if i in self.positions else b for i,b in enumerate(self.dna))
    def selected_reported_reference(self):return self.dna_product().replace('U','T')

def figure_conversion():
    changes = tuple(i for i, (reference, observed) in enumerate(
        zip(FIGURE_INTERVAL, FIGURE_ALIGNED_READ, strict=True)) if reference != observed)
    witness = SelectedDeamination(FIGURE_INTERVAL, changes)
    if witness.selected_reported_reference() != FIGURE_ALIGNED_READ:
        raise ValueError('The figure alignment must be consistent with the C-to-T calls')
    return witness


def interval_view(bases, label, *, inferred=False):
    scene = Scene()
    scene.strand('interval', [Segment('Displayed RPPH1 interval', bases, inferred=inferred)],
                 label=label)
    return scene


def protocol_graph():
    kit_reference = 'Zymo Pico Methyl-Seq manual D5455/D5456, sections 2–5; exact study revision open.'
    witness = figure_conversion()
    original = interval_view(witness.dna, 'Reported RPPH1 non-template DNA interval')
    converted = interval_view(witness.dna_product(), 'INFERRED — recovered DNA with physical uracils',
                              inferred=True)
    g=ProtocolGraph('bisDRIP-seq selected standard IP route',authority='Published eLife28306v2 Methods514–546,584–592; controls556–582 identified separately. Source-boundary partial graph; Pico-Methyl library stages checked against vendor reference.',representation='published_instance')
    x=g.input('cells','Independent source MCF7 dish; untreated/estrogen/triptolide study treatment choice unassigned here',K.BIOLOGICAL,primary=True,state=original)
    def op(key,label,kind,reagent,product, *, state=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.DEPROTEINIZATION};c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION);y=g.product(key+'_product',product,K.MOLECULAR,state=state)
        kw={'reason':'Actual named source component; complete molecular transition unassembled.'} if kind==S.MAGIC else {}
        g.react(key,label,kind,((x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)),(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source physically recovered nucleic-acid preparation; yield/carryover unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_removed','Physical source separated workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Actual physical source separation, no perfect molecular partition.');x=y
    def aliquot(key,label,selected,remaining):
        nonlocal x
        y=g.product(key+'_used',selected,K.MOLECULAR,state=x.state);rest=g.product(key+'_rest',remaining,K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actual remaining source material; current selected route does not assign its ultimate fate.'));x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Source production material after diagnostic allocation',K.MOLECULAR);q=g.product(key+'_assay',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Separate source analytical aliquot; no return to production.'));x=y
    clean('cell_wash','Source three PBS washes/scrape/pellet/PBS removal')
    op('bisulfite_lysis', 'Expose cells to bisulfite in the lysis buffer', S.CHEMICAL_CONVERSION,
       'Source sulfite, bisulfite, hydroquinone and EDTA lysis buffer',
       'Bisulfite-exposed cellular preparation; reaction starts during lysis and '
       'the extent of disruption and conversion remains open')
    aliquot('lysis_tube','Selected one of two source475ul tube allocations','Selected475ul lysate','Other475ul parallel-source tube and550ul unassigned residual of1.5ml; no implicit disposal or source-wide pooling')
    op('initial_conversion','Source add25ul lithiumdodecylsulfate;37C30min1100rpm dark',S.CHEMICAL_CONVERSION,'Source25ulLDS;stockconcentrationunassigned','Selectedbisulfite-exposed preparation with uracil/sulfonatedintermediates and protected/unconvertedclasses; RNA/proteins/reagentsremain')
    op('concentrated_conversion','Source higherbisulfite37C2h1100rpm dark',S.CHEMICAL_CONVERSION,'Source1mlammoniumbisulfitesolution/26.8ul20mMhydroquinone','Further sourceconversionmixture; exactconversionfraction notpredicted')
    clean('dialysis','SourceAmiconUltra4 30kMW nominal200fold dialysis then5000fold intoPKbuffer;1mleluate')
    op('proteinase','Source proteinaseK overnight37C',S.DEPROTEINIZATION,'50ul20percentSDS/200ul20ugulProteinaseK','Proteolyzed DNA/RNA mixture with retainedproteinfragments/reagents')
    extraction_inputs = tuple(
        g.product(f'organic_tube_{n}', 'Source aliquot of the proteinase-treated sample',
                  K.MOLECULAR)
        for n in (1, 2)
    )
    g.react('organic_split', 'Divide the sample into two tubes for extraction', S.SPLIT,
            ((x, R.TEMPLATE),), extraction_inputs)
    precipitates = []
    for n, x in enumerate(extraction_inputs, start=1):
        clean(f'organic_phenol_{n}', 'Phenol/chloroform extraction; transfer the aqueous phase')
        clean(f'organic_chloroform_{n}', 'Chloroform extraction; transfer the aqueous phase')
        clean(f'organic_precipitate_{n}', 'Ethanol precipitation; retain the precipitated DNA')
        precipitates.append(x)
    pooled = g.product('organic_pooled_dna', 'Combined precipitated DNA from the two extractions',
                       K.MOLECULAR)
    g.react('organic_pool', 'Combine the two precipitates in a new tube', S.POOL,
            tuple((precipitate, R.TEMPLATE) for precipitate in precipitates), (pooled,))
    x = pooled
    clean('organic_wash', 'Wash combined DNA with 70% ethanol')
    op('restriction','Source900ul restrictiondigest37Covernight',S.DIGESTION,'SourceHindIII/EcoRI/BsrGI/XbaI/SspI inNEB3.1','Restrictiondaughters andunprocessedDNA/RNA/reagents; full genomiccutcoordinatesunknown')
    qc('digest_gel','Source0.8percentagarosecheck;IPusedonlyifmostly1–10kb;allocationunassigned')
    qc('digest_quant','SourceQuantIT/SpectraMaxconcentrationassay;allocationunassigned')
    aliquot('ip_input','Source20ugDNAallocation tostandardIP','Source20ugdigestedDNA/RNA','RemainingdigestafterQC/IPallocation;massunassigned')
    antibody=g.input('s96','Source20ugS9.6antibody',K.SELECTION);cond=g.input('ip_buffer','Source1mlIPbuffer/overnight4Cendoverend',K.CONDITION);y=g.product('ip_complex','SourceS9.6associatedhybridsplusunboundDNA/RNA/antibodymixture',K.MOLECULAR);g.react('ip_bind','SourceS9.6binding',S.BINDING,((x,R.TEMPLATE),(antibody,R.SELECTION),(cond,R.CONDITION)),(y,));x=y
    bead_stock = g.input('bead_stock', 'Dynabeads Protein G stock, 150 µL', K.MOLECULAR)
    wash_buffer = g.input('bead_prewash_buffer', 'Immunoprecipitation buffer', K.CONDITION)
    beads = g.product('beads', 'Prewashed Dynabeads Protein G', K.SELECTION)
    prewash_waste = g.product('bead_prewash_waste', 'Separated prewash solution', K.WASTE)
    g.react('bead_prewash', 'Wash Protein G beads in immunoprecipitation buffer', S.CLEANUP,
            ((bead_stock, R.TEMPLATE), (wash_buffer, R.CONDITION)), (beads, prewash_waste))
    g.discard(prewash_waste, 'Separated reagent prewash solution.')
    binding = g.product('bead_binding_mix', 'Bead-bound immunocomplexes and unbound material',
                        K.MOLECULAR)
    g.react('bind_beads', 'Incubate the antibody-bound preparation with Protein G beads',
            S.BINDING, ((x, R.TEMPLATE), (beads, R.SELECTION),
                        (g.input('bead_binding_conditions', '2 h at 4 °C with end-over-end mixing',
                                 K.CONDITION), R.CONDITION)), (binding,))
    capture_source = 'Published eLife v2 Methods, standard IP, lines 538–540'
    captured = g.product('captured', 'Magnetically retained bead-associated IP fraction', K.MOLECULAR)
    unbound = g.product('capture_unbound', 'Supernatant removed after magnetic isolation', K.WASTE)
    g.react('capture', 'Collect the beads on a magnet for 3 min and remove supernatant',
            S.CLEANUP, ((binding, R.TEMPLATE),), (captured, unbound))
    g.discard(unbound, 'Separated supernatant.')
    x = captured
    clean('capture_wash','Source3x750ulIPbufferwash10min4C/magneticseparation')
    g.declare_reviewed_scope((
        's96', 'ip_buffer', 'ip_bind', 'bead_stock', 'bead_prewash_buffer',
        'bead_prewash', 'bead_binding_conditions', 'bind_beads',
        'capture', 'capture_wash_condition', 'capture_wash',
    ), capture_source)
    op('complete_conversion','Source NaOHcompletion37C20min',S.CHEMICAL_CONVERSION,'150ul0.3NNaOH','Sourcecompletedbisulfite-treatedDNAclasses with RNA/beads/antibodies/reagents; C-to-UchemicalproductdistinctfromTreportedbysequencing',state=converted)
    op('neutralize','Source neutralization',S.QUENCHING,'150ul0.3NHCl/17.5ul1MTrispH8','NeutralizedsourceDNA/RNA/matrixmixture',state=x.state)
    op('rnase_i','SourceRNaseI50C20min',S.DIGESTION,'0.5ul100UulRNaseI','SourceDNA plusoriginal/residualRNAandRNAfragments/matrix/remnants',state=x.state)
    op('rnase_h','SourceRNaseH37C20min',S.DIGESTION,'1ul0.5MMgCl2/3ul5UulRNaseH','SourceDNA andRNAcleavageproducts/matrix/reagents; no instantaneous physicalRNAremoval',state=x.state)
    op('elute_pk','SourceproteinaseKelution50C1h',S.DEPROTEINIZATION,'2ul20ugulProteinaseK','ElutedsourceDNAplusproteolysis/RNAdigestionproductsandbeadmatrix',state=x.state)
    clean('supernatant','Source3minmagnet/supernatanttransfer;matrixseparated')
    clean('post_ip_phenol','Sourceadd150ulwater/500ulphenolchloroform/5min18400g aqueousrecovery')
    aliquot('aqueous','Source400ulaqueoustransfer','Source400ulaqueousfraction','Untransferredaqueousfraction;totalvolume/recoveryunassigned')
    clean('post_ip_chloroform','Source400ulchloroform/2min18400g/supernatanttransfer')
    clean('precipitate','Source20ugglycogen-assistedethanolprecipitation48h')
    fragmentation_source = 'Published eLife v2 Methods, DNA library preparation, lines 584–588'
    te = g.input('fragmentation_te', '1× TE for resuspending recovered DNA', K.CONDITION,
                 source=fragmentation_source)
    suspension = g.product('fragmentation_suspension', 'Resuspended bisulfite-treated DNA', K.MOLECULAR,
                           state=x.state)
    g.react('resuspend_for_shear', 'Resuspend recovered DNA before sonication', S.GENERIC,
            ((x, R.TEMPLATE), (te, R.CONDITION)), (suspension,), changes_molecule=False,
            source=fragmentation_source)
    x = suspension
    op('shear', 'Fragment the resuspended DNA with a Covaris S2', S.FRAGMENTATION,
       'Source Covaris S2 sonication programme',
       'Sonicated DNA centred near 300 bp, including selected bisulfite conversions', state=x.state)
    g.declare_reviewed_scope((te.id, 'resuspend_for_shear'), fragmentation_source)
    prepamp_reference = 'Zymo D5455/D5456 Pico Methyl-Seq manual v1.2.0, §2; study kit revision open.'
    prep_primer = g.input('prepamp_primer', 'PrepAmp random primer stock', K.OLIGO,
                          source=prepamp_reference)
    priming_buffer = g.input('prepamp_priming_buffer', 'Separate PrepAmp priming buffer',
                             K.CONDITION, source=prepamp_reference)
    priming_mix = g.product('prepamp_priming_mix', 'Prepared DNA and random primer in one reaction',
                           K.MOLECULAR, state=x.state, inferred=True)
    g.react('assemble_prepamp', 'INFERRED — set up the PrepAmp priming reaction on ice',
            S.GENERIC, ((x, R.TEMPLATE), (prep_primer, R.STRUCTURAL),
                        (priming_buffer, R.CONDITION)), (priming_mix,),
            changes_molecule=False, source=prepamp_reference)
    prep_mix = g.input('prepamp_mix', 'Reference first PrepAmp mix containing polymerase, buffer and pre-mix',
                       K.MOLECULAR, source=prepamp_reference)
    prep_enzyme = g.product('prepamp_first_enzyme', 'Polymerase contribution in the PrepAmp mix', K.CATALYST)
    prep_buffer = g.product('prepamp_first_buffer', 'Buffer contribution in the same PrepAmp mix', K.CONDITION)
    prep_other = g.product('prepamp_first_premix', 'Pre-Mix contribution in the same PrepAmp mix', K.MOLECULAR)
    g.react('prepamp_mix_inventory', 'INFERRED — identify constituents of the first PrepAmp addition',
            S.GENERIC, ((prep_mix, R.TEMPLATE),), (prep_enzyme, prep_buffer, prep_other),
            source=prepamp_reference, changes_molecule=False)
    first_cycle_view = Scene()
    first_cycle_view.strand('copies', [
        Segment('Representative copied interval', revcomp(witness.dna_product()), inferred=True),
    ], label='INFERRED — first copy opposite the converted interval')
    first_cycle_view.strand('companions', [
        Segment('retained reaction', '[original DNA and remaining primer reaction]',
                placeholder=True, inferred=True),
    ])
    first_cycle = g.product('prepamp_first_cycle', 'First-cycle copies and remaining priming reaction',
                            K.MOLECULAR, state=first_cycle_view, inferred=True)
    g.react('prepamp', 'INFERRED — add PrepAmp mix and perform the first extension cycle',
            S.EXTENSION, ((priming_mix, R.TEMPLATE), (prep_enzyme, R.CATALYST),
                          (prep_buffer, R.CONDITION), (prep_other, R.STRUCTURAL)),
            (first_cycle,), source=prepamp_reference)
    reset_conditions = g.input('prepamp_reset_conditions', 'Reference denaturation and cooling',
                               K.CONDITION, source=prepamp_reference)
    cooled = g.product('prepamp_cooled', 'Same priming reaction after denaturation and cooling',
                       K.MOLECULAR, state=first_cycle_view, inferred=True)
    g.react('prepamp_reset', 'INFERRED — denature and cool the first-cycle reaction',
            S.THERMAL_TREATMENT, ((first_cycle, R.TEMPLATE), (reset_conditions, R.CONDITION)),
            (cooled,), source=prepamp_reference)
    fresh_polymerase = g.input('prepamp_fresh_polymerase', 'Fresh PrepAmp polymerase for cycle two',
                              K.CATALYST, source=prepamp_reference)
    prepamp_view = Scene()
    prepamp_view.strand('PrepAmp preparation', [
        Segment('Representative copied interval', revcomp(witness.dna_product()), inferred=True),
    ], label='Representative first-copy interval in the PrepAmp preparation')
    prepamp_view.strand('remaining preparation', [
        Segment('Cohandled original DNA and other reaction components',
                '[original DNA and remaining primer reaction]', placeholder=True),
    ], label='Co-present material before cleanup')
    primed = g.product('prepamp_product', 'Reference two-cycle products and reaction companions',
                       K.MOLECULAR, state=prepamp_view, inferred=True)
    g.react('prepamp_repeat', 'INFERRED — add only fresh PrepAmp polymerase for the second extension',
            S.EXTENSION, ((cooled, R.TEMPLATE), (fresh_polymerase, R.CATALYST)),
            (primed,), source=prepamp_reference)
    g.declare_reviewed_scope((
        'prepamp_primer', 'prepamp_priming_buffer', 'assemble_prepamp', 'prepamp_mix', 'prepamp_mix_inventory',
        'prepamp', 'prepamp_reset_conditions', 'prepamp_reset',
        'prepamp_fresh_polymerase', 'prepamp_repeat',
    ), prepamp_reference)
    x = primed
    clean('prepamp_cleanup', 'Recover PrepAmp products by column purification')

    for key, primer_label, label in (
        ('libraryamp', 'LibraryAmp Primers', 'Amplify recovered PrepAmp products'),
        ('index_pcr', 'Index Primer stock', 'Amplify and index the recovered library'),
    ):
        index_view = None
        if key == 'index_pcr':
            # Appendix item 8 gives this index motif, with the primer body unassigned.
            index_view = Scene()
            index_view.strand('kit index motif', [
                Segment('Reference kit index A', 'CGATGT', inferred=True,
                        feature=feature('bisdrip.reference.i7', 'sample_index', 'fixed')),
            ], label='INFERRED — example index motif from the vendor reference')
            index_view.note('kit index motif', 'Index A / Illumina Index 2. '
                            'The actual study index and full primer order are unresolved.')
        primers = g.input(key + '_primers', primer_label, K.OLIGO, state=index_view,
                          source=kit_reference)
        ends = tuple(g.product(key + '_primer_' + end.lower(), 'Functional primer at end ' + end,
                               K.OLIGO, state=index_view if end == 'A' else None,
                               inferred=True) for end in ('A', 'B'))
        g.react(key + '_primer_inventory', 'Track the two primer roles in the supplied stock',
                S.GENERIC, ((primers, R.TEMPLATE),), ends, changes_molecule=False,
                source=kit_reference)
        mix = g.input(key + '_mix', 'LibraryAmp Master Mix', K.CATALYST, source=kit_reference)
        product_name = 'Indexed library DNA' if key == 'index_pcr' else 'LibraryAmp amplicons'
        if key == 'index_pcr':
            product_view = Scene.duplex(list(pico_library()),
                                        label='INFERRED — TruSeq-compatible indexed library')
            product_view.note('top', 'The TruSeq ends follow the kit and study compatibility '
                                      'statements. The study index and random-primer lengths are open.')
        else:
            product_view = Scene.duplex([
                Segment('Copied RPPH1 interval in reference orientation',
                        witness.selected_reported_reference(), inferred=True),
            ], label='INFERRED — regional duplex from ' + product_name)
            product_view.note('top', 'The copied region represents the published local alignment. '
                                      'Which ends LibraryAmp adds before index PCR is not disclosed.')
        product = g.product(key + '_product', label + ' products and reaction companions',
                            K.MOLECULAR, state=product_view)
        g.react(key, label, S.PCR,
                ((x, R.TEMPLATE), (ends[0], R.STRUCTURAL), (ends[1], R.STRUCTURAL),
                 (mix, R.CATALYST)), (product,),
                geometry=PCRGeometry.unavailable(
                    x.state, reason=('These primers encounter the recovered library-tagging copies. ' if key != 'index_pcr'
                                     else 'Index PCR receives the column-recovered LibraryAmp products. ')
                                    + 'Exact study orders and occupied contacts remain open.'),
                source=kit_reference)
        if index_view is not None:
            g.annotate(DetailView(key, 'INFERRED — vendor index reference',
                                  'The kit table supplies the index motif. The manufacturer FAQ gives a trimming reference for the kit family. Study assignment and '
                                  'the primer’s occupied site remain open.', index_view))
        x = product
        clean(key + '_cleanup', 'Recover amplified library by column purification')
    qc_source = 'Published eLife v2 Methods, library quality checks and sequencing, lines 590–592'
    sizing = g.product('bioanalyzer_assay', 'Bioanalyzer sizing aliquot', K.QC)
    quant = g.product('library_quant_assay', 'Quant-iT dsDNA analytical aliquot', K.QC)
    retained = g.product('retained_indexed_library', 'Library retained for sequencing', K.LIBRARY,
                         state=x.state)
    g.react('allocate_library_qc', 'Allocate QC material from the amplified library',
            S.SPLIT, ((x,R.TEMPLATE),), (sizing, quant, retained),
            changes_molecule=False, source=qc_source)
    for key, sample, instrument_name in (
        ('sizing', sizing, 'Agilent 2100 Bioanalyzer'),
        ('quantification', quant, 'Quant-iT dsDNA Assay and SpectraMax M2 Microplate Reader'),
    ):
        instrument = g.input('qc_' + key + '_instrument', instrument_name, K.CONDITION,
                             source=qc_source)
        measured = g.product('qc_' + key + '_material', 'Assayed material outside sequencing stock', K.QC)
        g.react('measure_' + key, 'Measure library ' + key, S.GENERIC,
                ((sample,R.TEMPLATE),(instrument,R.CONDITION)), (measured,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Source analytical assay.'))
    other = g.input('other_libraries', 'Other prepared libraries for the five- or six-sample lane',
                    K.LIBRARY, primary=True)
    pool = g.product('pool', 'Physical Illumina lane pool', K.LIBRARY, state=retained.state)
    g.react('pool_load', 'Combine retained DNA with other prepared libraries for a sequencing lane',
            S.POOL, ((retained,R.TEMPLATE),(other,R.TEMPLATE)), (pool,),
            changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope(('allocate_library_qc', 'qc_sizing_instrument', 'measure_sizing',
                              'qc_quantification_instrument', 'measure_quantification',
                              'other_libraries', 'pool_load', pool.id), qc_source)
    paired_alignment = 'Trim the first ten 5′ bases before paired alignment; unaligned mates may enter separate alignment passes'
    run_source = 'Published PMC5705216, library sequencing, line 592'
    instrument = g.input('hiseq2500', 'Illumina HiSeq 2500, single-index paired-end acquisition',
                         K.CONDITION, source=run_source)
    submitted = g.product('submitted_pool', 'Multiplexed library at lane submission', K.LIBRARY,
                          state=pool.state)
    g.react('submit_pool', 'Submit the multiplexed pool for HiSeq acquisition', S.GENERIC,
            ((pool, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_pool', submitted.id), run_source)
    library = pico_library()
    g.sequence(submitted, SequencingPlan(
        library=library,
        primers=sp.standard_primers(library, ('Read 1', 'Index 1 (i7)', 'Read 2')),
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_lengths={'Read 1': 100, 'Read 2': 100},
        deposited_reads=(DepositedReadLayout(
            'SRR5547798', (('Mate 1', 101), ('Mate 2', 101)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR5547798'),),
        read_uses={'Read 1': 'include', 'Read 2': 'include', 'Index 1 (i7)': 'demultiplex'},
        limitation=paired_alignment + '. HiSeq 2500 paired-end 100-base reads and a single sample index are published. '
                   'The matched MCF-7 control SRR5547798 has two fixed stored read fields '
                   'of 101 bases. Its exact SRA XML leaves the individual read direction '
                   'unassigned. '
                   'The TruSeq Read 1, Index 1 and Read 2 contacts are inferred from the kit and study '
                   'compatibility statements. Index cycle count, the study index and the proprietary '
                   'Pico Methyl-Seq primer bodies remain open. '
                   'The discarded read bases do not establish an observed adapter or index footprint.'))
    g.annotate(SourceDiscrepancy(
        submitted.id, 'Published acquisition and archive spot layout',
        (SourceClaim('Published eLife v2 Methods, library sequencing', 'Paired-end 100-base reads.'),
         SourceClaim('SRA SRR5547798, matched MCF-7 control run',
                     'Two fixed 101-base stored fields.')),
        'Keep the published acquisition setting and deposited layout distinct.',
        'The deposited layout does not establish exact instrument cycle counts or index cycles.',
        'The relation between the reported acquisition and the extra deposited base interval remains open.',
        slot=AnnotationSlot.SEQUENCING))
    g.declare_reviewed_scope((
        'cells', 'cell_wash', 'cell_wash_condition', 'bisulfite_lysis', 'bisulfite_lysis_stock',
        'lysis_tube', 'initial_conversion', 'initial_conversion_stock', 'concentrated_conversion',
        'concentrated_conversion_stock', 'dialysis', 'dialysis_condition', 'proteinase',
        'proteinase_stock', 'organic_split', 'organic_pool', 'organic_wash',
        'organic_wash_condition', 'restriction', 'restriction_stock', 'digest_gel', 'digest_quant',
        *(f'organic_{stage}_{i}{suffix}' for stage in ('phenol', 'chloroform', 'precipitate')
          for i in (1, 2) for suffix in ('', '_condition')),
    ), 'Published eLife v2 Methods, bisDRIP-seq native standard-IP preparation, lines 514–536')
    g.declare_reviewed_scope((
        'ip_input', 'complete_conversion', 'complete_conversion_stock', 'neutralize',
        'neutralize_stock', 'rnase_i', 'rnase_i_stock', 'rnase_h', 'rnase_h_stock', 'elute_pk',
        'elute_pk_stock', 'supernatant', 'supernatant_condition', 'post_ip_phenol',
        'post_ip_phenol_condition', 'aqueous', 'post_ip_chloroform', 'post_ip_chloroform_condition',
        'precipitate', 'precipitate_condition',
    ), 'Published eLife v2 Methods, standard IP, completion and recovery, lines 538–546')
    g.declare_reviewed_scope(('shear', 'shear_stock'), fragmentation_source)
    g.declare_reviewed_scope((
        'prepamp_cleanup', 'prepamp_cleanup_condition',
        *(f'{stage}{suffix}' for stage in ('libraryamp', 'index_pcr')
          for suffix in ('', '_cleanup', '_cleanup_condition', '_mix', '_primer_inventory', '_primers')),
    ), kit_reference)
    g.declare_reviewed_scope({'rpph1_interval': 'complete_conversion_product'}, FIGURE_SOURCE)
    g.add_source_item(SourceItem('pending','Exact Pico-MethylSeq study revision, primers, index and end geometry;source-linkedGinno2012/ Yu2003/Hayatsu2004','Source main standardIProuteinspected;controlroutesidentifiedbutnotfullymodeled;noacceptedabsence.'))
    # 2026-12-20 review: the study follows the unmodified kit library steps (only the kit
    # bisulfite step is omitted), so the v1.2.0 manual serves as the vendor reference.
    # Ends are TruSeq-compatible per Methods line 588 and the manual; drawn as inferred.
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'index_pcr'))
    for key, label, source, coverage in (
        ('ginno_2012_ip', 'Ginno 2012 DRIP S9.6 capture basis',
         'Ginno et al. 2012, PMC3319272, Experimental Procedures',
         SourceCoverage('ginno_2012_ip', 'modelled', 'ip_bind')),
        ('hayatsu_2004_bisulfite', 'Hayatsu 2004 ammonium bisulfite solution preparation',
         'Hayatsu et al. 2004, Proc. Jpn. Acad. B 80:189, Materials and methods',
         SourceCoverage('hayatsu_2004_bisulfite', 'modelled', 'concentrated_conversion')),
        ('yu_2003_background', 'Yu 2003 non-denaturing bisulfite R-loop mapping',
         'eLife v2 lines 66, 70, 167 and 516 cite it for rationale',
         SourceCoverage('yu_2003_background', 'not applicable',
                        reason='Cited for the conceptual basis and strand-asymmetry criterion; '
                               'bisDRIP-seq states its own lysis-bisulfite procedure.')),
    ):
        g.add_source_item(SourceItem(key, label, source))
        g.cover_source_item(coverage)
    return g

PAGE_FILE = 'bisdrip-seq.html'


def render_page():
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    states = graph.materials
    route = Workflow(MolecularState('Published RPPH1 reference interval',
                                    tuple(states['cells'].state.rows())), track_graph=False)
    route.react('Mark the exposed strand and recover converted DNA',
                states['shear_product'].state.rows(),
                note='The published alignment identifies four C-to-T calls in this interval. '
                     'Their uracil intermediates are inferred.')
    route.react('Copy the converted interval during PrepAmp',
                states['prepamp_first_cycle'].state.rows(),
                note='A first copy has A opposite each U. The native random-primer contact remains open.')
    route.react('Amplify and index the copied interval',
                states['submitted_pool'].state.rows(),
                note='INFERRED — the kit adds TruSeq-compatible ends and one of six i7 indexes. '
                     'The study index and the random-primer-derived bases remain open.')
    readout = SequencingReadout(
        'submitted_pool',
        caption='INFERRED — TruSeq-compatible library with Read 1, Index 1 and Read 2 contacts',
        note='Both mates read genomic DNA after random-primer-derived bases; the study trims ten '
             'leading bases from each mate before paired alignment. C-to-T calls confined to one '
             'strand mark the exposed DNA of an R-loop. The single index identifies multiplexed '
             'samples. The ends follow the kit and study TruSeq-compatibility statements.')
    return assemble_page(graph, (
        head('bisDRIP-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>bisDRIP-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>Bisulfite added during non-denaturing lysis deaminates cytosines on single-stranded '
        'DNA, such as the displaced strand of an R-loop. S9.6 then captures the RNA–DNA hybrids, '
        'and the Pico Methyl-Seq library steps copy the recovered DNA without a second bisulfite '
        'treatment. The example follows the published RPPH1 alignment in an MCF-7 standard IP.</p>',
        info('INFERRED — the uracils are deduced from the published C-to-T calls, and the library '
             'ends from the TruSeq-compatibility statements in the study and the Zymo manual. '
             'The study index member, random-primer lengths and proprietary kit primer bodies are open.'),
        '<h2>From the exposed strand to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full capture, library preparation and other outcomes</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_pool')),
        AnnotationSlot.INTRO,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        readout.render_library(graph),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    c=Check();r=SelectedDeamination('ACGCC',(1,4));c('Physical product contains uracil not thymine',r.dna_product(),'AUGCU');c('Reported reference distinct from chemical product',r.selected_reported_reference(),'ATGCT');c('Original native DNA unchanged',r.dna,'ACGCC');c('Selected conversion inferred by default',r.inferred,True)
    for pos in ((0,),(5,),(1,1)):
        try:SelectedDeamination('ACGCC',pos);bad=False
        except ValueError:bad=True
        c('Invalid conversion coordinate rejected '+str(pos),bad,True)
    g=protocol_graph();c('RNAcleavage followschemicalcompletionandneutralization',g.steps['rnase_i'].inputs[0].material,'neutralize_product');c('RNaseHsubstrate retains RNaseIreaction',g.steps['rnase_h'].inputs[0].material,'rnase_i_product');c('Source20ugallocationleavesphysicalremainder',g.terminals['ip_input_rest'].disposition,Disposition.UNRESOLVED);c('ActualmatrixremovedonlyafterPKelution',g.steps['supernatant'].inputs[0].material,'elute_pk_product');c('Reviewed source holds are accounted for',g.publication_problems(),[])
    c('RPPH1 local figure alignment differs at just the shown C calls',
      figure_conversion().positions, (0, 3, 5, 15))
    c('PrepAmp represents the complementary copy of the converted span',
      g.materials['prepamp_first_cycle'].state.strands['copies'].segs[0].top,
      revcomp(figure_conversion().dna_product()))
    c('Regional library and published aligned sequence agree',
      g.materials['libraryamp_product'].state.strands['top'].segs[0].top, FIGURE_ALIGNED_READ)
    plan = g.sequencing['submitted_pool']
    c('Read 1 enters random-primer-derived bases on the inferred TruSeq library',
      sp.locate(plan.library, sp.TRUSEQ['R1']).reads_from, 'Random-primer-derived bases')
    c('Index 1 reads the unassigned kit index', sp.locate(plan.library, sp.TRUSEQ['I1']).reads_from,
      'Kit i7 sample index')
    from presentation_audit import sequencing_end_problems
    c('The open route ends at both readout library ends', sequencing_end_problems(render_page()), [])
    c.report()
if __name__=='__main__':selftest()
