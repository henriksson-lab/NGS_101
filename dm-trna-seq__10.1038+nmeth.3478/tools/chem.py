"""Source-owned DM-TGIRT states; molecular primitives contain no protocol recipe."""
from __future__ import annotations

from chemdraw import Construct, Scene, Segment, feature, revcomp
from circular import CircularizationGeometry
import illumina as il
import seqprimers as sp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import closed_circle, molecule, role

TITLE = 'DM-tRNA-seq (DM-TGIRT-seq)'
DOI = '10.1038/nmeth.3478'
CITATION = 'Zheng et al., Nature Methods (2015)'
SUMMARY = ("The walkthrough starts with AlkB-demethylated tRNA, then follows TGIRT "
           "copying, circularization and indexed PCR. The resulting libraries were "
           "sequenced on an Illumina HiSeq. The printed PCR-primer contacts do not "
           "establish native sequencing landings, acquired cycles or sample-index width.")
NOTES = '01_dm_trna_seq.html'
SOURCE = 'Zheng et al., Nature Methods (2015); <a href="https://doi.org/10.1038/nmeth.3478">doi:10.1038/nmeth.3478</a>.'
CAVEAT = ('INFERRED — The complementary DNA starter below is a minimal reconstruction: '
          'full pairing to the printed 41-nt RNA plus the source-specified single 3′ T. '
          'The cited predecessor preparation (Katibah et al. 2014 SI Methods) specifies a 42-nt '
          'complementary DNA primer for the same 41-nt RNA, consistent with this minimal length; '
          'the 2015 Methods do not state the DNA length. '
          'Additional DNA extensions and the position of the reported 32P label are not assigned. '
          'Reciprocal copies give one inferred product of the source PCR. The outer arms '
          'are fixed by the study’s primers. The loaded HiSeq primer remains unassigned. '
          'Published arithmetic discrepancy: Methods, Demethylation reactions (PDF lines 278–280; JATS86), '
          'estimates 40 pmol tRNA and calls the total-RNA D135S dose both 4× and 200 pmol. '
          'Four times that estimate is 160 pmol; the intended ratio or amount is unresolved. '
          'This model specifies the enzymes and incubation but leaves dose unassigned rather than choosing a correction.')
KATIBAH_SI = ('https://pmc.ncbi.nlm.nih.gov/articles/instance/4143023/bin/'
              '1412842111_pnas.201412842SI.pdf')
# Cited older TGIRT preparation (Katibah et al. 2014 PNAS SI Methods) versus the
# selected 2015 Methods. Comparison only: nothing below is imported into the graph.
TGIRT_COMPARISON = (
    ('RNA starter', '41-nt RNA with /3SpC3/, same bases', 'same'),
    ('DNA starter', '32P-labeled 42-nt DNA; equimolar A, C, G or T 3′ overhang',
     '32P-labeled DNA; single 3′ T overhang; length not stated'),
    ('Reverse transcriptase', 'TeI4c-MRF with C-terminal truncation (TGIRT)',
     'GsI-IIC MalE rigid fusion RT'),
    ('Input', 'IFIT5-bound RNA or synthetic miRNA control', 'demethylated tRNA or total RNA'),
    ('cDNA selection', 'gel pools excluding the 83-nt cDNA from switches to Read1,2 RNA',
     'denaturing 6% gel; interval not stated'),
    ('PCR primers', 'same multiplex and BARCODE primers', 'same'),
    ('PCR cycles', '15', '12'),
    ('Sequencing', 'MiSeq paired-end; only read 1 analysed', 'HiSeq; one forward read archived'),
)
GEO_SAMPLE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1624820'
RUN_RECORD = 'https://www.ebi.ac.uk/ena/browser/api/xml/SRR1836125'
FINAL_CAPTION = 'INFERRED — indexed DM-tRNA library for the treated tRNA sample'

RNA_SEQUENCE = 'AGAUCGGAAGAGCACACGUCUAGUUCUACAGUCCGACGAUC'
DM_TEMPLATE = Segment('blocked RNA starter', RNA_SEQUENCE, 'rna')
DM_FORWARD = Segment('multiplex PCR primer', il.P5 + il.TRUSEQ_SMALL_RNA_RA5, 'p5')
INDEX = role('sample index; width unassigned', tag='cbc',
             molecular_feature=feature('sample_index', 'sample_index', 'unknown'))
REVERSE_PARTS = (Segment('P7', il.P7, 'p7'), INDEX,
                 Segment('reverse PCR arm', il.TRUSEQ_READ2, 'r2'))
# RNA partitions into the two opposed PCR-primer annealing regions. The remaining
# primer bases are 5-prime tails, so full-primer containment is not required.
FORWARD_ANNEAL = il.TRUSEQ_SMALL_RNA_RA5[-20:]
REVERSE_ANNEAL = il.TRUSEQ_READ2[-21:]
READ1_FOOTPRINT = sp.custom(
    'Read 1', 'Compatible RA5-side footprint', il.TRUSEQ_SMALL_RNA_RA5,
    'Zheng et al. 2015 Methods, blocked starter and multiplex PCR primer',
    'Candidate template contact. The source does not name the loaded oligo.')
if RNA_SEQUENCE.replace('U', 'T') != revcomp(REVERSE_ANNEAL) + FORWARD_ANNEAL:
    raise ValueError('DM starter no longer partitions into the published PCR binding regions')

def oligos():
    return ('TGIRT RNA template — 5′-' + RNA_SEQUENCE + '/3SpC3/-3′',
            'multiplex PCR primer — 5′-' + DM_FORWARD.top + '-3′',
            'indexed PCR primer — 5′-' + il.P7 + '[BARCODE]' + il.TRUSEQ_READ2 + '-3′')

def dna_parts():
    return (Segment('minimal complementary DNA core', revcomp(RNA_SEQUENCE), 'r1', inferred=True),
            Segment('source-specified initiating T', 'T'),
            role('tRNA-derived cDNA beyond initiating T'))

def circle_copy_reference():
    """Unroll one traverse of the minimal circle without an opening reaction."""
    landing = Segment('Forward primer landing on circular DNA', revcomp(FORWARD_ANNEAL),
                      inferred=True)
    opposite = Segment('Reverse-primer region in circular DNA', REVERSE_ANNEAL, inferred=True)
    starter, *extended = dna_parts()
    if landing.top + opposite.top != starter.top:
        raise ValueError('The two priming regions must partition the source-derived circle core.')
    return Construct([opposite, *extended, landing], name='INFERRED — one circular traverse')


def starter_scene(*, extended=False):
    sc = Scene()
    sc.strand('rna', [DM_TEMPLATE], label='blocked RNA starter', mod3='/3SpC3/')
    parts = dna_parts() if extended else dna_parts()[:2]
    sc.anneal('dna', list(parts), to='rna',
              pair=('minimal complementary DNA core', DM_TEMPLATE.name),
              label='INFERRED — minimal DNA reconstruction')
    sc.note('dna', '32P label reported; position unassigned')
    return sc

def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=f'{CITATION}; doi:{DOI}; Methods, TGIRT and sequencing')
    trna = graph.input('trna', 'deacylated mature tRNA', MaterialKind.BIOLOGICAL,
                       state=molecule('deacylated tRNA', (role('structured tRNA'),
                                                         Segment('mature 3-prime CCA', 'CCA', 'rna'))), primary=True)
    alkb = graph.input('alkb', 'wild-type AlkB plus AlkB-D135S', MaterialKind.CATALYST)
    demethylated = graph.product('demethylated_trna', 'demethylated tRNA', MaterialKind.MOLECULAR,
        state=molecule('demethylated tRNA', (role('structured tRNA with relieved RT blocks'),
                                           Segment('mature 3-prime CCA', 'CCA', 'rna'))))
    graph.react('demethylate', 'Demethylate with wt/D135S AlkB (room temperature, 2 h)', StepKind.CHEMICAL_CONVERSION,
                ((trna, InputRole.TEMPLATE), (alkb, InputRole.CATALYST)), (demethylated,))
    pnk = graph.input('pnk', 'T4 polynucleotide kinase', MaterialKind.CATALYST, source=GEO_SAMPLE)
    rt_ready_trna = graph.product('rt_ready_trna', 'Demethylated tRNA treated to ensure a free 3′ hydroxyl',
                                  MaterialKind.MOLECULAR, state=demethylated.state, source=GEO_SAMPLE)
    graph.react('prepare_rt_ends', 'Treat the selected tRNA with T4 PNK before template switching',
                StepKind.CHEMICAL_CONVERSION, ((demethylated, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)),
                (rt_ready_trna,), source=GEO_SAMPLE)
    starter = graph.input('starter_duplex', 'blocked RNA / 32P-labeled DNA starter', MaterialKind.OLIGO,
                           state=starter_scene())
    tgirt = graph.input('tgirt', 'GsI-IIC MalE rigid fusion RT', MaterialKind.CATALYST)
    intermediate = graph.product('extended_starter', 'extended DNA with RNA starter still paired',
                                  MaterialKind.MOLECULAR, state=starter_scene(extended=True))
    graph.react('template_switch', 'INFERRED — DNA reconstruction extended by source-reported TGIRT switching',
                StepKind.TEMPLATE_SWITCHING,
                ((rt_ready_trna, InputRole.TEMPLATE), (starter, InputRole.STRUCTURAL),
                 (tgirt, InputRole.CATALYST)), (intermediate,))
    alkali = graph.input('alkali', 'NaOH; neutralization with HCl', MaterialKind.CONDITION)
    cdna_state = molecule('INFERRED — minimal starter-derived DNA', dna_parts())
    hydrolysate_state = Scene()
    hydrolysate_state.strand('cDNA', dna_parts(), label='Single-stranded cDNA')
    hydrolysate_state.strand('RNA products', (role('independent fragments from RNA hydrolysis'),))
    hydrolysate = graph.product('hydrolysis_reaction', 'Neutralized cDNA and RNA hydrolysis products',
                                MaterialKind.MOLECULAR, state=hydrolysate_state)
    graph.react('rna_hydrolysis', 'Hydrolyze RNA and neutralize the reaction', StepKind.CHEMICAL_CONVERSION,
                ((intermediate, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)), (hydrolysate,))
    page = graph.input('cdna_page', 'Denaturing 6% PAGE', MaterialKind.SELECTION)
    selected = graph.product('selected_cdna_band', 'cDNA in the selected gel interval',
                             MaterialKind.MOLECULAR, state=cdna_state)
    unselected = graph.product('outside_cdna_band', 'Gel fraction outside selected cDNA',
                               MaterialKind.WASTE)
    graph.react('select_cdna_band', 'Resolve and select cDNA on the denaturing gel', StepKind.SELECTION,
                ((hydrolysate, InputRole.TEMPLATE), (page, InputRole.SELECTION)),
                (selected, unselected), changes_molecule=False)
    graph.discard(unselected, 'Outside the selected cDNA gel interval. Molecular composition remains open.')
    recovery = graph.input('cdna_band_recovery',
                           'D-tube electroelution followed by sodium acetate and ethanol precipitation',
                           MaterialKind.SELECTION)
    cdna = graph.product('ss_cdna', 'Purified single-stranded DNA',
                         MaterialKind.MOLECULAR, state=cdna_state)
    rejected = graph.product('cdna_recovery_reject', 'Material outside the recovered cDNA fraction',
                             MaterialKind.WASTE)
    graph.react('recover_cdna_band', 'Electroelute and precipitate the selected cDNA', StepKind.CLEANUP,
                ((selected, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
                (cdna, rejected), changes_molecule=False)
    graph.discard(rejected, 'Excluded by the recovery workup.')
    circligase = graph.input('circligase', 'CircLigase II (Epicentre)', MaterialKind.CATALYST)
    circle_reference = circle_copy_reference()
    circle = graph.product('circular_cdna', 'circular single-stranded cDNA', MaterialKind.MOLECULAR,
                            state=closed_circle('INFERRED — minimal cDNA circle', dna_parts()),
                            chemical_state=circle_reference)
    graph.react('circularize', 'INFERRED — minimal assembly; CircLigase II circularization (60°C, 5 h)',
                StepKind.CIRCULARIZATION,
                ((cdna, InputRole.TEMPLATE), (circligase, InputRole.CATALYST)), (circle,),
                geometry=CircularizationGeometry.known('single-strand intramolecular ligation',
                    statement='The 2015 Methods circularize purified single-stranded cDNA with CircLigase II.'))
    solvent = graph.input('circle_extraction_solvent', 'Phenol/chloroform/isoamyl alcohol',
                         MaterialKind.CONDITION)
    extracted = graph.product('extracted_circle', 'Aqueous cDNA fraction after extraction',
                              MaterialKind.MOLECULAR, state=circle.state,
                              chemical_state=circle.chemical_state)
    organic = graph.product('circle_extraction_waste', 'Material outside the retained aqueous fraction',
                            MaterialKind.WASTE)
    graph.react('extract_circle', 'Extract the circularization reaction',
                StepKind.EXTRACTION, ((circle, InputRole.TEMPLATE), (solvent, InputRole.CONDITION)),
                (extracted, organic))
    graph.discard(organic, 'Excluded by the extraction workup.')
    ethanol = graph.input('circle_ethanol', 'Ethanol precipitation workup', MaterialKind.SELECTION)
    recovered = graph.product('purified_circle', 'Recovered circular cDNA for PCR',
                              MaterialKind.MOLECULAR, state=extracted.state,
                              chemical_state=extracted.chemical_state)
    supernatant = graph.product('circle_precipitation_waste', 'Nonretained precipitation fraction',
                                MaterialKind.WASTE)
    graph.react('precipitate_circle', 'Recover cDNA by ethanol precipitation',
                StepKind.CLEANUP, ((extracted, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (recovered, supernatant))
    graph.discard(supernatant, 'Outside the recovered cDNA fraction.')
    forward_body = Construct([DM_FORWARD], name='Published multiplex PCR primer')
    forward = graph.input('pcr_forward', 'source multiplex PCR primer stock', MaterialKind.OLIGO,
                          state=forward_body)
    reverse_body = Construct((
        *REVERSE_PARTS[:-1],
        Segment('reverse primer 5′ adapter portion', REVERSE_PARTS[-1].top[:-len(REVERSE_ANNEAL)]),
        Segment('reverse primer 3′ contact', REVERSE_ANNEAL, 'r2'),
    ), name='Published indexed PCR primer; barcode unassigned')
    reverse = graph.input('pcr_reverse', 'source indexed PCR primer', MaterialKind.OLIGO,
                          state=reverse_body)
    polymerase = graph.input('pcr_polymerase', 'Phusion-HF (Thermo Scientific)', MaterialKind.CATALYST)
    first_copy = PrimerExtension(
        circle_reference, forward_body, len(FORWARD_ANNEAL),
        'INFERRED — the linear view is the copying path within one representative '
        'traverse of the still-closed minimal circle.')
    copy_reference = first_copy.product('INFERRED — first circle-derived DNA copy')
    first_copy_scene = Scene()
    first_copy_scene.strand('First DNA copy', list(copy_reference), label=copy_reference.name)
    first_product = graph.product('first_circle_copy', 'INFERRED — first PCR copy from the circle',
                                  MaterialKind.MOLECULAR, state=first_copy_scene,
                                  chemical_state=copy_reference, inferred=True)
    pcr_reagents = ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                    (polymerase, InputRole.CATALYST))
    carried = tuple(
        (graph.product(reagent.id + '_after_first_copy', reagent.label + ' retained in the PCR',
                       reagent.kind, state=reagent.state), role)
        for reagent, role in pcr_reagents)
    graph.react('first_copy', 'INFERRED — Copy across the circular junction within the source PCR',
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), *pcr_reagents),
                (first_product, *(reagent for reagent, _ in carried)), geometry=first_copy)
    reverse_copy = PrimerExtension(
        first_product.chemical_state, reverse.state, len(REVERSE_ANNEAL),
        'The published indexed reverse primer pairs locally to the opposite site created '
        'by the modeled first copy. The ordered index remains unspecified.')
    indexed_strand = reverse_copy.product('First representative indexed strand')
    paired = Scene()
    paired.strand('first forward copy', list(copy_reference))
    contact = copy_reference.segments[-1]
    paired.anneal(
        'indexed reverse copy', list(indexed_strand), to='first forward copy',
        pair=('reverse primer 3′ contact', contact.name),
        unpaired=('P7', INDEX.name, 'reverse primer 5′ adapter portion',
                  *(part.name for part in indexed_strand
                    if part.placeholder and part.feature is None)))
    indexed = graph.product('first_index_copy', 'INFERRED — first copy carrying the sample index',
                            MaterialKind.MOLECULAR, state=paired,
                            chemical_state=indexed_strand, inferred=True)
    continued = tuple(
        (graph.product(reagent.id + '_after_index_copy', reagent.label,
                       reagent.kind, state=reagent.state), role)
        for reagent, role in carried)
    graph.react('first_index_extension', 'INFERRED — copy from the indexed primer in the same PCR',
                StepKind.EXTENSION, ((first_product, InputRole.TEMPLATE), *carried),
                (indexed, *(reagent for reagent, _ in continued)), geometry=reverse_copy)
    retained_forward = continued[0][0]
    retained_reverse = continued[1][0]
    completed_copy = PrimerExtension(
        indexed_strand, retained_forward.state, len(forward_body),
        'The multiplex primer copies the modeled indexed daughter back to its P7 end.')
    complete_library = completed_copy.product('Inferred reciprocal DM-tRNA PCR product')
    library = graph.product('library', 'indexed DM-tRNA library', MaterialKind.LIBRARY,
                            state=complete_library, inferred=True)
    graph.react('pcr', 'Complete amplification within the source 12-cycle Phusion HF program',
                StepKind.PCR,
                ((indexed, InputRole.TEMPLATE), (recovered, InputRole.TEMPLATE),
                 *continued), (library,),
                geometry=StrandPCRGeometry(
                    indexed.state,
                    (PCRStrandContact('indexed reverse copy', retained_forward.id, retained_forward.state,
                                      len(forward_body)),
                     PCRStrandContact('first forward copy', retained_reverse.id, retained_reverse.state,
                                      len(REVERSE_ANNEAL))),
                    'The contacts are checked on the two copied strands. Original circles '
                    'remain a separate template input. The retained library shows one reciprocal PCR product.',
                    template_id=indexed.id))
    graph.sequence(library, SequencingPlan(
        library=complete_library, primers=(READ1_FOOTPRINT,), acquired_roles=('Read 1',),
        limitation='The matched HiSeq 1000 archive describes one forward application read. '
                   'The full loaded primer, cycle mask and separate index acquisition remain open.'))
    graph.declare_reviewed_scope(tuple(graph.steps) + tuple(graph.materials), graph.authority)
    return graph.require_publishable()
