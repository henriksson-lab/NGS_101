"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, revcomp
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, SourceClaim, SourceDiscrepancy, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SourceCoverage, SequencingPlan, Terminal, Disposition
from protocol_views import deposited_read_layouts, render_annotations
from page import info
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
import seqprimers as sp
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from circular import CircularizationGeometry
from protocol_model import Drawing, closed_circle

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def oligo(g, key, name, bases, **mods):
    parts = []
    for i, block in enumerate(bases.split('[BtndT]')):
        if i: parts.append(Segment('Internal biotin-dT', 'T', note='Source [BtndT]; physical modification not inherited by copies'))
        if block: parts.append(Segment(key + str(i), block, placeholder=bool(set(block)-set('ACGTU')), note='IUPAC synthesis pattern retained; full landing unassembled'))
    sc = Scene(); sc.strand(key, parts, **mods)
    return g.input(key, name, K.OLIGO, state=sc, chemical_state=Construct(parts))

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None, pcr_limit=None, geometry=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.DEPHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = geometry or PCRGeometry.unavailable(x.state, reason=pcr_limit)
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, recovered_state=None, source=None):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR,
                     state=x.state if recovered_state is None else recovered_state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste), source=source)
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def assess_rna_integrity(g, rna):
    source = 'Published TIF-seq Supplementary Information, cap-ligation workflow'
    kept = g.product('rna_integrity_kept', 'RNA retained for separate A and B preparations',
                     K.MOLECULAR, state=rna.state)
    assay = g.product('rna_integrity_aliquot', 'RNA allocated for the Bioanalyzer', K.QC)
    g.react('rna_integrity', 'Allocate RNA for a separate integrity assessment', S.SPLIT,
            ((rna, R.TEMPLATE),), (kept, assay), changes_molecule=False, source=source)
    instrument = g.input('rna_integrity_instrument', 'Agilent RNA Bioanalyzer', K.CONDITION,
                         source=source)
    result = g.product('rna_integrity_result', 'RNA integrity assessment', K.QC)
    g.react('rna_integrity_measure', 'Assess RNA integrity after cap-oligo ligation',
            S.GENERIC, ((assay, R.TEMPLATE), (instrument, R.CONDITION)), (result,),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical result from the separate aliquot.'))
    g.declare_reviewed_scope(('rna_integrity', 'rna_integrity_instrument',
                              'rna_integrity_measure'), source)
    return kept

def finish(g, x, label, limitation):
    run_source = 'Associated PMC3705217 TIF-Seq method, lines 286–290; published SI Table 1'
    sequencer = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION, source=run_source)
    lib = g.product('library', label, K.LIBRARY, state=x.state, source=run_source)
    g.react('library_identity', 'Submit the recovered library for paired-end HiSeq acquisition',
            S.GENERIC, ((x, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'library_identity', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        library=Construct(lib.state.strands['top'].segs, name='TIF-seq mp1 reference library'),
        primers=PE_READ_REFERENCE,
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 105, 'Read 2': 105},
        deposited_reads=tuple(
            DepositedReadLayout(run, (('Read 1', 105), ('Read 2', 105)),
                                f'https://www.ncbi.nlm.nih.gov/sra/{experiment}')
            for experiment, run in YPD_RUNS
        ),
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'},
        limitation=limitation + ' After barcode removal, the analysis retained reads with '
                   'both internal chimera-control tags and a poly(A) tail. The analysis '
                   'kept like-tag A–A and B–B classes, discarded unlike-tag pairs and required '
                   'both trimmed transcript ends to map to the same chromosome. '
                   'The A/B controls lie next to the former circle junction inside the insert, '
                   'so their read cycles vary with the sonication break positions. '
                   'The six-base mp barcode is read inline at the start of both mates; '
                   'no separate index read is reported.'))
    kit_source = ('Associated PMC3705217 Methods lines 282–290; published SI pp. 27–28 and Table 2; '
                  '2014 author protocol PMC4111111 steps 75–110 and Table 1; ' + PE_REFERENCE_SOURCE)
    g.add_source_item(SourceItem(
        'standard_library_kit',
        'Standard Illumina DNA-Seq library steps with NEBNext master mixes, published mp forked '
        'adapters and Phusion enrichment', kit_source))
    g.cover_source_item(SourceCoverage(
        'standard_library_kit', 'modelled', 'final_pcr',
        'Standard vendor chemistry (user rule 2026-12-20): NEBNext end repair and dA tailing, '
        'printed Table 2 mp forked adapters and inferred Illumina PE PCR primers 1.0/2.0.'))
    g.add_source_item(SourceItem(
        'read_geometry',
        'Paired 105-base reads, inline mp sample barcode and variable-position A/B controls',
        kit_source + '; SRA SRX157933/SRX157939 run statistics'))
    g.cover_source_item(SourceCoverage(
        'read_geometry', 'modelled', 'library',
        'Inferred legacy PE Read 1/Read 2 primers on the mp fork arms; barcode demultiplexed and '
        'removed from both reads (2014 protocol step 110); A/B controls identified computationally.'))
    return g

SOURCE = ('Pelechano et al. Nature 497 (2013), published Methods in UCSF-hosted PDF p. 6; '
          'published SI MOESM98 overview and Table 2; associated manuscript checked for the selected route.')
YPD_RUNS = (('SRX157933', 'SRR518891'), ('SRX157939', 'SRR518897'),
            ('SRX157939', 'SRR518898'))
PE_REFERENCE_SOURCE = 'Illumina Genomic Paired End DNA oligo listing, doc. 1000000002694 v22'
PE_READ_REFERENCE = (
    sp.custom('Read 1', 'Legacy PE Read 1', TRUSEQ_READ1, PE_REFERENCE_SOURCE,
              min_anneal=len(TRUSEQ_READ1)),
    sp.custom('Read 2', 'Legacy PE Read 2', PE_READ2_PRIMER, PE_REFERENCE_SOURCE,
              min_anneal=len(PE_READ2_PRIMER)),
)
CAP_DNA = 'CACTCT'
CAP_RNA = 'GAGCAAUACC'
RT_A = 'TATAGCGGCCGCCTGGAGTTTTTTTTTTTTTTTTVN'
RT_B = 'TATAGCGGCCGCCTCCACTTTTTTTTTTTTTTTTVN'
BIO_A = 'TATAGCGGCCGCTA[BtndT]CACTCTGAGCAATACC'
BIO_B = 'TATAGCGGCCGCTA[BtndT]ATCACTCTGAGCAATACC'
AMP_A = 'CATGTATAGCGGCCGCCTGGAG'
AMP_B = 'ACATGTATAGCGGCCGCCTCCAC'

@dataclass(frozen=True)
class CappingOligo:
    dna: str = CAP_DNA
    rna: str = CAP_RNA
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or not self.rna or set(self.rna)-set('ACGU'):
            raise ValueError('Ordered explicit DNA and RNA blocks required')
    def scene(self):
        sc = Scene(); sc.strand('capping', [Segment('DNA block', self.dna), Segment('RNA block', self.rna)]); return sc
    def dna_copy(self):
        return revcomp((self.dna + self.rna).replace('U', 'T'))
    def flatten(self):
        raise ValueError('Mixed substrate cannot be represented as ordinary DNA')

PAGE_FILE = "tif-seq.html"


def cap_ligation(graph, template, adapter):
    donor = adapter.state
    donor.ligation_end("capping", "RNA block", kind="single-strand", polarity="3-prime",
                       owner="adapter", text="RNA 3′ OH")
    target = template.state
    transcript, = target.strands["target"].segs
    sealed = Scene()
    sealed.strand("target", [*donor.strands["capping"].segs, transcript],
                  label="Representative mixed-oligo-tagged transcript")
    sealed.junction("target", "RNA block", transcript.name, "Capping ligation")
    reagent_source = "TIF-seq associated manuscript PMC3705217, 5′ cap-oligo ligation"
    ligase = graph.input("cap_ligation_reagent", "T4 RNA ligase 1", K.CATALYST,
                         source=reagent_source)
    dmso = graph.input("cap_ligation_dmso", "DMSO for cap-oligo ligation", K.CONDITION,
                       source=reagent_source)
    inhibitor = graph.input("cap_ligation_inhibitor", "RNase inhibitor for cap-oligo ligation",
                            K.CONDITION, source=reagent_source)
    out = graph.product("cap_ligation_product", "Tagged RNA and possible reaction companions",
                        K.MOLECULAR, state=sealed)
    graph.react("cap_ligation", "Ligate the mixed DNA/RNA oligo to formerly capped RNA",
                S.LIGATION, ((template, R.TEMPLATE), (adapter, R.STRUCTURAL),
                (ligase, R.CATALYST), (dmso, R.CONDITION), (inhibitor, R.CONDITION)), (out,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", donor, target,
                    statement="The source oligo's RNA 3′ OH joins the decapped transcript's 5′ P."))
    graph.declare_reviewed_scope((ligase.id, dmso.id, inhibitor.id), reagent_source)
    return out


def render_page():
    from chemdraw import protocol_graph_panels
    from page import head
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    title = "TIF-seq — paired transcript ends"
    graph = protocol_graph()
    plan = graph.sequencing['library']
    readout = SequencingReadout(
        'library',
        caption='INFERRED — tube A mp1 reference library with legacy PE read primers',
        note='This represents the native yeast capped-RNA preparation with the published mp1 '
             'adapter example. The PE PCR and sequencing primers are inferred standard Illumina '
             'components. Both 105-base mates begin with the six-base mp barcode and the adapter '
             'T, then read inward toward the former circle junction. The A/B controls and the '
             'transcript ends are reached only when a sonication break lies close enough to '
             'the junction, so their read cycles vary between molecules.',
        reads=tuple(SourceRead(role, plan.read_lengths[role],
                               'mp sample barcode, then one transcript end and, when reached, '
                               'the adjacent A/B control and the former junction',
                               plan.read_uses[role]) for role in plan.acquired_roles),
    )
    return assemble_page(graph, (
        head(title), '<main class="wrap" data-protocol-complete="true">', f"<h1>{title}</h1>",
        '<p>TIF-seq joins the cap-side and poly(A)-side ends of each full-length cDNA in a '
        'circle, captures the biotinylated junction and sequences it from both sides. Separately '
        'barcoded A and B preparations report chimeric circularization.</p>',
        '<p><a href="https://doi.org/10.1038/nature12121">Pelechano, Wei and Steinmetz (2013)</a> · '
        '<a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        "<h2>From the barcoded cDNA pool to a sequenced transcript junction</h2>",
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(('library', 'pooled'),)),
        readout,
        "<details><summary>Reported read processing and YPD archive</summary>",
        info(plan.limitation), deposited_read_layouts(plan),
        "</details>",
        AnnotationSlot.AFTER_WORKFLOW,
        "</main>",
    ))

NOTI_SITE = 'GCGGCCGC'
NOTI_JUNCTION = ('RT-side NotI retained bases', 'Former cap-side NotI overhang')


def matched_amplicon(key, *, cut=False):
    """One selected biotinylated amplicon with the two Table 2 NotI sites."""
    bio = BIO_A if key == 'a' else BIO_B
    amp = AMP_A if key == 'a' else AMP_B
    cap_side, bio_suffix = bio.split('[BtndT]')
    cap_prefix, cap_inner = cap_side.split(NOTI_SITE)
    rt_inner, rt_suffix = revcomp(amp).split(NOTI_SITE)
    cap_tag = feature('tif_chimera_cap', 'inline_barcode', 'fixed',
                      group='tif_chimera', part='cap',
                      note='Tube-specific diagnostic bases in 5BioNotI, Table 2')
    rt_tag = feature('tif_chimera_rt', 'inline_barcode', 'fixed',
                     group='tif_chimera', part='rt',
                     note='Tube-specific interval after NotI in 3AmpNotI, Table 2')
    internal = [
        Segment('Cap-side NotI retained bases', NOTI_SITE[-2:] + cap_inner, inferred=True),
        Segment('Internal biotin-dT', 'T', inferred=True, note='Inherited from the incorporated 5BioNotI primer'),
        Segment('Cap-side chimera-control diagnostic bases', bio_suffix[:2], inferred=True, feature=cap_tag),
        Segment('Capping primer-derived shared sequence', bio_suffix[2:], inferred=True),
        Segment('Transcript-derived and RT anchor intervals', 'XXXX...XXXX', placeholder=True),
        Segment('RT-side chimera-control interval', rt_inner, inferred=True, feature=rt_tag),
        Segment('RT-side NotI retained bases', NOTI_SITE[:2], inferred=True),
    ]
    label = f'INFERRED — Tube {key.upper()} selected amplicon'
    if not cut:
        return Scene.duplex([
            Segment('Cap-side outside cut position',cap_prefix + NOTI_SITE[:6],inferred=True),
            *internal,
            Segment('RT-side outside cut position',NOTI_SITE[2:] + rt_suffix,inferred=True),
        ],label=label)
    overhang = NOTI_SITE[2:6]
    sc = Scene()
    sc.strand('top',[Segment('Cap-side NotI 5′ overhang',overhang,inferred=True),*internal],
              label=label + ' after NotI',mod5='P',mod3='OH')
    bottom = complement_segments(internal)
    sc.anneal('bottom',[Segment('RT-side NotI 5′ overhang',revcomp(overhang),inferred=True),*bottom],
              to='top',pair=(bottom[-1].name,internal[0].name),mod5='P',mod3='OH')
    sc.overhang('top','Cap-side NotI 5′ overhang',polarity='5-prime')
    sc.overhang('bottom','RT-side NotI 5′ overhang',polarity='5-prime')
    return sc


def branch(g, key, x):
    rt_bases = RT_A if key == 'a' else RT_B
    rt = oligo(g, 'rt_' + key, 'Published Table2 3cDNANotI_' + key + '; tube-specific inline-control feature spans unassembled', rt_bases)
    cdna = Scene()
    cdna.strand('First-strand cDNA', [
        Segment('Fixed part of the RT primer', rt_bases[:-2]),
        Segment('RT primer anchor', rt_bases[-2:], placeholder=True),
        Segment('Copied transcript and unassigned cap-side extent', '[cDNA]', placeholder=True),
    ])
    rt_mixture = deepcopy(cdna)
    rt_mixture.strand('original RNA', [Segment('Source RNA', '[original RNA]', placeholder=True)],
                      label='Original RNA templates; hybrid extent unassigned')
    x = op(g, 'rt_' + key + '_copy', x, 'Reverse transcribe from the tube-specific oligo-dT primer', S.REVERSE_TRANSCRIPTION, reagent='SuperScriptIII/dNTPs/DTT/RNase inhibitor', structural=(rt,), product='First-strand DNA plus original RNA/capping DNA/RNA oligo and unextended primers', state=rt_mixture)
    digestion = deepcopy(cdna)
    digestion.strand('RNA products', [Segment('RNA digestion products', '[RNA remnants]', placeholder=True)],
                     label='RNA digestion products and possible residual RNA')
    x = op(g, 'rnase_' + key, x, 'Digest the RNA with RNase cocktail and RNase H', S.DIGESTION, reagent='Source RNase cocktail/RNaseH', product='cDNA plus RNA hydrolysates and DNA oligo/primer/reagent remnants', state=digestion)
    recovery_view = deepcopy(cdna)
    recovery_view.strand('RNA products', [Segment('Possible RNA carryover', '[possible RNA remnants]', placeholder=True)],
                         label='Possible carryover after bead recovery; amount unassigned')
    copied_cap = CappingOligo().dna_copy()
    reference_cdna = Construct([
        *recovery_view.strands['First-strand cDNA'].segs[:2],
        Segment('Copied native transcript', 'X' * 24, placeholder=True),
        Segment('Complete capping oligo copy', copied_cap, inferred=True),
    ], name='Representative full-length first-strand cDNA')
    recovery_view.strand('cap-complete first strand', reference_cdna.segments,
                         label='INFERRED — cDNA class if reverse transcription reaches the capping oligo')
    x = clean(g, 'cdna_' + key, x, 'Source AMPure XP recovery', recovered_state=recovery_view)
    bi = oligo(g, 'bio_' + key, 'Published Table2 internally biotinylated 5BioNotI_' + key, BIO_A if key == 'a' else BIO_B)
    amp = oligo(g, 'amp_' + key, 'Published Table2 3AmpNotI_' + key, AMP_A if key == 'a' else AMP_B)
    first_contact = StrandPCRGeometry(
        x.state,
        (PCRStrandContact('cap-complete first strand', bi.id, bi.chemical_state, len(copied_cap)),),
        '5BioNotI pairs to the capping sequence in the full-length cDNA class. '
        'Truncated molecules may lack this site. Whole-product occupancy remains unresolved.',
    )
    first, = first_contact.bindings()
    second = PrimerExtension(
        first.product('Representative 5BioNotI extension'),
        Construct(list(amp.state.strands[amp.id].segs)), 18,
        'The 3′ end of 3AmpNotI pairs to the copied fixed portion of the matching RT primer.')
    x = op(g, 'pcr_' + key, x, 'Amplify full-length cDNA with the tube-specific biotinylated primer pair', S.PCR, reagent='Phusion HF mixture; paired tube-specific barcode primers', structural=(bi, amp), product='Barcoded biotinylated dsDNA PCR products plus original templates/primers/reagents',state=matched_amplicon(key),
           geometry=first_contact)
    g.annotate(DetailView('pcr_' + key, f'INFERRED — Tube {key.upper()} 3AmpNotI on subsequent copy',
                          second.statement + ' Occupancy in the actual pool remains unresolved.',
                          state=second.rows()))
    return clean(g, 'pcr_clean_' + key, x,
                 'Recover the corresponding tube-specific cDNA amplicon with AMPure XP',
                 source='Associated TIF-seq manuscript PMC3705217, JATS lines 258–267')

def protocol_graph():
    g = ProtocolGraph('TIF-seq — selected original2013 path, AM main qualified', authority=SOURCE, representation='published_instance')
    x = g.input('total_rna', 'Source DNA-free total yeast RNA plus capped/polyadenylated spike-ins', K.MOLECULAR, primary=True)
    cap_source = 'Published Supplementary Information MOESM98, cap selection workflow'
    sap_state = Scene()
    sap_state.strand('capped RNA', [Segment('Capped transcript', '[RNA body]', placeholder=True)],
                     mod5='cap', label='Representative capped RNA class')
    sap_state.strand('noncapped RNA',
                     [Segment('Noncapped RNA', '[RNA fragment]', placeholder=True)],
                     mod5='OH', label='Representative SAP-dephosphorylated class')
    x = op(g, 'sap', x, 'Dephosphorylate the 5′ ends of noncapped RNA with SAP', S.DEPHOSPHORYLATION,
           reagent='Shrimp alkaline phosphatase/RNase inhibitor',
           product='RNA classes with exposed noncapped ends dephosphorylated; capped RNA retained',
           state=sap_state)
    x = clean(g, 'sap_clean', x, 'Double phenol extraction/ethanol precipitation', source=cap_source)
    decapped = Scene()
    transcript = x.state.strands["capped RNA"].segs[0]
    decapped.strand("target", [transcript], label="Selected decapped RNA class", mod5="phosphate")
    decapped.ligation_end("target", transcript.name, kind="single-strand", polarity="5-prime",
                          owner="substrate", text="TAP-exposed RNA 5′ P")
    residual = x.state.strands['noncapped RNA']
    decapped.strand('noncapped RNA', residual.segs, mod5=residual.mod5,
                    label='SAP-dephosphorylated class carried into TAP')
    x = op(g, 'tap', x, 'Remove caps with TAP to expose 5′ phosphates', S.END_REPAIR, reagent='Tobacco acid pyrophosphatase',
           product='Formerly capped RNA5prime phosphate classes plus original RNA/cleavage/reagent remnants',
           state=decapped)
    x = clean(g, 'tap_clean', x, 'Phenol:chloroform extraction/ethanol precipitation')
    cap_oligo = CappingOligo()
    cap = g.input('cap_oligo', 'Published Table2 dCdAdCdTdCdTrGrArGrCrArArUrArCrC', K.ADAPTER, state=cap_oligo.scene(), chemical_state=cap_oligo)
    x = cap_ligation(g, x, cap)
    x = clean(g, 'rna_column', x, 'RNeasy column purification')
    x = assess_rna_integrity(g, x)
    a = g.product('aliquot_a', 'Separate RNA aliquot for A barcode branch',
                  K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    b = g.product('aliquot_b', 'Separate RNA aliquot for B barcode branch',
                  K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    g.react('split_barcodes', 'Physical RNA split before separate RT and PCR', S.SPLIT, ((x,R.TEMPLATE),),(a,b))
    a,b = branch(g,'a',a),branch(g,'b',b)
    a=op(g,'noti_a',a,'Cut the A preparation with NotI before pooling',S.DIGESTION,reagent='NotI',product='NotI-cut A preparation with released end pieces and any uncut DNA',state=matched_amplicon('a',cut=True))
    b=op(g,'noti_b',b,'Cut the B preparation with NotI before pooling',S.DIGESTION,reagent='NotI',product='NotI-cut B preparation with released end pieces and any uncut DNA',state=matched_amplicon('b',cut=True))
    g.annotate(SourceDiscrepancy(
        'noti_a', 'NotI recognition sequence in the published supplement', (
            SourceClaim('Supplementary Information p. 27', 'The prose prints GCCGGCCGC.'),
            SourceClaim('Supplementary Table 2 and NEB NotI catalogue', 'The ordered oligos contain GCGGCCGC, with cut site GC/GGCCGC.'),
        ), 'The model uses the NotI site in the printed oligo orders.',
        'Both ordered ends contain GCGGCCGC, which agrees with the manufacturer cut site.',
        'The record does not reconcile the added C in the supplemental prose. The selected cut geometry leaves cleavage completion and circular product classes open.',
    ))
    g.annotate(DetailView('noti_b', 'INFERRED — Tube B selected NotI-cut amplicon',
                          'The independently prepared B product carries the opposing GGCC 5′ ends.',
                          state=b.state))
    noti_workup_source = 'PMC3705217 associated manuscript, Library preparation, NotI digestion and cleanup'
    recovered = []
    for key, digest in (('a', a), ('b', b)):
        heating = g.input('noti_heat_' + key, 'Associated manuscript NotI heat-inactivation condition',
                          K.CONDITION, source=noti_workup_source)
        cooled = g.product('noti_stopped_' + key, 'NotI digest after heat inactivation',
                           K.MOLECULAR, state=digest.state, inferred=True)
        g.react('stop_noti_' + key, 'INFERRED — heat-inactivate NotI in each tube', S.QUENCHING,
                ((digest, R.TEMPLATE), (heating, R.CONDITION)), (cooled,), changes_molecule=False,
                source=noti_workup_source)
        cleanup_id = 'noti_clean_' + key
        eluate = clean(g, cleanup_id, cooled, 'INFERRED — recover the digest on AMPure XP')
        result = g.product('noti_yield_' + key, 'Reported DNA yield measurement for this digest',
                           K.CONDITION, inferred=True)
        sampled = g.product('noti_yield_sample_' + key, 'Separate analytical aliquot of the digest',
                            K.MOLECULAR, state=eluate.state, inferred=True)
        measured = g.product('noti_quantified_' + key, 'Source DNA stock after yield assessment',
                             K.MOLECULAR, state=eluate.state, inferred=True)
        assay = g.input('noti_yield_condition_' + key, 'DNA quantification method left open', K.CONDITION)
        allocation = 'sample_noti_yield_' + key
        assessment = 'assess_noti_yield_' + key
        g.react(allocation, 'INFERRED — reserve a sample for yield assessment', S.SPLIT,
                ((eluate, R.TEMPLATE),), (measured, sampled), changes_molecule=False,
                source=noti_workup_source)
        assayed = g.product('noti_yield_assayed_' + key, 'Measured analytical material', K.QC)
        g.react(assessment, 'INFERRED — assess DNA yield in the recovered digest', S.GENERIC,
                ((sampled, R.ANALYTE), (assay, R.CONDITION)), (assayed, result),
                changes_molecule=False, source=noti_workup_source)
        g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'The analytical aliquot stays outside the pool.'))
        recovered.append((measured, result))
        g.declare_reviewed_scope((heating.id, 'stop_noti_' + key, cleanup_id + '_condition',
                                  cleanup_id, assay.id, allocation, assessment), noti_workup_source)
    (a, yield_a), (b, yield_b) = recovered
    pooled = g.product('pooled', 'Pooled separately barcoded A-A and B-B cDNA preparations',
                       K.MOLECULAR, state=Drawing((*a.state.rows(), Row(), *b.state.rows())))
    g.react('pool', 'Pool the separately digested sticky-ended preparations', S.POOL,
            ((a, R.TEMPLATE), (b, R.TEMPLATE)), (pooled,))
    g.declare_reviewed_scope(
        ('pool',), 'Published TIF-seq Supplementary Information MOESM98 protocol overview. '
        'This route pools the separately NotI-treated cDNA preparations. '
        'The associated manuscript describes a different pooling order.')
    selected_digest = g.product('circularization_input', 'Reported 300–600 ng of digested cDNA',
                                K.MOLECULAR, state=pooled.state, inferred=True)
    unused_digest = g.product('unused_digest', 'Any unallocated pooled digest',
                              K.MOLECULAR, state=pooled.state, inferred=True)
    g.react('allocate_circularization', 'INFERRED — allocate digested cDNA for circularization', S.SPLIT,
            ((pooled, R.TEMPLATE), (yield_a, R.CONDITION), (yield_b, R.CONDITION)),
            (selected_digest, unused_digest), changes_molecule=False, source=noti_workup_source)
    g.mark_terminal(Terminal(unused_digest.id, Disposition.UNRESOLVED,
                             'Remaining amount and handling are unassigned.'))
    g.declare_reviewed_scope(('allocate_circularization',), noti_workup_source)
    ligase = g.input('circle_reagent', 'Source T4 DNA ligase for dilute ligation', K.CATALYST)
    closed = []
    junction_fragments = {}
    for key, material in (('A', a), ('B', b)):
        strand = material.state.strands['top']
        closed.extend(closed_circle(
            f'INFERRED — tube {key} circular cDNA, one strand shown',
            strand.segs, closure_label='Seal across the compatible NotI cohesive ends',
        ).rows())
        opposite = material.state.strands['bottom']
        closed.extend(closed_circle(
            f'INFERRED — tube {key} circular cDNA, opposite strand',
            opposite.segs, closure_label='Opposite seal at the NotI contact',
        ).rows())
        head = replace(strand.segs[0], name=NOTI_JUNCTION[1])
        tail = strand.segs[-1]
        linear_window = Scene.duplex([
            Segment('Unassigned linear flank on RT side', 'XXXX', placeholder=True),
            strand.segs[-2], tail, head, *strand.segs[1:4],
            Segment('Unassigned linear flank on cap side', 'XXXX', placeholder=True),
        ], label=f'INFERRED — tube {key} linear fragment retaining the former circle junction')
        linear_window.junction('top', tail.name, head.name, 'Former circularization junction')
        linear_window.note('top', 'The local reference retains the biotin-bearing interval. '
                           'The two sonication break positions are unassigned.')
        junction_fragments[key] = linear_window
    circles = g.product('circle_product', 'Selected circular cDNA classes with linear and chimeric companions',
                        K.MOLECULAR, state=Drawing(tuple(closed)))
    g.react('circle', 'Circularize sticky-ended cDNA by dilute intramolecular ligation',
            S.CIRCULARIZATION, ((selected_digest, R.TEMPLATE), (ligase, R.CATALYST)), (circles,),
            geometry=CircularizationGeometry.known(
                'double-strand intramolecular ligation',
                statement='Published Supplementary Information specifies dilute intramolecular '
                          'ligation after NotI cutting and pooling. The circle views are selected '
                          'same-tube classes. Intermolecular products are also possible.'))
    g.annotate(SourceDiscrepancy(
        'circle', 'Circularization described as intermolecular in the published figure legend', (
            SourceClaim('Supplementary Figure 1 legend, step 4 (SI p. 1)',
                        'Samples are pooled and circularized by intermolecular ligation.'),
            SourceClaim('Supplementary Fig. 1 panel 4, SI pp. 27–28 and Methods',
                        'Dilute intramolecular ligation; A–B and B–A intermolecular products are the measured chimera contaminants.'),
        ), 'The model circularizes each molecule intramolecularly and treats intermolecular joins as contaminants.',
        'The panel label, the detailed overview, the chimera-control logic and the Methods all describe intramolecular circles.',
        'The legend wording is not explained. The same SI paragraph also says sticky ends improve "intermolecular" ligation efficiency.',
    ))
    exo_i = g.input('exonuclease_i', 'Exonuclease I from the linear-DNA digestion', K.CATALYST)
    exo_iii = g.input('exonuclease_iii', 'Exonuclease III from the same digestion', K.CATALYST)
    x = g.product('exonuclease_product', 'Circle-enriched reaction including digestion products',
                  K.MOLECULAR, state=circles.state)
    g.react('exonuclease', 'Digest linear DNA with Exonucleases I and III', S.DIGESTION,
            ((circles, R.TEMPLATE), (exo_i, R.CATALYST), (exo_iii, R.CATALYST)), (x,))
    circle_workup_source = ('Published Nature Methods p. 6, TIF-Seq method; '
                            'PMC3705217 lines 269–280 corroborate circularization, '
                            'exonuclease treatment, quench and workup.')
    edta = g.input('exonuclease_edta', 'EDTA for exonuclease inactivation', K.CONDITION)
    quenched = g.product('edta_exonuclease_digest', 'EDTA-treated circular DNA and digestion products',
                         K.MOLECULAR, state=x.state)
    g.react('stop_exonuclease', 'Add EDTA to the exonuclease-treated mixture', S.QUENCHING,
            ((x, R.TEMPLATE), (edta, R.CONDITION)), (quenched,), changes_molecule=False)
    temperature = g.input('exonuclease_heat', '70 °C for 30 min', K.CONDITION)
    stopped = g.product('stopped_exonuclease_digest',
                        'Heat-treated circular DNA and digestion products',
                        K.MOLECULAR, state=quenched.state)
    g.react('heat_exonuclease_digest', 'Heat the EDTA-treated mixture before organic extraction',
            S.THERMAL_TREATMENT, ((quenched, R.TEMPLATE), (temperature, R.CONDITION)),
            (stopped,), changes_molecule=False)
    extracted = clean(g, 'circle_organic_extract', stopped,
                      'Recover circular DNA by phenol–chloroform extraction')
    pellet = clean(g, 'circle_clean', extracted, 'Precipitate recovered circular DNA with ethanol')
    elution_buffer = g.input('circle_elution_buffer', '130 µL EB for resuspending circular DNA',
                             K.CONDITION)
    suspension = g.product('circle_suspension', 'Resuspended circular cDNA before sonication',
                             K.MOLECULAR, state=pellet.state)
    g.react('resuspend_circles', 'Resuspend the purified circular DNA in EB',
            S.GENERIC, ((pellet, R.TEMPLATE), (elution_buffer, R.CONDITION)),
            (suspension,), changes_molecule=False)
    x = op(g, 'sonicate', suspension, 'Fragment resuspended circles by Covaris S220 sonication',
           S.FRAGMENTATION, reagent='Covaris S220, 4 min, 20% duty cycle, intensity 5, 200 cycles per burst',
           product='Junction-bearing biotin fragments and other physical DNA fragments',
           state=Drawing(tuple(
               row for state in (*junction_fragments.values(),
                                 scene('Other DNA', '[Other physical sonication products]'))
               for row in state.rows()
           )))
    g.declare_reviewed_scope(
        ('circle', 'sonicate'),
        'Published TIF-seq Fig. 1a (MOESM94) and Supplementary Information. '
        'Fig. 1a shows circularized cDNA and the recovered library interval spanning '
        'its former end-to-end junction. The sonication operation is specified by the supplement.')
    g.declare_reviewed_scope(
        (ligase.id, exo_i.id, exo_iii.id, 'exonuclease', edta.id, 'stop_exonuclease',
         temperature.id, 'heat_exonuclease_digest', 'circle_organic_extract_condition',
         'circle_organic_extract', 'circle_clean_condition', 'circle_clean',
         elution_buffer.id, 'resuspend_circles', 'sonicate_reagent'),
        circle_workup_source)
    ampure = g.input('fragment_cleanup_beads', 'AMPure XP for recovery of fragmented circular cDNA',
                     K.SELECTION, source=SOURCE)
    retained = g.product('fragment_cleanup_bound', 'Bead-retained DNA fragment mixture',
                         K.MOLECULAR, state=x.state)
    excluded = g.product('fragment_cleanup_unbound', 'Material outside the retained AMPure fraction', K.WASTE)
    g.react('fragment_bind', 'Recover fragmented DNA on AMPure XP beads', S.CLEANUP,
            ((x, R.TEMPLATE), (ampure, R.SELECTION)), (retained, excluded), source=SOURCE)
    g.discard(excluded, 'Separated by the AMPure recovery.')
    eluent = g.input('fragment_elution_buffer', '20 µL elution buffer (EB)', K.CONDITION, source=SOURCE)
    x = g.product('fragment_eluate', 'Recovered fragment mixture before streptavidin capture',
                  K.MOLECULAR, state=retained.state)
    used_ampure = g.product('fragment_cleanup_spent_beads', 'AMPure beads after elution', K.WASTE)
    g.react('fragment_elution', 'Elute the fragmented DNA before biotin capture', S.CLEANUP,
            ((retained, R.TEMPLATE), (eluent, R.CONDITION)), (x, used_ampure), source=SOURCE)
    g.discard(used_ampure, 'Only the recovered liquid proceeds to streptavidin capture.')
    g.declare_reviewed_scope(('fragment_cleanup_beads', 'fragment_bind',
                              'fragment_elution_buffer', 'fragment_elution'), SOURCE)
    beads = g.input('beads', '20 µL streptavidin Dynabeads M-280 stock', K.SELECTION)
    bound = g.product('bound', 'Bead-bound DNA fraction with unquantified carryover', K.MOLECULAR,
                      state=Drawing(tuple(row for state in junction_fragments.values()
                                          for row in state.rows())))
    unbound = g.product('unbound', 'Physical unbound capture fraction', K.WASTE)
    capture_condition = g.input('capture_condition', '30 min at room temperature', K.CONDITION)
    g.react('capture', 'Capture biotin-bearing fragments on M-280 beads', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (beads, R.SELECTION), (capture_condition, R.CONDITION)),
            (bound, unbound))
    g.discard(unbound, 'Unbound material removed during bead separation.')
    x = clean(g, 'wash', bound,
              'Wash the captured beads according to the cited manufacturer instructions '
              '(historical instructions pending review)')
    g.declare_reviewed_scope(
        (beads.id, capture_condition.id, 'capture', 'wash_condition', 'wash'),
        'Published Nature Methods p. 6, TIF-Seq method; PMC3705217 lines 279–283 '
        'corroborate biotin capture and delegation of the wash to the M-280 instructions. '
        'The historical wash formulation remains open.')
    insert = Construct(junction_fragments['A'].strands['top'].segs)
    repaired_reference = blunt_duplex_scene(insert, label='INFERRED — flush-end tube A junction fragment')
    x = op(g, 'nebnext_end_prep', x, 'INFERRED — prepare ends on captured DNA', S.END_REPAIR,
           reagent='Historical NEBNext end-preparation contribution; exact formulation unassigned',
           product='End-prepared DNA retained on the streptavidin beads',
           state=repaired_reference)
    tail_source = 'Pelechano et al. 2014, TIF-seq protocol, steps 75–87 and Table 1'
    tail_geometry = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphates=(None, None),
                                                      overhang_inferred=True),
                                    label='INFERRED — dA-tailed bead-associated duplex')
    enzyme = g.input('nebnext_da_enzyme', 'Reference Klenow fragment exo−', K.CATALYST,
                     inferred=True, source=tail_source)
    buffer = g.input('nebnext_da_buffer', 'Reference dA-tailing buffer', K.CONDITION,
                     inferred=True, source=tail_source)
    tailed = g.product('nebnext_tailed', 'Reference dA-tailed fragment retained on beads',
                       K.MOLECULAR, state=tail_geometry, inferred=True)
    g.react('nebnext_da', 'INFERRED — add opposing 3′ dA overhangs to the captured duplex',
            S.TAILING, ((x, R.TEMPLATE), (enzyme, R.CATALYST), (buffer, R.CONDITION)),
            (tailed,), source=tail_source)
    x = clean(g, 'nebnext_da_wash', tailed, 'INFERRED — wash and resuspend the dA-tailed bead stock')
    g.declare_reviewed_scope((enzyme.id, buffer.id, 'nebnext_da', 'nebnext_da_wash_condition',
                              'nebnext_da_wash'), tail_source)
    fork = Scene()
    mp1 = feature('tif_mp1_index', 'sample_index', 'fixed',
                  note='Published Table 2 mp1 multiplexing example, no run assignment.')
    fork.strand('mp1PE2', [
        Segment('mp1PE2 fork arm', TRUSEQ_READ1),
        Segment('mp1PE2 pairing region', 'AGCGCT', feature=mp1),
        Segment('3′ dT', 'T', note='The preceding linkage is marked * in Supplementary Table 2'),
    ])
    fork.anneal('mp1PE1', [
        Segment('mp1PE1 pairing region', 'AGCGCT', feature=mp1),
        Segment('mp1PE1 fork arm', 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'),
    ], to='mp1PE2', pair=('mp1PE1 pairing region', 'mp1PE2 pairing region'),
        unpaired=('mp1PE1 fork arm',), mod5='phosphate')
    fork.ligation_end('mp1PE2', '3′ dT', kind='cohesive', owner='adapter', polarity='3-prime')
    forked_adapter = g.input(
        'nebnext_adapter', 'Barcoded forked adapters, with the published mp1 example shown',
        K.ADAPTER, state=fork, source=tail_source)
    ligase = g.input('nebnext_reagent', 'Historical NEBNext ligation contribution', K.CATALYST)
    left_arm, left_pair, left_t = fork.strands['mp1PE2'].segs
    right_pair, right_arm = fork.strands['mp1PE1'].segs
    left_pair = replace(left_pair, inferred=True)
    right_pair = replace(right_pair, inferred=True)
    left_t = replace(left_t, inferred=True)
    insert_a = Segment('Insert right 3′ dA', 'A', inferred=True)
    core = [left_pair, left_t, *insert, insert_a, right_pair]
    product = Scene()
    product.strand('top', [left_arm, *core, right_arm],
                   label='INFERRED — selected TIF-seq reference ligation product')
    paired = complement_segments(core)
    product.anneal('bottom', [left_arm, *paired, right_arm], to='top',
                   pair=(paired[-1].name, core[0].name),
                   unpaired=(left_arm.name, right_arm.name))
    product.junction('top', left_t.name, insert.segments[0].name, 'Reference 3′ adapter T to DNA 5′ end')
    product.junction('top', *NOTI_JUNCTION,
                     'Former circularization junction')
    product.junction('top', insert_a.name, right_pair.name, 'Reference 3′ insert A to adapter 5′ end')
    adapted = g.product('nebnext_product', 'Reference bead-associated ligation product',
                        K.MOLECULAR, state=product, inferred=True)
    g.react('nebnext', 'INFERRED — ligate the reference forked adapters to captured DNA', S.LIGATION,
            ((x, R.TEMPLATE), (forked_adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (adapted,),
            geometry=AdapterLigationGeometry.known('cohesive', x.state, forked_adapter.state,
                contact_pairs=tuple((forked_adapter.state.overhangs[0], end)
                                    for end in x.state.overhangs),
                statement='The selected Table 2 adapter has a 3′ T complementary to the dA-tailed '
                          'DNA in the later workflow. The study native fragment and sealing remain open.'),
            source=tail_source)
    x = adapted
    x = clean(g, 'adapted_bead_cleanup', x,
              'Use magnetic separation of the captured DNA instead of AMPure cleanup')
    template = Construct([
        replace(part, inferred=True) for part in x.state.strands['top'].segs
    ])
    reference_forward = Construct([Segment('PE PCR Primer 1.0', TRUSEQ_P5_FULL, inferred=True)])
    reference_reverse = Construct([Segment('PE PCR Primer 2.0', PE_PCR_PRIMER_2, inferred=True)])
    first = PrimerExtension(template, reference_reverse, len(right_arm),
                            'Legacy PE primer 2.0 contacts the mp1PE1 reference arm.')
    second = PrimerExtension(first.product(), reference_forward, len(left_arm),
                             'Legacy PE primer 1.0 contacts the copied mp1PE2 arm.')
    amplicon = second.product()
    copied = [replace(part, name='Copy of biotin-dT position', note='')
              if part.name.rstrip("'").endswith('Internal biotin-dT') else part
              for part in amplicon]
    pcr_duplex = Scene.duplex(copied, label='INFERRED — library copy of the tube A junction')
    former_seal = [
        next(part.name for part in copied if part.name.rstrip("'").endswith(boundary))
        for boundary in NOTI_JUNCTION
    ]
    pcr_duplex.junction('top', *former_seal, 'Copied circularization junction')
    pcr_source = 'Associated PMC3705217 TIF-Seq method, lines 286–290'
    primer_source = ('Associated PMC3705217 lines 286–290 (standard Illumina DNA-Seq protocol, '
                     'Phusion enrichment); 2014 author protocol PMC4111111 step 95 names Illumina '
                     'PE1.0/PE2.0 with the same mp adapters; orders from ' + PE_REFERENCE_SOURCE)
    def library_primer(key, name, segment):
        sc = Scene(); sc.strand(key, [segment])
        return g.input(key, name, K.OLIGO, state=sc, chemical_state=Construct([segment]),
                       inferred=True, source=primer_source)
    forward = library_primer('final_pcr_f', 'INFERRED — Illumina PE PCR Primer 1.0 (P5 side)',
                             reference_forward.segments[0])
    reverse = library_primer('final_pcr_r', 'INFERRED — Illumina PE PCR Primer 2.0 (P7 side)',
                             reference_reverse.segments[0])
    x = op(g, 'final_pcr', x, 'Enrich the adapted junction fragments by PCR', S.PCR,
           reagent='Historical Phusion polymerase', structural=(forward, reverse), state=pcr_duplex,
           pcr_limit='The retained bead-selected adaptor-ligated DNA is the PCR template. '
                     'The standard Illumina PE PCR primers 1.0 and 2.0 are inferred from the '
                     'standard-protocol statement and the 2014 author protocol. Their contacts '
                     'are checked on the mp1 reference copies below. The forked arms become '
                     'double-stranded primer sites only after the first copy, so whole-product '
                     'occupancy is not asserted.')
    for copy in (first, second):
        g.annotate(DetailView('final_pcr', 'INFERRED — historical PE primer contact',
                              copy.statement, copy.rows()))
    g.declare_reviewed_scope((forward.id, reverse.id, 'final_pcr_reagent', 'final_pcr'),
                             primer_source)
    gel = g.input('library_egel', '2% E-Gel SizeSelect cassette', K.SELECTION)
    selected = g.product('selected_library_band', 'Source approximately 300 bp library fraction',
                         K.MOLECULAR, state=x.state)
    excluded = g.product('outside_library_band', 'Fractions outside the collected size class', K.WASTE)
    g.react('select_library_band', 'Select the approximately 300 bp library fraction', S.SELECTION,
            ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded), source=SOURCE)
    g.discard(excluded, 'Outside the collected library size fraction.')
    cassette_source = 'Invitrogen E-Gel SizeSelect 2% Quick Reference MAN0006812, Rev. 11 April 2012'
    recovery = g.input('size_condition', 'Collection-well liquid recovery, E-Gel SizeSelect reference',
                       K.CONDITION, source=cassette_source)
    x = g.product('size_kept', 'Approximately 300 bp library fraction recovered from the collection well',
                  K.LIBRARY, state=selected.state, source=SOURCE)
    g.react('size', 'Withdraw the selected library band from the collection well',
            S.GENERIC, ((selected,R.TEMPLATE),(recovery,R.CONDITION)), (x,),
            changes_molecule=False,source=cassette_source)
    g.declare_reviewed_scope(('nebnext_end_prep_reagent', 'nebnext_end_prep', 'nebnext_reagent',
                              'nebnext_adapter', 'nebnext', 'adapted_bead_cleanup_condition',
                              'adapted_bead_cleanup', 'library_egel', 'select_library_band',
                              'size_condition', 'size'), SOURCE)
    g.declare_reviewed_scope(
        ('total_rna', 'sap_reagent', 'sap', 'sap_clean_condition', 'sap_clean', 'tap_reagent', 'tap',
         'tap_clean_condition', 'tap_clean', 'cap_oligo', 'cap_ligation', 'rna_column_condition',
         'rna_column', 'split_barcodes'),
        'Published TIF-seq SI cap-ligation workflow and Table 2; associated manuscript '
        'PMC3705217, TIF-Seq method lines 230–246, corroborates conditions and branch allocation.')
    for key in ('a', 'b'):
        g.declare_reviewed_scope(
            ('rt_' + key, 'rt_' + key + '_copy_reagent', 'rt_' + key + '_copy',
             'rnase_' + key + '_reagent', 'rnase_' + key, 'cdna_' + key + '_condition', 'cdna_' + key,
             'bio_' + key, 'amp_' + key, 'pcr_' + key + '_reagent', 'pcr_' + key,
             'pcr_clean_' + key + '_condition', 'pcr_clean_' + key),
            'Published TIF-seq SI Table 2 for the matching tube orders; associated '
            'manuscript PMC3705217 lines 245–267 for RT, RNA removal, amplification and recovery.')
        g.declare_reviewed_scope(
            ('noti_' + key, 'noti_' + key + '_reagent'),
            'Published TIF-seq SI, NotI treatment of the separate A/B preparations; exact '
            'branch conditions are kept unresolved because the manuscript changes pooling order.')
    return finish(g, x, 'Physical TIF-seq junction-fragment library',
                  'The published Methods and supplement state HiSeq 2000 paired-end '
                  '105-base reads. Whole-run SRA statistics for YPD examples GSM956493 and '
                  'GSM956499 show fixed 105-base mates. Exact primer and index '
                  'geometry remain open. Chimera filtering occurs after acquisition.')

def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check(); a=CappingOligo(); c('Mixed capping copy preserves reverse block order',a.dna_copy(),revcomp(CAP_RNA.replace('U','T'))+revcomp(CAP_DNA))
    try:a.flatten(); rejected=False
    except ValueError:rejected=True
    c('Mixed capping substrate rejects ordinary DNA collapse',rejected,True)
    g=protocol_graph();c('Barcodes introduced after physical split',g.steps['rt_a_copy'].inputs[0].material,'aliquot_a')
    c('Second barcode branch uses independent RNA',g.steps['rt_b_copy'].inputs[0].material,'aliquot_b')
    c('Exonuclease does not directly discard linear fragments',g.steps['exonuclease'].outputs,('exonuclease_product',))
    c('Biotin capture explicitly separates physical unbound fraction',g.terminals['unbound'].disposition,Disposition.DISCARD)
    c('PublishedSIpoolingusesdigestedApreparation',g.steps['pool'].inputs[0].material,'noti_quantified_a')
    c('PublishedSIpoolingusesdigestedBpreparation',g.steps['pool'].inputs[1].material,'noti_quantified_b')
    c('Reviewed source graph is publishable',g.publication_problems(),[])
    src=Source(sources_root()/'tif-seq__10.1038+nature12121'/'nature12121_41586_2013_BFnature12121_MOESM98_ESM.pdf.txt','get_sources --slugs tif-seq__10.1038+nature12121')
    if have(c,src,label='published Table2'):
        c('Published mixed-sugar capping transcription','dCdAdCdTdCdTrGrArGrCrArArUrArCrC' in src.path.read_text(),True)
    layouts = g.sequencing['library'].deposited_reads
    for (experiment, run), layout in zip(YPD_RUNS, layouts, strict=True):
        archive = Source(src.path.parent / f'sra-{experiment}-full.xml', layout.source_url)
        if have(c, archive):
            record = ET.parse(archive.path)
            spot = record.find(f".//RUN[@accession='{run}']")
            c(f'{run} stores fixed HiSeq mates in the selected YPD preparation',
              (record.findtext('.//INSTRUMENT_MODEL'),
               [(int(read.get('average')), float(read.get('stdev')))
                for read in spot.findall('./Statistics/Read')]),
              ('Illumina HiSeq 2000', [(length, 0) for _, length in layout.reads]))
    c.report()
if __name__=='__main__':selftest()
