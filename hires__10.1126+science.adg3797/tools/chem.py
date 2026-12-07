"""HiRES joint Hi-C and RNA library, as described by the author protocol."""
from dataclasses import replace
from pcr import PCRGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp, complement_segments
from protocol_model import role
from protocol_graph import DetailView, Terminal, Disposition
import seqprimers as sp
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
TITLE = 'HiRES — single-cell Hi-C and RNA-seq'
NOTES = '01_hires.html'
SOURCE = 'Defining <a href="https://doi.org/10.1126/science.adg3797">Science paper</a>; <a href="https://doi.org/10.21769/BioProtoc.4886">author protocol</a>; authors\' <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917">GEO GSE223917</a> sample records.'
SUMMARY = 'The same fixed nucleus is reverse-transcribed, MboI-digested and proximity-ligated, then sorted into its own well. A joint amplification feeds tagmentation, an RNA-P7/i5 enrichment and i7 indexing PCR.'
CAVEAT = "This schematic follows the authors' Bio-protocol (doi:10.21769/BioProtoc.4886) and GEO GSE223917 sample records. The Science full text and supplement are pending source review. INFERRED — the RNA-P7 enrichment view shows the 23-base landing computed from the published RNA-P7 and GAT5-RT sequences, on a transcript-derived strand that retains this interval. Native TruePrep oligos, the opposite i5 landing, selected index-member bases and acquired index cycles remain unresolved. The two read classes come from one physical library."
UMI_FEATURE = feature('hires_umi', 'umi', 'random', note='GAT5-RT N8; sourceGEO deduplication association, not GAT5-7N priming window')
I5_FEATURE = feature('hires_i5', 'sample_index', 'unknown', note='well-specificUD primer; member/physicalwidth unassigned')
I7_FEATURE = feature('hires_i7', 'sample_index', 'unknown', note='well-specificUD primer; member/physicalwidth unassigned')
CONTACT = Construct([role('native TruePrep/PCR endA'), role('MboI-derived DNAcontact insert'), role('native i5 endcontext', molecular_feature=I5_FEATURE), role('native i7 endcontext', molecular_feature=I7_FEATURE)], name='HiRES contact read-class reference')
RNA = Construct([role('native RNA-P7/PCR endA'), role('GAT5-RT N8UMI lineage', length_bp=8, molecular_feature=UMI_FEATURE), role('RNA-derived insert'), role('native i5 endcontext', molecular_feature=I5_FEATURE), role('native i7 endcontext', molecular_feature=I7_FEATURE)], name='HiRES transcript read-class reference')
FINAL_LIBRARY = None
FINAL_LIBRARIES = (('Contact read-class reference', CONTACT, (), 'Computational class from one physicaljointlibrary; native strandassembly unassigned.', 'PE150; native index acquisition unassigned.'), ('Transcript read-class reference', RNA, (), 'Computational class from samejointlibrary; native RNA-P7junction unassigned.', 'RNA reads recognized by sourceGAT5RT arm nearRead2; RNARead1aligned.'))
SEQ_PRIMERS = ()
SHOW_READ_CONTENT = False
JOINT_READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
JOINT_READ_USES = {"Read 1": "include", "Read 2": "extract_then_include"}
JOINT_READ_CONTENT = {
    "Read 1": "Mapped for DNA contact calls or, after class assignment, transcript alignment",
    "Read 2": "Mapped with Read 1 for DNA contacts. In the RNA class, the GAT5-RT arm "
              "and UMI support classification and deduplication, and Read 1 provides alignment.",
}
READ_SPECS = (
    *(sp.read_spec(role, length, JOINT_READ_CONTENT[role], JOINT_READ_USES[role])
      for role, length in JOINT_READ_LENGTHS.items()),
    sp.read_spec("Index 1 (i7)", "unassigned", "Well UD index acquisition unassigned", "undetermined"),
    sp.read_spec("Index 2 (i5)", "unassigned", "Well UD index acquisition unassigned", "undetermined"),
)
SEQUENCING_ENDING = ("The author protocol reports a single NovaSeq 6000 paired-end 150 run. "
                    "The DNA and RNA classes are assigned computationally from those same paired reads. "
                    "The native dual-index run settings remain unassigned.")
GAT5_RT = 'GTAGGTGTGAGTGATGGTTGAGGTAGTATTGCGCAATGNNNNNNNNTTTTTTTTTTTTTTTVN'
GAT5_7N = 'GTAGGTGTGAGTGATGGTTGAGGTAGTNNNNNNN'
GAT5 = 'GTAGGTGTGAGTGATGGTTGAGGTAGT'
RNA_P7 = 'GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGGTTGAGGTAGTATTGCGCAATG'
RNA_P7_SITE = 'GGTTGAGGTAGTATTGCGCAATG'

def oligos():
    return [f'<b>GAT5-RT</b> — 5′-{GAT5_RT}-3′', f'<b>GAT5-7N</b> — 5′-{GAT5_7N}-3′', f'<b>GAT5</b> — 5′-{GAT5}-3′', f'<b>RNA-P7</b> — 5′-{RNA_P7}-3′']

def _oligo(name, seq):
    if name == 'GAT5-RT':
        return Construct(rt_parts(), name=name)
    if name == 'GAT5-7N':
        return Construct([Segment('GAT5common', GAT5), Segment('random7priming tract', 'N' * 7, placeholder=True, note='random priming, not an assigned UMI')], name=name)
    return Construct([Segment(name, seq)], name=name)

def rt_parts():
    n = GAT5_RT.index('N')
    tail = GAT5_RT[n + 8:]
    return [Segment('GAT5RT fixedhandle', GAT5_RT[:n]), Segment('GAT5RT UMI', 'N' * 8, placeholder=True, feature=UMI_FEATURE), Segment('RT polyT tract', tail[:-2]), Segment('VN anchor', 'VN', placeholder=True)]

def rna_p7_parts():
    fixed_handle, *rt_suffix = rt_parts()
    site_bases = len(RNA_P7_SITE)
    if not (RNA_P7.endswith(RNA_P7_SITE) and fixed_handle.top.endswith(RNA_P7_SITE)):
        raise ValueError('RNA-P7 must end in the GEO-reported GAT5-RT arm')
    primer = [Segment('RNA-P7 5′ tail', RNA_P7[:-site_bases]),
              Segment('RNA-P7 3′ arm', RNA_P7[-site_bases:])]
    local_cdna = [Segment('upstream GAT5-RT handle', fixed_handle.top[:-site_bases], inferred=True),
                  Segment('GAT5-RT binding region', RNA_P7_SITE, inferred=True),
                  *rt_suffix, role('transcript-derived DNA')]
    return primer, local_cdna


def rna_p7_binding_scene():
    primer, local_cdna = rna_p7_parts()
    scene = Scene()
    scene.strand('RNA-P7 target', complement_segments(local_cdna),
                 label='INFERRED — local transcript-derived template')
    scene.anneal('RNA-P7', primer, to='RNA-P7 target',
                 pair=('RNA-P7 3′ arm', "GAT5-RT binding region'"),
                 unpaired=('RNA-P7 5′ tail',), label='published RNA-P7')
    scene.arrow('RNA-P7', 'Extend toward the transcript-derived sequence')
    return scene


def mixture(stage):
    sc = Scene()
    if stage in ('raw', 'fixed'):
        sc.strand('DNA', [role('nuclear genomicDNA; native modifications retained')], label='independent DNA')
        sc.strand('RNA', [role('nuclear RNA; physicalU')], label='independent RNA')
        return sc
    dna = [role('native genomicDNA/contact extent unassigned')]
    if stage in ('digested',):
        dna = [Segment('MboI5′GATC', 'GATC'), role('restrictionfragmentbody; independentopposite fragments unassigned')]
    elif stage == 'copied':
        dna = [role('original nuclear genomicDNA; not yet digested or randomly primed')]
    elif stage in ('ligated', 'lysed'):
        dna = [role('locusA'), Segment('unfilled MboI religation junction', 'GATC'), role('locusB')]
    else:
        dna = [role('native random-primer-derived contactDNA; full strand/endassembly unassigned')]

    if stage in ('enriched','indexed'): dna.append(role('native i5-bearing DNA/carryover classes',molecular_feature=I5_FEATURE))
    if stage == 'indexed': dna.append(role('native i7-bearing DNA/carryover classes',molecular_feature=I7_FEATURE))
    sc.strand('DNA', dna, label='actual DNA/contact lineage; ' + stage)
    if stage == 'digested':
        opposite=complement_segments([dna[1]])
        sc.anneal('DNA opposite',opposite,to='DNA',pair=(opposite[0].name,dna[1].name),unpaired=(opposite[0].name,),mod5='p',label='opposite restriction strand; native extents unassigned')
        sc.overhang('DNA',dna[0].name,polarity='5-prime',owner='substrate',text='sourceMboI5′GATC cohesive end')
    cdna = [*rt_parts(), role('antisense transcript cDNA')]
    if stage in ('tagged', 'extended', 'enriched', 'indexed'):
        cdna.append(role('native TruePrep/RNA-P7extension footprint; gap/strand/retention unassigned'))
    if stage in ('enriched', 'indexed'):
        cdna.append(role('installed i5 primer lineage; member/extent unassigned', molecular_feature=I5_FEATURE))
    if stage == 'indexed':
        cdna.append(role('installed i7 primer lineage; member/extent unassigned', molecular_feature=I7_FEATURE))
    sc.strand('cDNA', cdna, label='independent RNAderivedDNA/copy population; ' + stage)
    if stage == 'enriched':
        primer, local_cdna = rna_p7_parts()
        parts = [replace(part, inferred=True) for part in [*primer, *local_cdna[2:]]]
        sc.strand('RNA-P7 product', parts,
                  label='INFERRED — RNA-P7 extension product, one class in the mixture')
    sc.strand('originals', [role('possible original RNA, genomic/cDNAtemplates, randomprimers and nonproductive tag products; recovery unresolved')], label='independent residualorigins; copying/nonamplification not disposal')
    return sc

def protocol_graph():
    source = 'Chen et al. 2023: https://doi.org/10.21769/BioProtoc.4886'
    g = ProtocolGraph(TITLE, authority=source)
    cells = g.input('cells', 'embryo single-cell suspension (~100,000 in 200 µl PBS) or cortex nuclei (~250,000 in 500 µl storage buffer)', MaterialKind.BIOLOGICAL, primary=True, state=mixture('raw'))
    formaldehyde = g.input('formaldehyde', '1.75% formaldehyde 10 min RT, BSA quench; Igepal lysis; 0.5% SDS 65 °C 10 min, Triton quench', MaterialKind.CONDITION)
    nuclei = g.product('nuclei', 'fixed, permeabilized nuclei containing chromatin and RNA', MaterialKind.MOLECULAR, state=mixture('fixed'))
    g.react('fix_permeabilize', 'Fix, lyse and SDS-permeabilize nuclei (procedure C)', StepKind.CROSS_LINKING, ((cells, InputRole.TEMPLATE), (formaldehyde, InputRole.CONDITION)), (nuclei,))
    rt_primer = g.input('gat5_rt', 'published GAT5-RT anchored primer', MaterialKind.OLIGO, state=_oligo('GAT5-RT', GAT5_RT))
    rt = g.input('rt', 'SuperScript IV reverse transcriptase (10 U/µl, 55 °C 15 min)', MaterialKind.CATALYST)
    copied = g.product('copied', 'nuclei containing in-situ cDNA and chromatin', MaterialKind.MOLECULAR, state=mixture('copied'))
    g.react('reverse_transcribe', 'Reverse-transcribe RNA in situ', StepKind.REVERSE_TRANSCRIPTION, ((nuclei, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (copied,))
    mboi = g.input('mboi', 'MboI restriction nuclease (37 °C overnight; 65 °C 20 min inactivation)', MaterialKind.CATALYST)
    digested = g.product('digested', 'MboI-cut chromatin with retained cDNA', MaterialKind.MOLECULAR, state=mixture('digested'))
    g.react('digest', 'Digest chromatin with MboI', StepKind.DIGESTION, ((copied, InputRole.TEMPLATE), (mboi, InputRole.CATALYST)), (digested,))
    ligase = g.input('ligase', 'T4 DNA ligase (Invitrogen, 16 °C 4 h, diluted to ~1 ml)', MaterialKind.CATALYST)
    joined = g.product('joined', 'nuclei with proximity-ligated DNA and cDNA', MaterialKind.MOLECULAR, state=mixture('ligated'))
    g.react('proximity_ligate', 'Ligate nearby genomic ends', StepKind.PROXIMITY_LIGATION, ((digested, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (joined,))
    sorter = g.input('facs', 'FACSAria single-nucleus sort into dry 96-well plates (FSC/SSC gating)', MaterialKind.CONDITION)
    sorted_nuclei = g.product('sorted', 'one ligated nucleus per well', MaterialKind.MOLECULAR, state=mixture('ligated'))
    unsorted = g.product('unsorted', 'debris, clumps and unallocated nuclei; disposition unassigned', MaterialKind.MOLECULAR)
    g.react('sort', 'Sort single nuclei into wells (procedure F)', StepKind.PARTITION, ((joined, InputRole.TEMPLATE), (sorter, InputRole.CONDITION)), (sorted_nuclei, unsorted), changes_molecule=False)
    g.mark_terminal(Terminal(unsorted.id,Disposition.UNRESOLVED,'Outside selectedsingle-nucleus lineage; unallocated suspension is not assumed destroyed.'))
    protease = g.input('qiagen_protease', 'Qiagen protease in SC lysis buffer with GAT5 (50 °C 3 h, 70 °C 1 h)', MaterialKind.CATALYST)
    lysed = g.product('lysed', 'deproteinized single-nucleus contact DNA and cDNA', MaterialKind.MOLECULAR, state=mixture('lysed'))
    g.react('lyse', 'Lyse each nucleus with protease (procedure G1-3)', StepKind.DEPROTEINIZATION, ((sorted_nuclei, InputRole.TEMPLATE), (protease, InputRole.CATALYST)), (lysed,))
    gat5 = g.input('gat5', 'published GAT5 primer', MaterialKind.OLIGO, state=_oligo('GAT5', GAT5))
    gat5_7n = g.input('gat5_7n', 'published GAT5-7N primer', MaterialKind.OLIGO, state=_oligo('GAT5-7N', GAT5_7N))
    polymerase = g.input('polymerase', 'Deep Vent (exo-) polymerase, ThermoPol buffer', MaterialKind.CATALYST)
    amplified = g.product('amplified', 'joint single-nucleus amplicons', MaterialKind.MOLECULAR, state=mixture('amplified'))
    g.react('preamp', 'Amplify contact DNA and transcript cDNA in one well (9 stepped random-priming cycles, then 14 cycles)', StepKind.PCR, ((lysed, InputRole.TEMPLATE), (gat5, InputRole.STRUCTURAL), (gat5_7n, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (amplified,), geometry=PCRGeometry.unavailable(lysed.state, reason='Actualmixed contactDNA/ss-cDNA/possibleRNA precursor; native randompriming/firstcycle geometry bounded.'))
    transposome = g.input('transposome', 'TruePrep V2 TTE Mix V50 in TTBL', MaterialKind.ADAPTER, inferred=True, source=source + ' (native adapter oligos unassigned)')
    tn5 = g.input('tn5', 'TruePrep transposase (55 °C 10 min; 0.2% SDS stop)', MaterialKind.CATALYST)
    water = g.input('preamplification_diluent', 'Water for dilution of the per-well PCR product', MaterialKind.CONDITION)
    diluted = g.product('diluted_preamplification', 'Diluted per-well PCR preparation',
                        MaterialKind.MOLECULAR, state=amplified.state)
    g.react('dilute_preamplification', 'Dilute the per-well preamplification product',
            StepKind.GENERIC, ((amplified, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
            (diluted,), changes_molecule=False)
    selected = g.product('tagment_input', '2 µl diluted preamplification product',
                         MaterialKind.MOLECULAR, state=diluted.state)
    remainder = g.product('preamplification_remainder', 'Untransferred diluted PCR stock',
                          MaterialKind.MOLECULAR, state=diluted.state)
    g.react('allocate_tagment_input', 'Withdraw the library preparation aliquot',
            StepKind.SPLIT, ((diluted, InputRole.TEMPLATE),), (selected, remainder),
            changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Use of the remaining stock is unassigned.'))
    g.declare_reviewed_scope(('preamplification_diluent', 'dilute_preamplification', 'allocate_tagment_input'), source)
    tagged = g.product('tagged', 'Tagmentation mixture containing candidate joint library products',
                       MaterialKind.MOLECULAR, inferred=True,
                       source=source + ' (native adapter oligos unassigned)', state=mixture('tagged'))
    g.react('tagment', 'Tagment the selected aliquot', StepKind.TAGMENTATION,
            ((selected, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
             (tn5, InputRole.CATALYST)), (tagged,))
    stop = g.input('sds_stop', '1.25µl0.2%SDS;RT10min', MaterialKind.CONDITION)
    stopped = g.product('stopped', 'SDS-stopped native taggedmixture', MaterialKind.MOLECULAR, state=tagged.state)
    g.react('stop_tagment', 'Stop source tagmentation withSDS', StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped,))
    tagged = stopped
    pcr_source = "Chen et al. Bio-protocol 4886, enrichment and indexing steps 9–14"
    enrichment_mix = g.input('rna_p7_master_mix', 'Prepared RNA-P7 enrichment master mix',
                             MaterialKind.MOLECULAR, source=pcr_source)
    rna_p7 = g.product('rna_p7', 'Published RNA-P7 primer in the master mix',
                       MaterialKind.OLIGO, state=_oligo('RNA-P7', RNA_P7), source=pcr_source)
    pcr_pol = g.product('pcr_polymerase', 'KAPA HiFi polymerase in the same mix',
                        MaterialKind.CATALYST, source=pcr_source)
    nucleotides = g.product('enrichment_dntps', 'dNTPs in the same mix',
                            MaterialKind.MOLECULAR, source=pcr_source)
    pcr_buffer = g.product('enrichment_buffer', 'KAPA HiFi GC buffer and water in the same mix',
                           MaterialKind.CONDITION, source=pcr_source)
    g.react('enrichment_mix_inventory', 'Identify the constituents of the prepared RNA-P7 master mix',
            StepKind.GENERIC, ((enrichment_mix, InputRole.TEMPLATE),),
            (rna_p7, pcr_pol, nucleotides, pcr_buffer), changes_molecule=False, source=pcr_source)
    i5 = g.input('i5', 'Well-specific i5 UD index primer', MaterialKind.OLIGO,
                 source=pcr_source, inferred=True)
    prepared = g.product('prepared_enrichment_mix', 'SDS-stopped DNA with the assembled i5/RNA-P7 mix',
                         MaterialKind.MOLECULAR, state=tagged.state)
    g.react('assemble_enrichment_mix', 'Add i5 and the RNA-P7 master mix to the retained well',
            StepKind.GENERIC, ((tagged, InputRole.TEMPLATE), (rna_p7, InputRole.STRUCTURAL),
                               (i5, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST),
                               (nucleotides, InputRole.STRUCTURAL), (pcr_buffer, InputRole.CONDITION)),
            (prepared,), changes_molecule=False, source=pcr_source)
    thermal = g.input('enrichment_initial_extension', 'Reported pre-cycle extension at 72 °C for 3 min',
                      MaterialKind.CONDITION, source=pcr_source)
    extended = g.product('extended', 'Same enrichment mixture after the pre-cycle extension',
                         MaterialKind.MOLECULAR, state=mixture('extended'))
    g.react('initial_extension', 'Run the pre-cycle extension in the assembled enrichment reaction',
            StepKind.EXTENSION, ((prepared, InputRole.TEMPLATE), (thermal, InputRole.CONDITION),
                                 (pcr_pol, InputRole.CATALYST)),
            (extended,), source=pcr_source)
    g.declare_reviewed_scope((enrichment_mix.id, 'enrichment_mix_inventory', 'assemble_enrichment_mix',
                              thermal.id), pcr_source)
    tagged = extended
    enriched = g.product('enriched', 'i5-extended products with RNA-P7-enriched cDNA reads', MaterialKind.MOLECULAR, inferred=True, source=source + ' (TruePrep adapter bases unavailable)', state=mixture('enriched'))
    g.react('enrich_pcr', 'INFERRED — RNA-P7 landing during five-cycle RNA-P7/i5 enrichment', StepKind.PCR, ((tagged, InputRole.TEMPLATE), (rna_p7, InputRole.STRUCTURAL), (i5, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST)), (enriched,), geometry=PCRGeometry.unavailable(tagged.state, reason='The regional RNA-P7 landing is shown on the transcript-derived class. The opposite i5 landing, exact TruePrep ends and complete amplicon boundaries remain unassigned.'))
    g.annotate(DetailView('enrich_pcr', 'INFERRED — RNA-P7 annealing in the enrichment PCR',
                         'The published RNA-P7 and GAT5-RT orders share this 23-base 3′ arm. '
                         'The growing strand copies toward the UMI and transcript-derived insert.',
                         state=rna_p7_binding_scene()))
    i7 = g.input('i7', 'well-specific i7 UD index primer', MaterialKind.OLIGO, inferred=True, source=source + ' (index member bases unavailable)')
    indexing_mix = g.product('prepared_indexing_mix',
                             'Enrichment reaction with i7 added to the same well',
                             MaterialKind.MOLECULAR, state=enriched.state)
    g.react('assemble_indexing_mix', 'Add the well-specific i7 primer to the enrichment reaction',
            StepKind.GENERIC, ((enriched, InputRole.TEMPLATE), (i7, InputRole.STRUCTURAL)),
            (indexing_mix,), changes_molecule=False, source=pcr_source)
    g.declare_reviewed_scope(('assemble_indexing_mix',), pcr_source)
    indexed_view = mixture('indexed')
    rna_p7_product = indexing_mix.state.strands['RNA-P7 product']
    indexed_view.strand('RNA-P7 product', rna_p7_product.segs,
                        label='INFERRED — RNA-P7-derived interval retained in the per-well mixture')
    indexed = g.product('indexed', 'per-well dual-indexed HiRES library', MaterialKind.LIBRARY,
                        inferred=True, source=source + ' (TruePrep adapter bases unavailable)',
                        state=indexed_view)
    g.react('index_pcr', 'Run 5 index PCR cycles with i5, RNA-P7 and KAPA HiFi carried over',
            StepKind.PCR, ((indexing_mix, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                           (i7, InputRole.STRUCTURAL), (rna_p7, InputRole.STRUCTURAL),
                           (pcr_pol, InputRole.CATALYST)), (indexed,),
            geometry=PCRGeometry.unavailable(
                indexing_mix.state, reason='The i7 primer was added to the actual enrichment mixture. '
                                           'The native i7 contact and complete end geometry remain open.'))
    pool_source = "Authors' Bio-protocol 4886, Procedure H, step 15"
    peer_view = Scene()
    peer_view.strand("peer libraries", [
        role("contact DNA and transcript-derived molecules from other indexed wells")
    ], label="Separate library contributions with their own well indexes")
    others = g.input('other_well_libraries', 'Other independently indexed wells',
                     MaterialKind.LIBRARY, state=peer_view, source=pool_source)
    pool_view = Scene()
    for stock in (indexed, others):
        for name, strand in stock.state.strands.items():
            pool_view.strand(name, strand.segs, label=strand.label)
    pooled = g.product('pooled', 'Same sequencing pool contains independently indexed well libraries',
                       MaterialKind.LIBRARY, state=pool_view)
    g.react('pool_wells', 'Pool indexed wells', StepKind.POOL,
            ((indexed, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (pooled,),
            changes_molecule=False, source=pool_source)
    ampure = g.input('ampure', '0.6x then 0.15x AMPure XP double-sided selection', MaterialKind.SELECTION)
    joint = g.product('joint_library', 'pooled, size-selected joint HiRES library', MaterialKind.LIBRARY, inferred=True, source=source + ' (TruePrep adapter bases unavailable)', state=pooled.state)
    size_waste = g.product('size_waste', 'fragments outside the bead size window and leftover primers', MaterialKind.WASTE)
    g.react('pool_select', 'Size-select the indexed well pool with AMPure XP', StepKind.CLEANUP,
            ((pooled, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
            (joint, size_waste), changes_molecule=False, source=pool_source)
    g.discard(size_waste, 'removed by the double-sided AMPure selection')
    g.sequence(joint, SequencingPlan(
        acquired_roles=tuple(JOINT_READ_LENGTHS), read_lengths=JOINT_READ_LENGTHS,
        read_uses=JOINT_READ_USES, limitation=SEQUENCING_ENDING))
    g.declare_reviewed_scope(('cells', 'formaldehyde', 'fix_permeabilize', 'gat5_rt', 'rt', 'reverse_transcribe', 'mboi', 'digest', 'ligase', 'proximity_ligate', 'facs', 'sort', 'qiagen_protease', 'lyse', 'gat5', 'gat5_7n', 'polymerase', 'preamp', 'transposome', 'tn5', 'tagment', 'sds_stop', 'stop_tagment', 'rna_p7', 'i5', 'pcr_polymerase', 'initial_extension', 'enrich_pcr', 'i7', 'index_pcr', 'other_well_libraries', 'pool_wells', 'ampure', 'pool_select', 'joint_library'), source)
    return g.require_publishable()
