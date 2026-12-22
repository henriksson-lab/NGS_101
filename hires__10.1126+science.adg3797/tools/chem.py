"""HiRES joint Hi-C and RNA library, as described by the author protocol."""
from copy import deepcopy
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp, complement_segments
from protocol_model import role
from protocol_graph import Terminal, Disposition
import illumina as il
import nextera as nx
import seqprimers as sp
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
TITLE = 'HiRES — single-cell Hi-C and RNA-seq'
NOTES = '01_hires.html'
SOURCE = 'Defining <a href="https://doi.org/10.1126/science.adg3797">Science paper</a>; <a href="https://doi.org/10.21769/BioProtoc.4886">author protocol</a>; authors\' <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917">GEO GSE223917</a> sample records.'
SUMMARY = ('The same paired 150-base read layout supplies DNA-contact and transcript read classes. '
           'Both start in the same sorted nucleus. MboI digestion and proximity ligation '
           'create the joined DNA, and GAT5-RT attaches the handle and UMI to the cDNA '
           'before the nucleus is sorted.')
CAVEAT = (
    "This model follows the original authors’ Bio-protocol and endogenous mouse study record. "
    "The named Illumina UD stock families support both fixed flow-cell ends in the representative contact "
    "and transcript products. TruePrep loaded oligo orders, exact well members and native index acquisition "
    "remain open. The Science article and supplementary-methods PDF remain blocked; its Tables S1–S2 "
    "list per-cell read counts and metadata but no library oligos or run settings."
)
UD_SOURCE = ("Illumina DNA/RNA UD Tagmentation sets A–D (20091654/56/58/60), "
             "product listing and official Illumina UD Indexes adapter sequence table")
TRUEPREP_SOURCE = "Vazyme TruePrep TD501/502/503 V2 manual, Workflow and Library Structure, pp. 2 and 5"
UMI_FEATURE = feature("hires_umi", "umi", "random", note="Eight bases inherited from GAT5-RT.")
I5_FEATURE = feature("hires_i5", "sample_index", "unknown", note="10-base well index; member open.")
I7_FEATURE = feature("hires_i7", "sample_index", "unknown", note="10-base well index; member open.")
SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["R2"])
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
SEQUENCING_ENDING = ("The author protocol reports paired-end 150-base NovaSeq 6000 sequencing. "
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
    elif stage in ('ligated', 'lysed', 'amplified', 'tagged', 'extended', 'enriched', 'indexed'):
        dna = [role('locus A'), Segment('MboI proximity ligation junction', 'GATC'), role('locus B')]
    else:
        dna = [role('native random-primer-derived contactDNA; full strand/endassembly unassigned')]

    sc.strand('DNA', dna, label='actual DNA/contact lineage; ' + stage)
    if stage == 'digested':
        opposite=complement_segments([dna[1]])
        sc.anneal('DNA opposite',opposite,to='DNA',pair=(opposite[0].name,dna[1].name),unpaired=(opposite[0].name,),mod5='p',label='opposite restriction strand; native extents unassigned')
        sc.overhang('DNA',dna[0].name,polarity='5-prime',owner='substrate',text='sourceMboI5′GATC cohesive end')
    cdna = [*rt_parts(), role('antisense transcript cDNA')]
    sc.strand('cDNA', cdna, label='independent RNAderivedDNA/copy population; ' + stage)
    sc.strand('originals', [role('possible original RNA, genomic/cDNAtemplates, randomprimers and nonproductive tag products; recovery unresolved')], label='independent residualorigins; copying/nonamplification not disposal')
    return sc

def _index_primer(side):
    is_i5 = side == "i5"
    return Construct([
        Segment("P5" if is_i5 else "P7", il.P5 if is_i5 else il.P7),
        Segment(side + " well index", "N" * 10, "cbc", placeholder=True,
                feature=I5_FEATURE if is_i5 else I7_FEATURE),
        Segment(side + " recognition handle", nx.S5 if is_i5 else nx.S7),
    ], name=f"Illumina {side} UD primer family")


def _template_classes():
    left = [Segment("s5 recognition handle", nx.S5, inferred=True),
            Segment("s5 mosaic end", nx.ME, inferred=True)]
    right = [Segment("s7 recognition handle", nx.S7, inferred=True),
             Segment("s7 mosaic end", nx.ME, inferred=True)]
    locus_a = Segment("contact locus A", "X" * 14, placeholder=True)
    locus_b = Segment("contact locus B", "X" * 14, placeholder=True)
    contact = Construct([
        *left, locus_a, Segment("MboI proximity ligation junction", "GATC"),
        locus_b, *complement_segments(right),
    ], name="Representative gap-completed contact fragment")
    rt = [Segment("GAT5-RT classifier", RNA_P7_SITE), *rt_parts()[1:],
          Segment("transcript-derived insert", "X" * 28, placeholder=True)]
    transcript = Construct([*left, *complement_segments(rt)],
                           name="Representative transcript template for RNA-P7")
    return contact, transcript


def _remember_duplex(scene, name, template):
    scene.strand(name, list(template), label=template.name)
    mate = complement_segments(list(template))
    scene.anneal(name + " opposite strand", mate, to=name,
                 pair=(mate[-1].name, template.segments[0].name))


def _finish_copy(template, primer, anneal_nt, statement, name):
    return PrimerExtension(template, primer, anneal_nt, statement).product(name)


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
    preamp_program = g.input('preamp_program', '9 stepped random-priming cycles, then 14 cycles', MaterialKind.CONDITION)
    g.react('preamp', 'Amplify contact DNA and transcript cDNA in one well', StepKind.PCR, ((lysed, InputRole.TEMPLATE), (gat5, InputRole.STRUCTURAL), (gat5_7n, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST), (preamp_program, InputRole.CONDITION)), (amplified,), geometry=PCRGeometry.unavailable(lysed.state, reason='Actualmixed contactDNA/ss-cDNA/possibleRNA precursor; native randompriming/firstcycle geometry bounded.'))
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
    contact_template, transcript_template = _template_classes()
    tagged_view = mixture("tagged")
    for direction, arm in (("s5", nx.S5), ("s7", nx.S7)):
        tagged_view.strand("inferred " + direction + " transfer", [
            Segment(direction + " recognition arm", arm, inferred=True),
            Segment("mosaic-end window", nx.ME, inferred=True),
            role("linked interior DNA from either original class"),
        ], label="TruePrep-compatible transfer window; cut register open")
    tagged = g.product('tagged', 'Tagmentation mixture containing candidate joint library products',
                       MaterialKind.MOLECULAR, inferred=True,
                       source=source + '; ' + TRUEPREP_SOURCE, state=tagged_view)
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
    i5 = g.input("i5", "Well-specific Illumina i5 UD primer family", MaterialKind.OLIGO,
                 state=_index_primer("i5"), inferred=True, source=UD_SOURCE)
    prepared = g.product('prepared_enrichment_mix', 'SDS-stopped DNA with the assembled i5/RNA-P7 mix',
                         MaterialKind.MOLECULAR, state=tagged.state)
    g.react('assemble_enrichment_mix', 'Add i5 and the RNA-P7 master mix to the retained well',
            StepKind.GENERIC, ((tagged, InputRole.TEMPLATE), (rna_p7, InputRole.STRUCTURAL),
                               (i5, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST),
                               (nucleotides, InputRole.STRUCTURAL), (pcr_buffer, InputRole.CONDITION)),
            (prepared,), changes_molecule=False, source=pcr_source)
    thermal = g.input('enrichment_initial_extension', 'Reported pre-cycle extension at 72 °C for 3 min',
                      MaterialKind.CONDITION, source=pcr_source)
    extended_view = mixture("extended")
    _remember_duplex(extended_view, "contact template", contact_template)
    _remember_duplex(extended_view, "RNA-P7 target", transcript_template)
    extended = g.product("extended", "Same enrichment mixture after the pre-cycle extension",
                         MaterialKind.MOLECULAR, state=extended_view, inferred=True)
    g.react("initial_extension", "Complete the compatible inner contacts in the initial extension",
            StepKind.EXTENSION, ((prepared, InputRole.TEMPLATE), (thermal, InputRole.CONDITION),
                                 (pcr_pol, InputRole.CATALYST)), (extended,),
            source=pcr_source + "; " + TRUEPREP_SOURCE)
    g.declare_reviewed_scope((enrichment_mix.id, "enrichment_mix_inventory", "assemble_enrichment_mix",
                              thermal.id), pcr_source)
    enrichment_statement = (
        "The kit-matched i5 primer contacts the s5 side. The printed RNA-P7 primer contacts "
        "the exact 23-base GAT5-RT region of the complementary transcript template."
    )
    enrichment_geometry = StrandPCRGeometry(extended.state, (
        PCRStrandContact("contact template opposite strand", i5.id, i5.state, len(nx.S5)),
        PCRStrandContact("RNA-P7 target", rna_p7.id, rna_p7.state, len(RNA_P7_SITE)),
    ), enrichment_statement, template_id=extended.id)
    contact_copy, transcript_copy = enrichment_geometry.bindings()
    dna_i5 = contact_copy.product("P5-bearing contact intermediate")
    rna_p7_copy = transcript_copy.product("RNA-P7-derived transcript copy")
    rna_i5 = _finish_copy(rna_p7_copy, i5.state, len(nx.S5), enrichment_statement,
                          "P5-bearing transcript intermediate")
    enriched_view = mixture("enriched")
    _remember_duplex(enriched_view, "contact after i5 PCR", dna_i5)
    _remember_duplex(enriched_view, "transcript after i5 PCR", rna_i5)
    enriched = g.product("enriched", "i5-amplified classes with opposite s7 recognition sites",
                         MaterialKind.MOLECULAR, inferred=True, source=pcr_source, state=enriched_view)
    g.react("enrich_pcr", "Enrich the transcript class and install P5 on compatible products",
            StepKind.PCR, ((extended, InputRole.TEMPLATE), (rna_p7, InputRole.STRUCTURAL),
                           (i5, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST)),
            (enriched,), source=pcr_source, geometry=enrichment_geometry)
    i7 = g.input("i7", "Well-specific Illumina i7 UD primer family", MaterialKind.OLIGO,
                 state=_index_primer("i7"), inferred=True, source=UD_SOURCE)
    indexing_mix = g.product("prepared_indexing_mix", "Same enrichment reaction plus the i7 index primer",
                             MaterialKind.MOLECULAR, state=enriched.state)
    g.react("assemble_indexing_mix", "Add the well-specific i7 primer to the enrichment reaction",
            StepKind.GENERIC, ((enriched, InputRole.TEMPLATE), (i7, InputRole.STRUCTURAL)),
            (indexing_mix,), changes_molecule=False, source=pcr_source)
    g.declare_reviewed_scope(("assemble_indexing_mix",), pcr_source)
    index_statement = (
        "The two representative i5 products share an s7 target for i7. The contact fragment inherits "
        "that target from TruePrep. RNA-P7 supplies it for the selected transcript fragment."
    )
    index_geometry = StrandPCRGeometry(indexing_mix.state, (
        PCRStrandContact("contact after i5 PCR", i7.id, i7.state, len(nx.S7)),
        PCRStrandContact("transcript after i5 PCR", i7.id, i7.state, len(nx.S7)),
    ), index_statement, template_id=indexing_mix.id)
    indexed_view = mixture("indexed")
    contact_bottom, transcript_bottom = (binding.product() for binding in index_geometry.bindings())
    contact_library = _finish_copy(contact_bottom, i5.state, len(nx.S5), index_statement,
                                   "HiRES contact DNA library class")
    transcript_library = _finish_copy(transcript_bottom, i5.state, len(nx.S5), index_statement,
                                      "HiRES transcript DNA library class")
    _remember_duplex(indexed_view, "contact DNA library", contact_library)
    _remember_duplex(indexed_view, "transcript DNA library", transcript_library)
    indexed = g.product("indexed", "Per-well dual-indexed HiRES library",
                        MaterialKind.LIBRARY, inferred=True, source=source + "; " + UD_SOURCE,
                        state=indexed_view)
    g.react("index_pcr", "Install P7 through the shared s7 contacts in the same well",
            StepKind.PCR, ((indexing_mix, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                           (i7, InputRole.STRUCTURAL), (rna_p7, InputRole.STRUCTURAL),
                           (pcr_pol, InputRole.CATALYST)), (indexed,),
            geometry=index_geometry, source=pcr_source)
    pool_source = "Authors' Bio-protocol 4886, Procedure H, step 15"
    peer_view = Scene()
    peer_view.strand("peer libraries", [
        role("contact DNA and transcript-derived molecules from other indexed wells")
    ], label="Separate library contributions with their own well indexes")
    others = g.input('other_well_libraries', 'Other independently indexed wells',
                     MaterialKind.LIBRARY, state=peer_view, source=pool_source)
    pool_view = deepcopy(indexed.state)
    for name, strand in others.state.strands.items():
        pool_view.strand(name, strand.segs, label=strand.label)
    pooled = g.product('pooled', 'Same sequencing pool contains independently indexed well libraries',
                       MaterialKind.LIBRARY, state=pool_view)
    g.react('pool_wells', 'Pool indexed wells', StepKind.POOL,
            ((indexed, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (pooled,),
            changes_molecule=False, source=pool_source)
    ampure = g.input('ampure', '0.6x then 0.15x AMPure XP double-sided selection', MaterialKind.SELECTION)
    joint = g.product('joint_library', 'pooled, size-selected joint HiRES library', MaterialKind.LIBRARY, inferred=True, source=source + '; ' + UD_SOURCE, state=pooled.state)
    size_waste = g.product('size_waste', 'fragments outside the bead size window and leftover primers', MaterialKind.WASTE)
    g.react('pool_select', 'Size-select the indexed well pool with AMPure XP', StepKind.CLEANUP,
            ((pooled, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
            (joint, size_waste), changes_molecule=False, source=pool_source)
    g.discard(size_waste, 'removed by the double-sided AMPure selection')
    g.sequence(joint, SequencingPlan(
        library=contact_library, primers=SEQ_PRIMERS, acquired_roles=tuple(JOINT_READ_LENGTHS),
        read_lengths=JOINT_READ_LENGTHS, read_uses=JOINT_READ_USES, limitation=SEQUENCING_ENDING))
    g.declare_reviewed_scope(('cells', 'formaldehyde', 'fix_permeabilize', 'gat5_rt', 'rt', 'reverse_transcribe', 'mboi', 'digest', 'preamp_program', 'ligase', 'proximity_ligate', 'facs', 'sort', 'qiagen_protease', 'lyse', 'gat5', 'gat5_7n', 'polymerase', 'preamp', 'transposome', 'tn5', 'tagment', 'sds_stop', 'stop_tagment', 'rna_p7', 'i5', 'pcr_polymerase', 'initial_extension', 'enrich_pcr', 'i7', 'index_pcr', 'other_well_libraries', 'pool_wells', 'ampure', 'pool_select', 'joint_library'), source)
    return g.require_publishable()
