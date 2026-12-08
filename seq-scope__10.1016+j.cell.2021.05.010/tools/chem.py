"""Source-owned protocol definition and reaction graph.

Authority: Cho et al., Cell 184:3559 (2021), PMC8238917 JATS (published author
manuscript), STAR Methods lines 211-285 (seed library, 1st-Seq, HDMI-array
processing, tissue, RT, second strand, library PCR) and analysis lines 341-343.
"""
from __future__ import annotations

from dataclasses import replace

from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal, Disposition)
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import role
import seqscope_chem as sc
from seqscope_chem import oligos as seqscope_oligos

SOURCE_LABEL = "Cho et al., Cell (2021)"
DOI = "10.1016/j.cell.2021.05.010"
AUTHORITY = f"{SOURCE_LABEL}, PMC8238917 STAR Methods; doi:{DOI}"

SEQUENCING = (
    "1st-Seq: the HDMI-DraI seed is clustered on a MiSeq v3 flow cell and read single-end "
    "with the custom Read1-DraI primer (25 cycles for HDMI-DraI, 37 for HDMI32-DraI); the run "
    "stops after Read 1 and the flow cell is retrieved. 2nd-Seq: the PCR library is read "
    "paired-end (100–150 bp; Illumina and BGI platforms) with the TruSeq primers. Read 1 "
    "gives the HDMI (the first 20 bases for HDMI-DraI, 30 for HDMI32-DraI, matched to the "
    "reverse complement of the 1st-Seq read); the first 9 bases of Read 2 are the random-"
    "primer UMI, followed by transcript sequence. The i7 read length is not stated.")

FINAL_LIBRARY, SEQ_PRIMERS = sc.final_library()
FIRST_READ_TR1_BASES = 5
FIRST_READ_CYCLES = len(sc.HDMI20) + FIRST_READ_TR1_BASES

TITLE = 'Seq-Scope — flow-cell spatial transcriptomics'
NOTES = '01_seq_scope.html'
SOURCE = AUTHORITY
SUMMARY = (
    "In the selected HDMI-DraI20 route, the first run reads the flow-cell cluster "
    "barcodes in 25 cycles to map capture sites. The expression library uses paired "
    "reads. The first 20 bases of Read 1 give the spatial barcode. The first nine "
    "bases of Read 2 give the random-primer UMI, followed by transcript-derived "
    "sequence. The selected run's exact mate lengths and i7 acquisition are unassigned."
)
CAVEAT = 'On-instrument bridge amplification/linearization remains an explicit gap. Native RNA, anchored DNA, SBS daughters, copied second strands and original primers remain separate populations. The final library is derived from printed primers, not used as the incoming PCR template. HDMI32 and EcoRI/UMI-array alternatives are not expanded in this graph. RNA hydrolysis and DNA exonuclease digestion do not themselves constitute physical removal.'
FINAL_CAPTION = 'Printed-oligo-derived final library reference: HDMI20 is spatial identity, N9 is random-primer-derived UMI, and the 8-mer i7 is a sample index. Original primer phosphorothioate bonds stay on native primer lineages; copying their bases does not copy their chemical bonds.'
SEQUENCING_INTRO = SEQUENCING
SEQUENCING_ENDING = 'Bottom-tile first-run HDMI reads are reverse-complemented into the whitelist; destroyed top tiles are physically lost at disassembly. The first 20 bases of raw Read 1 supply the HDMI; the first nine bases of raw Read 2 supply the random-primer UMI. Analysis copies that UMI into the Read 1 record and trims poly(A) from Read 2 before alignment. Second-run paired reads are 100–150 bases. Exact lengths and i7 acquisition remain unassigned for the selected run.'
oligos = seqscope_oligos


def seed_parts():
    return [Segment('source seed P7',sc.SEED_5P),Segment('source seed TR1',sc.TR1),
            sc._hdmi('seqscope_hdmi20',sc.HDMI20),Segment('source HR1',sc.HR1),
            Segment('capture dT30',sc.POLYT+sc.DRAI[:3])]


def eluted_reference():
    """PCR-eligible N9 daughter; any farther extension is left symbolic."""
    return Construct([
        *complement_segments(sc.second_strand_duplex().segments[1:]),
        role("possible further copied seed 5′ region; extension extent unassigned"),
    ], "Representative eluted N9-primed strand")


def native(stage):
    scene=Scene()
    if stage=='seed':
        scene.strand('seed',[*seed_parts(),Segment('remaining DraI half',sc.DRAI[3:]),Segment('DraI adapter',sc.DRAI_ADAPTER),Segment('source P5rc',sc.SEED_3P)],label='native IDT ssDNA seed; not completed transcript library')
    elif stage in ('clusters','decoded','cut','trimmed','array','captured','hybrid','cleared','first','second'):
        parts=seed_parts()
        has_read1_daughter = stage in ('decoded', 'cut', 'trimmed')
        if has_read1_daughter:
            _, tr1, hdmi, *_ = parts
            read_window = [Segment('decoded TR1 bases', tr1.top[-FIRST_READ_TR1_BASES:]), hdmi]
            parts[1:3] = [replace(tr1, top=tr1.top[:-FIRST_READ_TR1_BASES]), *read_window]
        if stage in ('clusters','decoded'):parts += [Segment('remaining DraI half',sc.DRAI[3:]),Segment('DraI adapter',sc.DRAI_ADAPTER),Segment('source P5rc',sc.SEED_3P)]
        if stage in ('hybrid','cleared','first','second'):parts += [role('DNA extension copied from captured RNA; length/sequence variable')]
        scene.strand('anchored_DNA',parts,label='P7-bound cluster DNA; original capture lineage remains attached')
        if has_read1_daughter:
            # The article reports the entire HDMI and five TR1 bases. The primer
            # starts at HR1 and spans the oligo-dT and DraI site before cleavage.
            primer_start = next(i for i, seg in enumerate(parts) if seg.name == 'source HR1')
            primer_template = parts[primer_start:-1] if stage == 'decoded' else parts[primer_start:]
            primer = complement_segments(primer_template)
            primer_bases = ''.join(seg.top for seg in primer)
            retained_primer = (sc.READ1_DRAI if stage == 'decoded'
                               else sc.READ1_DRAI[-len(primer_bases):])
            if primer_bases != retained_primer:
                raise ValueError('printed Read1-DraI primer differs from the seed contact')
            daughter = [*primer, *complement_segments(read_window)]
            scene.anneal('SBS_daughter', [replace(seg, inferred=True) for seg in daughter],
                         to='anchored_DNA', pair=("source HR1'", 'source HR1'),
                         label='INFERRED — representative first-read daughter; HDMI and five TR1 bases copied')
        if stage in ('clusters','decoded'):
            scene.strand('other_cluster_lineages',[role('possible native seed/other cluster strands; attachment, linearization and recovery unresolved')])
        if stage in ('cut','trimmed'):
            scene.strand('cleaved_ends',[role('released DraI-adapter/P5rc ends plus possible ExoI hydrolysates until actual wash')])
        if stage in ('captured','hybrid','cleared'):
            scene.strand('RNA',[role('original tissue mRNA body; RNA nucleotides'),role('RNA polyA hybridized to capture dT')],label='independent RNA template; not covalently joined to array DNA')
        if stage=='second':
            scene.strand('second_DNA',list(eluted_reference()),label='PCR-eligible N9-primed DNA daughter reference; original surface DNA remains separate')
        scene.strand('residuals',[role('possible unextended DNA, unbound RNA/oligos or hydrolysis products; class-specific recovery unresolved')])
    elif stage=='rna':
        scene.strand('RNA',[role('tissue mRNA'),role('polyA RNA')],label='released tissue RNA plus possible other tissue polymers')
    elif stage=='eluted':
        scene.strand('eluted_DNA',list(eluted_reference()),label='eluted single-stranded daughter reference; further extension extent and recovery unresolved')
        scene.strand('residuals',[role('possible detached DNA/free oligos; class-specific recovery unresolved')])
    elif stage in ('pcr1','pcr2'):
        con=sc.pcr1_product() if stage=='pcr1' else FINAL_LIBRARY
        # Native product classes remain separate; final canonical read reference is not a PCR input.
        scene.strand('daughter_one',list(con),label='amplified DNA strand; copied bases do not inherit original primer PS bonds')
        scene.strand('daughter_two',complement_segments(list(con)),label='independent complementary amplified DNA')
        scene.strand('originals',[role('possible original incoming DNA, originalPS-primers and off-target products; class recoveries unresolved')])
        scene.strand('PS_incorporated_daughters',[role('DNA molecules directly incorporating original PCR primers retain their two3′ phosphorothioate bonds; copied lineages do not inherit those bonds')])
    return scene


def _strip(seq):
    return seq.replace("*", "")


def _cleanup(graph, reviewed, ident, label, template, selection_label, kept_label,
             waste_label, waste_reason, state=None, kind=StepKind.CLEANUP,
             material=MaterialKind.MOLECULAR, chemical_state=None):
    matrix = graph.input(ident + "_matrix", selection_label, MaterialKind.SELECTION)
    kept = graph.product(ident + "_kept", kept_label, material,
                         state=state if state is not None else template.state,
                         chemical_state=chemical_state)
    waste = graph.product(ident + "_waste", waste_label, MaterialKind.WASTE)
    graph.react(ident, label, kind,
                ((template, InputRole.TEMPLATE), (matrix, InputRole.SELECTION)),
                (kept, waste))
    graph.discard(waste, waste_reason)
    reviewed.extend((ident + "_matrix", ident))
    return kept


def _local_graph():
    graph = ProtocolGraph(TITLE, authority=AUTHORITY)
    r = []
    exact = sc.graph_states()
    seed = graph.input("seed", "HDMI-DraI ssDNA seed library (IDT Ultramer)",
                       MaterialKind.OLIGO, state=native("seed"), primary=True)
    flow_cell = graph.input("flow_cell", "MiSeq v3 flow cell",
                            MaterialKind.CONDITION)
    loaded = graph.product("loaded_seed", "HDMI-DraI seed delivered to the flow cell",
                           MaterialKind.MOLECULAR, state=seed.state)
    graph.react("load_hdmi_seed", "Load 100 pM HDMI-DraI seed onto the MiSeq",
                StepKind.GENERIC, ((seed, InputRole.TEMPLATE), (flow_cell, InputRole.CONDITION)),
                (loaded,), changes_molecule=False)
    cluster_source = "Cho et al. published PMC8238917, Results on 1st-Seq and STAR Methods cluster generation"
    cluster_reagents = graph.input("cluster_reagents", "MiSeq solid-phase amplification catalyst",
                                 MaterialKind.CATALYST, source=cluster_source)
    clusters = graph.product("clusters", "HDMI clusters on the MiSeq flow cell",
                             MaterialKind.MOLECULAR,
                             state=native("clusters"))
    graph.react("cluster", "Generate clusters by solid-phase amplification on the MiSeq",
                StepKind.EXTENSION, ((loaded, InputRole.TEMPLATE),
                                     (cluster_reagents, InputRole.CATALYST)), (clusters,),
                source=cluster_source,
                reason="The loaded seed is copied on the flow-cell surface. The actual "
                       "bridge, strand-selection intermediates and reagent formulation remain unassigned.")
    read1_drai = graph.input("read1_drai", "Read1-DraI custom Read 1 primer", MaterialKind.OLIGO,
                             state=exact["read1_drai"])
    sbs = graph.input("first_seq_sbs", "MiSeq v3 SBS polymerase and reagents (manual mode, 25 cycles single end, no re-synthesis)",
                      MaterialKind.CATALYST)
    decoded = graph.product("decoded", "coordinate-decoded clusters with Read1-DraI duplex",
                            MaterialKind.MOLECULAR,
                            state=native("decoded"))
    coordinates = graph.product("first_seq_coordinates", "First sequencing base calls and tile coordinates",
                                MaterialKind.QC)
    graph.react("first_seq", "1st-Seq: read the HDMI with Read1-DraI",
                StepKind.EXTENSION,
                ((clusters, InputRole.TEMPLATE), (read1_drai, InputRole.STRUCTURAL),
                 (sbs, InputRole.CATALYST)), (decoded,coordinates))
    graph.mark_terminal(Terminal(coordinates.id, Disposition.QC,
                                 "Bottom-tile calls are used for the spatial barcode whitelist."))
    retrieved = graph.product("retrieved_flow_cell", "Retrieved flow cell with decoded clusters",
                              MaterialKind.MOLECULAR, state=decoded.state)
    graph.react("retrieve_flow_cell", "Retrieve the flow cell after the first read",
                StepKind.GENERIC, ((decoded, InputRole.TEMPLATE),),
                (retrieved,), changes_molecule=False)
    wash = graph.input("pre_drai_water", "Nuclease-free water for three flow-cell washes",
                       MaterialKind.CONDITION)
    washed = graph.product("washed_flow_cell", "Washed flow cell with decoded clusters",
                           MaterialKind.MOLECULAR, state=retrieved.state)
    wash_waste = graph.product("pre_drai_wash_waste", "Flow-cell water washes", MaterialKind.WASTE)
    graph.react("wash_before_drai", "Wash the retrieved flow cell three times",
                StepKind.CLEANUP, ((retrieved, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (washed, wash_waste), changes_molecule=False)
    graph.discard(wash_waste, "Removed before DraI, with composition and carryover unassigned")
    drai = graph.input("drai", "DraI (NEB R0129), 1× CutSmart, 37 °C overnight", MaterialKind.CATALYST)
    cut = graph.product("drai_cut", "clusters with exposed 3′ oligo-dT", MaterialKind.MOLECULAR,
                        state=native("cut"))
    graph.react("drai_digest", "DraI cleavage leaves the oligo(dT) tract on the attached strand",
                StepKind.DIGESTION,
                ((washed, InputRole.TEMPLATE), (drai, InputRole.CATALYST)), (cut,))
    exo1 = graph.input("exo1_array", "Exonuclease I (NEB M2903), 37 °C 45 min", MaterialKind.CATALYST)
    trimmed = graph.product("exo1_array_kept", "Read1-DraI-protected HDMI strands",
                            MaterialKind.MOLECULAR, state=native("trimmed"))
    graph.react("exo1_array_digest", "Exo I removes non-specific ssDNA", StepKind.DIGESTION,
                ((cut, InputRole.TEMPLATE), (exo1, InputRole.CATALYST)), (trimmed,))
    naoh = graph.input("naoh_array", "water, 3× 0.1 N NaOH 5 min, 0.1 M Tris pH 7.5, water washes",
                       MaterialKind.CONDITION)
    array = graph.product("hdmi_array", "single-stranded HDMI-array (oligo-dT 3′ ends)",
                          MaterialKind.MOLECULAR, state=native("array"))
    primer_waste = graph.product("read1_drai_removed", "wash fractions: SBS primer/daughters, cleaved ends and hydrolysates",
                                 MaterialKind.WASTE)
    graph.react("denature_array", "The Read1-DraI strand washes away, exposing the capture DNA",
                StepKind.STRAND_SEPARATION,
                ((trimmed, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)), (array, primer_waste))
    graph.discard(primer_waste, "Physically removed by water/NaOH/Tris washes; digestion alone was not a discard.")
    disassembly=graph.input("disassembly_condition","source flow-cell disassembly and water removal of glass/debris",MaterialKind.CONDITION)
    bottom=graph.product("bottom_array","retained bottom HDMI tiles",MaterialKind.MOLECULAR,state=array.state)
    top=graph.product("top_array_lost","destroyed top tiles plus glass/debris",MaterialKind.WASTE)
    graph.react("disassemble","Expose bottom array; top tiles physically destroyed",StepKind.SPLIT,((array,InputRole.TEMPLATE),(disassembly,InputRole.CONDITION)),(bottom,top))
    graph.discard(top,"Source states top tiles destroyed at disassembly; first-run coordinate whitelist subsequently uses bottom tiles only.")
    array=bottom
    tissue = graph.input("tissue", "10 µm fresh-frozen section on the disassembled HDMI-array, "
                         "4% formaldehyde, H&E imaging", MaterialKind.BIOLOGICAL)
    release = graph.input("rna_release", "collagenase I 37 °C 20 min, then 1 mg/mL pepsin in 0.1 M HCl 37 °C 10 min",
                          MaterialKind.CONDITION)
    rna = graph.product("released_rna", "poly(A) RNA released from the fixed section",
                        MaterialKind.MOLECULAR, state=native("rna"))
    graph.react("release_rna", "Release RNA from the fixed tissue over the array",
                StepKind.PERMEABILIZATION,
                ((tissue, InputRole.TEMPLATE), (release, InputRole.CONDITION)), (rna,))
    captured = graph.product("captured", "tissue poly(A) RNA hybridized to oligo-dT",
                             MaterialKind.MOLECULAR,
                             state=native("captured"))
    graph.react("capture", "Tissue RNA hybridizes to the array oligo(dT)",
                StepKind.HYBRIDIZATION,
                ((array, InputRole.TEMPLATE), (rna, InputRole.STRUCTURAL)), (captured,))
    rt = graph.input("maxima", "Maxima H− RT, Ficoll PM-400, actinomycin D, 42 °C overnight",
                     MaterialKind.CATALYST)
    hybrid = graph.product("rt_hybrid", "surface cDNA:RNA hybrid", MaterialKind.MOLECULAR,
                           state=native("hybrid"))
    graph.react("reverse_transcribe", "The array oligo(dT) extends along the captured RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((captured, InputRole.TEMPLATE), (captured, InputRole.SELF_PRIMER),
                 (rt, InputRole.CATALYST)), (hybrid,))
    exo1b = graph.input("exo1_tissue", "Exonuclease I, 37 °C 45 min", MaterialKind.CATALYST)
    extended = graph.product("exo1_tissue_kept", "RNA-hybridized cDNA strands",
                             MaterialKind.MOLECULAR, state=native("hybrid"))
    graph.react("exo1_tissue_digest", "Exo I removes DNA not hybridized with mRNA",
                StepKind.DIGESTION,
                ((hybrid, InputRole.TEMPLATE), (exo1b, InputRole.CATALYST)), (extended,))
    pk = graph.input("proteinase_k", "tissue digestion buffer with proteinase K, 37 °C 40 min",
                     MaterialKind.CATALYST)
    cleared = graph.product("tissue_cleared", "array cDNA:RNA after tissue removal",
                            MaterialKind.MOLECULAR, state=native("cleared"))
    graph.react("digest_tissue", "Digest the tissue from the array", StepKind.DEPROTEINIZATION,
                ((extended, InputRole.TEMPLATE), (pk, InputRole.CATALYST)), (cleared,))
    naoh2 = graph.input("naoh_rna", "water, 3× 0.1 N NaOH 5 min, Tris, water washes",
                        MaterialKind.CONDITION)
    first = graph.product("first_strand", "single-stranded surface cDNA", MaterialKind.MOLECULAR,
                          state=native("first"))
    rna_waste = graph.product("rna_removed", "NaOH/water wash RNA products, digested tissue and DNA hydrolysates", MaterialKind.WASTE)
    graph.react("strip_rna", "The RNA washes away while the first cDNA stays attached", StepKind.STRAND_SEPARATION,
                ((cleared, InputRole.TEMPLATE), (naoh2, InputRole.CONDITION)), (first, rna_waste))
    graph.discard(rna_waste, "removed by NaOH washes")
    random_primer = graph.input("random_primer", "TruSeq Read2-conjugated N9 random primer (IDT)",
                                MaterialKind.OLIGO,state=Construct([Segment("Read2 random-primer handle",sc.TR2_RANDOM[:-9]),Segment("nativeN9", "N"*9, feature=feature("seqscope_random_primer_umi","umi","random"))],"native randomprimer"))
    klenow = graph.input("klenow", "Klenow fragment (3′→5′ exo−), NEBuffer 2, 37 °C 2 h",
                         MaterialKind.CATALYST)
    duplex = graph.product("second_strand", "surface cDNA paired with random-primed second strand",
                           MaterialKind.MOLECULAR, state=native("second"))
    graph.react("second_strand_synthesis", "Random-primed second-strand synthesis on the array",
                StepKind.EXTENSION,
                ((first, InputRole.TEMPLATE), (random_primer, InputRole.STRUCTURAL),
                 (klenow, InputRole.CATALYST)), (duplex,))
    washed = _cleanup(graph, r, "wash_unbound", "Wash away DNA not bound to the array",
                      duplex, "three water washes", "array-bound second-strand duplexes",
                      "unbound primers and unanchored products", "washed off before elution")
    naoh3 = graph.input("naoh_elute", "2× 30 µL 0.1 N NaOH, 5 min per elution",
                        MaterialKind.CONDITION)
    eluted = graph.product("eluted", "eluted second strand", MaterialKind.MOLECULAR,
                           state=native("eluted"), chemical_state=eluted_reference())
    surface = graph.product("surface_left", "array-anchored first-strand cDNA", MaterialKind.WASTE, state=native("first"))
    graph.react("elute_second_strand", "The N9-primed copy leaves the array",
                StepKind.STRAND_SEPARATION,
                ((washed, InputRole.TEMPLATE), (naoh3, InputRole.CONDITION)), (eluted, surface))
    graph.discard(surface, "remains attached to the HDMI-array, which is not used further")
    neutralizer = graph.input("elution_neutralizer", "Potassium acetate and water for neutralization and volume adjustment",
                              MaterialKind.CONDITION)
    neutralized = graph.product("neutralized_eluate", "Neutralized second-strand eluate for bead cleanup",
                                 MaterialKind.MOLECULAR, state=eluted.state, chemical_state=eluted.chemical_state)
    graph.react("neutralize_eluate", "Neutralize the pooled second-strand eluate and adjust its volume",
                StepKind.GENERIC,
                ((eluted, InputRole.TEMPLATE), (neutralizer, InputRole.CONDITION)),
                (neutralized,), changes_molecule=False)
    graph.declare_reviewed_scope((neutralizer.id, "neutralize_eluate"),
                                 "Cho et al. STAR Methods, PMC8238917 JATS lines 273–275")
    purified = _cleanup(graph, r, "ampure_18", "AMPure XP 1.8× cleanup", neutralized,
                        "AMPure XP 1.8×, 40 µL elution", "purified second strand",
                        "AMPure supernatant", "not bound by the beads",
                        state=neutralized.state.rows(), chemical_state=neutralized.chemical_state)
    pcr1_source = "Cho et al. STAR Methods, PMC8238917 JATS lines 275–279"
    volume = graph.input("pcr1_volume", "40 µL recovered second-strand eluate for the 100 µL PCR",
                         MaterialKind.CONDITION, source=pcr1_source)
    pcr1_template = graph.product("pcr1_template", "Recovered 40 µL second-strand input in PCR 1",
                                  MaterialKind.MOLECULAR,state=purified.state,
                                  chemical_state=purified.chemical_state)
    graph.react("transfer_pcr1_template", "Transfer the recovered second-strand eluate to PCR 1",
                StepKind.GENERIC,((purified,InputRole.TEMPLATE),(volume,InputRole.CONDITION)),
                (pcr1_template,),changes_molecule=False,source=pcr1_source)
    graph.declare_reviewed_scope((volume.id,"transfer_pcr1_template"),pcr1_source)
    kapa = graph.input("kapa_pcr1", "KAPA HiFi HotStart ReadyMix, 13–15 cycles", MaterialKind.CATALYST)
    f1 = graph.input("pcr1_forward", "first-round forward primer (3′ phosphorothioates)",
                     MaterialKind.OLIGO, state=exact["pcr1_forward"])
    r1 = graph.input("pcr1_reverse", "first-round reverse primer (3′ phosphorothioates)",
                     MaterialKind.OLIGO, state=exact["pcr1_reverse"])
    first = PrimerExtension(pcr1_template.chemical_state, f1.state, len(sc.PCR1_FORWARD),
                            "The first forward primer binds the copied TR1 site on the eluted N9 strand.")
    forward_copy = first.product("Representative PCR1 forward copy")
    forward_scene = Scene()
    forward_scene.strand("forward copy", list(forward_copy))
    copied = graph.product("pcr1_forward_copy", forward_copy.name, MaterialKind.MOLECULAR,
                           state=forward_scene, chemical_state=forward_copy)
    graph.react("copy_pcr1_forward", "Extend the forward primer on the eluted strand",
                StepKind.EXTENSION, ((pcr1_template, InputRole.TEMPLATE), (f1, InputRole.STRUCTURAL),
                                     (kapa, InputRole.CATALYST)), (copied,), geometry=first)
    reverse = PrimerExtension(forward_copy, r1.state, len(sc.PCR1_REVERSE),
                              "The first reverse primer can bind after copying the N9 primer's Read 2 handle.")
    reverse_copy = reverse.product("Representative PCR1 reverse copy")
    verified_core = Construct(complement_segments(reverse_copy.segments),
                              name="Representative paired precursor of first-round amplification")
    pcr1_reference = sc.pcr1_product()
    if not PrimerExtension.matches_reference(verified_core, pcr1_reference):
        raise ValueError("first-round sequence or identifier order differs from the checked copies")
    copied_pair = graph.product("pcr1_reverse_copy", "Reverse PCR1 copy on the first copied strand",
                                MaterialKind.MOLECULAR,
                                state=native("pcr1"), chemical_state=reverse_copy)
    graph.react("copy_pcr1_reverse", "Extend the reverse primer on the first copy",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                                     (kapa, InputRole.CATALYST)), (copied_pair,), geometry=reverse)
    paired = graph.product("pcr1_paired", "Paired precursor with both first-round sites",
                           MaterialKind.MOLECULAR,
                           state=copied_pair.state, chemical_state=verified_core)
    founder_source = "Published Seq-Scope STAR Methods PCR1 and verified source primer copies"
    graph.react("identify_pcr1_duplex", "Identify the paired precursor created by the two copies",
                StepKind.GENERIC, ((copied_pair, InputRole.TEMPLATE),), (paired,),
                changes_molecule=False, source=founder_source)
    graph.declare_reviewed_scope(("identify_pcr1_duplex",), founder_source)
    geometry1 = PCRGeometry.exact(
        paired.chemical_state, PCRPrimer("PCR1 forward", sc.PCR1_FORWARD), PCRPrimer("PCR1 reverse", sc.PCR1_REVERSE),
        statement="Paired sites on the representative first-round duplex derived from the two copies.")
    graph.annotate(DetailView(paired.id, "Both first-round PCR sites", geometry1.statement, state=geometry1.rows()))
    pcr1 = graph.product("pcr1", "first-round PCR product", MaterialKind.MOLECULAR,
                         state=native("pcr1"), chemical_state=pcr1_reference)
    graph.react("pcr1_amplify", "Continue first-round library PCR",
                StepKind.PCR, ((paired, InputRole.TEMPLATE), (f1, InputRole.STRUCTURAL),
                               (r1, InputRole.STRUCTURAL), (kapa, InputRole.CATALYST)),
                (pcr1,), geometry=geometry1)
    pcr1_clean = _cleanup(graph, r, "ampure_12", "AMPure XP 1.2× cleanup", pcr1,
                          "AMPure XP 1.2×", "purified first-round product",
                          "AMPure supernatant", "not bound by the beads")
    pcr2_template=graph.product("pcr2_template","10µl2nM PCR1 physical aliquot",MaterialKind.MOLECULAR,state=pcr1_clean.state,
                                 chemical_state=pcr1_reference)
    remainder=graph.product("pcr1_remainder","unsampled PCR1 preparation",MaterialKind.MOLECULAR,state=pcr1_clean.state)
    aliquot=graph.input("pcr2_aliquot_condition","source10µl of2nM first-round product",MaterialKind.CONDITION)
    graph.react("aliquot_pcr2","Allocate template for indexing PCR",StepKind.SPLIT,((pcr1_clean,InputRole.TEMPLATE),(aliquot,InputRole.CONDITION)),(pcr2_template,remainder))
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"Physical unsampled preparation; downstream fate unspecified, not assumed discarded."))
    kapa2 = graph.input("kapa_pcr2", "KAPA HiFi HotStart ReadyMix, 8–9 cycles, 10 µL of 2 nM template",
                        MaterialKind.CATALYST)
    f2 = graph.input("pcr2_forward", "second-round P5 forward primer", MaterialKind.OLIGO,
                     state=exact["pcr2_forward"])
    r2 = graph.input("pcr2_reverse", "second-round P7 / 8-mer index reverse primer",
                     MaterialKind.OLIGO,state=Construct([Segment("sourceP7",sc.PCR2_REVERSE_5P),Segment("source8merindex","N"*8,feature=feature("seqscope_i7","sample_index","unknown")),Segment("sourceRead2andPS3end",sc.PCR2_REVERSE_3P,note="Two phosphorothioate bonds before terminal G,A on original primer; not copied as chemical bonds")],"native indexed reverse primer"))
    geometry2 = PCRGeometry.exact(
        pcr1_reference, PCRPrimer("PCR2 forward", sc.PCR2_FORWARD),
        PCRPrimer("PCR2 indexed reverse", r2.state.top()),
        statement="The source primers bind the PCR1 reference within the physical cleaned aliquot.")
    graph.annotate(DetailView(pcr2_template.id, "Indexing primer sites on the PCR1 precursor",
                              geometry2.statement, state=geometry2.rows()))
    library = graph.product("pcr2", "indexed Seq-Scope library", MaterialKind.LIBRARY,
                            state=native("pcr2"))
    graph.react("pcr2_amplify", "Second-round indexing PCR", StepKind.PCR,
                ((pcr2_template, InputRole.TEMPLATE), (f2, InputRole.STRUCTURAL),
                 (r2, InputRole.STRUCTURAL), (kapa2, InputRole.CATALYST)), (library,),
                geometry=geometry2)
    gel = _cleanup(graph, r, "gel_select", "Gel selection retains the 400–850 bp library", library,
                   "agarose gel, Zymoclean Gel DNA Recovery", "400–850 bp library",
                   "out-of-range gel products", "outside the excised 400–850 bp window",
                   kind=StepKind.SELECTION, material=MaterialKind.LIBRARY)
    final = _cleanup(graph, r, "ampure_final", "AMPure XP 0.6–0.7× cleanup", gel,
                     "AMPure XP 0.6–0.7×", "final Seq-Scope library",
                     "AMPure supernatant", "not bound by the beads",
                     material=MaterialKind.LIBRARY)
    pool_source = "Published Seq-Scope STAR Methods, Second-round library PCR, PMC8238917 line 281"
    peers = graph.input("other_indexed_libraries", "Other indexed libraries in the reported sequencing pool",
                        MaterialKind.LIBRARY, source=pool_source)
    pooled = graph.product("pooled_seqscope_library", "Seq-Scope library pool for paired-end sequencing",
                           MaterialKind.LIBRARY, state=final.state, inferred=final.inferred)
    graph.react("pool_expression_libraries", "Pool indexed expression libraries for sequencing",
                StepKind.POOL, ((final, InputRole.TEMPLATE),(peers, InputRole.TEMPLATE)), (pooled,),
                changes_molecule=False, source=pool_source)
    graph.declare_reviewed_scope((peers.id, "pool_expression_libraries", pooled.id), pool_source)
    acquisition_source = "Author GEO GSM5212845 and linked SRA SRX10457009, wild-type mouse colon"
    device = graph.input("expression_hiseq4000", "HiSeq 4000 for the selected colon expression library",
                         MaterialKind.CONDITION, source=acquisition_source)
    submitted = graph.product("submitted_expression_library", "Seq-Scope expression pool at acquisition",
                              MaterialKind.LIBRARY, state=pooled.state, inferred=pooled.inferred)
    graph.react("submit_expression_pool", "Submit the expression library pool to the HiSeq 4000",
                StepKind.GENERIC, ((pooled, InputRole.TEMPLATE), (device, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((device.id, "submit_expression_pool", submitted.id), acquisition_source)
    graph.sequence(submitted, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
                                         acquired_roles=("Read 1", "Read 2"),
                                         unassigned_roles=("Index 1 (i7)",),
                                         limitation=SEQUENCING_ENDING +
                                         " GEO GSM5212845/SRX10457009 identifies nine paired-end "
                                         "HiSeq 4000 runs from the wild-type mouse colon second "
                                         "sequencing. Their spot totals do not determine the loaded "
                                         "index or the two individual read lengths. Companion libraries "
                                         "remain unassigned.",
                                         read_uses={"Read 1": "extract",
                                                    "Read 2": "extract_then_include"}))
    graph.annotate(SourceDiscrepancy(
        "seed", "Seed end labels differ from the printed bases",
        (SourceClaim("STAR Methods, Generation of Seed HDMI-oligo Library (PMC8238917 JATS line 217)",
                     "backbone: (P5 sequence) (TR1) (HDMI) (HR1) (Oligo-dT) (DraI) (DraI-adapter) (P7 sequence)"),
         SourceClaim("Same section, HDMI-DraI and HDMI32-DraI sequences (JATS lines 221–225)",
                     "5′ CAAGCAGAAGACGGCATACGAGAT … GTGTAGATCTCGGTGGTCGCCGTATCATT 3′, i.e. the "
                     "Illumina P7 adapter and the reverse complement of P5")),
        "Segments are named for their bases (P7 adapter at the 5′ end, P5 complement at the 3′ "
        "end); the printed bases are used unchanged.",
        "The label/base identity is computed against the canonical Illumina sequences.",
        "The paper may label the ends by their side in the final library (TR1 side = P5 after "
        "PCR); it does not say so."))
    r.extend(("disassembly_condition","disassemble","pcr2_aliquot_condition","aliquot_pcr2","seed", "flow_cell",
              "load_hdmi_seed", "cluster_reagents", "cluster", "read1_drai", "first_seq_sbs", "first_seq",
              "retrieve_flow_cell", "pre_drai_water", "wash_before_drai",
              "drai", "drai_digest", "exo1_array", "exo1_array_digest", "naoh_array",
              "denature_array", "tissue", "rna_release", "release_rna", "capture", "maxima",
              "reverse_transcribe", "exo1_tissue", "exo1_tissue_digest", "proteinase_k",
              "digest_tissue", "naoh_rna", "strip_rna", "random_primer", "klenow",
              "second_strand_synthesis", "naoh_elute", "elute_second_strand", "kapa_pcr1",
              "pcr1_forward", "pcr1_reverse", "copy_pcr1_forward", "copy_pcr1_reverse", "pcr1_amplify", "kapa_pcr2", "pcr2_forward",
              "pcr2_reverse", "pcr2_amplify", "ampure_final_kept"))
    graph.declare_reviewed_scope(r, AUTHORITY)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph()
