"""Protocol-owned source, molecular workflow and reaction graph."""
from types import SimpleNamespace
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role
import illumina as il
import seqprimers as sp

DEFINITION = SimpleNamespace(
    title='sc-end5-seq',
    doi='10.1101/2021.04.04.438388',
    citation='Moody et al., bioRxiv (2021)',
    summary='Oligo(dT) or random priming followed by 10x template switching retains nucleotide-resolution RNA 5′ ends with cell barcodes and UMIs.',
    endpoint="The insert's genomic 5′ boundary reports a candidate transcription start site; cell barcode and UMI support single-cell counting.",
    notes='01_sc_end5_seq.html',
)
CELL = Segment("Cell barcode", "N" * 16, "cbc", placeholder=True,
               feature=feature("scend5_cell", "cell_barcode", "unknown"))
UMI = Segment("UMI", "N" * 10, "umi", placeholder=True,
              feature=feature("scend5_umi", "umi", "random"))
SAMPLE = Segment("Reference i7", "N" * 8, "cbc", placeholder=True,
                 feature=feature("scend5_i7", "sample_index", "unknown"))
TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a>.'
SUMMARY = DEFINITION.summary
RT_HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
REV_K_BEAD_HANDLE = "CTACACGACGCTCTTCCGATCT"
REV_K_RT_END_PRIMER = "AAGCAGTGGTATCAACGCAGAG"
DT_RT_PRIMER = RT_HANDLE + "T" * 30 + "VN"
SOURCE_OLIGO_EXCEPTIONS = {
    "dt_primer": "Moody v2 Methods, printed lines 349–350, give the whole oligo as "
                 "AAGCAGTGGTATCAACGCAGAGTAC–T(30)–VN. The local selftest expands "
                 "the contiguous source order before comparing. The general guard does not parse T(30).",
}
RANDOM_RT_PRIMER = RT_HANDLE + "N" * 6
# Preprint Methods (v2 PDF text line ~1810): the 13-nt TS-oligo sequence aligned
# against genomic sequence to remove strand invaders.  It is printed as read DNA,
# not as the bead oligo with its terminal ribonucleotides or its 5' portion.
TS_OLIGO_ANALYSIS_3PRIME = "TTTCTTATATGGG"
TS_COPY_EXAMPLE = Segment(
    "Sequenced template-switch interval, analysis orientation",
    TS_OLIGO_ANALYSIS_3PRIME, inferred=True,
    note="Reference used in Moody v2 analysis, lines 438–455. Selected examples can "
         "differ. The precise RT-added bases and bead-oligo boundary remain unassigned.",
)
# Preprint Methods line ~1421-1431: cDNA PCR cycles per variant.
CDNA_PCR_CYCLES = {"sc-end5-dT": 12, "sc-end5-rand": 14}
CAVEAT = (
    "The preprint names the initial 5′ Chromium kit, two distinct RT primers and two "
    "cDNA cycle counts. Official guides CG000086 Rev F and Rev K agree on the relevant "
    "GEX design. The sc-end5 template-switch sequence printed in the preprint matches "
    "the guide's bead TSO. The model follows a fragment that retains the barcode end. "
    "The exact study guide revision, oligo lots, i7 plate wells and index acquisition remain open."
)
KIT_SOURCE = (
    "Moody et al. v2 Methods, native 5′ GEX continuation; 10x CG000086 Rev F, "
    "GEX §§6.1–6.6 and p. 75; CG000086 Rev K oligo appendix, pp. 76 and 78."
)
BEAD_HANDLE = Segment("Bead Read 1 handle", REV_K_BEAD_HANDLE, "r1", inferred=True)
BEAD_PARTS = (BEAD_HANDLE, CELL, UMI, TS_COPY_EXAMPLE)
CDNA_F = Construct((BEAD_HANDLE,), name="Inferred bead-end PN-220106 primer")
CDNA_R = Construct((Segment("RT-end PN-220106", REV_K_RT_END_PRIMER, inferred=True),),
                   name="Inferred RT-end PN-220106 primer")
INDEX_F_SEQUENCE = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"
INDEX_F = Construct((
    Segment("P5 extension", INDEX_F_SEQUENCE[:-13], "p5", inferred=True),
    Segment("Bead-handle contact", INDEX_F_SEQUENCE[-13:], "r1", inferred=True),
), name="Inferred SI-PCR primer PN-220111")
INDEX_R_CONTACT = "GTGACTGGAGTTCAGACGTGT"
INDEX_R = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    SAMPLE,
    Segment("Partial Read 2 arm", INDEX_R_CONTACT, "r2", inferred=True),
), name="Inferred Chromium i7 PN-220103 family")
R2_ADAPTER = Segment("Ligated Read 2 adapter", il.INDEX1_PRIMER, "r2", inferred=True)
R2_STEM = Segment("Read 2 adapter duplex stem", R2_ADAPTER.top[:12], inferred=True)
R2_SHORT_STEM = Segment("Short adapter stem", revcomp(R2_STEM.top), inferred=True)
R2_SHORT_T = Segment("Short adapter 3′ dT", "T", inferred=True)
SEQ_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "R2", "I1"))
READ_LENGTHS = {"Read 1": 75, "Read 2": 75}


def adapter_reference():
    sc = Scene()
    sc.strand("Read 2 adaptor", (
        R2_STEM, Segment("Read 2 continuation", R2_ADAPTER.top[len(R2_STEM):], inferred=True),
    ))
    sc.anneal("Short adaptor", (R2_SHORT_STEM, R2_SHORT_T), to="Read 2 adaptor",
              pair=(R2_SHORT_STEM.name, R2_STEM.name), unpaired=(R2_SHORT_T.name,))
    sc.ligation_end("Short adaptor", R2_SHORT_T.name, kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def indexed_library(precursor, insert):
    reverse = PrimerExtension(precursor, INDEX_R, len(INDEX_R_CONTACT),
                              "The i7 primer binds the ligated Read 2 arm and installs P7 and i7.")
    forward = PrimerExtension(reverse.product("i7-bearing first copy"), INDEX_F, 13,
                              "SI-PCR adds P5 to the copy carrying the bead-derived end.")
    final = Construct((
        Segment("P5 extension", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
        Segment("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
        CELL, UMI, TS_COPY_EXAMPLE, insert,
        Segment("Ligation-derived dA", "A", inferred=True), R2_ADAPTER,
        *complement_segments(INDEX_R.segments[:-1]),
    ), name="Inferred bead-end-retaining 5′ GEX library")
    if not PrimerExtension.matches_reference(forward.product(), final):
        raise ValueError("Both inferred GEX ends must come from the full indexing primer copies")
    return final, reverse, forward


def oligos():
    return (
        "sc-end5-dT RT primer, 5′-" + RT_HANDLE + "-T(30)-VN-3′ (preprint Methods)",
        "sc-end5-rand RT primer, 5′-" + RANDOM_RT_PRIMER + "-3′ (17 µM; preprint Methods)",
        "TS-oligo 3′ sequence used for strand-invader filtering, 5′-…" + TS_OLIGO_ANALYSIS_3PRIME
        + "-3′ (preprint's analysis sequence)",
        "Initial-kit bead oligo reference, 5′-" + REV_K_BEAD_HANDLE + "[CB16][UMI10]TTTCTTATATrGrGrG-3′",
        "cDNA PCR primer reference, 5′-" + CDNA_F.top() + "-3′ and 5′-" + CDNA_R.top() + "-3′",
        "GEX Read 2 adapter reference, 5′-" + R2_ADAPTER.top + "-3′",
        "Index PCR references, 5′-" + INDEX_F.top() + "-3′ and 5′-" + INDEX_R.top() + "-3′",

    )


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    rna = molecule("single-cell RNA in a 10x droplet", (role("poly(A) and non-poly(A) RNA"),))
    dt_rna = graph.input("dt_input", "Single-cell RNA for sc-end5-dT",
                         MaterialKind.BIOLOGICAL, state=rna, primary=True)
    random_rna = graph.input("random_input", "Single-cell RNA for sc-end5-rand",
                             MaterialKind.BIOLOGICAL, state=rna, primary=True)
    platform = graph.input("chromium_5prime_platform",
                           "Chromium 5′ droplet workflow shared by the two preparations",
                           MaterialKind.CONDITION, source=source + "; v2 Methods, native 5′ library construction")
    reviewed = [dt_rna.id, random_rna.id, platform.id]

    def branch(prefix: str, template, primer_label: str, primer_bases: str, label: str):
        tail = primer_bases[len(RT_HANDLE):]
        handle = Segment(primer_label + " handle", RT_HANDLE)
        priming_region = (
            (Segment("poly(dT) tract", tail[:-2]), Segment("VN anchor", tail[-2:], placeholder=True))
            if prefix == "dt" else
            (Segment("random hexamer", tail, placeholder=True),)
        )
        primer_parts = (handle, *priming_region)
        primer = graph.input(prefix + "_primer", primer_label, MaterialKind.OLIGO,
                             state=Construct(primer_parts))
        rt = graph.input(prefix + "_rt_enzyme", "10x template-switching reverse transcriptase",
                         MaterialKind.CATALYST)
        first = graph.product(prefix + "_first_strand", label + " nascent first strand",
                              MaterialKind.MOLECULAR,
                              state=molecule("nascent first strand, 5′→3′", (
                                  *primer_parts, role("reverse-transcribed RNA sequence"))))
        graph.react(prefix + "_rt", "Prime first-strand synthesis with " + primer_label
                    + " in droplets (53 °C, 45 min)",
                    StepKind.REVERSE_TRANSCRIPTION,
                    ((template, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                     (rt, InputRole.CATALYST), (platform, InputRole.CONDITION)), (first,))
        bead = Construct((
            *BEAD_PARTS[:-1],
            Segment("Bead TSO terminal tract", TS_OLIGO_ANALYSIS_3PRIME,
                    note="The guide prints the last three G bases as rG.", inferred=True),
        ), name="Inferred initial-kit 5′ gel-bead oligo")
        bead_tso = graph.input(prefix + "_bead_tso", bead.name, MaterialKind.OLIGO,
                               state=bead, source=KIT_SOURCE, inferred=True)
        insert = role("RNA-derived transcript sequence")
        switched_strand = Construct((
            *primer_parts, insert, *complement_segments(BEAD_PARTS),
        ), name="Inferred switched first-strand cDNA")
        switched = graph.product(
            prefix + "_switched", label + " 5′-end cDNA",
            MaterialKind.MOLECULAR, state=molecule(switched_strand.name, switched_strand.segments),
            chemical_state=switched_strand, inferred=True)
        graph.react(prefix + "_template_switch", "Template-switch at the RNA 5-prime end",
                    StepKind.TEMPLATE_SWITCHING,
                    ((first, InputRole.TEMPLATE), (bead_tso, InputRole.STRUCTURAL),
                     (rt, InputRole.CATALYST)), (switched,))
        reviewed.extend((prefix + "_primer", prefix + "_rt_enzyme", prefix + "_rt",
                         prefix + "_bead_tso", prefix + "_template_switch"))
        cycles = CDNA_PCR_CYCLES[label]
        primer_mix = graph.input(prefix + "_primer_mix", "Initial Chromium Single Cell 5′ kit amplification primer mix",
                                 MaterialKind.OLIGO, source=SOURCE + " (v2 Methods, native 5′ library construction)",
                                 chemical_state={"input_class": "primer mix",
                                                 "scope": "Primer supply for the locally template-switched cDNA; exact kit revision and primer orders unassigned."})
        cdna_primers = graph.product(prefix + "_cdna_primers",
                                     CDNA_F.name, MaterialKind.OLIGO,
                                     state=CDNA_F, source=KIT_SOURCE, inferred=True)
        cdna_primers_rt = graph.product(prefix + "_cdna_primers_rt_end",
                                        CDNA_R.name, MaterialKind.OLIGO,
                                        state=CDNA_R, source=KIT_SOURCE, inferred=True)
        graph.react(prefix + "_primer_inventory", "INFERRED — primer roles within the kit mix",
                    StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),),
                    (cdna_primers, cdna_primers_rt), changes_molecule=False)
        cdna_polymerase = graph.input(prefix + "_cdna_polymerase", "kit cDNA amplification polymerase",
                                      MaterialKind.CATALYST)
        first_copy = PrimerExtension(switched_strand, CDNA_F, len(CDNA_F),
                                     "The bead-end primer copies the switched first strand.")
        amplified_strand = first_copy.product("Inferred amplified 5′ cDNA strand")
        reciprocal_cdna = PrimerExtension(
            amplified_strand, CDNA_R, len(CDNA_R),
            "The RT-end primer binds the first PCR daughter's distal arm.",
        )
        amplified_view = Scene.duplex(
            amplified_strand.segments, label=amplified_strand.name,
            unpaired=tuple(part.name + "'" for part in amplified_strand if part.is_role_token()),
        )
        amplified = graph.product(
            prefix + "_amplified_cdna", label + " amplified 5′-end cDNA",
            MaterialKind.MOLECULAR, state=amplified_view,
            chemical_state=amplified_strand, inferred=True)
        graph.react(prefix + "_cdna_pcr", f"Amplify cDNA with the kit cDNA primer mix ({cycles} cycles)",
                    StepKind.PCR,
                    ((switched, InputRole.TEMPLATE), (cdna_primers, InputRole.STRUCTURAL),
                     (cdna_primers_rt, InputRole.STRUCTURAL), (cdna_polymerase, InputRole.CATALYST)),
                    (amplified,), source=KIT_SOURCE,
                    geometry=StrandPCRGeometry(
                        switched.state,
                        (PCRStrandContact("molecule", cdna_primers.id, CDNA_F, len(CDNA_F)),),
                        "The guide bead primer binds the switched strand. The RT-end primer binds the first daughter."))
        graph.annotate(DetailView(amplified.id, "Inferred bead-end cDNA copy",
                                  first_copy.statement, state=first_copy.rows()))
        graph.annotate(DetailView(amplified.id, "Inferred reciprocal cDNA copy",
                                  reciprocal_cdna.statement, state=reciprocal_cdna.rows()))
        pre_frag_scope = ("Moody et al. v2, lines 354–356, standard continuation. "
                          "10x CG000086 Rev K §§3.2–3.3 and §6.1 comparator.")
        pre_frag_beads = graph.input(prefix + "_pre_fragment_beads",
                                     "SPRIselect for reference post-amplification recovery",
                                     MaterialKind.SELECTION, source=pre_frag_scope)
        cleaned_amp = graph.product(prefix + "_cleaned_amp", "Recovered amplified cDNA",
                                    MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
        cleanup_waste = graph.product(prefix + "_pre_fragment_waste",
                                      "Unretained cleanup material", MaterialKind.WASTE)
        pre_frag_cleanup = prefix + "_pre_fragment_cleanup"
        graph.react(pre_frag_cleanup, "INFERRED — recover the amplified cDNA before fragmentation",
                    StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                       (pre_frag_beads, InputRole.SELECTION)),
                    (cleaned_amp, cleanup_waste), changes_molecule=False, source=pre_frag_scope)
        graph.discard(cleanup_waste, "The guide carries the cleaned cDNA eluate forward.")
        pre_frag_qc = graph.product(prefix + "_pre_fragment_qc", "Guide cDNA quantification aliquot",
                                     MaterialKind.QC, state=cleaned_amp.state)
        pre_frag_kept = graph.product(prefix + "_pre_fragment_kept",
                                       "cDNA retained for standard library construction",
                                       MaterialKind.MOLECULAR, state=cleaned_amp.state, inferred=True)
        pre_frag_allocation = prefix + "_pre_fragment_qc_split"
        graph.react(pre_frag_allocation, "INFERRED — reserve a cDNA quantification aliquot",
                    StepKind.SPLIT, ((cleaned_amp, InputRole.TEMPLATE),),
                    (pre_frag_qc, pre_frag_kept), changes_molecule=False, source=pre_frag_scope)
        graph.mark_terminal(Terminal(pre_frag_qc.id, Disposition.QC,
                                       "Guide analytical material is separate from the retained cDNA."))
        graph.declare_reviewed_scope((pre_frag_beads.id, pre_frag_cleanup, pre_frag_allocation), pre_frag_scope)
        guide_scope = 'Moody et al. v2 Methods, 5′ kit continuation; 10x CG000086 Rev F, §6.1'
        frag_mix = graph.input(prefix + "_fragmentation_mix",
                               "Guide 5′ GEX fragmentation/end-preparation enzyme mix",
                               MaterialKind.CATALYST)
        retained_fragment = Construct((*BEAD_PARTS, insert), name="Inferred retained bead-end fragment")
        prepared = graph.product(prefix + "_gex_prepared",
                                 label + " bead-end-retaining, dA-tailed cDNA reference",
                                 MaterialKind.MOLECULAR, inferred=True, source=guide_scope,
                                 state=dA_tailed_scene(EndPreparedDuplex(
                                     retained_fragment.segments,
                                     five_prime_phosphate=None, overhang_inferred=True)))
        graph.react(prefix + "_gex_end_prep",
                    "INFERRED — fragment and end-prepare cDNA for 5′ GEX library construction",
                    StepKind.FRAGMENTATION,
                    ((pre_frag_kept, InputRole.TEMPLATE), (frag_mix, InputRole.CATALYST)), (prepared,),
                    source=guide_scope)
        construction_source = KIT_SOURCE
        def clean_gex(key, template, label):
            beads = graph.input(key + "_beads", "SPRIselect for the guide workup", MaterialKind.SELECTION)
            retained = graph.product(key + "_eluate", label, MaterialKind.MOLECULAR,
                                     state=template.state, inferred=True)
            excluded = graph.product(key + "_excluded", "Removed size-selection or cleanup fraction",
                                     MaterialKind.WASTE)
            graph.react(key,label,StepKind.CLEANUP,
                        ((template,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                        (retained,excluded),changes_molecule=False,source=construction_source)
            graph.discard(excluded,"Excluded from the guide-reference recovery.")
            graph.declare_reviewed_scope((beads.id,key),construction_source)
            return retained

        upper = clean_gex(
            prefix+"_gex_upper_size_selection", prepared,
            "INFERRED — retain the first 0.6× SPRIselect supernatant",
        )
        selected = clean_gex(
            prefix+"_gex_size_selection", upper,
            "INFERRED — recover the second bead-bound fraction at 0.8× SPRIselect",
        )
        adapter_view = adapter_reference()
        adapter = graph.input(prefix + "_gex_adapter", "5′ GEX Adaptor Mix PN 220026 reference",
                              MaterialKind.ADAPTER, state=adapter_view, inferred=True,
                              source=construction_source)
        ligase = graph.input(prefix + "_gex_ligase", "Guide DNA Ligase PN 220110/220131",
                             MaterialKind.CATALYST, inferred=True, source=construction_source)
        ligation_buffer = graph.input(prefix + "_gex_ligation_buffer", "Guide Ligation Buffer PN 220109",
                                      MaterialKind.CONDITION, inferred=True, source=construction_source)
        ligation_water = graph.input(prefix + "_gex_ligation_water", "Nuclease-free water in the guide ligation mix",
                                     MaterialKind.CONDITION, inferred=True, source=construction_source)
        _, tail = selected.state.strands["top"].segs[-2:]
        ligated_top = Construct((*retained_fragment, tail, R2_ADAPTER),
                                name="Inferred ligated bead-end cDNA")
        ligated_state = Scene()
        ligated_state.strand("top", ligated_top.segments, label=ligated_top.name)
        bottom = selected.state.strands["bottom"].segs
        ligated_state.anneal(
            "bottom", (R2_SHORT_STEM, R2_SHORT_T, *bottom),
            to="top", pair=(bottom[0].name, insert.name),
            unpaired=tuple(part.name for part in bottom if part.is_role_token()) + (bottom[-1].name,),
            label="Opposite fragment strand joined to the short adapter arm",
        )
        ligated_state.junction("top", tail.name, R2_ADAPTER.name, "Read 2 arm ligation")
        ligated_state.junction("bottom", R2_SHORT_T.name, bottom[0].name, "Short adapter arm ligation")
        ligated = graph.product(prefix+"_gex_ligated",ligated_top.name,
                                state=ligated_state,chemical_state=ligated_top,
                                kind=MaterialKind.MOLECULAR,inferred=True)
        donor, = adapter.state.overhangs
        recipient = next(end for end in selected.state.overhangs if end.strand == "top")
        graph.react(prefix+"_gex_ligation","INFERRED — attach the 5′ GEX Read 2 arm",StepKind.LIGATION,
                    ((selected,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
                     (ligation_buffer,InputRole.CONDITION),(ligation_water,InputRole.CONDITION)),
                    (ligated,),geometry=AdapterLigationGeometry.known(
                        "cohesive", selected.state, adapter.state,
                        contact_pairs=((donor, recipient),),
                        statement="Rev K shows the dT/dA contact and attached Read 2 arm on the retained fragment."),
                    source=construction_source)
        clean_ligated = clean_gex(prefix+"_gex_ligation_cleanup",ligated,"INFERRED — recover the ligated cDNA")
        index = graph.input(prefix+"_i7_primer", INDEX_R.name, MaterialKind.OLIGO,
                            state=INDEX_R, source=KIT_SOURCE, inferred=True)
        si = graph.input(prefix + "_si_stock", INDEX_F.name,
                         MaterialKind.OLIGO, state=INDEX_F, inferred=True, source=construction_source)
        stock = graph.input(prefix + "_index_master_mix", "Guide Amplification Master Mix (PN-220125)",
                            MaterialKind.MOLECULAR, inferred=True, source=construction_source)
        water = graph.input(prefix + "_index_water", "Guide nuclease-free water",
                            MaterialKind.MOLECULAR, inferred=True, source=construction_source)
        premix = graph.product(prefix + "_index_premix", "Guide prepared sample-index PCR mix",
                               MaterialKind.MOLECULAR, inferred=True)
        graph.react(prefix + "_prepare_index_mix", "INFERRED — prepare the index PCR mix",
                    StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (si, InputRole.STRUCTURAL),
                                       (water, InputRole.STRUCTURAL)), (premix,),
                    changes_molecule=False, source=construction_source)
        opposing = graph.product(prefix + "_opposing_primer", "SI-PCR primer in the prepared mix",
                                 MaterialKind.OLIGO, state=INDEX_F, inferred=True)
        pol = graph.product(prefix + "_index_polymerase", "Polymerase in the prepared mix",
                            MaterialKind.CATALYST, inferred=True)
        mix_components = graph.product(prefix + "_index_mix_components",
                                       "Other components and water in the prepared mix",
                                       MaterialKind.MOLECULAR, inferred=True)
        graph.react(prefix + "_index_mix_inventory", "INFERRED — identify PCR mix contributions",
                    StepKind.GENERIC, ((premix, InputRole.TEMPLATE),),
                    (opposing, pol, mix_components), changes_molecule=False,
                    source=construction_source)
        graph.declare_reviewed_scope((si.id, stock.id, water.id, prefix + "_prepare_index_mix",
                                      prefix + "_index_mix_inventory"), construction_source)
        final, first_index_copy, reciprocal_copy = indexed_library(ligated_top, insert)
        indexed = graph.product(prefix + "_indexed", label + " indexed PCR product",
                                MaterialKind.MOLECULAR, state=final, inferred=True)
        graph.react(prefix+"_gex_index_pcr","INFERRED — complete both library ends by index PCR",StepKind.PCR,
                    ((clean_ligated,InputRole.TEMPLATE),(index,InputRole.STRUCTURAL),
                     (opposing,InputRole.STRUCTURAL),(pol,InputRole.CATALYST),
                     (mix_components,InputRole.STRUCTURAL)),(indexed,),
                    geometry=StrandPCRGeometry(
                        clean_ligated.state,
                        (PCRStrandContact("top", index.id, INDEX_R, len(INDEX_R_CONTACT)),),
                        "The indexed reverse primer pairs with the ligated Read 2 arm. The SI-PCR "
                        "primer uses the first daughter to complete the opposing P5 end."),
                    source=construction_source)
        graph.annotate(DetailView(indexed.id, "Inferred first indexed copy",
                                  first_index_copy.statement, state=first_index_copy.rows()))
        graph.annotate(DetailView(indexed.id, "Inferred reciprocal indexed copy",
                                  reciprocal_copy.statement, state=reciprocal_copy.rows()))
        graph.declare_reviewed_scope((adapter.id, ligase.id, ligation_buffer.id, ligation_water.id,
                                      prefix+"_gex_ligation",index.id,opposing.id,
                                      pol.id,prefix+"_gex_index_pcr"),construction_source)
        recovery_scope = "Moody et al. v2 delegated 5′ kit continuation; 10x CG000086 Rev F, §6.6 comparator"
        beads = graph.input(prefix + "_post_index_beads", "SPRIselect beads in the GEX kit reference",
                            MaterialKind.SELECTION, source=recovery_scope, inferred=True)
        recovered = graph.product(prefix + "_post_index_eluate", "Recovered indexed library",
                                  MaterialKind.LIBRARY, state=final, inferred=True)
        excluded = graph.product(prefix + "_post_index_excluded", "Fractions excluded by size selection",
                                 MaterialKind.WASTE, inferred=True)
        graph.react(prefix + "_post_index_cleanup",
                    "INFERRED — recover the size-selected library after indexing",
                    StepKind.CLEANUP, ((indexed, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, excluded), source=recovery_scope)
        graph.discard(excluded, "Excluded by the reference double-sided size selection")
        graph.declare_reviewed_scope((beads.id, prefix + "_post_index_cleanup"), recovery_scope)
        qc_source = "Moody et al. v2 Methods, PDF expository lines 1449–1457"
        size_sample = graph.product(prefix + "_library_qc", label + " analytical Bioanalyzer sample",
                                     MaterialKind.QC, state=final)
        quantity_sample = graph.product(prefix + "_library_quantitation",
                                         label + " analytical KAPA sample", MaterialKind.QC, state=final)
        library = graph.product(prefix + "_library", label + " retained library for sequencing",
                                MaterialKind.LIBRARY, state=final)
        graph.react(prefix + "_qc_allocation", "Allocate indexed library material for size QC and quantification",
                    StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (size_sample, quantity_sample, library),
                    changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(size_sample.id, Disposition.QC, "Bioanalyzer size profiling; aliquot size unassigned."))
        graph.mark_terminal(Terminal(quantity_sample.id, Disposition.QC, "KAPA library quantification; aliquot size unassigned."))
        graph.declare_reviewed_scope((prefix + "_fragmentation_mix", prefix + "_gex_end_prep"), guide_scope)
        graph.sequence(library, SequencingPlan(
            library=final, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
            read_lengths=READ_LENGTHS, unassigned_roles=("Index 1 (i7)",),
            read_uses={"Read 1": "include", "Read 2": "include"},
            limitation=("The inferred kit architecture gives an eight-base i7 reference window. "
                        "The selected index member, exact historical kit revision and acquired index cycles remain open."),
        ))
        reviewed.extend((prefix + "_primer_mix", prefix + "_primer_inventory",
                         prefix + "_cdna_primers", prefix + "_cdna_primers_rt_end", prefix + "_cdna_polymerase",
                         prefix + "_cdna_pcr", prefix + "_qc_allocation", prefix + "_library"))

    branch("dt", dt_rna, "oligo(dT) RT primer", DT_RT_PRIMER, "sc-end5-dT")
    branch("random", random_rna, "random-hexamer RT primer", RANDOM_RT_PRIMER, "sc-end5-rand")
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
