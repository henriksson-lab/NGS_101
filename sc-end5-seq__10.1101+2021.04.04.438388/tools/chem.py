"""Protocol-owned source, molecular workflow and reaction graph."""
from types import SimpleNamespace
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

DEFINITION = SimpleNamespace(
    title='sc-end5-seq',
    doi='10.1101/2021.04.04.438388',
    citation='Moody et al., bioRxiv (2021)',
    summary='Oligo(dT) or random priming followed by 10x template switching retains nucleotide-resolution RNA 5′ ends with cell barcodes and UMIs.',
    endpoint="The insert's genomic 5′ boundary reports a candidate transcription start site; cell barcode and UMI support single-cell counting.",
    notes='01_sc_end5_seq.html',
)
CELL = role("cell barcode; original bead implementation unassigned", tag="cbc",
            molecular_feature=feature("scend5_cell", "cell_barcode", "unknown"))
UMI = role("UMI; original bead implementation unassigned", tag="umi",
           molecular_feature=feature("scend5_umi", "umi", "unknown"))
SAMPLE = role("i7 sample index; selected well and length unassigned", tag="cbc",
              molecular_feature=feature("scend5_i7", "sample_index", "unknown"))
PAYLOAD = (CELL, UMI, role("RNA 5-prime insert"))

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
TS_FIRST_STRAND_EXAMPLE = Segment(
    "Complementary switched first-strand interval",
    revcomp(TS_COPY_EXAMPLE.top), inferred=True, note=TS_COPY_EXAMPLE.note,
)
# Preprint Methods line ~1421-1431: cDNA PCR cycles per variant.
CDNA_PCR_CYCLES = {"sc-end5-dT": 12, "sc-end5-rand": 14}
CAVEAT = ("The preprint prints both sc-end5 RT primers. Its nearby ACATrGrGrG "
          "template-switch oligo belongs to the sc-end3-dT control, not the sc-end5 "
          "gel bead; for sc-end5 analysis the preprint prints only the 13-nt TS-oligo "
          "3′ sequence TTTCTTATATGGG (as DNA). Library steps after cDNA PCR are "
          "delegated to the kit guide. Rev F gives a historical 5′ GEX end-preparation reference and "
          "Rev K gives same-kit bead architecture, "
          "but the experiment's exact kit revision and chosen i7 well are unresolved. "
          "The local PCR reference matches depend on the indicated handle copies. "
          "The reported run used 75-base paired reads on a HiSeq 2500.")
FINAL_LIBRARY = Construct([role("5′ kit library end; implementation unassigned"), *PAYLOAD,
                           SAMPLE, role("i7-primer-derived opposite library end")],
                          name="sc-end5 source-limited kit endpoint")
SEQ_PRIMERS = ()
FINAL_CAPTION = DEFINITION.endpoint
SEQUENCING_INTRO = DEFINITION.endpoint
READ_LENGTHS = {"Read 1": 75, "Read 2": 75}
SEQUENCING_ENDING = DEFINITION.endpoint
SEQUENCING_UNAVAILABLE = "The original kit revision and selected i7 well are not identified by the preprint. The later guide's primer placement is a comparator, not proof of the experiment's exact run."

def oligos():
    return (
        "sc-end5-dT RT primer, 5′-" + RT_HANDLE + "-T(30)-VN-3′ (preprint Methods)",
        "sc-end5-rand RT primer, 5′-" + RANDOM_RT_PRIMER + "-3′ (17 µM; preprint Methods)",
        "TS-oligo 3′ sequence used for strand-invader filtering, 5′-…" + TS_OLIGO_ANALYSIS_3PRIME
        + "-3′ (printed as DNA read sequence; full bead oligo and ribonucleotides not printed)",
    )


def primer_reference(primer_bases, copied_handle, label):
    template = Segment(label, copied_handle, inferred=True)
    primer = Segment("Rev K cDNA PCR primer", primer_bases)
    view = Scene()
    view.strand("copy reference", [template])
    view.anneal("guide primer", [primer], to="copy reference",
                pair=(primer.name, template.name))
    return view


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    final = FINAL_LIBRARY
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
        bead_tso = graph.input(prefix + "_bead_tso", "cell-barcode/UMI gel-bead template-switch oligo",
                               MaterialKind.OLIGO)
        switched = graph.product(
            prefix + "_switched", label + " 5-prime-end cDNA",
            MaterialKind.MOLECULAR,
            state=molecule("INFERRED — switched first-strand cDNA", (
                *primer_parts, role("transcript cDNA"), TS_FIRST_STRAND_EXAMPLE,
                UMI, CELL, role("copied bead handle; sequence unassigned")),))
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
                                     "bead-oligo-end primer class", MaterialKind.OLIGO,
                                     inferred=True)
        cdna_primers_rt = graph.product(prefix + "_cdna_primers_rt_end",
                                        "RT-primer-end primer class", MaterialKind.OLIGO,
                                        inferred=True)
        graph.react(prefix + "_primer_inventory", "INFERRED — primer roles within the kit mix",
                    StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),),
                    (cdna_primers, cdna_primers_rt), changes_molecule=False)
        cdna_polymerase = graph.input(prefix + "_cdna_polymerase", "kit cDNA amplification polymerase",
                                      MaterialKind.CATALYST)
        cDNA_interior = Segment("Transcript cDNA interior", "X" * 24,
                                  placeholder=True, inferred=True)
        opposite_interior = Segment("Complementary cDNA interior", "x" * 24,
                                    placeholder=True, inferred=True)
        amplified_view = Scene()
        amplified_view.strand("selected cDNA", (CELL, UMI, TS_COPY_EXAMPLE,
                                                 cDNA_interior),
                              label="INFERRED — one amplified 5′-end cDNA")
        amplified_view.anneal("opposite strand", [opposite_interior, TS_FIRST_STRAND_EXAMPLE],
                               to="selected cDNA",
                               pair=(opposite_interior.name, cDNA_interior.name),
                               label="Paired cDNA interior; termini and kit primer sites unassigned")
        amplified = graph.product(
            prefix + "_amplified_cdna", label + " amplified 5-prime-end cDNA",
            MaterialKind.MOLECULAR, state=amplified_view)
        graph.react(prefix + "_cdna_pcr", f"Amplify cDNA with the kit cDNA primer mix ({cycles} cycles)",
                    StepKind.PCR,
                    ((switched, InputRole.TEMPLATE), (cdna_primers, InputRole.STRUCTURAL),
                     (cdna_primers_rt, InputRole.STRUCTURAL), (cdna_polymerase, InputRole.CATALYST)), (amplified,),
                    geometry=PCRGeometry.unavailable(
                        switched.state,
                        reason="The preprint names the kit cDNA primer mix. This model has not assigned the original kit-specific primer sequences or footprints on the switched cDNA; the two end components remain inferred."))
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
        prepared = graph.product(prefix + "_gex_prepared",
                                 label + " fragmented, end-repaired and dA-tailed cDNA reference",
                                 MaterialKind.MOLECULAR, inferred=True, source=guide_scope,
                                 state=dA_tailed_scene(EndPreparedDuplex(
                                     (Segment("Fragmented transcript cDNA", "N" * 8, placeholder=True),),
                                     five_prime_phosphate=False, overhang_inferred=True)))
        graph.react(prefix + "_gex_end_prep",
                    "INFERRED — fragment and end-prepare cDNA for 5′ GEX library construction",
                    StepKind.FRAGMENTATION,
                    ((pre_frag_kept, InputRole.TEMPLATE), (frag_mix, InputRole.CATALYST)), (prepared,),
                    source=guide_scope)
        construction_source = "Moody et al. v2 delegated 5′ kit continuation; 10x CG000086 Rev K §§6.2–6.5 comparator"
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
        adapter_view = Scene()
        adapter_view.strand("5′ GEX kit adapter", [role("Guide Adaptor Mix PN 220026; native strands unassigned")])
        adapter = graph.input(prefix + "_gex_adapter", "5′ GEX Adaptor Mix PN 220026 reference",
                              MaterialKind.ADAPTER, state=adapter_view, inferred=True,
                              source=construction_source)
        ligase = graph.input(prefix + "_gex_ligase", "Guide DNA Ligase PN 220110/220131",
                             MaterialKind.CATALYST, inferred=True, source=construction_source)
        ligation_buffer = graph.input(prefix + "_gex_ligation_buffer", "Guide Ligation Buffer PN 220109",
                                      MaterialKind.CONDITION, inferred=True, source=construction_source)
        ligation_water = graph.input(prefix + "_gex_ligation_water", "Nuclease-free water in the guide ligation mix",
                                     MaterialKind.CONDITION, inferred=True, source=construction_source)
        insert, tail = selected.state.strands["top"].segs
        ligated_state = Scene()
        ligated_state.strand(
            "top", [role("unassigned adapter-proximal interval"), insert, tail,
                    role("unassigned historical adaptor junction")],
            label="INFERRED — selected cDNA and carried dA after adapter ligation",
        )
        bottom = selected.state.strands["bottom"].segs
        ligated_state.anneal("bottom", bottom, to="top",
                             pair=(bottom[0].name, insert.name), unpaired=(bottom[-1].name,),
                             label="Retained opposing fragment strand and its original dA")
        ligated_state.note("top", "Both dA additions remain part of the end-prepared fragments "
                           "shown in this class. The exact adapter junctions are unassigned.")
        ligated = graph.product(prefix+"_gex_ligated","Adapter-ligated cDNA",MaterialKind.MOLECULAR,
                                state=ligated_state,inferred=True)
        graph.react(prefix+"_gex_ligation","INFERRED — ligate the GEX library adapter",StepKind.LIGATION,
                    ((selected,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
                     (ligation_buffer,InputRole.CONDITION),(ligation_water,InputRole.CONDITION)),
                    (ligated,),geometry=AdapterLigationGeometry.unavailable(
                        "Rev K §6.3 identifies the Adaptor Mix after selection of the end-prepared cDNA. "
                        "The reference stock and retained cDNA are separate inputs. Native adapter "
                        "strands and the sealed junction remain open.",
                        selected.state, adapter.state), source=construction_source)
        clean_ligated = clean_gex(prefix+"_gex_ligation_cleanup",ligated,"INFERRED — recover the ligated cDNA")
        index = graph.input(prefix+"_i7_primer","i7 sample-index primer; selected well unresolved",MaterialKind.OLIGO)
        si = graph.input(prefix + "_si_stock", "Guide SI-PCR Primer (PN-220111)",
                         MaterialKind.OLIGO, inferred=True, source=construction_source)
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
                                 MaterialKind.OLIGO, inferred=True)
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
        indexed = graph.product(prefix + "_indexed", label + " i7-assigned PCR product",
                                MaterialKind.MOLECULAR, state=final)
        graph.react(prefix+"_gex_index_pcr","INFERRED — index-amplify the ligated GEX library",StepKind.PCR,
                    ((clean_ligated,InputRole.TEMPLATE),(index,InputRole.STRUCTURAL),
                     (opposing,InputRole.STRUCTURAL),(pol,InputRole.CATALYST),
                     (mix_components,InputRole.STRUCTURAL)),(indexed,),
                    geometry=PCRGeometry.unavailable(clean_ligated.state,
                        reason="Native junctions and indexed-primer binding sites are unresolved."),
                    source=construction_source)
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
        graph.sequence(library, SequencingPlan(library=final, acquired_roles=("Read 1", "Read 2"),
            read_lengths={"Read 1": 75, "Read 2": 75},
            limitation=label + ": HiSeq 2500 paired 75-base reads are source-stated; original primer sites, i7 well and acquired index cycles remain unassigned in this model."))
        reviewed.extend((prefix + "_primer_mix", prefix + "_primer_inventory",
                         prefix + "_cdna_primers", prefix + "_cdna_primers_rt_end", prefix + "_cdna_polymerase",
                         prefix + "_cdna_pcr", prefix + "_qc_allocation", prefix + "_library"))

    branch("dt", dt_rna, "oligo(dT) RT primer", DT_RT_PRIMER, "sc-end5-dT")
    branch("random", random_rna, "random-hexamer RT primer", RANDOM_RT_PRIMER, "sc-end5-rand")
    graph.annotate(DetailView(
        "dt_cdna_pcr", "INFERRED — Rev K primer on the copied bead handle",
        "This reference applies to either branch if RT copies the same bead handle "
        "shown in the later guide. The study's exact kit revision remains open.",
        primer_reference(REV_K_BEAD_HANDLE, revcomp(REV_K_BEAD_HANDLE), "copied bead handle"),
    ))
    graph.annotate(DetailView(
        "dt_cdna_pcr", "INFERRED — Rev K primer on the copied RT-primer handle",
        "This contact requires a complementary strand that reaches the shared "
        "RT-primer handle. That copy and its occupied site remain unresolved in both branches.",
        primer_reference(
            REV_K_RT_END_PRIMER, revcomp(RT_HANDLE[:len(REV_K_RT_END_PRIMER)]),
            "copied RT-primer interval",
        ),
    ))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
