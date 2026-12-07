"""Protocol-owned source, molecular workflow and reaction graph."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role

DEFINITION = SimpleNamespace(
    title='spinDrop',
    doi='10.1038/s41467-023-40322-w',
    citation='De Jonghe et al., Nature Communications (2023)',
    summary='Fluorescence sorting enriches occupied inDrop-v3 droplets before a second device picoinjects reverse-transcription reagent.',
    endpoint='The inDrop-v3 barcode read identifies cell and molecule; the insert read reports the transcript 3′ end.',
    notes='01_spindrop.html',
)
CELL = role("inDrop-v3 cell-barcode architecture; not yet declared", tag="cbc",
            molecular_feature=feature("spindrop_cell", "cell_barcode", "unknown"))
UMI = role("inDrop-v3 UMI; length not yet declared", tag="umi",
           molecular_feature=feature("spindrop_umi", "umi", "unknown"))
SAMPLE = role("inDrop-v3 library index architecture; not yet declared", tag="cbc",
              molecular_feature=feature("spindrop_library_index", "sample_index", "unknown"))
PAYLOAD = (CELL, UMI, role("3-prime transcript insert"))
BEAD_METHOD = "https://doi.org/10.1038/nprot.2016.154"
BA19 = "B" + "A" * 19  # Zilionis Reagent Setup and bead synthesis step 71.
CAPTURE_TRACT = Segment("inferred oligo(dT) tract", revcomp(BA19[1:]), inferred=True)
CAPTURE_ANCHOR = Segment("inferred 3′ anchor (A/C/G)", "V", placeholder=True, inferred=True)
BEAD_PRIMER = (CELL, UMI, CAPTURE_TRACT, CAPTURE_ANCHOR)

TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a>.'
SUMMARY = ("The reported NextSeq run uses 61/8/8/14 cycles. In the opening sorted droplets, "
           "UV has released the bead primers before heat treatment. Picoinjected reagents "
           "then copy polyadenylated RNA with the released primers.")
CAVEAT = (f'The bead primer’s 3′ anchoring tract is inferred from the cited <a href="{BEAD_METHOD}">Zilionis bead synthesis protocol</a>. '
          'The whole v3 oligo and barcode arrangement remain open. UV releases the bead primer before picoinjection. '
          'The cited inDrop protocol supports an inferred amplification and recovery route. The v3 primer identities remain unassigned.')
FINAL_LIBRARY = Construct([role("inDrop-v3 library end; not yet declared"), *PAYLOAD,
                           SAMPLE, role("inDrop-v3 opposite library end; not yet declared")],
                          name="spinDrop inherited library endpoint roles")
SEQ_PRIMERS = ()
FINAL_CAPTION = DEFINITION.endpoint
SEQUENCING_INTRO = DEFINITION.endpoint
READ_LENGTHS = {"Read 1": 61, "Index 1 (i7)": 8, "Index 2 (i5)": 8, "Read 2": 14}
SEQUENCING_ENDING = DEFINITION.endpoint
SEQUENCING_UNAVAILABLE = "The source-stated 61/8/8/14 acquired cycles are retained; the implementation-specific inDrop-v3 primers and identifier geometry remain unassigned in this model."

def oligos():
    return ()


def _droplet_population_state(label, cell_role, primer_label):
    """Cellular material and bead-primer species occupy separate rows."""
    sc = Scene()
    sc.strand("cellular material", [role(cell_role)], label=label+": cellular material")
    sc.strand("barcode primer", list(BEAD_PRIMER), label=primer_label)
    return sc


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    final = FINAL_LIBRARY
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    inputs = graph.input(
        "cells_and_microgels", "fluorescently labelled cells and inDrop-v3 microgels",
        MaterialKind.BIOLOGICAL,
        state=_droplet_population_state("cell and inDrop-v3 microgel",
            "cell or nucleus", "microgel-bound barcode/UMI primer"), primary=True)
    sorting = graph.input("fads_gate", "occupied/viable/target fluorescence gates",
                          MaterialKind.SELECTION)
    selected = graph.product("selected_droplets", "selected occupied droplets",
                             MaterialKind.MOLECULAR,
                             state=_droplet_population_state("selected droplet",
                                 "selected cell", "microgel-bound barcode/UMI primer"))
    rejected = graph.product("rejected_droplets", "empty, damaged or unwanted droplets",
                             MaterialKind.WASTE)
    graph.react("sort_droplets", "INFERRED bead primer end — co-encapsulate and fluorescence-sort droplets",
                StepKind.SELECTION,
                ((inputs, InputRole.TEMPLATE), (sorting, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "fails the inline fluorescence selection gates")
    lysis_hold = graph.input("lysis_hold", "25-minute incubation at 23 °C in the collection chamber",
                             MaterialKind.CONDITION)
    lysed = graph.product("lysed_droplets", "Selected droplets with cellular lysate and bead-bound primers",
                         MaterialKind.MOLECULAR,
                         state=_droplet_population_state(
                             "lysed selected droplet", "cellular lysate", "microgel-bound barcode/UMI primer"))
    graph.react("lyse_droplets", "Incubate the collected droplets for lysis", StepKind.CHEMICAL_CONVERSION,
                ((selected, InputRole.TEMPLATE), (lysis_hold, InputRole.CONDITION)), (lysed,))
    uv = graph.input("uv_release", "7-minute UV exposure after the lysis hold", MaterialKind.CONDITION)
    released = graph.product("released_primers", "Selected droplets with solubilized bead primers",
                             MaterialKind.MOLECULAR,
                             state=_droplet_population_state(
                                 "lysed selected droplet", "cellular lysate", "UV-released barcode/UMI primer"))
    graph.react("release_primers", "INFERRED bead primer end — release the bound primers by UV",
                StepKind.CHEMICAL_CONVERSION,
                ((lysed, InputRole.TEMPLATE), (uv, InputRole.CONDITION)), (released,))
    heat = graph.input("heat_treatment", "droplet heat-treatment condition",
                       MaterialKind.CONDITION)
    treated = graph.product("treated_droplets", "heat-treated selected droplets",
                            MaterialKind.MOLECULAR, state=released.state)
    graph.react("heat_treat", "Heat-treat selected droplets (70°C, 10 min), then chill", StepKind.THERMAL_TREATMENT,
                ((released, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (treated,), changes_molecule=False)
    reviewed = ["cells_and_microgels", "fads_gate", "sort_droplets",
                "lysis_hold", "lyse_droplets", "heat_treatment", "heat_treat",
                "uv_release", "release_primers"]
    # The released bead primer is already present before RT mix injection.
    rt_mix = graph.input("rt_mix", "Picoinjected First Strand Buffer, MgCl2, DTT, RNaseOUT and SuperScript III", MaterialKind.CONDITION)
    injected = graph.product("rt_injected", "selected droplets after RT-mix picoinjection", MaterialKind.MOLECULAR, state=treated.state)
    graph.react("picoinject", "Picoinject RT solution into lysate droplets at 1:1 flow ratio", StepKind.GENERIC,
                ((treated, InputRole.TEMPLATE), (rt_mix, InputRole.CONDITION)), (injected,), changes_molecule=False)
    rt_template = graph.product("library_rt_template", "RNA template within injected droplets",
                                MaterialKind.MOLECULAR, state=injected.state)
    rt_primer = graph.product("library_rt_primer", "UV-released bead primer carried in those droplets",
                              MaterialKind.OLIGO,
                              state=Construct(list(BEAD_PRIMER), name="Released barcode and UMI primer"))
    rt = graph.product("library_rt_enzyme", "SuperScript III carried in the injected solution",
                       MaterialKind.CATALYST)
    graph.react("identify_rt_components", "Identify the co-present template, released primer and injected enzyme",
                StepKind.GENERIC, ((injected, InputRole.TEMPLATE),), (rt_template, rt_primer, rt),
                changes_molecule=False, source=source)
    cdna = graph.product("library_cdna", "barcoded first-strand cDNA after picoinjection", MaterialKind.MOLECULAR,
        state=Construct([*BEAD_PRIMER, role("captured transcript cDNA")], name="spinDrop first-strand cDNA roles"))
    graph.react("library_rt", "INFERRED capture tract — reverse-transcribe 2 h at 50 °C, then 70 °C 15 min", StepKind.REVERSE_TRANSCRIPTION,
                ((rt_template, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (cdna,))
    recovery_source = "Zilionis et al., Nature Protocols 2017, Introduction and droplet breaking"
    break_mix = graph.input("post_rt_recovery", "Reference inDrop droplet-breaking and phase recovery",
                            MaterialKind.SELECTION, inferred=True, source=recovery_source)
    recovered = graph.product("pooled_first_strand", "Recovered pool of separately barcoded first strands",
                              MaterialKind.MOLECULAR, state=cdna.state, inferred=True)
    separated = graph.product("emulsion_fraction", "Separated emulsion fraction",
                              MaterialKind.WASTE, inferred=True)
    graph.react("recover_first_strand", "INFERRED inherited inDrop — break droplets and recover cDNA",
                StepKind.CLEANUP, ((cdna, InputRole.TEMPLATE), (break_mix, InputRole.SELECTION)),
                (recovered, separated), changes_molecule=False, source=recovery_source)
    graph.discard(separated, "Excluded by droplet breaking and recovery; molecular carryover remains unassigned.")
    graph.declare_reviewed_scope((break_mix.id, "recover_first_strand"), recovery_source)
    duplex_source = "Zilionis et al. (2017), Nature Protocols, steps 138–140"
    second_strand_mix = graph.input("reference_second_strand_mix",
        "Reference NEBNext mRNA second-strand enzyme mixture",
        MaterialKind.CATALYST, inferred=True, source=duplex_source)
    second_strand_buffer = graph.input("reference_second_strand_buffer",
        "Second-strand synthesis buffer from the same reference module",
        MaterialKind.CONDITION, inferred=True, source=duplex_source)
    paired = Scene()
    paired.strand("first cDNA strand", [*BEAD_PRIMER, role("captured transcript cDNA")],
                  label="INFERRED — representative first cDNA strand")
    copied_tract = Segment("reference second-strand oligo(dA) tract", revcomp(CAPTURE_TRACT.top),
                           inferred=True)
    paired.anneal("second-strand window", [copied_tract], to="first cDNA strand",
                  pair=(copied_tract.name, CAPTURE_TRACT.name),
                  label="INFERRED — local second-strand window")
    duplex = graph.product("reference_second_strand", "Representative double-stranded cDNA",
                            MaterialKind.MOLECULAR, state=paired, inferred=True)
    graph.react("synthesize_reference_second_strand",
                "INFERRED inherited inDrop — synthesize the complementary cDNA strand",
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE),
                                     (second_strand_mix, InputRole.CATALYST),
                                     (second_strand_buffer, InputRole.CONDITION)),
                (duplex,), source=duplex_source)
    graph.declare_reviewed_scope((second_strand_mix.id, second_strand_buffer.id,
                                  "synthesize_reference_second_strand"), duplex_source)
    ivt_source = 'Cited Zilionis et al. Nature Protocols inDrop workflow, steps 141–143; spinDrop Methods line 293'
    t7 = graph.input('ivt_polymerase', 'T7 RNA polymerase in inherited inDrop reference',
                     MaterialKind.CATALYST, inferred=True, source=ivt_source)
    rntps = graph.input('ivt_rntps', 'RNA nucleotide supply in the inherited IVT stock',
                        MaterialKind.MOLECULAR, inferred=True, source=ivt_source)
    ivt_products = Scene()
    ivt_products.strand('amplified RNA', [CELL, UMI, role('RNA copied from selected cDNA')],
                        label='INFERRED — released amplified RNA')
    ivt_products.strand('retained cDNA', [role('Promoter-bearing ds cDNA remains in IVT mixture')],
                        label='INFERRED — original cDNA template class')
    transcribed = graph.product('ivt_mixture', 'Amplified RNA and template cDNA during inherited IVT',
                                MaterialKind.MOLECULAR, state=ivt_products, inferred=True)
    graph.react('reference_ivt', 'INFERRED inherited inDrop — transcribe amplified RNA',
                StepKind.TRANSCRIPTION, ((duplex, InputRole.TEMPLATE), (t7, InputRole.CATALYST),
                                         (rntps, InputRole.STRUCTURAL)), (transcribed,), source=ivt_source)
    graph.declare_reviewed_scope((t7.id, rntps.id, 'reference_ivt'), ivt_source)
    post_ivt_source = "spinDrop Methods line 293; cited Zilionis et al. 2017, step 143"
    bead_workup = graph.input("reference_post_ivt_beads", "AMPure RNA recovery from the delegated reference",
                              MaterialKind.SELECTION, source=post_ivt_source, inferred=True)
    rna_view = Scene()
    rna_view.strand("amplified RNA", ivt_products.strands["amplified RNA"].segs,
                    label="INFERRED — recovered amplified RNA; purity and yield unassigned")
    purified_rna = graph.product("reference_recovered_arna", "Recovered amplified RNA for library preparation",
                                 MaterialKind.MOLECULAR, state=rna_view, inferred=True)
    wash_fraction = graph.product("reference_post_ivt_waste", "Separated bead-workup fractions",
                                  MaterialKind.WASTE, inferred=True)
    graph.react("recover_reference_arna", "INFERRED inherited inDrop — recover amplified RNA after IVT",
                StepKind.CLEANUP, ((transcribed, InputRole.TEMPLATE),
                                   (bead_workup, InputRole.SELECTION)),
                (purified_rna, wash_fraction), source=post_ivt_source)
    graph.declare_reviewed_scope((bead_workup.id, "recover_reference_arna"), post_ivt_source)
    graph.discard(wash_fraction, "Reference bead wash/flowthrough; exact molecular partition unassigned.")
    fragmentation_source = "spinDrop Methods line 293; cited Zilionis et al. 2017, steps 146–150"
    fragmentation_mix = graph.input(
        "reference_rna_fragmentation_mix", "Zinc-ion RNA fragmentation reagents in the inDrop reference",
        MaterialKind.CONDITION, source=fragmentation_source, inferred=True)
    fragments = Scene()
    fragments.strand("fragmented amplified RNA", (role("variable interval of the amplified RNA"),),
                     label="INFERRED — heterogeneous fragments; endpoints and feature retention vary")
    fragmented_rna = graph.product(
        "reference_fragmented_arna", "Fragmented amplified RNA",
        MaterialKind.MOLECULAR, state=fragments, inferred=True)
    graph.react("fragment_reference_arna", "INFERRED inherited inDrop — fragment amplified RNA",
                StepKind.FRAGMENTATION, ((purified_rna, InputRole.TEMPLATE),
                                         (fragmentation_mix, InputRole.CONDITION)),
                (fragmented_rna,), source=fragmentation_source)
    stop_beads = graph.input(
        "reference_fragmentation_workup", "STOP mix with AMPure beads in the inDrop reference",
        MaterialKind.SELECTION, source=fragmentation_source, inferred=True)
    recovered_fragments = graph.product(
        "reference_recovered_arna_fragments", "Recovered aRNA fragments for random-primed RT",
        MaterialKind.MOLECULAR, state=fragments, inferred=True)
    removed = graph.product(
        "reference_fragmentation_removed", "Separated bead-workup fractions",
        MaterialKind.WASTE, inferred=True)
    graph.react("recover_reference_arna_fragments",
                "INFERRED inherited inDrop — stop fragmentation and recover RNA fragments",
                StepKind.CLEANUP, ((fragmented_rna, InputRole.TEMPLATE),
                                   (stop_beads, InputRole.SELECTION)),
                (recovered_fragments, removed), source=fragmentation_source)
    graph.discard(removed, "Reference bead wash and flowthrough; composition unassigned.")
    graph.declare_reviewed_scope(
        (fragmentation_mix.id, "fragment_reference_arna", stop_beads.id,
         "recover_reference_arna_fragments"), fragmentation_source)
    library_rt_source = "spinDrop published Methods line 293; cited Zilionis et al. 2017, steps 151–156"
    random_primer = graph.input("reference_library_rt_primer", "inDrop random-priming oligo class",
                                MaterialKind.OLIGO, source=library_rt_source, inferred=True)
    reverse_transcriptase = graph.input("reference_library_rt", "InDrop reference reverse transcriptase",
                                       MaterialKind.CATALYST, source=library_rt_source, inferred=True)
    cdna_view = Scene()
    cdna_view.strand("copied cDNA", (role("copied aRNA interval; primer and transcript boundaries open"),),
                     label="INFERRED inDrop-reference cDNA from recovered amplified RNA")
    retained_rna = recovered_fragments.state.strands["fragmented amplified RNA"]
    cdna_view.strand("amplified RNA template", retained_rna.segs,
                     label="Separate retained RNA template in the RT mixture")
    copied_cdna = graph.product("reference_library_cdna", "Random-primed library cDNA and companion RNA",
                         MaterialKind.MOLECULAR, state=cdna_view, inferred=True)
    graph.react("reference_library_copy", "INFERRED inherited inDrop — copy recovered aRNA fragments",
                StepKind.REVERSE_TRANSCRIPTION,
                ((recovered_fragments, InputRole.TEMPLATE), (random_primer, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (copied_cdna,), source=library_rt_source)
    reserve = graph.product("reference_library_backup", "InDrop pre-PCR cDNA backup",
                            MaterialKind.MOLECULAR, state=copied_cdna.state, inferred=True)
    processing = graph.product("reference_library_processing", "RT-product aliquot for bead cleanup",
                               MaterialKind.MOLECULAR, state=copied_cdna.state, inferred=True)
    graph.react("reference_library_allocate", "INFERRED inherited inDrop — separate the pre-PCR backup",
                StepKind.SPLIT, ((copied_cdna, InputRole.TEMPLATE),), (processing, reserve),
                changes_molecule=False, source=library_rt_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.STORED, "Stored in the delegated workflow."))
    reference_beads = graph.input("reference_library_beads", "InDrop reference AMPure cleanup",
                                  MaterialKind.SELECTION, source=library_rt_source, inferred=True)
    clean_view = Scene()
    clean_view.strand("copied cDNA", copied_cdna.state.strands["copied cDNA"].segs,
                      label="INFERRED cDNA recovered for library finishing")
    pre_pcr = graph.product("reference_library_pre_pcr", "Recovered library cDNA",
                            MaterialKind.MOLECULAR, state=clean_view, inferred=True)
    removed = graph.product("reference_library_removed", "Separated bead-workup fractions",
                            MaterialKind.WASTE, inferred=True)
    graph.react("reference_library_cleanup", "INFERRED inherited inDrop — recover the cDNA aliquot",
                StepKind.CLEANUP, ((processing, InputRole.TEMPLATE), (reference_beads, InputRole.SELECTION)),
                (pre_pcr, removed), source=library_rt_source)
    graph.discard(removed, "Separated reference workup fractions. RNA partition remains open.")
    graph.declare_reviewed_scope((random_primer.id, reverse_transcriptase.id, "reference_library_copy",
                                  "reference_library_allocate", reference_beads.id, "reference_library_cleanup"),
                                 library_rt_source)
    finishing_source = "spinDrop Methods, Picoinjection of RT mix; Zilionis et al. 2017, steps 160–163"
    primer_mix = graph.input("reference_library_pcr_primer_mix", "InDrop reference library PCR primer mix",
                             MaterialKind.MOLECULAR, source=finishing_source, inferred=True)
    primers = tuple(graph.product(
        f"reference_library_pcr_primer_{number}", f"Primer {number} contribution to the inDrop library PCR mix",
        MaterialKind.OLIGO, source=finishing_source, inferred=True,
    ) for number in (1, 2))
    graph.react("reference_library_primer_components", "Identify two primer contributions from one reference mix",
                StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), primers,
                changes_molecule=False, source=finishing_source)
    polymerase = graph.input("reference_library_pcr_mix", "InDrop reference PCR mix",
                             MaterialKind.CATALYST, source=finishing_source, inferred=True)
    amplified = graph.product("reference_library_amplified", "Amplified spinDrop library mixture",
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react(
        "reference_library_pcr", "INFERRED inherited inDrop — amplify the recovered library cDNA",
        StepKind.PCR, ((pre_pcr, InputRole.TEMPLATE), (primers[0], InputRole.STRUCTURAL),
                       (primers[1], InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
        (amplified,), geometry=PCRGeometry.unavailable(
            pre_pcr.state, reason="The cited protocol specifies library PCR with a primer pair. "
            "The exact spinDrop v3 primer stocks, binding sites and PCR product geometry remain open."),
        source=finishing_source,
    )
    recovery = graph.input("reference_amplified_library_beads", "InDrop reference post-PCR bead cleanup",
                           MaterialKind.SELECTION, source=finishing_source, inferred=True)
    library = graph.product("library_library", "Recovered spinDrop sequencing library",
                            MaterialKind.LIBRARY, state=amplified.state, inferred=True)
    recovery_waste = graph.product("reference_amplified_library_waste",
                                   "Fractions separated during the reference cleanup",
                                   MaterialKind.WASTE, inferred=True)
    graph.react("reference_library_pcr_cleanup", "INFERRED inherited inDrop — recover the amplified library",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
                (library, recovery_waste), changes_molecule=False, source=finishing_source)
    graph.discard(recovery_waste, "The reference workup collects the bead eluate. Fraction composition is unassigned.")
    graph.declare_reviewed_scope(
        (primer_mix.id, "reference_library_primer_components", *(p.id for p in primers),
         polymerase.id, recovery.id, "reference_library_pcr", "reference_library_pcr_cleanup",
         library.id), finishing_source)
    acquisition_source = "Published spinDrop Methods, Picoinjection of RT mix"
    sequencing_context = graph.input(
        "nextseq_sequencing_context", "NextSeq 75-bp High Output acquisition",
        MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "spinDrop library at the reported acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_library", "Supply the inDrop-v3 library to the reported NextSeq run",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE),
                                   (sequencing_context, InputRole.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("nextseq_sequencing_context", "load_library", loaded.id),
                                 acquisition_source)
    graph.sequence(loaded, SequencingPlan(library=loaded.state,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"), read_lengths=READ_LENGTHS,
        limitation="Published NextSeq profile: R1 61, I1 8, I2 8, R2 14 cycles. The v3 primer landing sites and identifier architecture remain open; acquired index cycles do not establish index-region lengths."))
    reviewed.extend(("rt_mix", "picoinject", "identify_rt_components", "library_rt"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
