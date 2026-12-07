"""Yeast TeloTag nanopore workflow (Sholes et al. 2022)."""
from __future__ import annotations
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, oligo, revcomp)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal, Disposition)

SOURCE=('Sholes et al. 2022, <a href="https://doi.org/10.1101/gr.275868.121">'
        'doi:10.1101/gr.275868.121</a>.')
TITLE="Yeast TeloTag nanopore sequencing"
KIT_SOURCE="ONT NBE_9065_v109 revV, overview p. 3 and procedure pp. 8–14"

# Supplemental Table S5 (the Methods text points to S6, which is the plasmid table).
TELOTAG_CORE="CAGTCTACACATATTCTCTG"
TELOTAG_PRIMERS=(
    TELOTAG_CORE+"T"*35,
    TELOTAG_CORE+"T"*36+"CAC",
    TELOTAG_CORE+"T"*36+"ACA",
    TELOTAG_CORE+"T"*36+"CCA",
    TELOTAG_CORE+"T"*36+"ACC",
)
POLYA = "A" * (len(TELOTAG_PRIMERS[0]) - len(TELOTAG_CORE))
SAMPLE_INDEX=feature("ont_native_sample_index", "sample_index", "whitelist",
                     whitelist="Oxford Nanopore EXP-NBD104 native barcode set")

def tagged_end_scene(stage: str) -> Scene:
    """Fig. 1A end states for the first printed TeloTag oligo."""
    subtelomere = Segment("subtelomere", "X" * 16, placeholder=True)
    telomere = Segment("unassigned telomere sequence", "X" * 18, placeholder=True)
    overhang = Segment("native 3′ telomere overhang", "X" * 12, placeholder=True)
    tail = Segment("poly(A) pairing extent", POLYA, inferred=True)
    core = Segment("TeloTag core", TELOTAG_CORE, "r3")
    dt = Segment("TeloTag oligo(dT)", TELOTAG_PRIMERS[0][len(TELOTAG_CORE):], "r2")
    filled = stage in {"filled", "sealed"}
    top = [subtelomere, telomere, overhang]
    if stage != "native":
        top.append(tail)
    if filled:
        top.append(Segment("new copy of TeloTag core", revcomp(TELOTAG_CORE), "r3"))
    native_bottom = complement_segments(top[:2])
    tag_bottom = [core, dt]
    if filled:
        tag_bottom.extend(complement_segments([overhang]))
    sc = Scene()
    sc.strand("G-rich", top, label="chromosome, G-rich strand")
    if stage == "sealed":
        sc.anneal("sealed", [*tag_bottom, *native_bottom], to="G-rich",
                  pair=(dt.name, tail.name), label="continuous tagged strand")
        sc.junction("sealed", "native 3′ telomere overhang'", telomere.name + "'",
                    "sealed TeloTag–chromosome nick")
    else:
        sc.anneal("C-rich", native_bottom, to="G-rich",
                  pair=(telomere.name + "'", telomere.name), label="native recessed strand")
        if filled:
            sc.anneal("extended tag", tag_bottom, to="G-rich",
                      pair=(dt.name, tail.name), label="extended TeloTag strand")
            sc.note("extended tag", "The extended tag meets the recessed chromosome 5′ end at a nick.")
    if stage != "native":
        sc.note("G-rich", "The displayed A tract is the representative first-primer pairing extent; "
                         "the full TdT tail length and chromosome-specific telomere bases are unassigned.")
    return sc


def nanopore_library() -> Construct:
    return Construct([
        Segment("motor-loaded ONT adapter", "[motor adapter]", "r2", placeholder=True),
        Segment("left ONT native barcode", "[ONT barcode]", "cbc", placeholder=True,
                feature=SAMPLE_INDEX),
        Segment("TeloTag-labelled chromosome", "[tagged chromosome]", placeholder=True),
        Segment("right ONT native barcode", "[ONT barcode]", "cbc", placeholder=True,
                feature=SAMPLE_INDEX),
    ], name="barcoded TeloTag nanopore library")

def oligos():
    return tuple(oligo(f"TeloTag mix {i}", (Segment("TeloTag primer", sequence),))
                 for i, sequence in enumerate(TELOTAG_PRIMERS, 1))

def protocol_graph() -> ProtocolGraph:
    """Protocol-owned graph from the final Methods (PMC8997346 JATS lines 185-203).

    Assembled locally rather than through the queued shared telomere recipe so
    that each reagent, condition and cleanup is the one this article prints.
    """
    g=ProtocolGraph(TITLE, authority=SOURCE)
    gdna=g.input("genomic_dna","2 µg high-molecular-weight yeast genomic DNA with native telomere ends",
                 MaterialKind.BIOLOGICAL,primary=True,
                 state=tagged_end_scene("native"))
    tdt=g.input("tdt","terminal transferase (NEB M0315), 20 U",MaterialKind.CATALYST)
    datp=g.input("datp","5 mM dATP",MaterialKind.MOLECULAR)
    tail_buffer=g.input("tail_buffer","1× terminal transferase buffer with 1× CoCl₂",MaterialKind.CONDITION)
    tailed=g.product("polya_tailed","poly(A)-tailed DNA 3-prime ends (tail length not measured)",
                     MaterialKind.MOLECULAR,state=tagged_end_scene("tailed"))
    g.react("polya_tail","INFERRED pairing extent — terminal transferase adds poly(A) to 3′ ends, 1 h 37 °C; 10 min 70 °C stop",
            StepKind.TAILING,((gdna,InputRole.TEMPLATE),(tdt,InputRole.CATALYST),(datp,InputRole.STRUCTURAL),
                               (tail_buffer,InputRole.CONDITION)),
            (tailed,))
    tag=g.input("terminal_tag","TeloTag primer mix (five Supplemental Table S5 oligos)",
                MaterialKind.OLIGO,state=Construct([Segment("First TeloTag pool member", TELOTAG_PRIMERS[0])]))
    pol=g.input("gap_fill_polymerase","Sulfolobus DNA Polymerase IV (NEB M0327S), 4 U",
                MaterialKind.CATALYST)
    dntps=g.input("gap_fill_dntps","2.5 mM dNTP mix",MaterialKind.MOLECULAR)
    tag_buffer=g.input("tag_buffer","1× ThermoPol buffer with 1 mM ATP",MaterialKind.CONDITION)
    filled=g.product("gap_filled","TeloTag annealed to poly(A) and extended to the recessed chromosome 5-prime end in the ATP-containing mixture",
                     MaterialKind.MOLECULAR,state=tagged_end_scene("filled"))
    g.react("anneal_fill","INFERRED pairing extent — anneal TeloTag mix and fill in, 1 min 56 °C then 10 min 72 °C",StepKind.EXTENSION,
            ((tailed,InputRole.TEMPLATE),(tag,InputRole.STRUCTURAL),(pol,InputRole.CATALYST),
             (dntps,InputRole.STRUCTURAL),(tag_buffer,InputRole.CONDITION)),(filled,))
    ligase=g.input("nick_ligase","T4 DNA ligase (NEB M0202), 400 U, added to the existing gap-fill mixture",MaterialKind.CATALYST)
    sealed=g.product("sealed","nick-sealed TeloTag-labelled chromosome end",MaterialKind.MOLECULAR,state=tagged_end_scene("sealed"))
    g.react("seal_nick","INFERRED pairing extent — seal the filled TeloTag–chromosome nick, 20 min 12 °C",StepKind.NICK_SEALING,
            ((filled,InputRole.TEMPLATE),(ligase,InputRole.CATALYST)),(sealed,))
    beads=g.input("ampure","AMPure XP beads",MaterialKind.SELECTION)
    cleaned=g.product("tag_cleaned","bead-purified tagged gDNA",MaterialKind.MOLECULAR,state=sealed.state)
    unbound=g.product("tag_unbound","excess TeloTag oligos, enzymes and nucleotides in the supernatant",MaterialKind.WASTE)
    g.react("cleanup_tagged","Purify tagged gDNA with AMPure XP beads",StepKind.CLEANUP,
            ((sealed,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(cleaned,unbound),changes_molecule=False)
    g.discard(unbound,"bead supernatant removed")
    sre=g.input("short_read_eliminator","Circulomics Short Read Eliminator XS (SS-100-121-01)",MaterialKind.SELECTION)
    large=g.product("size_selected","tagged gDNA retained above 10 kb",MaterialKind.MOLECULAR,state=cleaned.state)
    short=g.product("short_fragments","DNA below the kit's 10-kb retention threshold",MaterialKind.WASTE)
    g.react("size_select","Size-select tagged gDNA with Short Read Eliminator XS",StepKind.SELECTION,
            ((cleaned,InputRole.TEMPLATE),(sre,InputRole.SELECTION)),(large,short),changes_molecule=False)
    g.discard(short,"removed by the size-selection kit")
    repair = g.input("kit_repair", "RevV FFPE repair and Ultra II end-preparation mixture",
                     MaterialKind.CATALYST, source=KIT_SOURCE)
    retained_tagged_interval = large.state.strands["G-rich"].segs
    genomic_window = Construct(retained_tagged_interval, name="Retained TeloTag-bearing duplex interval")
    end_prepared = dA_tailed_scene(
        EndPreparedDuplex(genomic_window, five_prime_phosphates=(True, True), overhang_inferred=True),
        label="INFERRED for the study — RevV duplex with 5′ phosphates and opposing 3′ dA")
    end_prepared.junction("bottom", "native 3′ telomere overhang'",
                          "unassigned telomere sequence'", "Retained TeloTag–chromosome junction")
    prepared = g.product("kit_end_prepared", "End-prepared tagged genomic DNA",
                         MaterialKind.MOLECULAR, state=end_prepared, inferred=True)
    g.react("kit_endprep", "INFERRED RevV geometry — repair ends and add 3′ dA before barcoding",
            StepKind.END_REPAIR, ((large, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
            (prepared,), source=KIT_SOURCE)
    prep_beads = g.input("endprep_beads", "AMPure XP recovery of end-prepared DNA",
                         MaterialKind.SELECTION, source=KIT_SOURCE)
    barcode_ready = g.product("barcode_ready", "Recovered end-prepared tagged DNA",
                              MaterialKind.MOLECULAR, state=end_prepared, inferred=True)
    prep_waste = g.product("endprep_waste", "Separated pre-barcode cleanup liquids", MaterialKind.WASTE)
    g.react("clean_endprep", "Recover end-prepared DNA before barcode ligation", StepKind.CLEANUP,
            ((prepared, InputRole.TEMPLATE), (prep_beads, InputRole.SELECTION)),
            (barcode_ready, prep_waste), source=KIT_SOURCE)
    g.discard(prep_waste, "Removed during recovery of end-prepared DNA.")

    barcode_portion = g.product("barcode_portion", "End-prepared DNA allocated to one barcode reaction",
                                MaterialKind.MOLECULAR, state=barcode_ready.state, inferred=True)
    unused_prepared = g.product("unused_prepared_dna", "Any end-prepared DNA outside the barcode allocation",
                                MaterialKind.MOLECULAR, state=barcode_ready.state, inferred=True)
    g.react("select_barcode_portion", "Select the recovered DNA portion for the RevV barcode reaction",
            StepKind.SPLIT, ((barcode_ready, InputRole.TEMPLATE),),
            (barcode_portion, unused_prepared), source=KIT_SOURCE)
    g.mark_terminal(Terminal(unused_prepared.id, Disposition.UNRESOLVED,
                             "Unused amount and downstream fate remain unassigned."))

    barcode_stock = Scene()
    barcode_stock.strand("native barcode stock",
                         [Segment("EXP-NBD104 donor", "[reactive ends unassigned]", placeholder=True)])
    barcodes=g.input("native_barcodes","Oxford Nanopore EXP-NBD104 native barcodes",MaterialKind.ADAPTER,
                     state=barcode_stock, inferred=True, source=KIT_SOURCE)
    barcode_ligase = g.input("barcode_ligase", "RevV Blunt/TA Ligase Master Mix",
                            MaterialKind.CATALYST, source=KIT_SOURCE)
    tagged_interval = barcode_portion.state.strands["top"].segs[:-1]
    barcoded_view = Scene()
    barcoded_view.strand("native-barcoded gDNA", [
        Segment("left ONT native barcode", "[ONT barcode]", "cbc", placeholder=True, feature=SAMPLE_INDEX),
        *tagged_interval,
        Segment("right ONT native barcode", "[ONT barcode]", "cbc", placeholder=True, feature=SAMPLE_INDEX),
    ], label="Representative barcoded strand; ligation-facing ends unassigned")
    complementary_interval = complement_segments(tagged_interval)
    barcoded_view.anneal("retained genomic complement", complementary_interval,
                         to="native-barcoded gDNA",
                         pair=(complementary_interval[-1].name, tagged_interval[0].name),
                         label="Paired chromosome and TeloTag interval")
    barcoded_view.junction("retained genomic complement", "native 3′ telomere overhang'",
                          "unassigned telomere sequence'", "Retained TeloTag–chromosome junction")
    barcoded=g.product("barcoded","native-barcoded tagged gDNA (1 µg input)",MaterialKind.MOLECULAR,
                       state=barcoded_view)
    g.react("native_barcode","Ligate native EXP-NBD104 barcodes to recovered end-prepared DNA",
            StepKind.LIGATION, ((barcode_portion, InputRole.TEMPLATE), (barcodes, InputRole.STRUCTURAL),
                                (barcode_ligase, InputRole.CATALYST)), (barcoded,),
            geometry=AdapterLigationGeometry.unavailable(
                "The matching RevV overview shows 5′ phosphates and opposing 3′ dA on the receiving "
                "DNA class. The historical barcode donor's termini, member and "
                "occupied junction remain unresolved.", barcode_portion.state, barcodes.state),
            source=KIT_SOURCE)
    barcode_cleanup = g.input("barcode_cleanup", "AMPure XP cleanup, ethanol washes and water elution",
                              MaterialKind.SELECTION)
    barcode_cleaned = g.product("barcode_cleaned", "Recovered native-barcoded DNA from one sample",
                             MaterialKind.MOLECULAR, state=barcoded.state)
    barcode_waste = g.product("barcode_cleanup_waste", "Separated pre-AMII cleanup liquids",
                              MaterialKind.WASTE)
    g.react("clean_barcode_pool", "Recover native-barcoded DNA from the individual reaction",
            StepKind.CLEANUP,
            ((barcoded, InputRole.TEMPLATE), (barcode_cleanup, InputRole.SELECTION)),
            (barcode_cleaned, barcode_waste), source="ONT NBE_9065_v109 revV, Native barcode ligation.")
    g.discard(barcode_waste, "Removed during individual barcode reaction cleanup.")
    peer_state = Scene()
    peer_state.strand("other native-barcoded sample", [
        Segment("Companion sample molecules", "[independently tagged and native-barcoded DNA]",
                placeholder=True),
    ])
    peer = g.input("peer_barcoded_sample", "Separately prepared tagged yeast DNA with a different native barcode",
                   MaterialKind.MOLECULAR, state=peer_state, primary=True)
    pooled_state = deepcopy(barcode_cleaned.state)
    pooled_state.strand("other native-barcoded sample",
                        peer.state.strands["other native-barcoded sample"].segs,
                        label="Independent sample carried through the same AMII allocation")
    barcode_pool = g.product("barcode_pool", "Pool of separately recovered native-barcoded samples",
                             MaterialKind.MOLECULAR, state=pooled_state)
    g.react("pool_barcoded_samples", "Pool the separately cleaned barcode reactions before AMII ligation",
            StepKind.POOL, ((barcode_cleaned, InputRole.TEMPLATE),(peer, InputRole.TEMPLATE)),
            (barcode_pool,), changes_molecule=False,
            source="Sholes et al. Results, two samples per flow cell; ONT NBE_9065_v109 revV p. 12.")
    motor_portion = g.product("motor_portion", "Pooled barcoded DNA portion for AMII ligation",
                              MaterialKind.MOLECULAR, state=barcode_pool.state, inferred=True)
    pool_remainder = g.product("barcode_pool_remainder", "Any pooled DNA outside the AMII allocation",
                               MaterialKind.MOLECULAR, state=barcode_pool.state, inferred=True)
    g.react("select_motor_portion", "Select the pooled barcoded DNA portion for the RevV AMII reaction",
            StepKind.SPLIT, ((barcode_pool, InputRole.TEMPLATE),),
            (motor_portion, pool_remainder), source=KIT_SOURCE)
    g.mark_terminal(Terminal(pool_remainder.id, Disposition.UNRESOLVED,
                             "Unused amount and downstream fate remain unassigned."))

    motor_view = Scene()
    motor_view.strand("Adapter Mix II stock", [
        Segment("AMII reagent", "[stock strands and termini unassigned]", placeholder=True),
    ])
    motor=g.input("motor_adapter","SQK-LSK109 Adapter Mix II",MaterialKind.ADAPTER,
                  state=motor_view, source=SOURCE+" (matching ONT workflow NBE_9065_v109)")
    motor_ligase=g.input("motor_ligase","RevV Quick T4 DNA ligase",MaterialKind.CATALYST,source=KIT_SOURCE)
    motor_buffer=g.input("motor_buffer","RevV NEBNext Quick Ligation Reaction Buffer",MaterialKind.CONDITION,
                        source=KIT_SOURCE)
    motor_adapted = deepcopy(motor_portion.state)
    motor_adapted.strand("motor adapter region", motor.state.strands["Adapter Mix II stock"].segs,
                         label="Reported AMII contribution; attachment position unassigned")
    motor_adapted.note("native-barcoded gDNA", "The retained barcode-bearing interval is "
                       "unchanged in this view. The AMII junction is outside the assigned bases.")
    library=g.product("library","barcoded TeloTag nanopore library with AMII; terminal junction unresolved",
                      MaterialKind.LIBRARY,state=motor_adapted, inferred=True)
    g.react("ligate_motor","Attach the motor-loaded nanopore sequencing adapter",StepKind.LIGATION,
            ((motor_portion,InputRole.TEMPLATE),(motor,InputRole.STRUCTURAL),(motor_ligase,InputRole.CATALYST),
             (motor_buffer,InputRole.CONDITION)),(library,),
            geometry=AdapterLigationGeometry.unavailable(
                "The matching ONT workflow identifies AMII for the prepared barcoded DNA. "
                "The internal TeloTag interval is retained. Historical stock termini, accepting strand and sealed junction remain open.",
                motor_portion.state, motor.state), source=KIT_SOURCE)
    motor_cleanup = g.input("motor_cleanup", "AMPure XP cleanup with kit fragment buffer and EB elution",
                             MaterialKind.SELECTION)
    recovered = g.product("sequencing_library", "Recovered motor-adapted TeloTag library",
                          MaterialKind.LIBRARY, state=library.state)
    motor_waste = g.product("motor_cleanup_waste", "Separated post-AMII cleanup liquids",
                             MaterialKind.WASTE)
    g.react("clean_motor_library", "Recover the adapted library before nanopore loading",
            StepKind.CLEANUP,
            ((library, InputRole.TEMPLATE), (motor_cleanup, InputRole.SELECTION)),
            (recovered, motor_waste), source="ONT NBE_9065_v109 revV, Adapter ligation and clean-up.")
    g.discard(motor_waste, "Removed after motor ligation; short or long fragment wash choice unassigned.")
    g.sequence(recovered,SequencingPlan(acquired_roles=("Sequencing output",),
        limitation="MinION/Flongle R9.4.1 nanopore reads; motor entry is platform-driven and no sequencing primer binds. Only reads with barcodes on both ends pass, and telomere/TeloTag reads are then selected computationally (TideHunter, SeqKit), not by a physical separation."))
    g.declare_reviewed_scope(("genomic_dna","tdt","datp","tail_buffer","polya_tail","terminal_tag","gap_fill_polymerase",
                              "gap_fill_dntps","tag_buffer",
                              "anneal_fill","nick_ligase","seal_nick","ampure","cleanup_tagged",
                              "short_read_eliminator","size_select","kit_repair","kit_endprep","endprep_beads","clean_endprep",
                              "select_barcode_portion","select_motor_portion",
                              "native_barcodes","barcode_ligase","native_barcode","motor_adapter","motor_ligase","motor_buffer",
                              "barcode_cleanup","clean_barcode_pool","peer_barcoded_sample","pool_barcoded_samples","ligate_motor","library",
                              "motor_cleanup","clean_motor_library","sequencing_library"),SOURCE)
    return g.require_publishable()
