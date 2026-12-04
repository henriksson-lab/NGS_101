"""Yeast TeloTag nanopore workflow (Sholes et al. 2022)."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, oligo, revcomp)
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

SOURCE=('Sholes et al. 2022, <a href="https://doi.org/10.1101/gr.275868.121">'
        'doi:10.1101/gr.275868.121</a>.')
TITLE="Yeast TeloTag nanopore sequencing"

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
    filled=g.product("gap_filled","TeloTag annealed to poly(A) and extended to the recessed chromosome 5-prime end",
                     MaterialKind.MOLECULAR,state=tagged_end_scene("filled"))
    g.react("anneal_fill","INFERRED pairing extent — anneal TeloTag mix and fill in, 1 min 56 °C then 10 min 72 °C",StepKind.EXTENSION,
            ((tailed,InputRole.TEMPLATE),(tag,InputRole.STRUCTURAL),(pol,InputRole.CATALYST),
             (dntps,InputRole.STRUCTURAL),(tag_buffer,InputRole.CONDITION)),(filled,))
    ligase=g.input("nick_ligase","T4 DNA ligase (NEB M0202), 400 U, 1 mM ATP present",MaterialKind.CATALYST)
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
    barcodes=g.input("native_barcodes","Oxford Nanopore EXP-NBD104 native barcodes",MaterialKind.ADAPTER,
                     inferred=True,source=SOURCE+" (barcode sequences and kit end-preparation reagents are not printed)")
    barcoded_view = Scene()
    barcoded_view.strand("native-barcoded gDNA", [
        Segment("left ONT native barcode", "[ONT barcode]", "cbc", placeholder=True, feature=SAMPLE_INDEX),
        Segment("TeloTag-labelled chromosome", "[tagged chromosome]", placeholder=True),
        Segment("right ONT native barcode", "[ONT barcode]", "cbc", placeholder=True, feature=SAMPLE_INDEX),
    ], label="Representative barcoded strand; ligation-facing ends unassigned")
    barcoded=g.product("barcoded","native-barcoded tagged gDNA (1 µg input)",MaterialKind.MOLECULAR,
                       state=barcoded_view)
    g.react("native_barcode","Native barcoding per EXP-NBD104 kit workflow",StepKind.MAGIC,
            ((large,InputRole.TEMPLATE),(barcodes,InputRole.STRUCTURAL)),(barcoded,),
            reason="The matching ONT NBE_9065_v109 2019 workflow describes DNA repair/end-prep, purification and native barcode ligation. Study-specific barcode assignment and exact recorded kit revision remain open.")
    barcode_cleanup = g.input("barcode_cleanup", "AMPure XP cleanup, ethanol washes and water elution",
                              MaterialKind.SELECTION)
    barcode_pool = g.product("barcode_pool", "Recovered pooled native-barcoded tagged DNA",
                             MaterialKind.MOLECULAR, state=barcoded.state)
    barcode_waste = g.product("barcode_cleanup_waste", "Separated pre-AMII cleanup liquids",
                              MaterialKind.WASTE)
    g.react("clean_barcode_pool", "Recover and pool native-barcoded DNA before AMII",
            StepKind.CLEANUP,
            ((barcoded, InputRole.TEMPLATE), (barcode_cleanup, InputRole.SELECTION)),
            (barcode_pool, barcode_waste), source="ONT NBE_9065_v109 revV, Native barcode ligation.")
    g.discard(barcode_waste, "Removed from the pooled DNA by the kit cleanup.")
    motor_view = Scene()
    motor_view.strand("Adapter Mix II stock", [
        Segment("AMII reagent", "[stock strands and termini unassigned]", placeholder=True),
    ])
    motor=g.input("motor_adapter","SQK-LSK109 Adapter Mix II",MaterialKind.ADAPTER,
                  state=motor_view, source=SOURCE+" (matching ONT workflow NBE_9065_v109)")
    motor_ligase=g.input("motor_ligase","SQK-LSK109 adapter ligation reagents",MaterialKind.CATALYST)
    library=g.product("library","barcoded TeloTag nanopore library",MaterialKind.LIBRARY,state=nanopore_library())
    g.react("ligate_motor","Attach the motor-loaded nanopore sequencing adapter",StepKind.LIGATION,
            ((barcode_pool,InputRole.TEMPLATE),(motor,InputRole.STRUCTURAL),(motor_ligase,InputRole.CATALYST)),(library,),
            geometry=AdapterLigationGeometry.unavailable(
                "The matching ONT workflow identifies AMII for the prepared barcoded DNA. "
                "Historical stock termini, accepting strand and sealed junction remain open.",
                barcode_pool.state, motor.state))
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
                              "short_read_eliminator","size_select","native_barcodes","native_barcode","motor_adapter","motor_ligase",
                              "barcode_cleanup","clean_barcode_pool","ligate_motor","library",
                              "motor_cleanup","clean_motor_library","sequencing_library"),SOURCE)
    return g.require_publishable()
