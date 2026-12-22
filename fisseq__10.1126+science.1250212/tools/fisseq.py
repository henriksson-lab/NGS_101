"""Molecular model, graph, and page for transcriptome-wide RNA FISSEQ."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import seqprimers as sp
from chemdraw import Construct, Scene, Segment, annotation_rows, panel, protocol_graph_panels
from circular import CircularizationGeometry, circularize_ssdna, rolling_circle
from page import head, info, table
from protocol_graph import (AnnotationSlot, DetailStyle, DetailView, Disposition, InputRole, MaterialKind,
                            MolecularRelation, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind, Terminal)
from protocol_views import PlanLimitationSection, assemble_page
from topology import CircularPrimerTopology


TITLE = "FISSEQ — transcriptome sequencing inside fixed cells"
PAGE_FILE = "fisseq.html"
SOURCE = ("Lee et al., Science (2014), doi:10.1126/science.1250212; "
          "Lee et al., Nature Protocols (2015), doi:10.1038/nprot.2014.191")


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


ADAPTER = "TCTCGGGAACGCTGAAGA"
RANDOM_HEXAMER = "N" * 6
CDNA = "N" * 36
RT_PRIMER_WRITTEN = "/5phos/TCTCGGGAACGCTGAAGANNNNNN"
RCA_PRIMER = "TCTTCAGCGTTCCCGAGA"
RCA_PRIMER_WRITTEN = "TCTTCAGCGTTCCCGA*G*A"
SEQUENCING_PRIMERS = (
    ("N", ADAPTER),
    ("N-1", ADAPTER[1:]),
    ("N-2", ADAPTER[2:]),
    ("N-3", ADAPTER[3:]),
    ("N-4", ADAPTER[4:]),
)
CIRCLIGASE_C = 60
CIRCLIGASE_MIN = 60


def rt_scene(*, copied: bool = False) -> Scene:
    target = [seg("RNA upstream", "N" * len(CDNA), placeholder=True),
              seg("random landing site", "N" * 6, placeholder=True),
              seg("RNA downstream", "N" * 18, placeholder=True)]
    primer = [seg("5-prime adapter", ADAPTER, "r1"),
              seg("random hexamer", RANDOM_HEXAMER, "r3", placeholder=True)]
    sc = Scene()
    sc.strand("RNA", target, label="cellular RNA")
    strand = "cDNA" if copied else "RT primer"
    if copied:
        primer.append(seg("transcript copy", CDNA, placeholder=True))
    sc.anneal(strand, primer, to="RNA",
              pair=("random hexamer", "random landing site"),
              unpaired=("5-prime adapter",), label=strand, mod5="p")
    if not copied:
        sc.arrow(strand, "M-MuLV copies RNA; aminoallyl-dUTP marks cDNA")
    return sc


def linear_cdna() -> Construct:
    return Construct([
        seg("adapter", ADAPTER, "r1"),
        seg("random hexamer", RANDOM_HEXAMER, "r3", placeholder=True),
        seg("cDNA", CDNA, placeholder=True),
    ], name="cross-linked single-stranded cDNA")


CIRCLE = circularize_ssdna(linear_cdna(), five_prime_phosphate=True)
RCA = rolling_circle(CIRCLE, RCA_PRIMER, copies=3)
RCA_TOPOLOGY = CircularPrimerTopology(
    "FISSEQ covalently closed cDNA",
    CIRCLE.sequence,
    "phosphorothioate-protected RCA primer",
    RCA_PRIMER,
)


def rca_priming_scene() -> Scene:
    template = list(linear_cdna())
    primer = [seg("RCA primer", RCA.primer, "r2")]
    sc = Scene(); sc.strand("circle opened for drawing", template, label="cDNA circle")
    sc.anneal("RCA primer", primer, to="circle opened for drawing",
              pair=("RCA primer", "adapter"), label="RCA primer")
    sc.arrow("RCA primer", "Phi29 copies repeatedly around the circle")
    return sc


def rca_primed_rows():
    """Show circle topology and an exact opened-out view of the primer site together."""
    return [*CIRCLE.rows("CircLigase II closure"),
            *rca_priming_scene().rows()]


def rolony() -> Construct:
    p, c = len(RCA.primer), len(CDNA)
    unit = RCA.unit
    one = (unit[:p], unit[p:p + c], unit[p + c:])
    parts = []
    for i in range(1, RCA.copies + 1):
        parts.extend([
            seg(f"adapter complement {i}", one[0], "r1"),
            seg(f"transcript copy {i}", one[1], placeholder=True),
            seg(f"random hexamer copy {i}", one[2], "r3", placeholder=True),
        ])
    product = Construct(parts, name="RCA concatemer (three repeats drawn)")
    if product.top() != RCA.sequence:
        raise AssertionError("drawn rolony must come from the RCA product")
    return product


FIBROBLAST_SPAN = 29
FIBROBLAST_UNCALLED = (26, 27)


SEQ_N = sp.custom("SOLiD sequencing", "FISSEQ primer N", ADAPTER,
                  "Lee et al., Nature Protocols 2015")


def sequencing_scene(primers=SEQUENCING_PRIMERS, *, fibroblast_boundaries=False) -> Scene:
    product = rolony()
    sc = Scene()
    sc.strand("rolony", list(product), label="RCA concatemer", repeat_template=True)
    if not primers:
        return sc
    hits = sp.locate_all(product, SEQ_N)
    if len(hits) != RCA.copies:
        raise ValueError("primer N must bind once per RCA repeat")
    target = hits[len(hits) // 2].covers[0]
    for name, sequence in primers:
        strand = f"primer {name}"
        segment = f"sequencing primer {name}"
        sc.anneal(strand, [seg(segment, sequence, "r2")], to="rolony",
                  pair=(segment, target), label=strand, mod5="p")
    # Lee et al. 2015 Fig. 1b/Box 1: probe cleavage leaves a 5'-phosphorylated ligation
    # complex, and the offsets are 5' truncations with a shared 3' end, so probes ligate
    # at each primer's 5'-phosphate end (toward the transcript copy), not by 3' extension.
    sc.note("primer N", "probes ligate at the 5′-phosphate ends; the 3′ ends coincide")
    if fibroblast_boundaries:
        sc.mark_repeat_read(
            "rolony", "primer N", FIBROBLAST_SPAN, "Called positions 1–25, 28 and 29",
            primer_end="5-prime", uncalled=FIBROBLAST_UNCALLED,
        )
    return sc


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input("cellular_rna", "cellular RNA in fixed cells or tissue",
                      MaterialKind.BIOLOGICAL, state=rt_scene(), primary=True)
    rt_primer = graph.input(
        "rt_primer", "5-prime-phosphorylated adapter–random-hexamer RT primer",
        MaterialKind.OLIGO,
        state=Construct(list(linear_cdna())[:2], name="FISSEQ RT primer"))
    reverse_transcriptase = graph.input(
        "reverse_transcriptase", "M-MuLV reverse transcriptase", MaterialKind.CATALYST)
    aminoallyl_dutp = graph.input(
        "aminoallyl_dutp", "aminoallyl-dUTP", MaterialKind.MOLECULAR)
    hybrid_state = rt_scene(copied=True)
    hybrid = graph.product(
        "rna_cdna_hybrid", "aminoallyl-bearing RNA–cDNA hybrid",
        MaterialKind.MOLECULAR, state=hybrid_state)
    graph.react(
        "reverse_transcribe",
        "Copy RNA from the adapter-bearing random primer",
        StepKind.REVERSE_TRANSCRIPTION,
        ((rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
         (reverse_transcriptase, InputRole.CATALYST),
         (aminoallyl_dutp, InputRole.STRUCTURAL)), (hybrid,))

    crosslinker = graph.input("crosslinker", "BS(PEG)9 cross-linker",
                              MaterialKind.CONDITION)
    immobilized_hybrid = graph.product(
        "immobilized_hybrid", "immobilized aminoallyl-bearing RNA–cDNA hybrid",
        MaterialKind.MOLECULAR, state=hybrid_state)
    graph.react("immobilize_cdna",
                "Immobilize the aminoallyl-bearing cDNA in place",
                StepKind.CROSS_LINKING,
                ((hybrid, InputRole.TEMPLATE), (crosslinker, InputRole.CONDITION)),
                (immobilized_hybrid,), relations=(MolecularRelation.STRAND_ORDER,))

    ribonucleases = graph.input("ribonucleases", "RNase plus RNase H",
                                MaterialKind.CATALYST)
    rinse_source = "Lee et al. (2015), Nature Protocols, Procedure Steps 6–7 and 10–13"
    digested = graph.product("rnase_treated_cdna", "Immobilized linear cDNA and RNA digestion products",
                             MaterialKind.MOLECULAR, state=linear_cdna())
    graph.react("remove_rna", "Digest the RNA template",
                StepKind.DIGESTION,
                ((immobilized_hybrid, InputRole.TEMPLATE),
                 (ribonucleases, InputRole.CATALYST)), (digested,))
    water = graph.input("precircle_water", "Nuclease-free water for two rinses",
                        MaterialKind.CONDITION, source=rinse_source)
    linear = graph.product("linear_cdna", "Rinsed immobilized single-stranded cDNA",
                           MaterialKind.MOLECULAR, state=linear_cdna())
    rna_waste = graph.product("rna_waste", "Removed RNase reaction and water-rinse liquid",
                              MaterialKind.WASTE)
    graph.react("rinse_before_circularization", "Rinse twice to remove traces of phosphate",
                StepKind.CLEANUP, ((digested, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (linear, rna_waste), source=rinse_source)
    graph.discard(rna_waste, "RNA digestion products leave with the removed liquid.")

    circligase = graph.input("circligase", "CircLigase II", MaterialKind.CATALYST)
    circle = graph.product(
        "cdna_circle", "covalently closed single-stranded cDNA circle",
        MaterialKind.MOLECULAR,
        chemical_state=CIRCLE,
        state=tuple([*CIRCLE.rows("CircLigase II"),
                     *annotation_rows(linear_cdna(), prefix_width=6)]))
    graph.react(
        "circularize",
        "Join the cDNA 3′ hydroxyl to its 5′ phosphate",
        StepKind.CIRCULARIZATION,
        ((linear, InputRole.TEMPLATE), (circligase, InputRole.CATALYST)), (circle,),
        geometry=CircularizationGeometry.known(
            "single-strand intramolecular ligation",
            statement=("CircLigase II directly closes the phosphorylated single-stranded "
                       "cDNA by joining its 3-prime and 5-prime ends.")),
        relations=(MolecularRelation.CIRCLE_CLOSURE,))

    pbs = graph.input("pbs_before_rca", "PBS for removing the circularization mix",
                      MaterialKind.CONDITION, source=rinse_source)
    washed_circle = graph.product("washed_cdna_circle", "Washed immobilized cDNA circle",
                                  MaterialKind.MOLECULAR, state=circle.state,
                                  chemical_state=CIRCLE)
    ligation_waste = graph.product("circle_wash_waste", "Removed circularization and wash liquid",
                                   MaterialKind.WASTE)
    graph.react("wash_after_circularization", "Remove the circularization mix and wash with PBS",
                StepKind.CLEANUP, ((circle, InputRole.TEMPLATE), (pbs, InputRole.CONDITION)),
                (washed_circle, ligation_waste), source=rinse_source)
    graph.discard(ligation_waste, "Removed before RCA primer annealing.")

    rca_primer = graph.input(
        "rca_primer", "phosphorothioate-protected RCA primer", MaterialKind.OLIGO,
        state=Construct([seg("RCA primer", RCA_PRIMER, "r2")], name="RCA primer"))
    primed_circle = graph.product(
        "primed_cdna_circle", "RCA-primer-bound cDNA circle", MaterialKind.MOLECULAR,
        chemical_state=CIRCLE,
        state=tuple(rca_primed_rows()))
    graph.react(
        "bind_rca_primer",
        "Anneal the RCA primer on the circle’s adapter site",
        StepKind.HYBRIDIZATION,
        ((washed_circle, InputRole.TEMPLATE), (rca_primer, InputRole.STRUCTURAL)),
        (primed_circle,))
    hybridization_buffer = graph.input("rca_hybridization_wash", "RCA hybridization buffer at 60 °C",
                                       MaterialKind.CONDITION, source=rinse_source)
    heated_wash = graph.product("warm_washed_primed_circle", "Primed circle after the warm wash",
                                MaterialKind.MOLECULAR, state=primed_circle.state,
                                chemical_state=CIRCLE)
    excess_primer = graph.product("rca_primer_waste", "Removed primer solution and warm wash",
                                  MaterialKind.WASTE)
    graph.react("wash_annealed_primer", "Wash away excess RCA primer in warm hybridization buffer",
                StepKind.CLEANUP, ((primed_circle, InputRole.TEMPLATE),
                                   (hybridization_buffer, InputRole.CONDITION)),
                (heated_wash, excess_primer), source=rinse_source)
    graph.discard(excess_primer, "Removed before the SSC and PBS washes.")
    ssc_and_pbs = graph.input("rca_ssc_pbs", "Successive 2× SSC, 1× SSC and PBS washes",
                              MaterialKind.CONDITION, source=rinse_source)
    rca_ready = graph.product("rca_ready_circle", "Washed primer-bound cDNA circle ready for RCA",
                              MaterialKind.MOLECULAR, state=primed_circle.state,
                              chemical_state=CIRCLE)
    ssc_waste = graph.product("rca_ssc_waste", "Removed SSC and PBS wash liquid", MaterialKind.WASTE)
    graph.react("exchange_rca_buffer", "Wash the primed specimen in 2× SSC, 1× SSC and PBS",
                StepKind.CLEANUP, ((heated_wash, InputRole.TEMPLATE),
                                   (ssc_and_pbs, InputRole.CONDITION)),
                (rca_ready, ssc_waste), source=rinse_source)
    graph.discard(ssc_waste, "Removed during the SSC and PBS washes.")

    phi29 = graph.input("phi29", "phi29 strand-displacing DNA polymerase",
                        MaterialKind.CATALYST)
    rolony_product = graph.product(
        "rolony_product", "aminoallyl-bearing rolling-circle concatemer",
        MaterialKind.MOLECULAR, state=sequencing_scene(()), chemical_state=RCA)
    retained_circle = graph.product("retained_rca_circle", "Original cDNA circle retained in the specimen",
                                    MaterialKind.MOLECULAR, state=washed_circle.state,
                                    chemical_state=rca_ready.chemical_state)
    graph.react(
        "rolling_circle",
        "Copy the cDNA circle into a tandem-repeat rolony",
        StepKind.EXTENSION,
        ((rca_ready, InputRole.TEMPLATE), (phi29, InputRole.CATALYST),
         (aminoallyl_dutp, InputRole.STRUCTURAL)),
        (rolony_product, retained_circle), relations=(MolecularRelation.ROLLING_CIRCLE_COPY,))
    graph.mark_terminal(Terminal(retained_circle.id, Disposition.UNRESOLVED,
                                 "The template is copied during RCA. Its later association with "
                                 "the rolony and fate in subsequent workup are unassigned."))

    finishing_source = "Lee et al. (2015), Nature Protocols, Procedure Steps 15–16"
    post_rca_pbs = graph.input("post_rca_pbs", "PBS for the pre-crosslink wash",
                               MaterialKind.CONDITION, source=finishing_source)
    washed_rolony = graph.product("washed_rolony", "Washed aminoallyl-bearing rolony",
                                  MaterialKind.MOLECULAR, state=rolony_product.state,
                                  chemical_state=rolony_product.chemical_state)
    removed_rca = graph.product("removed_rca_liquid", "Removed RCA and PBS wash liquid",
                               MaterialKind.WASTE)
    graph.react("wash_after_rca", "Wash away the RCA reaction mixture before cross-linking",
                StepKind.CLEANUP, ((rolony_product, InputRole.TEMPLATE),
                                   (post_rca_pbs, InputRole.CONDITION)),
                (washed_rolony, removed_rca), changes_molecule=False, source=finishing_source)
    graph.discard(removed_rca, "Removed liquid outside the retained rolony.")
    fixed_rolony = graph.product("fixed_rolony", "Cross-linked FISSEQ rolony before quenching",
                                 MaterialKind.MOLECULAR, state=washed_rolony.state,
                                 chemical_state=washed_rolony.chemical_state)
    graph.react("immobilize_rolony", "Immobilize the amplified rolony in place",
                StepKind.CROSS_LINKING,
                ((washed_rolony, InputRole.TEMPLATE), (crosslinker, InputRole.CONDITION)),
                (fixed_rolony,), source=finishing_source)
    quench = graph.input("post_rca_tris", "PBS wash and Tris quench after cross-linking",
                         MaterialKind.CONDITION, source=finishing_source)
    quenched = graph.product("quenched_rolony", "Cross-linked FISSEQ rolony after quenching",
                            MaterialKind.LIBRARY, state=fixed_rolony.state,
                            chemical_state=fixed_rolony.chemical_state)
    graph.react("quench_rolony_crosslinker", "Wash the rolony with PBS and quench with Tris",
                StepKind.QUENCHING, ((fixed_rolony, InputRole.TEMPLATE), (quench, InputRole.CONDITION)),
                (quenched,), changes_molecule=False, source=finishing_source)
    graph.declare_reviewed_scope(("post_rca_pbs", "wash_after_rca", "post_rca_tris",
                                  "quench_rolony_crosslinker"), finishing_source)
    read_source = "Lee et al. 2015, Nature Protocols, Procedure Steps 23–33 and Reagents"
    primer_inputs = []
    for pos, (name, sequence) in enumerate(SEQUENCING_PRIMERS):
        primer = Scene()
        primer.strand(name, [seg(f"sequencing primer {name}", sequence)], mod5="p")
        primer_inputs.append(graph.input(
            f"sequencing_primer_{pos}", f"5′-phosphorylated sequencing primer {name}",
            MaterialKind.OLIGO, state=primer, source=read_source))
    primed = graph.product("primer_n_rolony", "Fixed rolony with one representative primer N contact",
                           MaterialKind.MOLECULAR, state=sequencing_scene(SEQUENCING_PRIMERS[:1]))
    graph.react("bind_sequencing_primer_n", "Anneal sequencing primer N on the fixed rolony",
                StepKind.HYBRIDIZATION,
                ((quenched, InputRole.TEMPLATE),(primer_inputs[0], InputRole.STRUCTURAL)),
                (primed,), source=read_source)
    probes = graph.input("solid_top_probes", "SOLiD ToP fluorescent oligonucleotide pool",
                         MaterialKind.OLIGO, source=read_source)
    ligase = graph.input("sequencing_ligase", "T4 DNA ligase for sequencing by ligation",
                         MaterialKind.CATALYST, source=read_source)
    optics = graph.input("confocal_imaging", "Confocal imaging and SOLiD cleavage and strip solutions",
                         MaterialKind.CONDITION, source=read_source)
    library = graph.product("sequencing_library", "Fixed rolony interrogated by the five sequential primers",
                            MaterialKind.LIBRARY, state=quenched.state, chemical_state=quenched.chemical_state)
    graph.react("solid_cycles", "Image and cleave the ligated probes, then strip and repeat for each offset primer",
                StepKind.GENERIC,
                ((primed, InputRole.TEMPLATE),(probes, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST),(optics, InputRole.CONDITION),
                 *((primer, InputRole.STRUCTURAL) for primer in primer_inputs[1:])),
                (library,), changes_molecule=False, source=read_source,
                reason="The five primer series run in sequence. The first images from N−2, N−3 and N−4 "
                       "are excluded during analysis. Exact ligated probe orders remain open.")
    graph.declare_reviewed_scope((*(primer.id for primer in primer_inputs), probes.id, ligase.id,
                                  optics.id, "bind_sequencing_primer_n", "solid_cycles"), read_source)
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Sequencing output",),
        limitation=("FISSEQ uses five offset SOLiD sequencing-by-ligation primers on "
                    "every repeat of an in-situ rolony, rather than one unique linear "
                    "R1/I1/I2/R2 primer landing site. The 2015 detailed protocol illustrates "
                    "seven cycles per offset with SOLiD ToP probes and fluorophore cleavage. The "
                    "first Science fibroblast experiment reports 27 calls over 29 template "
                    "positions. Positions 26 and 27 have no calls.")))
    graph.declare_reviewed_scope((
        "cellular_rna", "rt_primer", "reverse_transcriptase", "aminoallyl_dutp",
        "reverse_transcribe", "crosslinker", "immobilize_cdna", "ribonucleases",
        "remove_rna", "circligase", "circularize", "rca_primer", "bind_rca_primer", "phi29",
        "rolling_circle", "immobilize_rolony", "sequencing_library"), SOURCE)
    graph.declare_reviewed_scope((
        "precircle_water", "rinse_before_circularization", "pbs_before_rca",
        "wash_after_circularization", "rca_hybridization_wash", "wash_annealed_primer",
        "rca_ssc_pbs", "exchange_rca_buffer",
    ), rinse_source)
    graph.annotate(DetailView(
        "cdna_circle", "Circular template and RCA primer",
        "The complete cDNA is covalently closed. The protected RCA primer binds "
        "the adapter antiparallel; Phi29 extends from its 3′ end, and the resulting "
        "concatemer is shown as the next molecular state in the workflow.",
        state=RCA_TOPOLOGY, slot=AnnotationSlot.BEFORE_WORKFLOW,
        style=DetailStyle.FOLDED))
    graph.annotate(SourceDiscrepancy(
        "sequencing_library", "Ligation positions in Box 1 and Figure 4a",
        (SourceClaim("Lee et al. 2015 Nature Protocols, Figure 4a",
                     "Figures label the positions for primer N as 2, 7, 12, 17, 22, 27 and 32. "
                     "Primer N−4 labels are 3, 8, 13, 18, 23, 28 and 33. "
                     "The initial cycles for N−2, N−3 and N−4 are marked as having no image."),
         SourceClaim("Lee et al. 2015 Nature Protocols, Box 1",
                     "Primer N is listed as 1, 6, 11, 16, 20, 26, 31. "
                     "Primer N−4 is listed as 2, 7, 12, 16, 22, 27, 32.")),
        "Use the Figure 4a pattern when explaining the detailed protocol's five-base stride.",
        "Subtracting one from the Figure 4a position labels aligns the two coordinate origins. "
        "Two entries still differ. The figure's fourth N−4 label corresponds to 17 in "
        "Box 1 coordinates, and its fifth N label corresponds to 21.",
        "The 2014 fibroblast experiment's retained cycles and read boundaries remain unverified.",
        AnnotationSlot.SEQUENCING))
    graph.annotate(DetailView(
        "sequencing_library", "Sequencing primers on the finished rolony",
        "All five sliding primers are shown on the middle repeat. The three primer-N "
        "sites in this three-repeat drawing are found computationally. The primers act in separate series; every physical "
        "repeat carries the same nested sites.",
        state=sequencing_scene(), slot=AnnotationSlot.SEQUENCING))
    return graph.require_publishable()


def render_page() -> str:
    graph = protocol_graph()
    primer_orders = [(name, f"5′-p {sequence}-3′", len(sequence))
                     for name, sequence in SEQUENCING_PRIMERS]
    return assemble_page(graph, [head("FISSEQ library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>FISSEQ &mdash; transcriptome sequencing inside fixed cells</h1>',
        '<p class="research-notes"><a href="01_fisseq.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1126/science.1250212">Lee et al., <i>Science</i> (2014)</a>. Exact oligos and reaction order are from the authors\' open <a href="https://doi.org/10.1038/nprot.2014.191"><i>Nature Protocols</i> procedure</a>.'),
        '<h2>How the reads are built</h2>',
        '<p>The RT primer supplies the adapter to each cDNA. Cross-linking preserves '
        'its position, and digestion removes the RNA. Closing and copying the cDNA '
        'circle repeats the adapter and the transcript-derived sequence. A second '
        'cross-link retains the amplified rolony for optical reading.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("rnase_treated_cdna", "cellular_rna"),
                                          ("cdna_circle", "linear_cdna"),
                                          ("primed_cdna_circle", "washed_cdna_circle"),
                                          ("rolony_product", "rca_ready_circle"),
                                          ("sequencing_library", "washed_rolony"))),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Fluorescent ligation cycles report dinucleotide colors from fixed rolonies, '
        'preserving their position in the specimen. Five offset primers interleave '
        'the positions read within each repeated copy. The fibroblast experiment reported '
        '27 calls at template positions 1–25, 28 and 29 after the sequencing primer. '
        'Positions 26 and 27 lack base calls. '
        '<a href="https://www.ebi.ac.uk/biostudies/files/S-EPMC4140943/'
        'NIHMS574721-supplement-Supplementary_Material.docx">Original supplementary methods</a>.</p>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "27 calls over 29 positions",
                         "First fibroblast experiment. Offset ligation probes report rolony cDNA",
                         "include")],
            "FISSEQ uses SOLiD sequencing-by-ligation rather than an R1/I1/I2/R2 run."),
        panel(sequencing_scene(SEQUENCING_PRIMERS[:1], fibroblast_boundaries=True).rows(),
              cls="long", caption="First fibroblast experiment on a repeated template"),
        '<p>Figure 4a of the detailed protocol shows a five-base stride and identifies '
        'the first cycles without recorded images for primers N−2, N−3 and N−4. Its two '
        'position labels that differ from Box 1 are explained below.</p>',
        '<details><summary>Offset-primer orders, ligation cycles and source discrepancy</summary>',
        table(("Primer", "Sequence", "Length"), primer_orders, scroll=False),
        AnnotationSlot.SEQUENCING,
        PlanLimitationSection("sequencing_library"),
        '</details>',
        '</section>',
        AnnotationSlot.BEFORE_WORKFLOW,
        '</div>'])


def selftest() -> None:
    """Check oligos and incubation against the Lee et al. procedure."""
    from checks import Check, Source, have, run_common
    from presentation_audit import sequencing_end_problems
    from storage import sources_root
    check = Check()
    check.section("Lee et al. protocol choices")
    check("RT primer as published", RT_PRIMER_WRITTEN,
          "/5phos/TCTCGGGAACGCTGAAGANNNNNN")
    check("RCA primer as published", RCA_PRIMER_WRITTEN, "TCTTCAGCGTTCCCGA*G*A")
    check("CircLigase II incubation", (CIRCLIGASE_C, CIRCLIGASE_MIN), (60, 60))
    graph = protocol_graph()
    product = graph.materials["rolony_product"].state
    check("The open RCA product shows a single strand with tandem copies",
          tuple((strand.repeat_template, "".join(segment.top for segment in strand.segs))
                for strand in product.strands.values()),
          ((True, RCA.sequence),))
    check("Primer N binds the quenched rolony first",
          tuple(port.material for port in graph.steps["bind_sequencing_primer_n"].inputs),
          ("quenched_rolony", "sequencing_primer_0"))
    check("Only the four later offset primers are added after primer N",
          tuple(port.material for port in graph.steps["solid_cycles"].inputs
                if port.material.startswith("sequencing_primer_")),
          tuple(f"sequencing_primer_{pos}" for pos in range(1, 5)))
    supplement = Source(
        sources_root() / "fisseq__10.1126+science.1250212"
        / "NIHMS574721-supplement-Supplementary_Material.docx.txt", "Original Science supplement")
    if have(check, supplement):
        import re

        alignment = next((line for line in supplement.path.read_text().splitlines()
                          if line.startswith("Bowtie read alignment.")), "")
        positions = re.search(r"nucleotides 1-(\d+), plus nucleotides (\d+) and (\d+)", alignment)
        called = ((*range(1, int(positions[1]) + 1), int(positions[2]), int(positions[3]))
                  if positions else ())
        check("The published fibroblast calls match the bracketed offsets",
              tuple(i for i in range(1, FIBROBLAST_SPAN + 1) if i not in FIBROBLAST_UNCALLED), called)
    check("The source-defined calls trace back to the visible fixed rolony",
          sequencing_end_problems(render_page()), [])
    run_common(check)
    check.report()
