"""Source-backed Drop-scChIP-seq bead assembly and sequencing library."""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from adapter_ligation import CohesiveDuplex, cohesive_duplex
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      complement_segments, duplex_rows, feature, revcomp)
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_model import role
from protocol_graph import (DetailView, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind)


TITLE = "Drop-scChIP-seq — droplet single-cell ChIP-seq"
NOTES = "01_drop-scchip-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41588-019-0424-9">'
          'Grosselin et al., <i>Nature Genetics</i> (2019)</a>.')
SUMMARY = ("MNase-released nucleosomes receive a bead identity assembled by three "
           "96-way cohesive-end ligations. After immunoprecipitation, T7 transcription, "
           "random-primed reverse transcription and PCR produce a library in which "
           "Read 1 is genomic DNA and Read 2 traverses the bead barcode.")
CAVEAT = ("The drawings use the published A01 member from each 96-oligo barcode plate. "
          "The barcode is three plate identities, not a UMI. The final 12-bp linker and "
          "76-bp barcode dimensions follow Supplementary Figure 4; the source does not "
          "resolve individual bases retained at the PacI processing junction beyond "
          "those dimensions. The article Methods cite Supplementary Table 4 for SEQ1, "
          "SEQ2, SEQ4 and SEQ5 (local article lines 1880–1890, 1943–1947), but those "
          "oligos are in Supplementary Table 5 (workbook lines 4750–4762); Table 4 "
          "contains the three barcode plates. The article's Table 5 citation for "
          "barcode structure at line 1969 is likewise reversed. The model uses the "
          "workbook locations. "
          "The first four Read 2 cycles were dark (Methods lines 1948–1951), so "
          "diagram positions describe molecule order, not an uninterrupted base-called read.")

BC1 = feature("drop_scchip_bc1", "cell_barcode", "whitelist",
              group="drop_scchip_cell", part="round 1",
              whitelist="Grosselin et al. Supplementary Table 4, Index 1")
BC2 = feature("drop_scchip_bc2", "cell_barcode", "whitelist",
              group="drop_scchip_cell", part="round 2",
              whitelist="Grosselin et al. Supplementary Table 4, Index 2")
BC3 = feature("drop_scchip_bc3", "cell_barcode", "whitelist",
              group="drop_scchip_cell", part="round 3",
              whitelist="Grosselin et al. Supplementary Table 4, Index 3")
I7 = feature("drop_scchip_i7", "sample_index", "unknown")

# Supplementary Table 5 common oligos, written 5′→3′ without ordering syntax.
SEQ1_TOP = "TTAAGAATTTAATACGACTCACTATAGGGAGAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
SEQ1_BOTTOM = "CGAAAGATCGGAAGAGCACACGTCTGAACTCCAGTCACTCTCCCTATAGTGAGTCGTATTAAATTCTTAA"
SEQ2_TOP = "CAACGTGATTGCTTGTGACTTAA"
SEQ2_BOTTOM = "TTAAGTCACAAGCAATCAC"
SEQ3_TOP = "GATACCGTCGAC"       # preceded by one of TTCG / TGAC / TCCC linkers
SEQ3_BOTTOM = "GTCGACGGTATC"
RT_PRIMER = "TACACGACGCTCTTCCGATCT" + "N" * 6
FORWARD_PCR = il.TRUSEQ_P5_FULL

# Supplementary Table 4, A01 representative of each 96-member plate.
ROUND_WRITTEN = (
    ("round 1", "TTCGGCTTGGTTGCGCTTGGTTGC", "GTCAGCAACCAAGCGCAACCAAGC", BC1),
    ("round 2", "TGACACTTGGCGCTACTTGGCGCT", "GGGAAGCGCCAAGTAGCGCCAAGT", BC2),
    ("round 3", "TCCCGCCATTGGACGCCATTGGAC", "GTTGGTCCAATGGCGTCCAATGGC", BC3),
)


def _plate_duplex(name: str, top: str, bottom: str, identity) -> CohesiveDuplex:
    return cohesive_duplex(name, top, bottom, core_name=f"{name} A01 identity",
                           core_feature=identity, top_mod5="/5Phos/",
                           bottom_mod5="/5Phos/")


SEQ1 = cohesive_duplex("SEQ1 bead flank", SEQ1_TOP, SEQ1_BOTTOM,
                       core_name="PacI half-site + T7 promoter + Read-2 flank",
                       top_mod5="/5PCBio/", bottom_mod3="/3C3/")
ROUNDS = tuple(_plate_duplex(*row) for row in ROUND_WRITTEN)
SEQ2 = cohesive_duplex("SEQ2 terminal flank", SEQ2_TOP, SEQ2_BOTTOM,
                       core_name="terminal common flank", top_mod5="/5Phos/",
                       bottom_mod5="/5Phos/")

# Compatibility is an assembly invariant, not a prose assertion.
_END_CHAIN = (SEQ1.bottom_overhang, ROUNDS[0].top_overhang,
              ROUNDS[0].bottom_overhang, ROUNDS[1].top_overhang,
              ROUNDS[1].bottom_overhang, ROUNDS[2].top_overhang,
              ROUNDS[2].bottom_overhang, SEQ2.top_overhang)
for upstream, downstream in zip(_END_CHAIN[::2], _END_CHAIN[1::2]):
    if revcomp(upstream) != downstream:
        raise ValueError(f"incompatible Drop-scChIP ligation: {upstream}/{downstream}")


def oligos():
    rows = [f"<b>SEQ1 top</b> — 5′-/5PCBio/{SEQ1_TOP}-3′",
            f"<b>SEQ1 bottom</b> — 5′-{SEQ1_BOTTOM}/3C3/-3′"]
    for name, top, bottom, _identity in ROUND_WRITTEN:
        rows.extend((f"<b>{name} A01 top</b> — 5′-/5Phos/{top}-3′",
                     f"<b>{name} A01 bottom</b> — 5′-/5Phos/{bottom}-3′"))
    rows.extend((f"<b>SEQ2 top</b> — 5′-/5Phos/{SEQ2_TOP}-3′",
                 f"<b>SEQ2 bottom</b> — 5′-/5Phos/{SEQ2_BOTTOM}-3′",
                 f"<b>Random RT primer</b> — 5′-{RT_PRIMER}-3′",
                 f"<b>Forward PCR primer</b> — 5′-{FORWARD_PCR}-3′",
                 "<b>Reverse PCR primer</b> — 5′-CAAGCAGAAGACGGCATACGAGAT[index]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT-3′"))
    return tuple(rows)


def _barcode_segments(through: int = 3) -> list[Segment]:
    out = []
    for round_ in ROUNDS[:through]:
        if round_.top_overhang:
            out.append(Segment(f"{round_.name} incoming cohesive end",
                               round_.top_overhang))
        feat = next(s.feature for s in round_.scene.strands["top"].segs if s.feature)
        out.append(Segment(f"{round_.name} A01 identity", round_.paired_core,
                           "cbc", feature=feat))
    return out


def _barcode_ligation_stock(duplex: CohesiveDuplex, *, recipient: bool) -> Scene:
    """Draw the printed duplex with only the end used by this ligation marked."""
    top = duplex.scene.strands["top"]
    bottom = duplex.scene.strands["bottom"]
    core = top.segs[-1]
    core_other = bottom.segs[-1]
    scene = Scene()
    scene.strand("top", top.segs, label=top.label, mod5=top.mod5, mod3=top.mod3)
    scene.anneal("bottom", bottom.segs, to="top", pair=(core_other.name, core.name),
                 label=bottom.label, mod5=bottom.mod5, mod3=bottom.mod3)
    strand, end, owner = ("bottom", bottom.segs[0], "substrate") if recipient else (
        "top", top.segs[0], "adapter")
    scene.overhang(strand, end.name, polarity="5-prime", owner=owner)
    return scene


def _assembled_barcode_scene(through: int) -> Scene:
    parts = [Segment("bead flank", SEQ1_TOP), *_barcode_segments(through)]
    sc = Scene(); sc.strand("barcode strand", parts,
                            label=f"bead barcode through round {through}",
                            mod5="/5PCBio/")
    previous = "bead flank"
    for round_ in ROUNDS[:through]:
        incoming = f"{round_.name} incoming cohesive end"
        sc.junction("barcode strand", previous, incoming, f"{round_.name} ligation")
        previous = f"{round_.name} A01 identity"
    distal_round = ROUNDS[through - 1]
    distal_bottom = distal_round.scene.strands["bottom"]
    core = parts[-1]
    sc.anneal("retained distal bottom", distal_bottom.segs, to="barcode strand",
              pair=(distal_bottom.segs[-1].name, core.name),
              label="Distal duplex window carrying the recipient for the next round",
              mod5=distal_bottom.mod5)
    sc.overhang("retained distal bottom", distal_bottom.segs[0].name,
                polarity="5-prime", owner="substrate")
    sc.labels("barcode strand")
    return sc


def _completed_barcode_scene() -> Scene:
    parts = [Segment("bead flank", SEQ1_TOP), *_barcode_segments(),
             Segment("terminal CAAC cohesive end", SEQ2.top_overhang),
             Segment("terminal common flank", SEQ2.paired_core)]
    sc = Scene(); sc.strand("barcode strand", parts, label="completed bead barcode",
                            mod5="/5PCBio/")
    previous = "bead flank"
    for round_ in ROUNDS:
        incoming = f"{round_.name} incoming cohesive end"
        sc.junction("barcode strand", previous, incoming, f"{round_.name} ligation")
        previous = f"{round_.name} A01 identity"
    sc.junction("barcode strand", previous, "terminal CAAC cohesive end",
                "terminal-flank ligation")
    sc.note("barcode strand", "76-bp three-round barcode followed by the terminal common flank")
    sc.labels("barcode strand")
    return sc


def _barcoded_nucleosome_scene() -> Scene:
    parts = [Segment("T7 promoter", "TAATACGACTCACTATAGGGAGA"),
             Segment("Read-2 primer site", il.TRUSEQ_READ2, "r2"),
             *_barcode_segments(),
             Segment("terminal CAAC barcode boundary", SEQ2.top_overhang),
             Segment("published 12-bp linker", "GTGATTGCTTGT"),
             Segment("nucleosomal DNA", "X" * 40, placeholder=True)]
    sc = Scene(); sc.strand("template", parts, label="barcoded nucleosome template")
    sc.junction("template", "published 12-bp linker", "nucleosomal DNA",
                "barcode-to-nucleosome junction")
    sc.labels("template")
    return sc


def _ivt_scene(template: Scene) -> Scene:
    coding = template.strands["template"].segs
    promoter, *downstream = coding
    start_bases = promoter.top[len("TAATACGACTCACTATA"):]
    rna_parts = [Segment("Transcribed promoter suffix", start_bases.replace("T", "U"), inferred=True)]
    rna_parts.extend(replace(part, top=part.top.replace("T", "U"), inferred=True) for part in downstream)
    view = Scene.duplex(coding)
    view.strands["top"].label = "Coding DNA for the illustrated T7 promoter"
    view.strands["bottom"].label = "T7 DNA template"
    view.strand("released IVT RNA", rna_parts, at=len(promoter.top)-len(start_bases),
                label="Separate released barcoded RNA")
    return view


def _rt_scene() -> Scene:
    target = [Segment("barcode-derived RNA", "N" * 28, placeholder=True),
              Segment("RNA landing site", "N" * 6, placeholder=True),
              Segment("RNA beyond landing site", "N" * 18, placeholder=True)]
    primer = [Segment("Read-1 partial arm", RT_PRIMER[:-6], "r1"),
              Segment("random hexamer", RT_PRIMER[-6:], placeholder=True)]
    sc = Scene(); sc.strand("IVT RNA", target, label="linearly amplified RNA")
    sc.anneal("RT primer", primer, to="IVT RNA",
              pair=("random hexamer", "RNA landing site"),
              unpaired=("Read-1 partial arm",), label="SEQ4 random RT primer")
    sc.arrow("RT primer", "reverse transcription")
    sc.labels("RT primer")
    return sc


# Supplementary Figure 4 draws the final amplified strand from P7 to P5.
P5_UNIQUE = il.P5[:-4]
FINAL_LIBRARY = Construct([
    Segment("P7", il.P7, "p7"),
    Segment("i7 sample index", "N" * 8, "cbc", placeholder=True, feature=I7, inferred=True),
    Segment("Read-2 primer site", il.TRUSEQ_READ2, "r2"),
    *_barcode_segments(),
    Segment("terminal CAAC barcode boundary", SEQ2.top_overhang),
    Segment("published 12-bp linker", "GTGATTGCTTGT"),
    Segment("nucleosomal DNA", "X" * 150, placeholder=True),
    Segment("Read-1 primer site reverse complement", revcomp(il.TRUSEQ_READ1), "r1"),
    Segment("P5 unique portion reverse complement", revcomp(P5_UNIQUE), "p5"),
], name="Drop-scChIP-seq library")

def _cdna_segments():
    upstream = [*FINAL_LIBRARY.segments[2:-2]]
    return [Segment("SEQ4 handle", RT_PRIMER[:-6], "r1"),
            *complement_segments(upstream, suffix=" complement")]


def _pcr_contacts():
    scene = Scene()
    cdna = _cdna_segments()
    scene.strand("cDNA", cdna, label="Representative SEQ4-primed cDNA after RNA digestion")
    reverse = FINAL_LIBRARY.segments[:3]
    scene.anneal("indexed primer", reverse, to="cDNA",
                 pair=("Read-2 primer site", cdna[-1].name),
                 unpaired=("P7", "i7 sample index"), label="SEQ5 indexed primer")
    copied_suffix = complement_segments(cdna[:-1], suffix=" copy")
    scene.strand("first copy", [*reverse, *copied_suffix],
                 label="First extension product")
    part = RT_PRIMER[:-6]
    if not FORWARD_PCR.endswith(part):
        raise ValueError("SEQ5 forward primer must end with the SEQ4 handle")
    scene.anneal("forward primer", [Segment("5′ tail", FORWARD_PCR[:-len(part)]),
                                    Segment("3′ footprint", part)],
                 to="first copy", pair=("3′ footprint", copied_suffix[-1].name),
                 unpaired=("5′ tail",), label="SEQ5 forward primer")
    return scene

ACQUIRED_ROLES = ("Read 1", "Read 2")
SEQ_PRIMERS = sp.standard_primers(FINAL_LIBRARY, ACQUIRED_ROLES)
READ_LENGTHS = {"Read 1": 50, "Read 2": 100}
READ_USES = {"Read 1": "include", "Read 2": "extract_then_include"}
FINAL_CAPTION = ("Source-oriented P7→P5 strand. Read 1 enters nucleosomal DNA; Read 2 "
                 "reads the 76-bp bead-barcode region, the 12-bp linker and then genomic DNA.")
SEQUENCING_INTRO = ("Standard TruSeq primer sites are inferred from the completed library. "
                    "The defining study acquired 50 cycles for genomic Read 1 and 100 cycles "
                     "for barcode-side Read 2, with its first four cycles dark. "
                    "The SEQ5 primer carries an eight-base sample index. Its acquisition cycle count is unassigned.")


def workflow() -> Workflow:
    start_rows = [*SEQ1.scene.rows(),
                  *Scene.duplex([Segment("MNase-released nucleosomal DNA", "X" * 34,
                                         placeholder=True)],
                                label="MNase-released chromatin").rows()]
    wf = Workflow(MolecularState("Bead flank and MNase-released chromatin", tuple(start_rows)))
    for number, round_ in enumerate(ROUNDS, 1):
        wf.react(f"Split, ligate {round_.name} A01 representative, pool and resplit",
                 [*round_.scene.rows(), *_assembled_barcode_scene(number).rows()],
                 name=f"Bead barcode after {round_.name}",
                 note="Source-written strands determine both 4-nt 5′ cohesive ends; compatibility with adjacent rounds is checked during construction.")
    wf.react("Ligate the terminal SEQ2 common flank and cap incomplete products",
             [*SEQ2.scene.rows(), *_completed_barcode_scene().rows()],
             name="Completed bead barcode",
             note="SEQ3 blocking oligos carry a 5′ C3 spacer and 3′ inverted dT; they cap failed chains rather than contribute to complete products.")
    wf.react("Photorelease bead barcodes and barcode nucleosomes in fused droplets",
             _barcoded_nucleosome_scene().rows(), name="Barcoded nucleosomes",
             note="The final source schematic resolves a 76-bp barcode and 12-bp linker next to nucleosomal DNA. PacI processing closes and reopens the flanking half-sites.")
    wf.react("Immunoprecipitate the chosen histone mark and transcribe from T7",
             _ivt_scene(_barcoded_nucleosome_scene()).rows(), name="Linearly amplified barcoded RNA",
             note="Antibody enrichment selects the chromatin target; it does not add an inline target barcode. T7 IVT amplifies the recovered templates.")
    wf.react("Random-prime reverse transcription with SEQ4", _rt_scene().rows(),
             name="Random-primed cDNA",
             note="The six random bases are a priming tract, not a UMI. The 5′ arm supplies the partial Read-1 site.")
    wf.react("PCR with the exact P5 and indexed P7 primers",
             [*_pcr_contacts().rows(), *duplex_rows(FINAL_LIBRARY, label="sequencing library")],
             name="Final Illumina library",
             note="PCR completes the Read-1 site and adds P5, i7 and P7 while retaining the bead barcode beside the Read-2 site.")
    return wf


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/s41588-019-0424-9"
    graph = ProtocolGraph("Drop-scChIP-seq", authority=source)
    chromatin = graph.input("chromatin", "MNase-released nucleosomal chromatin",
                            MaterialKind.BIOLOGICAL, primary=True)
    bead_flank = graph.input("bead_flank", "SEQ1 bead flank", MaterialKind.ADAPTER,
                             state=_barcode_ligation_stock(SEQ1, recipient=True))
    current = bead_flank
    barcode_source = "Published Methods, Production of hydrogel beads carrying barcoded DNA adapters"
    barcode_ligase = graph.input("barcode_ligase", "T7 DNA ligase for split-and-pool assembly",
                                  MaterialKind.CATALYST, source=barcode_source)
    graph.declare_reviewed_scope((barcode_ligase.id,), barcode_source)
    for number, round_ in enumerate(ROUNDS, 1):
        adapter = graph.input(f"round_{number}_adapter", f"barcode round {number} duplex",
                              MaterialKind.ADAPTER, state=_barcode_ligation_stock(round_, recipient=False))
        assembled = graph.product(f"barcode_round_{number}",
                                  f"bead barcode after ligation round {number}",
                                  MaterialKind.MOLECULAR,
                                  state=_assembled_barcode_scene(number))
        donor, = adapter.state.overhangs
        recipient, = current.state.overhangs
        graph.react(f"barcode_ligation_{number}",
                    f"Ligate barcode round {number}, pool and resplit", StepKind.LIGATION,
                    ((current, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                     (barcode_ligase, InputRole.CATALYST)),
                    (assembled,), source=barcode_source,
                    geometry=AdapterLigationGeometry.known(
                        "cohesive", current.state, adapter.state, contact_pairs=((donor, recipient),),
                        statement="Supplementary Table 4 supplies the source-written cohesive duplex."))
        current = assembled
    terminal_flank = graph.input("terminal_flank", "SEQ2 terminal common flank",
                                 MaterialKind.ADAPTER, state=_barcode_ligation_stock(SEQ2, recipient=False))
    completed = graph.product("completed_barcode", "completed three-round bead barcode",
                              MaterialKind.MOLECULAR, state=_completed_barcode_scene())
    donor, = terminal_flank.state.overhangs
    recipient, = current.state.overhangs
    graph.react("terminal_ligation", "Ligate the terminal SEQ2 common flank",
                StepKind.LIGATION,
                ((current, InputRole.TEMPLATE), (terminal_flank, InputRole.STRUCTURAL)),
                (completed,), geometry=AdapterLigationGeometry.known(
                    "cohesive", current.state, terminal_flank.state, contact_pairs=((donor, recipient),),
                    statement="Supplementary Table 4 supplies the terminal SEQ2 stock."))
    droplet_condition = graph.input("droplet_condition", "bead–nucleosome droplet fusion",
                                    MaterialKind.CONDITION)
    barcoded = graph.product("barcoded_nucleosomes", "barcoded nucleosome templates",
                             MaterialKind.MOLECULAR, state=_barcoded_nucleosome_scene())
    graph.react("droplet_barcoding", "Photorelease bead barcodes and barcode nucleosomes",
                StepKind.ADAPTER_ATTACHMENT,
                ((chromatin, InputRole.TEMPLATE), (completed, InputRole.STRUCTURAL),
                 (droplet_condition, InputRole.CONDITION)), (barcoded,))
    antibody = graph.input("antibody", "histone-mark antibody", MaterialKind.SELECTION)
    selected = graph.product("selected_templates", "immunoprecipitated barcoded nucleosomes",
                             MaterialKind.MOLECULAR, state=_barcoded_nucleosome_scene())
    rejected = graph.product("unselected_templates", "unselected chromatin", MaterialKind.WASTE)
    graph.react("immunoprecipitation", "Immunoprecipitate the chosen histone mark",
                StepKind.AFFINITY_CAPTURE,
                ((barcoded, InputRole.TEMPLATE), (antibody, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "chromatin not retained by the antibody is washed away")
    ivt_source = "Grosselin et al. published Methods, sequencing-library preparation, extracted lines 1933–1947"
    elution = graph.input("chip_dna_elution", "Source SDS-containing ChIP elution buffer",
                          MaterialKind.CONDITION, source=ivt_source)
    released_dna = graph.product("released_chip_dna", "Promoter-bearing DNA released from ChIP particles",
                                 MaterialKind.MOLECULAR, state=selected.state)
    residual = graph.product("used_chip_particles", "Magnetic particles outside the DNA eluate",
                             MaterialKind.WASTE)
    graph.react("elute_chip_dna", "Recover the ChIP DNA eluate from the magnetic particles",
                StepKind.EXTRACTION, ((selected, InputRole.TEMPLATE), (elution, InputRole.CONDITION)),
                (released_dna, residual), source=ivt_source)
    graph.discard(residual, "Used magnetic support stays outside the selected DNA eluate.")
    dna_beads = graph.input("dna_cleanup_beads", "AMPure XP for the ChIP DNA eluate",
                            MaterialKind.SELECTION, source=ivt_source)
    restored = graph.product("recovered_ivt_template", "Water-eluted promoter-bearing DNA",
                             MaterialKind.MOLECULAR, state=selected.state)
    spent = graph.product("pre_ivt_cleanup_waste", "Fractions not carried into the water eluate",
                          MaterialKind.WASTE)
    graph.react("purify_ivt_template", "Purify recovered ChIP DNA before IVT", StepKind.CLEANUP,
                ((released_dna, InputRole.TEMPLATE), (dna_beads, InputRole.SELECTION)),
                (restored, spent), source=ivt_source)
    graph.discard(spent, "Material outside the retained DNA eluate.")
    graph.declare_reviewed_scope((elution.id, "elute_chip_dna", dna_beads.id, "purify_ivt_template"), ivt_source)
    t7 = graph.input("t7_polymerase", "T7 RNA polymerase", MaterialKind.CATALYST)
    rna = graph.product("ivt_rna", "linearly amplified barcoded RNA and promoter-bearing DNA",
                        MaterialKind.MOLECULAR, state=_ivt_scene(restored.state), inferred=True)
    graph.react("ivt", "Transcribe selected templates from the T7 promoter",
                StepKind.TRANSCRIPTION,
                ((restored, InputRole.TEMPLATE), (t7, InputRole.CATALYST)), (rna,))
    rna_beads = graph.input("rna_cleanup_beads", "1× RNAClean XP beads", MaterialKind.SELECTION)
    recovered_view = Scene()
    released = rna.state.strands["released IVT RNA"]
    recovered_view.strand("recovered RNA", released.segs, label="Recovered barcoded RNA")
    recovered_view.strand("other possible material", [role("Possible co-carried DNA and other remnants")])
    recovered_rna = graph.product("recovered_ivt_rna", "Recovered amplified RNA",
                                  MaterialKind.MOLECULAR, state=recovered_view)
    rna_waste = graph.product("rna_cleanup_waste", "Fractions excluded by RNA bead cleanup",
                               MaterialKind.WASTE)
    graph.react("rna_cleanup", "Purify transcribed RNA before reverse transcription",
                StepKind.CLEANUP, ((rna, InputRole.TEMPLATE), (rna_beads, InputRole.SELECTION)),
                (recovered_rna, rna_waste), changes_molecule=False)
    graph.discard(rna_waste, "Excluded during RNA bead recovery")
    rt_primer = graph.input("random_rt_primer", "SEQ4 random RT primer", MaterialKind.OLIGO,
                            state=_rt_scene())
    reverse_transcriptase = graph.input("reverse_transcriptase", "reverse transcriptase",
                                       MaterialKind.CATALYST)
    cdna = graph.product("cdna", "random-primed cDNA", MaterialKind.MOLECULAR,
                         state=_rt_scene())
    graph.react("reverse_transcription", "Random-prime reverse transcription with SEQ4",
                StepKind.REVERSE_TRANSCRIPTION,
                ((recovered_rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (cdna,))
    rna_digestion = graph.input("rna_digestion",
                                "RNA digestion catalyst role; the post-RT reagent is unassigned",
                                MaterialKind.CATALYST, inferred=True)
    cdna_state = Scene()
    cdna_state.strand("cDNA", _cdna_segments())
    digested = graph.product("rna_depleted_cdna", "cDNA and products of RNA digestion",
                             MaterialKind.MOLECULAR, state=cdna_state,
                             chemical_state=Construct(_cdna_segments(), name="Representative SEQ4 cDNA"))
    graph.react("digest_rna", "Digest RNA before PCR", StepKind.DIGESTION,
                ((cdna, InputRole.TEMPLATE), (rna_digestion, InputRole.CATALYST)), (digested,),
                reason="The published Methods specify post-RT RNA digestion. The catalyst identity "
                       "and strand products remain open. No physical separation is assigned.")
    graph.annotate(DetailView(digested.id, "Co-carried RNA populations",
                              "The reaction may retain RNA digestion products and residual RNA. "
                              "The schematic follows the representative cDNA.",
                              state=Construct([role("RNA digestion products and possible residual RNA")])))
    primer_source = "Grosselin et al. Supplementary Table 5, SEQ4 and SEQ5"
    p5 = graph.input("p5_primer", "SEQ5 forward PCR primer", MaterialKind.OLIGO,
                     state=Construct([Segment("SEQ5 forward", FORWARD_PCR)]), source=primer_source)
    p7 = graph.input("p7_primer", "SEQ5 indexed reverse PCR primer", MaterialKind.OLIGO,
                     state=Construct(FINAL_LIBRARY.segments[:3]), source=primer_source)
    polymerase = graph.input("pcr_polymerase", "PCR polymerase", MaterialKind.CATALYST)
    copy_reverse = PrimerExtension(
        digested.chemical_state, p7.state, len(il.TRUSEQ_READ2),
        "The SEQ5 reverse primer pairs to the copied SEQ1 flank after RNA digestion.")
    i7_copy = copy_reverse.product("Representative first SEQ5 reverse copy")
    first_strand = Scene()
    first_strand.strand("first PCR copy", list(i7_copy))
    copied = graph.product("seq5_first_copy", i7_copy.name, MaterialKind.MOLECULAR,
                           state=first_strand, chemical_state=i7_copy, inferred=True)
    graph.react("seq5_reverse_copy", "INFERRED within PCR — extend the indexed reverse primer",
                StepKind.EXTENSION, ((digested, InputRole.TEMPLATE),(p7, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (copied,),
                source=primer_source, geometry=copy_reverse)
    copy_forward = PrimerExtension(
        i7_copy, p5.state, len(RT_PRIMER) - 6,
        "The enlarged SEQ5 forward primer binds the copied SEQ4 handle.")
    complete = copy_forward.product("Representative SEQ5 library strand")
    founding_pair = Scene()
    founding_pair.strand("second PCR copy", list(complete))
    founding_pair.anneal("first PCR copy", list(i7_copy), to="second PCR copy",
                        pair=(i7_copy.segments[0].name, complete.segments[-1].name))
    founded = graph.product("seq5_second_copy", complete.name, MaterialKind.MOLECULAR,
                            state=founding_pair, chemical_state=complete, inferred=True)
    graph.react("seq5_forward_copy", "INFERRED within PCR — extend SEQ5 forward from the copied SEQ4 site",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE),(p5, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (founded,),
                source=primer_source, geometry=copy_forward)
    graph.declare_reviewed_scope(("seq5_reverse_copy", "seq5_forward_copy", copied.id, founded.id),
                                 primer_source)
    amplified = graph.product("pcr_library", "PCR product before gel size selection",
                              MaterialKind.LIBRARY, state=complete)
    graph.react("library_pcr", "Amplify the representative daughter with both SEQ5 primers", StepKind.PCR,
                ((founded, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.exact(
                    complete, PCRPrimer("SEQ5 forward", p5.state.top(), len(RT_PRIMER) - 6),
                    PCRPrimer("SEQ5 indexed reverse", p7.state.top(), len(il.TRUSEQ_READ2)),
                    statement="Both SEQ5 primer footprints are present after the two modelled copies."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    gel = graph.input("size_selection_gel", "Gel electrophoresis", MaterialKind.SELECTION)
    library = graph.product("library", "Gel size-selected sequencing library",
                            MaterialKind.LIBRARY, state=amplified.state)
    rejected_sizes = graph.product("excluded_gel_fraction", "DNA excluded by gel size selection",
                                   MaterialKind.WASTE)
    graph.react("select_library", "Size-select the amplified library by gel electrophoresis",
                StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (library, rejected_sizes), changes_molecule=False,
                reason="The published Methods specify gel size selection. The recovered interval is unassigned.")
    graph.discard(rejected_sizes, "Outside the retained gel fraction")
    graph.sequence(library, SequencingPlan(
        library=library.state, primers=SEQ_PRIMERS, acquired_roles=ACQUIRED_ROLES,
        unassigned_roles=("Index 1 (i7)",),
        read_lengths=READ_LENGTHS, read_uses=READ_USES, limitation=SEQUENCING_INTRO))
    graph.declare_reviewed_scope((
        "chromatin", "bead_flank", "round_1_adapter", "barcode_ligation_1",
        "round_2_adapter", "barcode_ligation_2", "round_3_adapter",
        "barcode_ligation_3", "terminal_flank", "terminal_ligation",
        "droplet_condition", "droplet_barcoding", "antibody", "immunoprecipitation",
        "t7_polymerase", "ivt", "random_rt_primer", "reverse_transcriptase",
        "rna_cleanup_beads", "rna_cleanup", "reverse_transcription", "rna_digestion", "digest_rna",
        "p5_primer", "p7_primer", "pcr_polymerase",
        "library_pcr", "size_selection_gel", "select_library", "library"), source)
    return graph.require_publishable()
