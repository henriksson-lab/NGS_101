"""ChAR-seq RNA–DNA bridge chemistry."""
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp
from protocol_model import role
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import blunt_duplex_scene, dA_tailed_scene, dA_tail_only
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)


TITLE = "ChAR-seq — chromatin-associated RNA sequencing"
NOTES = "01_char-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.7554/eLife.27024">'
          'Bell et al., <i>eLife</i> (2018)</a>, Figure 1—figure supplement 1 and caption.')
CAVEAT = ("<b>Published bridge variants:</b> <a href=\"https://cdn.elifesciences.org/articles/27024/elife-27024-fig1-figsupp1-v2.jpg\">"
          "Bell et al. 2018 Figure 1—figure supplement 1</a> "
          "draws 5′-App-AAAAAAACCGGCGTCCAAGGATCTAG-3′-Sp3 paired with "
          "3′-TGGCCGCAGGTTCCTAGATCCTAG-5′, with internal desthiobiotin-TEG and no UMI. "
          "<a href=\"https://pmc.ncbi.nlm.nih.gov/articles/PMC7607860/\">Limouse et al. 2020, Methods in Molecular Biology §2.3</a> instead prints top "
          "/5rApp/AANNNAAACCGGCGTCCAAGGATCTTTAATTAAGTCGCAG/3SpC3/ and bottom "
          "/5Phos/GATCTGCGACTTAATTAAAGATCCTTGGACGCCGG/iBiodT/T, adding NNN and a PacI site. "
          "This page models the defining 2018 bridge; "
          "the figure does not resolve the exact TEG attachment bond. "
          "The 2018 Methods name a NEBNext USER hairpin and TruSeq-compatible indexing, "
          "and leave the historical kit revision and index member unassigned. The diagram "
          "uses the single-index candidate from the later NEBNext E7335-family manual.")

BRIDGE_TOP = "AAAAAAACCGGCGTCCAAGGATCTAG"
# Ordered 5′→3′; the original figure draws this strand 3′→5′.
BRIDGE_BOTTOM = "GATCCTAGATCCTTGGACGCCGGT"
# Published graphic, not a preprint exception. Both ordering strings are pinned by
# tools/selftest.py; the source guard cannot extract bases from this raster original.
SOURCE_OLIGO_EXCEPTIONS = {
    "bridge": "Visually verified in published eLife Figure 1—figure supplement 1, "
              "elife-27024-fig1-figsupp1.jpg inside the PMC5962340 supplementary ZIP; "
              "5′→3′ top/bottom transcriptions pinned in tools/selftest.py. "
              "This is an image-only transcription exemption, not a text-match pass."
}
TOP_TAIL = "AAAAAA"  # six unpaired bases; the seventh A enters the duplex
TOP_CORE = "ACCGGCGTCCAAGGATCTAG"
BOTTOM_DPNII_TAIL = "GATC"
BOTTOM_CORE = "CTAGATCCTTGGACGCCGGT"
RETAINED_BRIDGE = "ACCGGCGTCCAAG"  # upstream of the DpnII cut

# Only the source-positive biological acquisition is declared here. Omitting
# an index reference primer is not a claim that no index read was acquired.
SEQ_PRIMERS = (sp.TRUSEQ["R1"],)


# Original NEB manual E7335/E7500/E7710/E7730 v8.0_6/24 p. 5.
NEB_SINGLE_INDEX_SOURCE = (
    "NEB E7335/E7500/E7710/E7730, v8.0_6/24, p. 5. "
    "Single-index candidate for Bell et al. Steps 23 and 25."
)
NEB_UNIVERSAL = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
NEB_INDEX_PREFIX = "CAAGCAGAAGACGGCATACGAGAT"
NEB_INDEX_ARM = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
NEB_INDEX_LENGTH = 6
NEB_INDEX_FAMILY = NEB_INDEX_PREFIX + "N" * NEB_INDEX_LENGTH + NEB_INDEX_ARM
NEB_INDEX_CONSTRUCT = Construct([
    Segment("P7", NEB_INDEX_PREFIX, "p7", inferred=True),
    Segment("i7 candidate family", "N" * NEB_INDEX_LENGTH, "cbc", placeholder=True, inferred=True,
            feature=feature("sample_index_i7", "sample_index", "whitelist",
                            whitelist="NEB E7335-family single-index tables")),
    Segment("Read 2 arm", NEB_INDEX_ARM, "r2", inferred=True),
], name="NEBNext indexed P7 primer family")


def _single_index_amplicon(opened):
    # The first base of the copied index arm is the preceding dA junction
    # already drawn on the contact.
    insert = [part for part in opened.strands["top"].segs
              if not part.is_role_token() and not part.name.startswith("upper ")]
    reverse_arm = revcomp(NEB_INDEX_ARM)
    if insert[-1].top != reverse_arm[0]:
        raise ValueError("The vendor amplicon arm disagrees with the modelled dA junction")
    p5_length = len(NEB_UNIVERSAL) - len(il.TRUSEQ_READ1)
    return Construct([
        Segment("P5 side", NEB_UNIVERSAL[:p5_length], "p5", inferred=True),
        Segment("Read 1 arm", NEB_UNIVERSAL[p5_length:], "r1", inferred=True),
        *insert,
        Segment("Copied index-primer arm", reverse_arm[1:], "r2", inferred=True),
        Segment("i7 candidate family", "N" * NEB_INDEX_LENGTH, "cbc", placeholder=True,
                inferred=True, feature=feature("sample_index_i7", "sample_index", "whitelist",
                                                whitelist="NEB E7335-family single-index tables")),
        Segment("P7 reverse complement", revcomp(NEB_INDEX_PREFIX), "p7", inferred=True),
    ], name="Inferred NEBNext single-index ChAR-seq library")


FINAL_CAPTION = ("INFERRED — One single-index NEBNext family architecture. The original "
                 "flies were sequenced with a 152-base single-end read. Bell et al. (2018) "
                 "name NEBNext Indexing Primers but not the kit revision or the index used; "
                 "the TruSeq-compatible Read 1 primer is inferred.")
READ_LENGTHS = {"Read 1": 152}
READ_SPECS = (
    sp.read_spec('Read 1', READ_LENGTHS['Read 1'],
                 'RNA-derived cDNA, bridge junction and nearby genomic DNA when reached', 'include'),
    sp.read_spec('Index 1 (i7)', 'unassigned', 'Index-read acquisition and cycles not reported by Bell et al. (2018)', 'undetermined'),
    sp.read_spec('Index 2 (i5)', 'unassigned', 'Index-read acquisition and cycles not reported by Bell et al. (2018)', 'undetermined'),
)
READ_SPECS_NOTE = (
    "The analysis selects reads with a single complete bridge and sequence on both sides. "
    "It assigns RNA and DNA by bridge polarity and keeps the original Read 1 identifier "
    "on the two resulting fragments. The source does not report index-read acquisition."
)
SEQUENCING_UNAVAILABLE = ("No second biological read was collected in the defining experiment. "
                          "Bell et al. (2018) do not report index-read cycles; the NEBNext hairpin "
                          "adapter arms are inferred from the standard NEB adaptor sequence.")


def oligos():
    return (
        f"<b>Candidate NEBNext Universal</b> — 5′-{NEB_UNIVERSAL[:-1]}*T-3′",
        f"<b>Candidate NEBNext index family</b> — 5′-{NEB_INDEX_FAMILY[:-1]}*T-3′ (six variable bases)",
        f"<b>2018 bridge top</b> — 5′-App-{BRIDGE_TOP}-3′-Sp3",
        f"<b>2018 bridge bottom</b> — 5′-{BRIDGE_BOTTOM}-3′ (internal desthiobiotin-TEG; the figure does not draw its attachment chemistry)",
    )


def bridge_scene() -> Scene:
    top = [Segment("5-prime RNA-ligation tail", TOP_TAIL),
           Segment("paired bridge top", TOP_CORE, "me")]
    bottom = [Segment("5-prime DpnII-side tail", BOTTOM_DPNII_TAIL, "me"),
              Segment("paired bridge bottom", BOTTOM_CORE, "me")]
    sc = Scene()
    sc.strand("bridge top", top, label="5′-adenylated top", mod5="App",
              mod3="Sp3")
    sc.anneal("bridge bottom", bottom, to="bridge top",
              pair=("paired bridge bottom", "paired bridge top"),
              unpaired=("5-prime DpnII-side tail", "5-prime RNA-ligation tail"),
              label="bottom strand with internal desthiobiotin-TEG")
    sc.mark("bridge bottom", "paired bridge bottom", "internal desthiobiotin-TEG; attachment chemistry not drawn in the source figure")
    sc.ligation_end("bridge top", "5-prime RNA-ligation tail", kind="single-strand",
                    polarity="5-prime", owner="adapter",
                    text="5′-App end ligates an RNA 3′-OH")
    sc.labels("bridge top")
    return sc


def _rna_ligation_substrate() -> Scene:
    sc = Scene()
    sc.strand("RNA substrate", [Segment("chromatin RNA", "R" * 28, placeholder=True)],
              label="Selected fragmented chromatin RNA", mod3="OH")
    sc.ligation_end("RNA substrate", "chromatin RNA", kind="single-strand",
                    polarity="3-prime", owner="substrate", text="RNA 3′-OH")
    return sc


def _rna_ligation_geometry(substrate: Scene, bridge: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "single-strand", substrate, bridge,
        statement="The printed 5′-App bridge top is selectively ligated to fragmented RNA 3′-OH ends by truncated T4 RNA ligase 2.")


def _rna_joined_scene(*, copied=False, opened=False, genome=True) -> Scene:
    """RNA ligation and Bst copying retain distinct RNA/DNA strand identities."""
    sc = Scene()
    core = RETAINED_BRIDGE if opened else TOP_CORE
    sc.strand("RNA–bridge", [Segment("chromatin RNA", "R" * 28, placeholder=True),
        Segment("bridge RNA-ligation tail", TOP_TAIL),
        Segment("bridge remainder", core, "me")],
        label="RNA covalently joined to bridge DNA", mod3="" if opened else "Sp3")
    sc.junction("RNA–bridge", "chromatin RNA", "bridge RNA-ligation tail", "T4 Rnl2(tr) ligation")
    bottom = [Segment("DpnII overhang" if opened else "original bottom 5-prime tail", "GATC", "me"),
              Segment("bridge bottom core", revcomp(core), "me")]
    if copied:
        bottom += [Segment("copied RNA-ligation tail", revcomp(TOP_TAIL)),
                   Segment("RNA-derived cDNA", "r" * 28, placeholder=True)]
    sc.anneal("bridge copy", bottom, to="RNA–bridge",
        pair=("bridge bottom core", "bridge remainder"),
        unpaired=(bottom[0].name,), label="Bst-extended DNA" if copied else "original DNA bridge primer")
    sc.mark("bridge copy", "bridge bottom core", "internal desthiobiotin-TEG; attachment chemistry not drawn in the source figure")
    if opened:
        sc.overhang("bridge copy", "DpnII overhang", polarity="5-prime", owner="adapter", text="DpnII-compatible bridge end")
    if genome:
        sc.strand("genomic DNA", [role("nearby chromatin DNA; separate from RNA–bridge")], label="genomic DNA population")
    return sc


def _genomic_end(sc=None):
    sc = Scene() if sc is None else sc
    sc.strand("genomic top", [Segment("genomic DpnII overhang", "GATC", "me"),
        Segment("genomic DNA body", "D" * 30, placeholder=True)], label="DpnII-cut genomic DNA")
    sc.anneal("genomic bottom", [Segment("genomic DNA complement", "d" * 30, placeholder=True)],
        to="genomic top", pair=("genomic DNA complement", "genomic DNA body"),
        label="genomic complementary strand")
    sc.overhang("genomic top", "genomic DpnII overhang", polarity="5-prime", owner="substrate", text="genomic 5-prime GATC end")
    return sc


def _dpnii_geometry(bridge: Scene, genome: Scene) -> AdapterLigationGeometry:
    donor, = bridge.overhangs
    recipient, = genome.overhangs
    return AdapterLigationGeometry.known(
        "cohesive", bridge, genome, contact_pairs=((donor, recipient),),
        statement="DpnII removes the bridge's 3′ C3-blocked distal piece and produces a GATC-compatible bridge end while cutting nearby genomic DNA to the same cohesive-end class.")


def _contact_scene(*, rna=False) -> Scene:
    sc = Scene.duplex([
        Segment("retained RNA" if rna else "RNA-derived cDNA", "R" * 28, placeholder=True),
        Segment("bridge RNA-ligation tail", TOP_TAIL),
        Segment("retained bridge", RETAINED_BRIDGE, "me"),
        Segment("DpnII genomic junction", "GATC", "me"),
        Segment("nearby genomic DNA", "D" * 30, placeholder=True),
    ], label="RNA/DNA strand paired to DNA; RNA persists" if rna else "cDNA–bridge–genomic DNA chimera")
    if rna:
        sc.note("top", "Mixed-polymer strand: RNA persists on the RNA side; bridge and genomic portions are DNA.")
        sc.note("bottom", "DNA strand: Bst-generated cDNA across the RNA side, with bridge/genomic DNA at the other end.")
    sc.junction("top", "retained RNA" if rna else "RNA-derived cDNA", "bridge RNA-ligation tail", "RNA-side bridge")
    sc.junction("top", "retained bridge", "DpnII genomic junction",
                "DpnII cohesive ligation")
    _mark_capture_tag(sc)
    sc.labels("top")
    return sc


def _mark_capture_tag(scene):
    scene.mark("bottom", "retained bridge'", "internal desthiobiotin-TEG; attachment chemistry not drawn in the source figure")


def _contact_interval(label, insert, *, right_arm=None):
    """Keep the internal contact duplex while leaving its adapted ends unassigned."""
    top = [
        role("NEBNext hairpin adapter on the opposite end", inferred=True),
        *insert,
        right_arm if right_arm is not None else role("NEBNext hairpin adapter", inferred=True),
    ]
    scene = Scene.duplex(
        top, on=insert.segments[1].name, label=label,
        unpaired=tuple(part.name + "'" for part in top if part.is_role_token()),
    )
    return scene


NEB_R1_ARM = il.NEBNEXT_ARM_READ1   # USER-opened arm ending in the 3' T
NEB_R2_ARM = il.NEBNEXT_ARM_READ2   # USER-opened arm after the 12-base stem
NEB_STEM = 12
NEB_ADAPTER_SCOPE = ("INFERRED — standard NEBNext Adaptor for Illumina (NEB E7601-family "
                     "hairpin) arms after USER; Bell et al. (2018) name the NEBNext USER "
                     "hairpin adapter but do not print it")


def _opened_contact(label, adapted_insert):
    """Both USER-opened NEBNext forks on the dA-tailed contact (inferred arms)."""
    r1_tail = len(NEB_R1_ARM) - NEB_STEM - 1
    def arms(prefix):
        return ([Segment(prefix + " Read 1 arm tail", NEB_R1_ARM[:r1_tail], "r1", inferred=True),
                 Segment(prefix + " Read 1 stem + T", NEB_R1_ARM[r1_tail:], "r1", inferred=True)],
                [Segment(prefix + " Read 2 stem", NEB_R2_ARM[:NEB_STEM], "r2", inferred=True),
                 Segment(prefix + " Read 2 arm tail", NEB_R2_ARM[NEB_STEM:], "r2", inferred=True)])
    insert = list(adapted_insert)
    top_r1, top_r2 = arms("upper")
    bottom_r1, bottom_r2 = arms("lower")
    body = insert[:-1]
    bottom = [*bottom_r1, *complement_segments(body),
              Segment("lower insert dA", "A", inferred=True), *bottom_r2]
    scene = Scene()
    scene.strand("top", [*top_r1, *insert, *top_r2], label=label)
    scene.anneal("bottom", bottom, to="top", pair=(body[1].name + "'", body[1].name),
                 unpaired=("lower Read 1 arm tail", "lower Read 2 arm tail",
                           "upper Read 1 arm tail", "upper Read 2 arm tail"))
    return scene


def _distal_bridge_fragment():
    """The DpnII-detached source bridge piece retains the original C3 block."""
    distal_top = TOP_CORE[len(RETAINED_BRIDGE):]
    retained_bottom = "GATC" + revcomp(RETAINED_BRIDGE)
    if not BRIDGE_BOTTOM.endswith(retained_bottom):
        raise ValueError("source bridge cannot be partitioned at the declared DpnII cut")
    distal_bottom = BRIDGE_BOTTOM[:-len(retained_bottom)]
    scene = Scene()
    scene.strand("distal top", [Segment("new DpnII 5-prime tail", distal_top[:4]),
                                Segment("distal top paired core", distal_top[4:])],
                 label="detached C3-blocked bridge piece", mod3="Sp3")
    scene.anneal("distal bottom", [Segment("original bottom 5-prime tail", distal_bottom[:4]),
                                   Segment("distal bottom paired core", distal_bottom[4:])],
                 to="distal top", pair=("distal bottom paired core", "distal top paired core"),
                 unpaired=("new DpnII 5-prime tail", "original bottom 5-prime tail"))
    scene.labels("distal top")
    return scene


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.7554/eLife.27024 Figure 1—figure supplement 1 (published image); extended protocol Steps 1–27"
    hairpin_source = source + "; NEBNext kit family named in 2018 Methods; E7335/E7600 manuals are candidate family references, not version or index assignments"
    graph = ProtocolGraph("ChAR-seq", authority=source)
    contact = graph.input("contact", "fixed chromatin-associated RNA–DNA contact",
                          MaterialKind.BIOLOGICAL, primary=True)
    fragmentation = graph.input("rna_fragmentation", "RNA-fragmentation condition",
                                MaterialKind.CONDITION)
    fragmented = graph.product("fragmented_contact", "fragmented RNA beside chromatin DNA",
                               MaterialKind.MOLECULAR, state=_rna_ligation_substrate())
    graph.react("fragment_rna", "Fragment chromatin-associated RNA", StepKind.FRAGMENTATION,
                ((contact, InputRole.TEMPLATE), (fragmentation, InputRole.CONDITION)),
                (fragmented,))
    bridge = graph.input("bridge", "2018 pre-annealed desthiobiotinylated ChAR-seq bridge",
                         MaterialKind.ADAPTER, state=bridge_scene())
    rna_ligase = graph.input("rna_ligase", "truncated T4 RNA ligase 2 (R55K K227Q, trKQ) in 25% PEG",
                             MaterialKind.CATALYST)
    rna_joined = graph.product("rna_joined", "RNA-ligated bridge",
                               MaterialKind.MOLECULAR, state=_rna_joined_scene())
    graph.react("rna_ligation", "The RNA 3′ end joins the activated bridge", StepKind.LIGATION,
                ((fragmented, InputRole.TEMPLATE), (bridge, InputRole.STRUCTURAL),
                 (rna_ligase, InputRole.CATALYST)), (rna_joined,),
                geometry=_rna_ligation_geometry(fragmented.state, bridge.state))
    bst = graph.input("bst", "Bst 3.0 reverse transcriptase", MaterialKind.CATALYST)
    stabilized = graph.product("stabilized_hybrid", "RNA/cDNA–bridge hybrid",
                               MaterialKind.MOLECULAR, state=_rna_joined_scene(copied=True))
    graph.react("reverse_transcription", "The bridge’s DNA strand primes the first cDNA copy",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna_joined, InputRole.TEMPLATE), (rna_joined, InputRole.SELF_PRIMER), (bst, InputRole.CATALYST)), (stabilized,))
    dpnii = graph.input("dpnii", "DpnII", MaterialKind.CATALYST)
    opened_bridge = graph.product("opened_bridge", "DpnII-opened RNA/cDNA bridge",
                                  MaterialKind.MOLECULAR, state=_rna_joined_scene(copied=True, opened=True, genome=False))
    genomic_end = graph.product("genomic_end", "nearby DpnII-cut genomic DNA",
                                MaterialKind.MOLECULAR, state=_genomic_end())
    detached = graph.product("detached_bridge_piece", "DpnII-detached distal bridge fragment retaining the C3 block",
                             MaterialKind.MOLECULAR, state=_distal_bridge_fragment())
    graph.react("dpnii_digest", "DpnII exposes complementary ends on the bridge and genomic DNA",
                StepKind.DIGESTION,
                ((stabilized, InputRole.TEMPLATE), (dpnii, InputRole.CATALYST)),
                (opened_bridge, genomic_end, detached))
    graph.mark_terminal(Terminal(detached.id, Disposition.UNRESOLVED,
        "DpnII cleavage releases this distal bridge piece; no separate physical removal is assigned at this step."))
    dna_ligase = graph.input("dna_ligase", "T4 DNA ligase", MaterialKind.CATALYST)
    chimera = graph.product("contact_chimera", "RNA–bridge–DNA contact chimera",
                            MaterialKind.MOLECULAR, state=_contact_scene(rna=True))
    graph.react("contact_ligation", "The opened bridge joins nearby genomic DNA",
                StepKind.LIGATION,
                ((opened_bridge, InputRole.TEMPLATE), (genomic_end, InputRole.STRUCTURAL),
                 (dna_ligase, InputRole.CATALYST)), (chimera,), geometry=_dpnii_geometry(opened_bridge.state, genomic_end.state))
    dna_pol = graph.input("dna_polymerase", "E. coli DNA polymerase I with limiting RNase H",
                          MaterialKind.CATALYST)
    duplex = graph.product("contact_duplex", "double-stranded contact chimera",
                           MaterialKind.MOLECULAR, state=_contact_scene())
    graph.react("second_strand", "A DNA copy replaces RNA in the contact duplex", StepKind.EXTENSION,
                ((chimera, InputRole.TEMPLATE), (dna_pol, InputRole.CATALYST)), (duplex,))
    protk = graph.input("proteinase_k", "SDS/NaCl with proteinase K, 70 C overnight",
                        MaterialKind.CATALYST)
    reversed_dna = graph.product("reversed_dna", "crosslink-reversed, precipitated contact DNA",
                                 MaterialKind.MOLECULAR, state=_contact_scene())
    graph.react("reverse_crosslinks", "Reverse crosslinks and precipitate the DNA",
                StepKind.DEPROTEINIZATION,
                ((duplex, InputRole.TEMPLATE), (protk, InputRole.CATALYST)), (reversed_dna,))
    shear = graph.input("shearing_condition", "Covaris shearing to ~200 bp", MaterialKind.CONDITION)
    sheared = graph.product("sheared_contacts", "sheared bridge-bearing contacts",
                            MaterialKind.MOLECULAR, state=_contact_scene())
    graph.react("shear", "Shearing shortens the contact DNA", StepKind.FRAGMENTATION,
                ((reversed_dna, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (sheared,))
    streptavidin = graph.input("streptavidin", "Dynabeads MyOne Streptavidin T1",
                               MaterialKind.SELECTION)
    captured = graph.product("captured_contacts", "purified biotin-bearing contacts",
                             MaterialKind.MOLECULAR, state=_contact_scene())
    uncaptured = graph.product("uncaptured_contacts", "non-bridge-bearing fragments",
                               MaterialKind.WASTE)
    graph.react("capture", "Streptavidin retains fragments carrying the bridge", StepKind.AFFINITY_CAPTURE,
                ((sheared, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, uncaptured))
    graph.discard(uncaptured, "fragments lacking the internal biotin bridge are washed away")
    end_repair = graph.input("end_repair_enzymes", "NEBNext End Prep enzyme mix (on bead)",
                             MaterialKind.CATALYST)
    insert = Construct(captured.state.strands["top"].segs, name="sheared bridge-bearing contact")
    blunt = blunt_duplex_scene(insert, label="blunt contact duplex")
    _mark_capture_tag(blunt)
    repaired = graph.product("repaired_contacts", "end-repaired contact duplexes",
                             MaterialKind.MOLECULAR, state=blunt)
    graph.react("end_repair", "End repair blunts the captured duplexes", StepKind.END_REPAIR,
                ((captured, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)),
                (repaired,))
    tailing = graph.input("tailing_polymerase", "NEBNext End Prep enzyme mix (dA tailing)",
                          MaterialKind.CATALYST)
    tailed_state = dA_tail_only(insert, top_five_prime_phosphate=None,
                                bottom_five_prime_phosphate=None)
    tailed_scene = dA_tailed_scene(tailed_state, label="dA-tailed contact duplex")
    _mark_capture_tag(tailed_scene)
    tailed = graph.product("tailed_contacts", "dA-tailed contact duplexes",
                           MaterialKind.MOLECULAR, state=tailed_scene)
    graph.react("da_tail", "A single 3′ dA projects from each end", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)), (tailed,))
    # Draw a single regional join while retaining the hairpin topology as a role.
    contact = Segment("contact flank", "XXXXXXXXXXXX", placeholder=True)
    tail = tailed.state.strands["top"].segs[-1]
    tip = Segment("inferred adapter 3′ dT", "T", inferred=True)
    ready = Scene()
    ready.strand("contact", [contact, tail], mod3="OH")
    ready.anneal("hairpin tip", [tip], to="contact", pair=(tip.name, tail.name),
                 label="INFERRED local hairpin tip; remainder outside this view")
    recipient = next(end for end in tailed.state.overhangs if end.strand == "top")
    donor = ready.ligation_end("hairpin tip", tip.name, kind="cohesive", polarity="3-prime")
    geometry = AdapterLigationGeometry.known(
        "cohesive", tailed.state, ready, contact_pairs=((donor, recipient),),
        statement="The reported dA-tailed substrate and NEBNext USER hairpin "
                                    "support an inferred local 3′ dA/dT junction.")
    junction = Segment("local adapter junction", tail.top, inferred=True)
    adapted_insert = Construct([*insert, junction])
    adapter_arm = role("hairpin arm continuing into the USER-sensitive loop", inferred=True)
    joined = _contact_interval("INFERRED — hairpin-ligated contact", adapted_insert,
                               right_arm=adapter_arm)
    _mark_capture_tag(joined)
    joined.junction("top", junction.name, adapter_arm.name, "contact joins the hairpin 5′ end")
    hairpin = graph.input("hairpin_adapter", "NEBNext USER hairpin adapter", MaterialKind.ADAPTER,
                          source=hairpin_source, inferred=True)
    hairpin_ligated = graph.product("hairpin_ligated", "hairpin-adapted contact library",
                                    MaterialKind.MOLECULAR, state=joined, inferred=True, source=hairpin_source)
    graph.react("hairpin_ligation", "A hairpin adapter joins the dA-tailed contact", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (hairpin, InputRole.STRUCTURAL),
                 (dna_ligase, InputRole.CATALYST)), (hairpin_ligated,),
                geometry=geometry,
                source=hairpin_source)
    user = graph.input("user_enzyme", "USER enzyme", MaterialKind.CATALYST)
    opened_view = _opened_contact("INFERRED — USER-opened contact with NEBNext arms", adapted_insert)
    _mark_capture_tag(opened_view)
    opened_view.junction("top", junction.name, "upper Read 2 stem", "retained contact-to-adapter bond")
    opened = graph.product("opened_library", "USER-opened adapter library",
                           MaterialKind.MOLECULAR, state=opened_view, source=hairpin_source, inferred=True)
    graph.react("user_opening", "USER opens the attached hairpins", StepKind.DIGESTION,
                ((hairpin_ligated, InputRole.TEMPLATE), (user, InputRole.CATALYST)),
                (opened,), source=hairpin_source)
    post_user_wash = graph.input("post_user_wash", "Step22: twice750µl1×TWB; first wash warmed50°C2min", MaterialKind.SELECTION)
    washed_opened = graph.product("washed_opened_library", "washed on-bead USER-opened contacts", MaterialKind.MOLECULAR, state=opened.state)
    user_waste = graph.product("post_user_waste", "post-ligation/USER supernatant and TWB washes", MaterialKind.WASTE)
    graph.react("wash_user_opened", "Wash the USER-treated on-bead library", StepKind.CLEANUP,
                ((opened, InputRole.TEMPLATE), (post_user_wash, InputRole.SELECTION)), (washed_opened, user_waste))
    graph.discard(user_waste, "Step22 explicitly discards the supernatant and wash fractions")
    p5 = graph.input("p5_primer", "NEBNext Universal PCR primer", MaterialKind.OLIGO,
                     state=NEB_UNIVERSAL, source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
    p7 = graph.input("p7_primer", "NEBNext indexed P7 PCR primer", MaterialKind.OLIGO,
                     state=NEB_INDEX_FAMILY, source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
    pcr = graph.input("pcr_polymerase", "NEBNext High-Fidelity PCR master mix",
                      MaterialKind.CATALYST)
    mix_water = graph.input("pcr1_mix_water", "Water for the Step 23 premix", MaterialKind.MOLECULAR)
    pcr1_mix = graph.product("prepared_pcr1_mix", "Mixed Step 23 primer and polymerase stock",
                             MaterialKind.MOLECULAR)
    graph.react("prepare_pcr1_mix", "Assemble one Step 23 mix for on-bead PCR and analytical qPCR",
                StepKind.GENERIC, ((mix_water, InputRole.TEMPLATE), (pcr, InputRole.CATALYST),
                                   (p5, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL)), (pcr1_mix,),
                changes_molecule=False, source=hairpin_source)
    on_bead_mix = graph.product("on_bead_mix", "Step 23 on-bead amplification mix", MaterialKind.MOLECULAR)
    reserved_mix = graph.product("reserved_qpcr_mix", "Step 23 mix reserved for Step 25 qPCR",
                                 MaterialKind.MOLECULAR)
    graph.react("reserve_qpcr_mix", "Divide prepared mix between on-bead PCR and qPCR",
                StepKind.SPLIT, ((pcr1_mix, InputRole.TEMPLATE),), (on_bead_mix, reserved_mix),
                changes_molecule=False, source=hairpin_source)

    def mix_components(portion):
        forward = graph.product(portion.id + "_forward", "Universal primer in this portion", MaterialKind.OLIGO, state=NEB_UNIVERSAL,
                                source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
        reverse = graph.product(portion.id + "_reverse", "Indexing primer in this portion", MaterialKind.OLIGO, state=NEB_INDEX_CONSTRUCT,
                                source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
        enzyme = graph.product(portion.id + "_enzyme", "PCR master mix in this portion", MaterialKind.CATALYST)
        graph.react(portion.id + "_components", "Identify components of the same prepared mix",
                    StepKind.GENERIC, ((portion, InputRole.TEMPLATE),), (forward, reverse, enzyme),
                    changes_molecule=False, source=hairpin_source)
        return ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST))

    on_bead_reagents = mix_components(on_bead_mix)
    qpcr_reagents = mix_components(reserved_mix)
    pcr1 = graph.product("pcr1", "on-bead eight-cycle indexed amplification product",
                         MaterialKind.MOLECULAR, state=_single_index_amplicon(washed_opened.state),
                         source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
    graph.react("index_pcr", "Indexed PCR copies the bridge-bearing insert on bead",
                StepKind.PCR,
                ((washed_opened, InputRole.TEMPLATE), *on_bead_reagents), (pcr1,),
                geometry=StrandPCRGeometry(
                    washed_opened.state,
                    tuple(PCRStrandContact(strand, on_bead_reagents[1][0].id, NEB_INDEX_CONSTRUCT,
                                           1 + len(NEB_R2_ARM)) for strand in ("top", "bottom")),
                    NEB_ADAPTER_SCOPE + ". The candidate index primer spans the insert dA and "
                    "the opened Read 2 arm on both strands; the Universal primer acts on the copies."),
                source=hairpin_source)
    candidate_contacts = PCRGeometry.exact(
        pcr1.state,
        PCRPrimer("NEBNext Universal candidate", NEB_UNIVERSAL, inferred=True),
        PCRPrimer("NEBNext Index family candidate", NEB_INDEX_FAMILY, inferred=True),
        statement="Contacts on the inferred single-index PCR1 product. "
                  "Bell et al. (2018) do not report which index member was used.",
    )
    bead_separation = graph.input("pcr1_bead_separation", "Step23: magnetically pellet original streptavidin beads after PCR1", MaterialKind.SELECTION)
    pcr1_solution = graph.product("pcr1_supernatant", "soluble eight-cycle PCR1 amplicons", MaterialKind.MOLECULAR, state=pcr1.state)
    original_beads = graph.product("pcr1_beads", "original streptavidin beads and remaining bound material", MaterialKind.MOLECULAR)
    graph.react("recover_pcr1_supernatant", "Collect PCR1 supernatant after magnetic separation", StepKind.CLEANUP,
                ((pcr1, InputRole.TEMPLATE), (bead_separation, InputRole.SELECTION)), (pcr1_solution, original_beads), changes_molecule=False)
    graph.mark_terminal(Terminal(original_beads.id, Disposition.UNRESOLVED, "Step24 processes PCR supernatant; no later disposition of the original magnetic beads is assigned."))
    first_ampure = graph.input("first_ampure", "Step24: equal-volume1:1 AMPureXP;70%EtOHwash;30µl10mMTrispH8eluate", MaterialKind.SELECTION)
    cleaned1 = graph.product("pcr1_cleaned", "Step24 eluate of eight-cycle amplicons", MaterialKind.MOLECULAR, state=pcr1.state)
    saved_first_supernatant = graph.product("pcr1_saved_supernatant", "Step24 AMPure supernatant retained until completed-library QC", MaterialKind.MOLECULAR)
    first_wash = graph.product("pcr1_ethanol_wash", "Step24 70%ethanol wash supernatant", MaterialKind.WASTE)
    graph.react("first_ampure_cleanup", "Clean PCR1 supernatant with1:1 AMPure and elute30µl", StepKind.CLEANUP,
                ((pcr1_solution, InputRole.TEMPLATE), (first_ampure, InputRole.SELECTION)),
                (cleaned1, saved_first_supernatant, first_wash))
    graph.mark_terminal(Terminal(saved_first_supernatant.id, Disposition.STORED, "Step24 explicitly saves this supernatant until library validation by qPCR/Bioanalyzer, for troubleshooting."))
    graph.discard(first_wash, "Step24 removes the ethanol wash supernatant before elution")
    qpcr_aliquot = graph.product("qpcr_aliquot", "5µl Step24 eluate for cycle-determination qPCR", MaterialKind.MOLECULAR, state=cleaned1.state)
    production_aliquot = graph.product("production_aliquot", "remaining25µl Step24 eluate for production PCR2", MaterialKind.MOLECULAR, state=cleaned1.state)
    graph.react("split_pcr1_eluate", "Allocate5µl to qPCR and25µl to production amplification", StepKind.SPLIT,
                ((cleaned1, InputRole.TEMPLATE),), (qpcr_aliquot, production_aliquot), changes_molecule=False)
    qpcr_mix = graph.input("cycle_qpcr_mix", "Step 25 SYBR Green added to the reserved PCR mix", MaterialKind.CONDITION)
    qpcr_product = graph.product("qpcr_product", "qPCR-amplified analytical5µl aliquot", MaterialKind.MOLECULAR, state=qpcr_aliquot.state)
    graph.react("cycle_qpcr", "Determine additional cycles to reach about one-third saturation", StepKind.PCR,
                ((qpcr_aliquot, InputRole.TEMPLATE), *qpcr_reagents, (qpcr_mix, InputRole.CONDITION)), (qpcr_product,),
                geometry=candidate_contacts, source=NEB_SINGLE_INDEX_SOURCE)
    cycle_choice = graph.product("pcr2_cycle_choice", "Additional cycle count from the analytical qPCR",
                                 MaterialKind.CONDITION)
    assessed = graph.product("assessed_qpcr", "Analytical qPCR fraction", MaterialKind.QC)
    graph.react("assess_cycle_qpcr", "Use the qPCR trace to set the production cycle count",
                StepKind.GENERIC, ((qpcr_product, InputRole.TEMPLATE),), (assessed, cycle_choice),
                changes_molecule=False, source=hairpin_source)
    graph.mark_terminal(Terminal(assessed.id, Disposition.QC, "Analytical material from the cycle-selection assay."))
    prep_source = "Bell et al. eLife version 2, library PCR 2, Steps 24–25"
    pcr2_p5 = graph.input("pcr2_universal_primer", "2.5 µL NEBNext Universal primer for PCR2",
                          MaterialKind.OLIGO, state=NEB_UNIVERSAL,
                          source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
    pcr2_p7 = graph.input("pcr2_indexed_primer", "2.5 µL NEBNext Indexing primer for PCR2",
                          MaterialKind.OLIGO, state=NEB_INDEX_FAMILY,
                          source=NEB_SINGLE_INDEX_SOURCE, inferred=True)
    pcr2_stock = graph.input("pcr2_master_mix", "30 µL 2× NEBNext High-Fidelity master mix for PCR2",
                             MaterialKind.MOLECULAR, source=prep_source)
    pcr2_mix = graph.product("pcr2_mix", "Off-bead PCR2 mixture prepared from the production aliquot",
                             MaterialKind.MOLECULAR, state=production_aliquot.state)
    graph.react("prepare_index_pcr2", "Assemble PCR2 from the retained PCR1 eluate and fresh reagents",
                StepKind.GENERIC,
                ((production_aliquot, InputRole.TEMPLATE), (pcr2_p5, InputRole.STRUCTURAL),
                 (pcr2_p7, InputRole.STRUCTURAL), (pcr2_stock, InputRole.STRUCTURAL)),
                (pcr2_mix,), changes_molecule=False, source=prep_source)
    pcr2_reagents = mix_components(pcr2_mix)
    graph.declare_reviewed_scope(("prepare_index_pcr2", pcr2_mix.id + "_components", pcr2_p5.id, pcr2_p7.id, pcr2_stock.id), prep_source)
    pcr2 = graph.product("pcr2_product", "off-bead production-PCR2 amplicons", MaterialKind.MOLECULAR,
                         state=pcr2_mix.state)
    graph.react("index_pcr2", "The retained indexed product is amplified off bead", StepKind.PCR,
                ((pcr2_mix, InputRole.TEMPLATE), *pcr2_reagents,
                 (cycle_choice, InputRole.CONDITION)), (pcr2,),
                geometry=candidate_contacts, source=NEB_SINGLE_INDEX_SOURCE)
    high_beads = graph.input("high_size_ampure", "Step26:0.5×AMPureXP (30µl beads per60µl PCRmix), RT5min", MaterialKind.SELECTION)
    upper_supernatant = graph.product("upper_size_supernatant", "Step26 first-bind supernatant, source-described0–500bp fraction", MaterialKind.MOLECULAR, state=pcr2.state)
    stored_high = graph.product("stored_high_size_beads", "Step26 first-bind high-size beads with70%EtOH added", MaterialKind.MOLECULAR)
    graph.react("high_size_selection", "The largest products bind first", StepKind.SELECTION,
                ((pcr2, InputRole.TEMPLATE), (high_beads, InputRole.SELECTION)), (upper_supernatant, stored_high))
    graph.mark_terminal(Terminal(stored_high.id, Disposition.STORED, "Step26 adds70%EtOH to the larger-fragment beads and sets them aside."))
    low_beads = graph.input("low_size_ampure", "Step26:add another30µl beads (0.5×original60µl; cumulative1:1)", MaterialKind.SELECTION)
    target_bound = graph.product("polishing_bound", "Step26 cumulative1:1 bound target fraction", MaterialKind.MOLECULAR, state=pcr2.state)
    saved_low = graph.product("saved_low_size_supernatant", "Step26 second-bind low-size/adaptor-dimer supernatant", MaterialKind.MOLECULAR)
    graph.react("low_size_selection", "Intermediate-size products bind while short products remain in solution", StepKind.SELECTION,
                ((upper_supernatant, InputRole.TEMPLATE), (low_beads, InputRole.SELECTION)), (target_bound, saved_low))
    graph.mark_terminal(Terminal(saved_low.id, Disposition.STORED, "Step26 explicitly saves this low-size supernatant just in case; it is not recorded as discarded."))
    ethanol = graph.input("polishing_wash", "Step26:two700µl70%EtOHwashes;dry~5min;elute50µl20mMTrispH8", MaterialKind.SELECTION)
    eluate = graph.product("polished_eluate", "Recovered ~100–500 bp eluate", MaterialKind.MOLECULAR,
                            state=target_bound.state, source=hairpin_source, inferred=True)
    ethanol_waste = graph.product("polishing_ethanol_waste", "Step26 discarded ethanol wash supernatants", MaterialKind.WASTE)
    graph.react("polishing_elution", "The selected library is recovered in the eluate", StepKind.CLEANUP,
                ((target_bound, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)), (eluate, ethanol_waste))
    graph.discard(ethanol_waste, "Step26 explicitly discards both ethanol wash supernatants")
    bioanalyzer = graph.product("bioanalyzer_qc", "Analytical material for High Sensitivity Bioanalyzer",
                                MaterialKind.QC, state=eluate.state)
    quantification = graph.product("phix_qpcr_qc", "Analytical material for PhiX qPCR quantification",
                                   MaterialKind.QC, state=eluate.state)
    library = graph.product("library", "Polished library stock retained for sequencing",
                            MaterialKind.LIBRARY, state=eluate.state, inferred=True)
    graph.react("allocate_final_qc", "Reserve separate portions for final QC and quantification",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),),
                (bioanalyzer, quantification, library), changes_molecule=False)
    final_assay_source = "Published ChAR-seq Step 27, Library QC and quantification."
    size_assay = graph.input("final_bioanalyzer", "High Sensitivity Bioanalyzer assay",
                            MaterialKind.CONDITION)
    size_result = graph.product("final_size_profile", "Analytical library size profile", MaterialKind.QC)
    graph.react("measure_final_size", "Measure a 1:10 library dilution on the Bioanalyzer",
                StepKind.GENERIC, ((bioanalyzer,InputRole.TEMPLATE),(size_assay,InputRole.CONDITION)),
                (size_result,),changes_molecule=False,source=final_assay_source)
    graph.mark_terminal(Terminal(size_result.id,Disposition.QC,"Library sizing observation."))
    phix_assay = graph.input("phix_qpcr_assay", "Published PhiX qPCR quantification method",
                             MaterialKind.CONDITION)
    quantity = graph.product("final_qpcr_result", "Analytical library quantity", MaterialKind.QC)
    graph.react("measure_final_quantity", "Quantify reserved library material by PhiX qPCR",
                StepKind.GENERIC, ((quantification,InputRole.TEMPLATE),(phix_assay,InputRole.CONDITION)),
                (quantity,),changes_molecule=False,source=final_assay_source)
    graph.mark_terminal(Terminal(quantity.id,Disposition.QC,"Library quantification observation."))
    graph.declare_reviewed_scope((size_assay.id,phix_assay.id,'measure_final_size','measure_final_quantity'),final_assay_source)
    acquisition_source = "Bell et al. published ChAR-seq library preparation, PMC5962340 JATS line 911"
    platform = graph.input("sequencing_platform", "Illumina MiSeq or NextSeq",
                           MaterialKind.CONDITION, source=acquisition_source)
    submitted = graph.product("submitted_library", "Retained ChAR-seq library submitted for sequencing",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Submit the retained fly library for the reported single-end acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", submitted.id), acquisition_source)
    graph.sequence(submitted, SequencingPlan(
        library=submitted.state,
        primers=SEQ_PRIMERS, acquired_roles=("Read 1",),
        read_lengths=READ_LENGTHS, read_uses={"Read 1": "include"},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation=SEQUENCING_UNAVAILABLE + " The original reports MiSeq and NextSeq. "
                   "GSE97131 also includes control libraries, so no individual run is assigned to this graph."))
    graph.declare_reviewed_scope((
        "contact", "rna_fragmentation", "fragment_rna", "bridge", "rna_ligase",
        "rna_ligation", "bst", "reverse_transcription", "dpnii", "dpnii_digest", "detached_bridge_piece",
        "dna_ligase", "contact_ligation", "dna_polymerase", "second_strand",
        "proteinase_k", "reverse_crosslinks",
        "shearing_condition", "shear", "streptavidin", "capture",
        "end_repair_enzymes", "end_repair", "tailing_polymerase", "da_tail",
        "hairpin_adapter", "hairpin_ligation", "user_enzyme", "user_opening",
        "post_user_wash", "wash_user_opened", "washed_opened_library",
        "p5_primer", "p7_primer", "pcr_polymerase", "index_pcr", "pcr1",
        "pcr1_bead_separation", "recover_pcr1_supernatant", "first_ampure", "first_ampure_cleanup",
        "pcr1_cleaned", "pcr1_saved_supernatant", "split_pcr1_eluate", "qpcr_aliquot", "production_aliquot",
        "pcr1_mix_water", "prepare_pcr1_mix", "reserve_qpcr_mix", "on_bead_mix_components",
        "reserved_qpcr_mix_components", "cycle_qpcr_mix", "cycle_qpcr", "qpcr_product",
        "assess_cycle_qpcr", "pcr2_cycle_choice", "index_pcr2", "pcr2_product",
        "high_size_ampure", "high_size_selection", "stored_high_size_beads", "low_size_ampure",
        "low_size_selection", "saved_low_size_supernatant", "polishing_wash", "polishing_elution", "allocate_final_qc", "library"), source)
    return graph.require_publishable()
