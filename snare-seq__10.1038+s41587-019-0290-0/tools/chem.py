"""SNARE-seq RNA and accessible-chromatin molecular states.

Authority: Chen, Lake & Zhang, Nat. Biotechnol. 37:1452 (2019), PMC6893138 JATS
Methods (tagmentation, nuclei barcoding, library preparation, NGS sequencing) and
Supplementary Table 4 ("Oligonucleotide sequences").  Drop-seq (Macosko 2015) is the
cited predecessor for droplets, bead primers and the Nextera XT cDNA library.
"""
import illumina as il
import nextera as nx
import seqprimers as sp

from chemdraw import Construct, MolecularState, Row, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from assembly_geometry import pcr_product
from protocol_graph import (DetailView, Highlight, Disposition, Input, InputRole, Material, MaterialKind,
                            ProtocolGraph, SequencingPlan, Step, StepKind, Terminal)

TITLE = "SNARE-seq — transcriptome and chromatin accessibility"
NOTES = "01_snare-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41587-019-0290-0">'
          'Chen et al., <i>Nature Biotechnology</i> (2019)</a>.')
SUMMARY = ("Both libraries use a 30-cycle Read 1 for the shared cell barcode and UMI. "
           "RNA Read 2 is 80 bases of transcript-derived sequence. Accessibility uses "
           "75-base genomic reads in the Index 1 and Read 2 slots, with eight Index 2 "
           "cycles for sample demultiplexing. The RNA index acquisitions remain unassigned.")
CAVEAT = ('<b>Published table cross-reference error:</b> The <a href="https://doi.org/10.1038/s41587-019-0290-0">article Methods</a> name “Table S3” for Nextera-R1-rc-polyA. '
          '<a href="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-019-0290-0/MediaObjects/41587_2019_290_MOESM5_ESM.xlsx">Table S3</a> instead contains differential-accessibility results. '
          'The actual /5Phos/ Nextera-R1-rc-polyA sequence is in the “Oligonucleotide sequences” sheet of '
          '<a href="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-019-0290-0/MediaObjects/41587_2019_290_MOESM6_ESM.xlsx">Table S4</a>; this model uses that printed strand. The source does not identify a particular library’s index-primer member. '
          '<br><b>Inferred RNA-library ends:</b> the cDNA library is made “with Nextera XT kit as described previously” (Drop-seq); its P5-side primer, '
          'the bases joining P5 to the Read1CustSeqB site, and the i7 adapter are inferred from the cited Drop-seq route. The companion view checks local primer contacts on that reference; the exact study choices remain open. '
          'HP10/HP11 are Illumina reagent primer mixes named, not printed, by the paper; their Nextera Read 1/Read 2 sites are inferred.')

BEAD_SMART = "AAGCAGTGGTATCAACGCAGAGTAC"
BEAD_SPACER = "T" * 8
CELL_NT, UMI_NT = 12, 8
# Supplementary Table 4 prints the 63-nt splint as ...CCGACG + A31; the first of those
# As completes the S5 complement, leaving a 30-nt poly(A) beyond the 33-nt Nextera arm.
BEAD_DT, SPLINT_POLYA = "T" * 30, "A" * 30
SPLINT = nx.ME_RC + nx.S5_RC + SPLINT_POLYA
NEXTERA_R1_BK = nx.S5 + nx.ME
NEXTERA_AD2_BK = nx.S7_RC
TSO = "AAGCAGTGGTATCAACGCAGAGTGAAT"  # followed by rGrGrG as ordered
TSO_PCR = "AAGCAGTGGTATCAACGCAGAGT"
NEXTERA_R2 = nx.S7 + nx.ME
# Supplementary Table 4, verbatim (first member of each index family; *: phosphorothioate).
P501_TSO = "AATGATACGGCGACCACCGAGATCTACACTAGATCGCGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC"
AD2_1 = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGAGATGT"
READ1_CUSTOM = "GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC"
TSO_INDEX_SPACER = P501_TSO[len(il.P5) + 8:-len(BEAD_SMART)]
if (P501_TSO[:len(il.P5)] != il.P5 or TSO_INDEX_SPACER + BEAD_SMART != READ1_CUSTOM
        or revcomp(il.P7_RC) + "TCGCCTTA" + nx.S7 + nx.ME[:6] != AD2_1):
    raise AssertionError("Supplementary Table 4 index primers changed shape")


def _cell_segment():
    return Segment("12-nt cell barcode", "N" * CELL_NT, "cbc",
                   feature=feature("cell_barcode", "cell_barcode", "combinatorial",
                                   note="12 split-pool synthesis cycles (Drop-seq); "
                                   "ChemGenes Macosko201110 beads, no fixed list"))


def _umi_segment():
    return Segment("8-nt UMI", "N" * UMI_NT, "umi",
                   feature=feature("umi", "umi", "random"))


def _bead_segments():
    return [Segment("bead spacer", BEAD_SPACER),
            Segment("bead SMART handle", BEAD_SMART, "r1"),
            _cell_segment(), _umi_segment(), Segment("bead oligo-dT", BEAD_DT)]


def _tagged_segments():
    return [Segment("S5 handle", nx.S5, "s5"),
            Segment("left mosaic end", nx.ME, "me"),
            Segment("accessible genomic fragment", "X" * 42, placeholder=True),
            Segment("right mosaic-end complement", nx.ME_RC, "me"),
            Segment("S7-handle complement", nx.S7_RC, "s7")]


def tagmented_scene():
    sc = Scene.duplex(_tagged_segments(), label="productive TDE1-tagged chromatin")
    sc.junction("top", "left mosaic end", "accessible genomic fragment", "Tn5 transfer")
    sc.junction("top", "accessible genomic fragment", "right mosaic-end complement",
                "Tn5 transfer")
    sc.note("top", "Only an S5 end binds the capture splint; later PCR selects the asymmetric S5/S7 product.")
    sc.labels("top")
    return sc


def capture_scene():
    """Exact three-strand S5-end/splint/bead capture intermediate."""
    sc = Scene()
    sc.strand("tagged DNA", [Segment("S5 handle", nx.S5, "s5"),
                             Segment("mosaic end", nx.ME, "me"),
                             Segment("accessible genomic DNA", "X" * 36,
                                     placeholder=True)],
              label="tagmented accessible DNA")
    sc.anneal("phosphorylated capture splint", [
        Segment("mosaic-end reverse complement", nx.ME_RC, "me"),
        Segment("S5-handle reverse complement", nx.S5_RC, "s5"),
        Segment("30-nt poly(A) capture tail", SPLINT_POLYA),
    ], to="tagged DNA", pair=("mosaic-end reverse complement", "mosaic end"),
              label="Nextera-R1-rc-polyA", mod5="/5Phos/")
    sc.anneal("bead oligo", _bead_segments(), to="phosphorylated capture splint",
              pair=("bead oligo-dT", "30-nt poly(A) capture tail"),
              label="Drop-seq bead oligo")
    sc.mark("phosphorylated capture splint", "30-nt poly(A) capture tail",
            "hybridization transfers this chromatin end to the barcode bead")
    sc.labels("phosphorylated capture splint")
    sc.labels("bead oligo")
    return sc


def atac_template():
    return Construct([
        *_bead_segments(),
        Segment("copied S5 handle", nx.S5, "s5"),
        Segment("copied left mosaic end", nx.ME, "me"),
        Segment("accessible genomic fragment", "X" * 42, placeholder=True),
        Segment("right mosaic-end complement", nx.ME_RC, "me"),
        Segment("S7-handle complement", nx.S7_RC, "s7"),
    ], name="gap-filled and ligated SNARE-seq chromatin template")


def gap_filled_scene():
    sc = Scene.duplex(list(atac_template()), label="barcoded chromatin PCR template")
    sc.junction("bottom", "copied left mosaic end'", "accessible genomic fragment'",
                "T7 ligation after gap fill")
    sc.mark("top", "12-nt cell barcode", "same bead identity as the RNA branch")
    sc.labels("top")
    return sc


def preamp_product():
    # The PCR starts inside the SMART handle, so the bead's eight-T spacer is absent.
    return Construct(list(atac_template())[1:], name="SNARE-seq common ATAC preamp product")


def rna_preamp_template():
    return Construct([
        *_bead_segments()[1:],
        Segment("Transcript cDNA and switch junction", "[copied interval]", placeholder=True),
        Segment("Copied TSO-PCR handle", revcomp(TSO_PCR), "r1"),
    ], name="Representative paired cDNA from the common preamplification")


def rna_preamp_scene(template):
    unknown = tuple(part.name + "'" for part in template if part.is_role_token())
    return Scene.duplex(list(template), label=template.name, unpaired=unknown)


def preamp_scene(template=None):
    sc = Scene.duplex(list(preamp_product() if template is None else template),
                      label="Nextera-R2 / TSO-PCR amplicon")
    sc.mark("top", "12-nt cell barcode", "cell identity")
    sc.mark("top", "8-nt UMI", "used for RNA molecules")
    sc.labels("top")
    return sc


def atac_library():
    """P5xx-Tso / Ad2.x chromatin library (Supplementary Table 4 primers)."""
    return Construct([
        Segment("P5", il.P5, "p5"),
        Segment("i5 (P50x-Tso)", "J" * 8, "cbc", placeholder=True,
                feature=feature("sample_index_i5", "sample_index", "whitelist",
                                whitelist="Supplementary Table 4 P501–P506-Tso")),
        Segment("P5xx-Tso linker", TSO_INDEX_SPACER),
        *preamp_product(),
        Segment("i7 (Ad2.x)", "I" * 8, "cbc", placeholder=True,
                feature=feature("sample_index_i7", "sample_index", "whitelist",
                                whitelist="Supplementary Table 4 Ad2.1–Ad2.6")),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="SNARE-seq accessibility library")


def rna_library():
    """Nextera XT cDNA library; adapter ends beyond the bead handle are inferred."""
    return Construct([
        Segment("P5 (inferred)", il.P5, "p5", inferred=True),
        Segment("P5-to-SMART linker (inferred)", TSO_INDEX_SPACER, inferred=True),
        Segment("bead SMART handle", BEAD_SMART, "r1"),
        _cell_segment(), _umi_segment(), Segment("bead oligo-dT", BEAD_DT),
        Segment("cDNA (3′ end)", "X" * 42, placeholder=True),
        Segment("Nextera XT mosaic-end complement (inferred)", nx.ME_RC, "me", inferred=True),
        Segment("S7 complement (inferred)", nx.S7_RC, "s7", inferred=True),
        Segment("i7 (inferred, not read)", "I" * 8, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_index_i7", "sample_index", "unknown")),
        Segment("P7 reverse complement (inferred)", il.P7_RC, "p7", inferred=True),
    ], name="SNARE-seq RNA library")


def tagged_rna_precursor():
    scene = Scene()
    scene.strand("retained bead end", [
        Segment("Bead SMART handle", BEAD_SMART, inferred=True),
        _cell_segment(), _umi_segment(),
        Segment("Fragment and tag intervals", "[cDNA and partial Nextera end]", placeholder=True),
    ], label="Representative bead-end contribution of tagmented cDNA")
    scene.note("retained bead end", "The view follows a retained bead end. The opposite tag "
               "and gap-fill state, and other recovered fragment classes, remain unassigned.")
    return scene


def dropseq_rna_contact_reference():
    template = Construct([
        Segment("Bead SMART handle", BEAD_SMART, inferred=True),
        _cell_segment(), _umi_segment(),
        Segment("Transcript cDNA", "X" * 24, placeholder=True),
        Segment("Copied Nextera XT terminal assembly", nx.ME_RC + nx.S7_RC, inferred=True),
    ], name="Conditional bead-end cDNA copy from the cited Drop-seq route")
    forward = PCRPrimer("Drop-seq P5-TSO Hybrid", il.P5 + READ1_CUSTOM, len(BEAD_SMART))
    reverse = PCRPrimer("Drop-seq N701 example", nx.n7xx_primer("TCGCCTTA"), len(nx.S7))
    return PCRGeometry.exact(
        template, forward, reverse,
        statement="The published Drop-seq supplement names these primers for retaining the "
                  "cDNA 3′ end. This contact view shows the paired sites if the bead and "
                  "tagmentation ends have both been copied. The exact SNARE-seq primer "
                  "orders, occupied sites and sample index remain open.")


_SRC = "Chen et al. 2019 Methods (NGS sequencing) and Supplementary Table 4"
READ1_CUST = sp.custom("Read 1", "Read1CustSeqB", READ1_CUSTOM, _SRC)
HP10 = sp.custom("Index 1 (i7)", "HP10 in the Index 1 slot (Nextera Read 1 site, inferred)",
                 nx.READ1_PRIMER, "Chen et al. 2019 Methods names HP10; contents not printed",
                 note="75-cycle genomic read from the S5/ME end")
HP11 = sp.custom("Read 2", "HP11 (Nextera Read 2 site, inferred)", nx.READ2_PRIMER,
                 "Chen et al. 2019 Methods names HP11; contents not printed")
RNA = rna_library()
ATAC = atac_library()
RP = (READ1_CUST, HP11)
AP = (READ1_CUST, HP10, HP11)
FINAL_LIBRARIES = (
    ("RNA library", RNA, RP,
     "Read 1 (30 cycles, Read1CustSeqB) reads the 12-nt cell barcode, 8-nt UMI and oligo-dT; "
     "Read 2 (80 cycles, HP11) reads cDNA. Ends beyond the bead handle are inferred.",
     "HiSeq 2500: Read1CustSeqB for Read 1 (30 bp) and HP11 for Read 2 (80 bp); no index read is stated."),
    ("Accessibility library", ATAC, AP,
     "Read 1 (30 cycles) reads the same bead barcode and UMI; HP10 in the Index 1 slot and HP11 "
     "read 75 bp from each genomic end. The 8-bp Index 2 (i5) read is stated but its "
     "priming site is not printed, so it is not drawn.",
     "HiSeq 2500: Read1CustSeqB Read 1 (30 bp), HP10 Index 1 (75 bp), HP11 Read 2 (75 bp), "
     "plus an 8-bp Index 2 read for demultiplexing (not drawn; primer not printed)."),
)

# Methods "NGS Sequencing": the chromatin run also acquires an 8-bp Index 2 read whose
# priming site is not printed; it is declared as acquired without a represented site.
ATAC_INDEX2_READ = sp.read_spec("Index 2 (i5)", 8, "P50x-Tso i5 index", "demultiplex")


def oligos():
    return [f"<b>Nextera-R1-rc-polyA</b> — 5′-/5Phos/{SPLINT}-3′",
            f"<b>Nextera-R1-bk</b> — 5′-/5Phos/{NEXTERA_R1_BK}/3InvdT/-3′",
            f"<b>Nextera-Ad2-bk</b> — 5′-/5Phos/{NEXTERA_AD2_BK}/3InvdT/-3′",
            f"<b>TSO</b> — 5′-{TSO}rGrGrG-3′",
            f"<b>Tso-PCR</b> — 5′-{TSO_PCR}-3′",
            f"<b>Nextera-R2</b> — 5′-{NEXTERA_R2}-3′",
            f"<b>P501-Tso, example i5 primer</b> — 5′-{P501_TSO[:-2]}*A*C-3′",
            f"<b>Ad2.1_TAAGGCGA, example i7 primer</b> — 5′-{AD2_1}-3′",
            f"<b>Read1CustomSeqB</b> — 5′-{READ1_CUSTOM}-3′"]


def protocol_graph() -> ProtocolGraph:
    """RNA and chromatin captured on one bead, co-amplified, then split in two halves."""
    source = "Chen et al. 2019, doi:10.1038/s41587-019-0290-0"
    graph = ProtocolGraph(TITLE, authority=source)

    def add_input(key, label, kind, *, primary=False, state=None):
        graph.add_input(Material(key, label, kind, primary=primary, source=source, state=state))

    def add_step(key, label, kind, ports, products, *, geometry=None):
        products = tuple(products)
        graph.add_step(Step(key, label, kind, tuple(ports),
                            tuple(x.id for x in products), geometry=geometry,
                            source=source), products)

    def mol(key, label, state=None, kind=MaterialKind.MOLECULAR, *, chemical_state=None):
        return Material(key, label, kind, state=state, source=source, chemical_state=chemical_state)

    add_input("nucleus", "~200,000 permeabilized nuclei (poly(A) RNA + chromatin)",
              MaterialKind.BIOLOGICAL, primary=True)
    add_input("loaded_tn5_adapters", "TDE1-loaded Nextera adapters", MaterialKind.ADAPTER)
    add_input("tde1", "TDE1 Tagment DNA Enzyme (37 °C, 30 min)", MaterialKind.CATALYST)
    tagged = mol("tagmented_nucleus", "nucleus with productively tagmented chromatin",
                 tagmented_scene())
    tag_waste = mol("non_library_tn5_products",
                    "symmetric S5/S5 and S7/S7 Tn5 products", kind=MaterialKind.WASTE)
    add_step("tagment", "Tagment accessible chromatin in nuclei", StepKind.TAGMENTATION,
             (Input("nucleus", InputRole.TEMPLATE),
              Input("loaded_tn5_adapters", InputRole.STRUCTURAL),
              Input("tde1", InputRole.CATALYST)), (tagged, tag_waste))
    graph.mark_terminal(Terminal(tag_waste.id, Disposition.DISCARD,
                                 "candidate: not the asymmetric S5/S7 product; not selectively "
                                 "amplified by the S5-side capture and Nextera-R2/Tso-PCR pair"))

    add_input("capture_splint", "phosphorylated Nextera-R1-rc-polyA splint (in lysis buffer)",
              MaterialKind.OLIGO, state=SPLINT)
    add_input("barcode_bead_oligo", "Drop-seq barcoded bead primers (ChemGenes Macosko201110)",
              MaterialKind.OLIGO)
    captured = mol("captured_nucleus", "RNA and chromatin captured on one barcode bead",
                   capture_scene())
    add_step("capture", "Co-encapsulate nuclei and beads; 72 °C 5 min lysis releases Tn5; "
             "splint and poly(A) RNA hybridize to the bead", StepKind.HYBRIDIZATION,
             (Input(tagged.id, InputRole.TEMPLATE),
              Input("capture_splint", InputRole.STRUCTURAL),
              Input("barcode_bead_oligo", InputRole.STRUCTURAL)), (captured,))
    add_input("droplet_breaker", "Source perfluoro-octanol droplet-breaking reagent",
              MaterialKind.CONDITION)
    recovered = mol("harvested_barcode_beads", "Barcode beads harvested from the broken droplets",
                    captured.state)
    separated_emulsion = mol("emulsion_residue", "Nonretained emulsion and free liquid",
                             kind=MaterialKind.WASTE)
    add_step("harvest_beads", "Break the droplets with perfluoro-octanol and harvest the beads",
             StepKind.EXTRACTION,
             (Input(captured.id, InputRole.TEMPLATE),
              Input("droplet_breaker", InputRole.CONDITION)), (recovered, separated_emulsion))
    graph.discard(separated_emulsion, "Outside the transferred bead fraction.")
    add_input("nextera_r1_bk", "Nextera-R1-bk blocking oligo (/5Phos/ … /3InvdT/)",
              MaterialKind.OLIGO, state=NEXTERA_R1_BK)
    add_input("nextera_ad2_bk", "Nextera-Ad2-bk blocking oligo (/5Phos/ … /3InvdT/)",
              MaterialKind.OLIGO, state=NEXTERA_AD2_BK)
    add_input("blocking_ssc", "6× SSC for the source blocker wash", MaterialKind.CONDITION)
    blocked = mol("blocked_beads", "Beads after incubation with blocking oligos in 6× SSC")
    blocker_liquid = mol("blocker_wash_liquid", "Separated liquid from the blocking wash",
                          kind=MaterialKind.WASTE)
    add_step("block", "Wash harvested beads with blocking oligos in 6× SSC",
             StepKind.CLEANUP,
             (Input(recovered.id, InputRole.TEMPLATE),
              Input("nextera_r1_bk", InputRole.STRUCTURAL),
              Input("nextera_ad2_bk", InputRole.STRUCTURAL),
              Input("blocking_ssc", InputRole.CONDITION)), (blocked, blocker_liquid))
    graph.discard(blocker_liquid, "Removed from the retained bead preparation.")
    wash_material = blocked
    for key, buffer, label in (
        ("wash_ssc_again", "Fresh 6× SSC", "Wash the blocked beads again with 6× SSC"),
        ("wash_rt_buffer", "Reverse-transcription buffer", "Wash the beads once with RT buffer"),
    ):
        buffer_key = key + "_stock"
        add_input(buffer_key, buffer, MaterialKind.CONDITION)
        retained_beads = mol(key + "_kept", "Barcode bead fraction retained after the buffer wash")
        wash_liquid = mol(key + "_removed", "Separated buffer and carried material",
                         kind=MaterialKind.WASTE)
        add_step(key, label, StepKind.CLEANUP,
                 (Input(wash_material.id, InputRole.TEMPLATE),
                  Input(buffer_key, InputRole.CONDITION)), (retained_beads, wash_liquid))
        graph.discard(wash_liquid, "Removed during the source wash.")
        wash_material = retained_beads

    add_input("tso", "Template Switch Oligo (rGrGrG 3′ end)", MaterialKind.OLIGO, state=TSO)
    add_input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    add_input("gap_fill_polymerase", "Hemo KlenTaq", MaterialKind.CATALYST)
    add_input("t7_ligase", "T7 DNA ligase", MaterialKind.CATALYST)
    rna_cdna = mol("barcoded_cdna", "cell-barcoded, UMI-bearing, template-switched cDNA",
                   (Row(chunks=[("SMART handle — cell barcode — UMI — dT — cDNA — TSO", None, False)]),))
    sealed = mol("sealed_atac", "gap-filled, splint-ligated, bead-extended chromatin template",
                 gap_filled_scene())
    add_input("rt_ligation_condition", "Room temperature 30 min, then 42 °C 90 min", MaterialKind.CONDITION)
    add_step("rt_ligation", "One RT/ligation mix on the beads: RT with template switching, "
             "gap fill and splint-side ligation",
             StepKind.REVERSE_TRANSCRIPTION,
             (Input(wash_material.id, InputRole.TEMPLATE),
              Input("rt_ligation_condition", InputRole.CONDITION),
              Input("tso", InputRole.STRUCTURAL),
              Input("reverse_transcriptase", InputRole.CATALYST),
              Input("gap_fill_polymerase", InputRole.CATALYST),
              Input("t7_ligase", InputRole.CATALYST)), (rna_cdna, sealed))
    add_input("exonuclease_i", "Exonuclease I", MaterialKind.CATALYST)
    add_input("exo_i_condition", "37 °C for 45 min", MaterialKind.CONDITION)
    exo_beads = mol("exo_treated_beads", "beads carrying barcoded cDNA and chromatin templates")
    exo_waste = mol("exo_digested", "single-stranded oligos digested by Exonuclease I",
                    kind=MaterialKind.WASTE)
    add_step("exo_i", "Exonuclease I treatment of the beads", StepKind.DIGESTION,
             (Input(rna_cdna.id, InputRole.TEMPLATE), Input(sealed.id, InputRole.TEMPLATE),
              Input("exonuclease_i", InputRole.CATALYST),
              Input("exo_i_condition", InputRole.CONDITION)), (exo_beads, exo_waste))
    graph.mark_terminal(Terminal(exo_waste.id, Disposition.DISCARD,
                                 "digested by Exonuclease I; which bead-bound species it removes "
                                 "is not stated (Drop-seq: unextended primers)"))

    bead_count = graph.input("preamp_bead_count", "Select an aliquot of 10,000 beads",
                             MaterialKind.CONDITION, source=source)
    aliquot_beads = mol("preamp_bead_aliquot", "10,000 Exonuclease I-treated beads")
    remaining_beads = mol("remaining_beads", "Exonuclease-treated stock outside the 10,000-bead aliquot")
    graph.react("allocate_preamp_beads", "Take 10,000 beads from the treated stock", StepKind.SAMPLING,
                ((exo_beads, InputRole.TEMPLATE), (bead_count, InputRole.CONDITION)),
                (aliquot_beads, remaining_beads), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(remaining_beads.id, Disposition.UNRESOLVED,
                                 "Outside the selected preamplification aliquot; later fate open."))
    spin = graph.input("preamp_bead_spin", "Centrifugation of the allocated bead aliquot",
                       MaterialKind.SELECTION, source=source)
    preamp_beads = mol("preamp_beads", "Pelleted 10,000 beads for preamplification")
    spin_liquid = mol("preamp_bead_supernatant", "Liquid remaining after bead pelleting")
    graph.react("pellet_preamp_beads", "Pellet the aliquot and transfer the beads to common PCR",
                StepKind.SELECTION,
                ((aliquot_beads, InputRole.TEMPLATE), (spin, InputRole.SELECTION)),
                (preamp_beads, spin_liquid), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(spin_liquid.id, Disposition.UNRESOLVED,
        "The selected PCR uses the beads. Handling of the liquid after the spin is unassigned."))

    add_input("tso_pcr", "Tso-PCR", MaterialKind.OLIGO, state=TSO_PCR)
    add_input("nextera_r2", "Nextera-R2", MaterialKind.OLIGO, state=NEXTERA_R2)
    add_input("pcr_polymerase", "PCR polymerase (not named)", MaterialKind.CATALYST)
    rna_template = rna_preamp_template()
    rna_duplex = rna_preamp_scene(rna_template)
    class_separator = Row(chunks=[("Independent transcript cDNA product", None, False)])
    chromatin_copy = preamp_product()
    mixed_preamp_state = MolecularState("Common preamplification products", (
        *preamp_scene(chromatin_copy).rows(), class_separator, *rna_duplex.rows(),
    ))
    preamp = mol("common_preamp", "co-amplified cDNA and chromatin product (10,000 beads)",
                 mixed_preamp_state, chemical_state=chromatin_copy)
    add_step("preamp_pcr", "PCR 10,000 beads with Nextera-R2 / Tso-PCR for 16 cycles", StepKind.PCR,
             (Input(preamp_beads.id, InputRole.TEMPLATE),
              Input("tso_pcr", InputRole.STRUCTURAL), Input("nextera_r2", InputRole.STRUCTURAL),
              Input("pcr_polymerase", InputRole.CATALYST)), (preamp,),
             geometry=PCRGeometry.exact(
                 atac_template(), PCRPrimer("Tso-PCR", TSO_PCR),
                 PCRPrimer("Nextera-R2", NEXTERA_R2),
                 statement="Supplementary Table 4 prints both primers; drawn on the chromatin "
                 "product. cDNA amplifies through Tso-PCR sites at both ends."))
    add_input("preamp_column", "Column purification supplies (kit and buffers unassigned)",
              MaterialKind.SELECTION)
    purified = mol("purified_preamp", "Recovered common cDNA and chromatin PCR preparation",
                   preamp.state, chemical_state=preamp.chemical_state)
    column_waste = mol("preamp_column_waste", "Excluded column fractions",
                       kind=MaterialKind.WASTE)
    add_step("purify_preamp", "Column-purify the common PCR product before splitting",
             StepKind.CLEANUP,
             (Input(preamp.id, InputRole.TEMPLATE), Input("preamp_column", InputRole.SELECTION)),
             (purified, column_waste))
    graph.discard(column_waste, "Excluded during column purification; composition and recovery open.")
    rna_half = mol("rna_half", "half of the PCR product for the cDNA library", purified.state)
    atac_half = mol("atac_half", "half of the PCR product for the chromatin library",
                    purified.state, chemical_state=purified.chemical_state)
    add_step("split_halves", "Split the purified PCR product into two halves", StepKind.SPLIT,
             (Input(purified.id, InputRole.TEMPLATE),), (rna_half, atac_half))

    add_input("spri_06x", "First 0.6X bead size-selection inventory", MaterialKind.SELECTION)
    selected_rna_material = mol("rna_selection_retained", "Size-selected portion before enrichment; "
                                "individual template recoveries unassigned", rna_half.state)
    short_in = mol("rna_selection_removed", "First size-selection excluded fraction",
                   kind=MaterialKind.WASTE)
    add_step("rna_pre_selection", "Size-select the RNA preparation aliquot at 0.6X",
             StepKind.CLEANUP,
             (Input(rna_half.id, InputRole.TEMPLATE), Input("spri_06x", InputRole.SELECTION)),
             (selected_rna_material, short_in))
    graph.discard(short_in, "Physical first bead-selection rejects.")
    rna_amp_state = MolecularState("Representative amplified cDNA and possible co-carried products", (
        *rna_duplex.rows(),
        Row(chunks=[("Residual copies and non-target product recovery are unassigned.", None, False)]),
    ))
    rna_amp = mol("rna_amp", "Tso-PCR amplified RNA preparation", rna_amp_state)
    add_input("rna_enrichment_primer", "Separate Tso-PCR addition for the cDNA enrichment", MaterialKind.OLIGO,
              state=TSO_PCR)
    add_input("rna_enrichment_polymerase", "Polymerase for the separate cDNA enrichment PCR",
              MaterialKind.CATALYST)
    add_step("rna_enrich", "Enrich cDNA with Tso-PCR alone", StepKind.PCR,
             (Input(selected_rna_material.id, InputRole.TEMPLATE),
              Input("rna_enrichment_primer", InputRole.STRUCTURAL),
              Input("rna_enrichment_polymerase", InputRole.CATALYST)), (rna_amp,),
             geometry=PCRGeometry.symmetric(
                 rna_template, PCRPrimer("Table S4 Tso-PCR", TSO_PCR, anneal_nt=len(TSO_PCR)),
                 statement="The same source primer binds opposing SMART sites on the "
                           "paired cDNA made by the common PCR. Insert and switch junction "
                           "are symbolic; recovery of other molecular classes is unassigned."))
    add_input("spri_06x_second", "Second 0.6X bead size-selection inventory", MaterialKind.SELECTION)
    rna_enriched = mol("rna_enriched", "Tso-PCR-enriched cDNA after second 0.6X selection",
                       rna_amp.state)
    rna_small = mol("rna_small_fragments", "Second size-selection excluded fraction",
                    kind=MaterialKind.WASTE)
    add_step("rna_post_selection", "Repeat the 0.6X bead size selection", StepKind.CLEANUP,
             (Input(rna_amp.id, InputRole.TEMPLATE), Input("spri_06x_second", InputRole.SELECTION)),
             (rna_enriched, rna_small))
    graph.discard(rna_small, "Physical second bead-selection rejects.")
    graph.annotate(Highlight(
        rna_enriched.id, "SNARE-seq cDNA entering the cited Nextera XT preparation",
        "Chen et al. Methods, Sequencing library preparation "
        "(PMC6893138, line 68), specifies cDNA enrichment and a second bead selection "
        "before Nextera XT. Macosko et al. Extended Experimental Procedures, cDNA "
        "Library for Sequencing, starts its corresponding interval with amplified cDNA. "
        "SNARE-seq supplies its own enriched cDNA and uses the cited downstream procedure; "
        "the selected material is produced locally in this graph.",
    ))
    add_input("nextera_xt", "Nextera XT tagmentation supply", MaterialKind.MOLECULAR)
    loaded_ends = mol("rna_loaded_adapters", "Loaded partial Nextera XT adapters",
                      kind=MaterialKind.ADAPTER)
    transposase = mol("rna_xt_transposase", "Nextera XT transposase component",
                      kind=MaterialKind.CATALYST)
    graph.react("rna_xt_inventory", "Identify components of the same tagmentation supply",
                StepKind.GENERIC, (("nextera_xt", InputRole.TEMPLATE),),
                (loaded_ends, transposase), changes_molecule=False)
    tagged = mol("rna_tagged", "Tagmented RNA-derived cDNA with possible bead-end fragments",
                 tagged_rna_precursor())
    add_step("rna_xt_tagment", "Tagment the selected cDNA with Nextera XT",
             StepKind.TAGMENTATION,
             (Input(rna_enriched.id, InputRole.TEMPLATE),
              Input(loaded_ends.id, InputRole.STRUCTURAL),
              Input(transposase.id, InputRole.CATALYST)), (tagged,))
    neutralize_source = ("Published Chen et al. Methods, PMC6893138 line 68, and delegated "
                         "Macosko et al. supplement pp. 3–4; Illumina Nextera XT 15031942 "
                         "Rev C, Neutralize NTA. The neutralization follows the inherited "
                         "standard kit workflow, with no study-specific timing assigned.")
    nt_buffer = graph.input("rna_neutralization_buffer", "Nextera XT Neutralize Tagment Buffer",
                            MaterialKind.CONDITION, source=neutralize_source)
    neutralized = mol("rna_neutralized", "Neutralized RNA-derived cDNA fragments",
                      tagged.state)
    graph.react("neutralize_rna_tagmentation", "Neutralize tagmentation before RNA library PCR",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (nt_buffer, InputRole.CONDITION)),
                (neutralized,), changes_molecule=False, source=neutralize_source)
    graph.declare_reviewed_scope((nt_buffer.id, "neutralize_rna_tagmentation"), neutralize_source)
    # Chen et al. Methods: "constructed with Nextera XT kit as described previously" (ref. 3,
    # Macosko et al. 2015). Macosko Extended Experimental Procedures pp. 3-4 replace the kit
    # primers with P5-TSO_Hybrid and Nextera_N70x (Table S6 prints N701-N703). Inherited for
    # this step only; Chen et al. do not report which N70x member each RNA library received.
    add_input("rna_finish_p5", "P5-TSO Hybrid primer (Drop-seq Table S6, inherited)",
              MaterialKind.OLIGO, state=Construct([
                  Segment("P5", il.P5, "p5", inferred=True),
                  Segment("Read1CustSeqB site", READ1_CUSTOM, inferred=True)],
                  name="P5-TSO Hybrid"))
    add_input("rna_finish_p7", "Nextera N70x index primer (Drop-seq family; member not reported by Chen et al.)",
              MaterialKind.OLIGO, state=Construct([
                  Segment("P7", il.P7, "p7", inferred=True),
                  Segment("N70x i7", "N" * 8, "cbc", placeholder=True, inferred=True),
                  Segment("Nextera S7", nx.S7, "s7", inferred=True)],
                  name="Nextera N70x"))
    mix_source = ("Macosko et al. Extended Experimental Procedures, cDNA library preparation; "
                  "Illumina Nextera XT guide 15031942 Rev C, PCR Amplification.")
    pcr_mix = graph.input("rna_xt_pcr_mix", "Nextera PCR Master Mix (NPM)",
                          MaterialKind.MOLECULAR, source=mix_source)
    rna_pcr_enzyme = graph.product("rna_xt_pcr_enzyme", "Polymerase activity in the supplied NPM",
                                   MaterialKind.CATALYST, inferred=True)
    rna_pcr_components = graph.product("rna_xt_pcr_components", "Other components of the same NPM",
                                       MaterialKind.MOLECULAR, inferred=True)
    graph.react("rna_xt_mix_inventory", "INFERRED — identify co-present NPM contributions",
                StepKind.GENERIC, ((pcr_mix, InputRole.TEMPLATE),),
                (rna_pcr_enzyme, rna_pcr_components), changes_molecule=False, source=mix_source)
    graph.declare_reviewed_scope((pcr_mix.id, "rna_xt_mix_inventory"), mix_source)
    graph.annotate(Highlight(
        "rna_xt_pcr_mix", "Nextera XT master mix and the custom primer substitution",
        "Chen et al. cite the Drop-seq Nextera XT cDNA preparation. Macosko et al., "
        "Extended Experimental Procedures pp. 3–4, replace the kit primers with their custom pair. "
        "Illumina 15031942 Rev C names NPM as the library PCR master mix. "
        "SNARE-seq inherits that pair (P5-TSO Hybrid and a Nextera N70x primer); Chen et al. "
        "do not report which N70x index each RNA library received.",
    ))
    rna_library = mol("rna_library", "SNARE-seq RNA library", RNA, MaterialKind.LIBRARY)
    add_step("finish_rna", "Amplify eligible tagmented bead-end cDNA",
             StepKind.PCR,
             (Input(neutralized.id, InputRole.TEMPLATE),
              Input("rna_finish_p5", InputRole.STRUCTURAL),
              Input("rna_finish_p7", InputRole.STRUCTURAL),
              Input(rna_pcr_enzyme.id, InputRole.CATALYST),
              Input(rna_pcr_components.id, InputRole.STRUCTURAL)), (rna_library,),
             geometry=PCRGeometry.unavailable(
                 neutralized.state, reason="The inherited Drop-seq primers bind the bead SMART "
                 "handle and the Nextera XT S7 end. The tagmented input is drawn only at its "
                 "bead end, so the paired sites are checked on the Drop-seq contact view."))
    contact = dropseq_rna_contact_reference()
    graph.annotate(DetailView(tagged.id, "INFERRED — Primer contacts in the cited Drop-seq route",
                              contact.statement, state=contact.rows()))

    add_input("p5xx_tso", "P50x-Tso index primer family", MaterialKind.OLIGO, state=P501_TSO)
    add_input("ad2x", "Ad2.x index primer family", MaterialKind.OLIGO, state=AD2_1)
    atac_index_geometry = PCRGeometry.exact(
        atac_half.chemical_state,
        PCRPrimer("P501-Tso", P501_TSO, anneal_nt=len(BEAD_SMART)),
        PCRPrimer("Ad2.1_TAAGGCGA", AD2_1, anneal_nt=len(nx.S7) + 6),
        statement="The Supplementary Table 4 primers land on the SMART and Nextera "
                  "ends of the retained chromatin preamplification product. Their sequencing "
                  "adapter and index tails enter with this PCR.",
    )
    i5_feature = ATAC.segments[1].feature
    i7_feature = ATAC.segments[-2].feature
    i5_start = len(il.P5)
    i7_start = len(il.P7)
    forward_index = Construct((
        Segment("P5 flow-cell end", P501_TSO[:i5_start]),
        Segment("Illustrative P501 i5", P501_TSO[i5_start:i5_start + 8], feature=i5_feature),
        Segment("P501 linker and SMART core", P501_TSO[i5_start + 8:]),
    ))
    reverse_index = Construct((
        Segment("P7 flow-cell end", AD2_1[:i7_start]),
        Segment("Illustrative Ad2.1 i7", AD2_1[i7_start:i7_start + 8], feature=i7_feature),
        Segment("Ad2.1 S7 and mosaic-end footprint", AD2_1[i7_start + 8:]),
    ))
    selected_indexed = pcr_product(
        atac_index_geometry, forward_index, reverse_index,
        name="Indexed chromatin product with the printed example primer pair",
        whole_placeholders=True,
    )
    atac_pcr = mol("atac_indexed", "P5/P7-indexed chromatin amplicons", selected_indexed)
    add_step("finish_atac", "Index PCR with P5XX-Tso / Ad2.X", StepKind.PCR,
             (Input(atac_half.id, InputRole.TEMPLATE),
              Input("p5xx_tso", InputRole.STRUCTURAL), Input("ad2x", InputRole.STRUCTURAL),
              Input("pcr_polymerase", InputRole.CATALYST)), (atac_pcr,),
             geometry=atac_index_geometry)
    add_input("page_gel", "PAGE gel for selection of 225–1000 bp DNA", MaterialKind.SELECTION)
    atac_slice = mol("atac_slice", "Excised chromatin library band", atac_pcr.state)
    atac_off = mol("atac_out_of_range", "chromatin amplicons outside 225–1000 bp",
                   kind=MaterialKind.WASTE)
    add_step("size_atac", "Excise 225–1000 bp from PAGE gel", StepKind.SELECTION,
             (Input(atac_pcr.id, InputRole.TEMPLATE), Input("page_gel", InputRole.SELECTION)),
             (atac_slice, atac_off))
    graph.mark_terminal(Terminal(atac_off.id, Disposition.DISCARD,
                                 "left in the gel outside the excised 225–1000 bp band"))

    add_input("atac_column", "Column purification of the excised chromatin library",
              MaterialKind.SELECTION)
    atac_library = mol("atac_library", "Column-purified SNARE-seq accessibility library", atac_slice.state,
                       MaterialKind.LIBRARY)
    atac_column_waste = mol("atac_column_waste", "Unretained column workup fraction",
                            kind=MaterialKind.WASTE)
    add_step("purify_atac", "Column-purify the DNA from the excised band", StepKind.CLEANUP,
             (Input(atac_slice.id, InputRole.TEMPLATE), Input("atac_column", InputRole.SELECTION)),
             (atac_library, atac_column_waste))
    graph.discard(atac_column_waste, "Physical column workup material excluded from the eluate.")

    rna_workup_source = ("SNARE-seq Methods; cited Macosko et al. 2015 Supplemental Experimental Procedures, "
                          "Preparation of Drop-Seq cDNA Library for Sequencing.")
    rna_beads = graph.input("rna_library_cleanup_beads", "AMPure XP in the cited Drop-seq workup",
                            MaterialKind.SELECTION,source=rna_workup_source)
    purified_rna = mol("rna_library_eluate", "RNA library recovered after the reference workup",
                       RNA,MaterialKind.LIBRARY)
    rna_waste = mol("rna_library_cleanup_waste", "Unretained bead cleanup material",kind=MaterialKind.WASTE)
    graph.react("purify_rna_library", "INFERRED — purify the indexed RNA library on AMPure XP",
                StepKind.CLEANUP,
                ((rna_library,InputRole.TEMPLATE),(rna_beads,InputRole.SELECTION)),
                (purified_rna,rna_waste),changes_molecule=False,source=rna_workup_source)
    graph.discard(rna_waste,"Excluded by the reference bead cleanup; native class recovery is unassigned.")
    graph.declare_reviewed_scope((rna_beads.id,"purify_rna_library",purified_rna.id),rna_workup_source)

    sequencing_source = "Chen et al. 2019, defining NGS Sequencing Methods."
    hiseq = graph.input("hiseq_2500", "Illumina HiSeq 2500 used for both acquisitions",
                        MaterialKind.CONDITION, source=sequencing_source)
    rna_loaded = mol("rna_hiseq_input", "SNARE cDNA library presented for HiSeq acquisition", RNA,
                      MaterialKind.LIBRARY)
    atac_loaded = mol("atac_hiseq_input", "SNARE chromatin library presented for HiSeq acquisition", atac_library.state,
                       MaterialKind.LIBRARY)
    for prefix, stock, loaded in (("rna", purified_rna, rna_loaded), ("atac", atac_library, atac_loaded)):
        graph.react(prefix + "_prepare_hiseq", "Present this library for its HiSeq acquisition",
                    StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                    (loaded,), changes_molecule=False, source=sequencing_source)
        graph.declare_reviewed_scope((prefix + "_prepare_hiseq", loaded.id), sequencing_source)
    graph.declare_reviewed_scope((hiseq.id,), sequencing_source)
    graph.mark_terminal(Terminal(rna_loaded.id, Disposition.SEQUENCING),
                        SequencingPlan(RNA, RP, ("Read 1", "Read 2"),
                                       read_lengths={"Read 1": 30, "Read 2": 80},
                                       read_uses={"Read 1": "extract", "Read 2": "include"},
                                       unassigned_roles=("Index 1 (i7)", "Index 2 (i5)")))
    graph.mark_terminal(Terminal(atac_loaded.id, Disposition.SEQUENCING),
                        SequencingPlan(ATAC, AP, ("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
                                       read_lengths={"Read 1": 30, "Index 1 (i7)": 75,
                                                     "Read 2": 75},
                                       read_uses={"Read 1": "extract", "Index 1 (i7)": "include",
                                                  "Read 2": "include"},
                                       unplaced_reads=(ATAC_INDEX2_READ,)))

    reviewed_targets = (
        "nucleus", "loaded_tn5_adapters", "tde1", "tagment", "capture_splint",
        "barcode_bead_oligo", "capture", "droplet_breaker", "harvest_beads",
        "nextera_r1_bk", "nextera_ad2_bk", "blocking_ssc", "block",
        "wash_ssc_again_stock", "wash_ssc_again", "wash_rt_buffer_stock", "wash_rt_buffer",
        "tso", "reverse_transcriptase", "gap_fill_polymerase", "t7_ligase", "rt_ligation_condition", "rt_ligation",
        "exonuclease_i", "exo_i_condition", "exo_i", "preamp_bead_count", "allocate_preamp_beads",
        "preamp_bead_spin", "pellet_preamp_beads", "tso_pcr", "nextera_r2", "pcr_polymerase", "preamp_pcr",
        "preamp_column", "purify_preamp", "split_halves", "spri_06x", "rna_pre_selection", "rna_enrichment_primer", "rna_enrichment_polymerase", "rna_enrich",
        "spri_06x_second", "rna_post_selection", "nextera_xt", "rna_xt_inventory",
        "rna_xt_tagment", "rna_finish_p5", "rna_finish_p7", "finish_rna", "p5xx_tso", "ad2x", "finish_atac", "page_gel", "size_atac", "atac_column", "purify_atac",
        "rna_library", "atac_library",
    )
    graph.declare_reviewed_scope(reviewed_targets, source)
    return graph.require_publishable()
