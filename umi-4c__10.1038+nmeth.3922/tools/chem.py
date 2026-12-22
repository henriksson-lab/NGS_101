import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from chromosome_capture import ThreeCLibrary
from conformation_replication_specs import Definition, chain, molecule, role
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
SAMPLE_INDEX = Segment("adapter sample index", "I" * 6, "cbc", placeholder=True,
                       feature=feature("sample_index", "sample_index", "unknown"))
SUPPLEMENT = "https://doi.org/10.1038/nmeth.3922 (Supplementary Table 4)"
SUPP_FIG1 = "https://doi.org/10.1038/nmeth.3922 (Supplementary Figure 1c legend)"
SUPP_FIG1A = "https://doi.org/10.1038/nmeth.3922 (Supplementary Figure 1a legend: 3C DNA sonication)"
SAMPLE_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2037356"
SAMPLE_METHOD = f"{SAMPLE_URL} (GSE76763, G1_165kb DND41 sample, Extraction protocol)"
# Supplementary Table 4, transcribed verbatim (bases only; modifications kept below).
DS_PREFIX = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
UNIVERSAL_PRIMER_2 = "CAAGCAGAAGACGGCATACGA"
G1P1_US = "CATCCCCTCAACTCCACCTTAC"
G1P1_DS = "CTCAACTCCACCTTACCCACCAT"
SOURCE_OLIGO_EXCEPTIONS = {
    "nested2_viewpoint_primer": "Supplementary Table 4 prints the G1p1 DS sequence and "
    "the mandatory Illumina prefix in different rows. The model concatenates them "
    "in the order specified by the table."
}


FORK_STRAND_1 = DS_PREFIX                      # printed identically, no modification
FORK_STRAND_2_5P = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"   # after (PO4)-
FORK_STRAND_2_3P = "ATCTCGTATGCCGTCTTCTGCTTG"            # after (NNNNNN)
import illumina as il
# The printed shell is the canonical TruSeq P5/Read 1, Index 1/Read 2 and P7 shell;
# P5 and the Read 1 primer site overlap by four bases (ACAC).
if not (DS_PREFIX == il.P5[:-4] + il.TRUSEQ_READ1 and FORK_STRAND_2_5P == il.INDEX1_PRIMER
        and FORK_STRAND_2_3P == il.P7_RC and il.P7.startswith(UNIVERSAL_PRIMER_2)):
    raise ValueError("UMI-4C Supplementary Table 4 transcription no longer matches the TruSeq shell")


def adapter_scene() -> Scene:
    """Annealed fork derived by computation from the two printed strands."""
    paired = FORK_STRAND_1[-13:-1]
    if revcomp(paired) != FORK_STRAND_2_5P[:12]:
        raise ValueError("printed fork strands no longer pair")
    sc = Scene()
    sc.strand("strand 1", [Segment("unpaired P5 / Read 1 arm", FORK_STRAND_1[:-13]),
                           Segment("paired fork core", paired),
                           Segment("3-prime T overhang", FORK_STRAND_1[-1])],
              label="forked adapter strand 1")
    sc.anneal("strand 2", [Segment("paired core complement", FORK_STRAND_2_5P[:12]),
                           Segment("unpaired Read 2 arm", FORK_STRAND_2_5P[12:]),
                           SAMPLE_INDEX,
                           Segment("unpaired P7 arm", FORK_STRAND_2_3P)],
              to="strand 1", pair=("paired core complement", "paired fork core"),
              unpaired=("unpaired Read 2 arm", SAMPLE_INDEX.name, "unpaired P7 arm"),
              mod5="phosphate", label="forked adapter strand 2")
    sc.ligation_end("strand 1", "3-prime T overhang", kind="cohesive", polarity="3-prime",
                    owner="adapter",
                    text="derived from the printed strands: single 3-prime T meets a dA-tailed end")
    return sc

ENDPOINT = Segment("random sonication endpoint identifier",
                   "[random shearing endpoint used as UMI]", "umi", placeholder=True,
                   feature=feature("sonication_endpoint", "umi", "random",
                                   note="physical shearing coordinate, not a synthesized barcode"))

DEFINITION = Definition(
        "UMI-4C — quantitative targeted chromosome contacts", "10.1038/nmeth.3922",
        "Schwartzman et al., Nature Methods (2016)",
        "Random shearing supplies molecule-specific endpoints before single-end adapter ligation and nested viewpoint PCR, enabling quantitative targeted 3C profiling.",
        (role("nested viewpoint / Illumina end"), role("viewpoint"),
         role("contact reporter"), role("universal adapter end")),
        "Paired-end reads (R1/R2 FASTQs in the authors' package): Read 1 begins with the DS bait primer and pad (Supplementary Table 1), In the modeled library, Read 2 starts on reporter DNA at the sonication endpoint. The inferred dA junction falls within the Read 2 primer footprint. Read lengths and whether the six-base adapter index was read are not given in the inspected sources.", False,
        "The published ‘UMI’ is the genomic sonication endpoint, not a fixed-length random oligonucleotide. Supplementary Table 4 prints both forked-adapter strands, a six-base adapter index window, Universal Primer 2 and the US/DS bait primers; fork pairing is computed from those strands. The authors' GSM2037356 deposit reports end repair, dA tailing, loss of the DNA 5′ phosphates and release of the unligated adapter strand. The draw uses the sample's reported preparation as support for the end classes, and the published G1p1 oligos supply the illustrated nested sites. The defining Online Methods remain unread. The regional first-round G1p1 product and second PCR sites are inferred from the printed overlapping primers. Supplementary Figure 1c reports linear Universal-Primer-2 products that are not sequenceable.")


# Substrate strands before adapter ligation. Both ends of a sheared fragment are random
# sonication ends; the reporter-side end is the one read after the adapter junction.
# The deposit reports tailing; the drawn one-base overhang follows from the
# complementary unpaired 3′ T in the printed adapter.
TAIL_GEOMETRY = ("GSM2037356 reports dA tailing. A single 3′ dA per compatible end "
                 "follows from the 3′ T overhang computed from Supplementary Table 4.")


def contact_parts() -> list[Segment]:
    """One sonicated viewpoint-contact fragment, viewpoint side left, endpoint right."""
    return [Segment("viewpoint-side sonication end", "[viewpoint-side sheared end]",
                    "gene", placeholder=True),
            Segment("viewpoint fragment", "[viewpoint DNA]", "gene", placeholder=True),
            Segment("DpnII site", "GATC", "gene"),
            Segment("contact reporter", "[DpnII-ligated reporter DNA]", "insert",
                    placeholder=True),
            ENDPOINT]


def contact_fragment_scene(label: str) -> Scene:
    top = contact_parts()
    bottom = complement_segments(top)
    scene = Scene()
    scene.strand("top", top, label=label)
    scene.anneal("bottom", bottom, to="top", pair=(bottom[-1].name, top[0].name),
                 unpaired=tuple(part.name for part in bottom if part.is_role_token()),
                 label=label)
    return scene


def tailed_duplex(five_prime_phosphate: bool | None) -> EndPreparedDuplex:
    return EndPreparedDuplex(Construct(contact_parts(), name="end-repaired UMI-4C fragment"),
                             five_prime_phosphate=five_prime_phosphate,
                             three_prime_overhang="A", overhang_inferred=True)


def tailed_scene() -> Scene:
    """dA-tailed duplex; the 5-prime phosphate state after end repair is not reported."""
    return dA_tailed_scene(tailed_duplex(None),
                           "dA-tailed UMI-4C fragment (inferred 3-prime dA); "
                           "5-prime phosphate state unassigned")


def dephosphorylated_scene() -> Scene:
    product = EndPreparedDuplex(
        tailed_duplex(False).insert, overhang_inferred=True,
        five_prime_phosphates=(False, False),
    )
    return dA_tailed_scene(product,
                           "5-prime-dephosphorylated dA-tailed fragment "
                           "(GSM2037356 end class; inferred individual product)")


def g1p1_first_amplicon() -> Construct:
    """Infer the local nested arrangement from the two printed G1p1 primers."""
    overlap = max(n for n in range(1, len(G1P1_DS) + 1)
                  if G1P1_US.endswith(G1P1_DS[:n]))
    return Construct([
        Segment("G1p1 upstream primer start", G1P1_US[:-overlap], "gene", inferred=True),
        Segment("G1p1 nested bait site", G1P1_US[-overlap:] + G1P1_DS[overlap:],
                "gene", inferred=True),
        *contact_parts()[2:],
        Segment("reporter-side dA", "A", inferred=True),
        Segment("strand 2 ligation arm", FORK_STRAND_2_5P, "r2"),
        SAMPLE_INDEX,
        Segment("UP2-installed terminal complement", revcomp(UNIVERSAL_PRIMER_2),
                "p7", inferred=True),
    ], name="Inferred first-round G1p1 UMI-4C amplicon")


def released_adapter_template() -> Scene:
    """Representative reporter-side strand after release of the unligated adapter."""
    insert = contact_parts()
    tail = Segment("reporter-side dA", "A", inferred=True)
    adapter = Segment("strand 2 ligation arm", FORK_STRAND_2_5P, "r2")
    scene = Scene()
    scene.strand(
        "reporter", [*insert, tail, adapter, SAMPLE_INDEX,
                     Segment("strand 2 terminal arm", FORK_STRAND_2_3P, "p7")],
        label="Reporter-side strand after heat release")
    scene.junction("reporter", tail.name, adapter.name, "inferred ligation")
    return scene


def protocol_graph() -> ProtocolGraph:
    """UMI-4C graph from the published oligos and the defining sample record."""
    definition, final, primers = DEFINITION, SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS
    source = f"{definition.citation}; doi:{definition.doi}"
    graph = ProtocolGraph(definition.title, authority=source)
    fixed = graph.input("fixed_chromatin", "formaldehyde-fixed chromatin",
                        MaterialKind.BIOLOGICAL,
                        state=molecule("formaldehyde-fixed chromatin",
                                       ("viewpoint", "proximal chromatin")), primary=True)
    restriction = graph.input("primary_restriction_enzyme", "DpnII",
                              MaterialKind.CATALYST)
    digested = graph.product(
        "restriction_fragments", "restriction-digested fixed chromatin",
        MaterialKind.MOLECULAR,
        state=molecule("restriction fragments", ("viewpoint fragment",
                                                   "proximal reporter fragments")))
    graph.react("primary_digest", "Digest fixed chromatin with DpnII",
                StepKind.DIGESTION,
                ((fixed, InputRole.TEMPLATE),
                 (restriction, InputRole.CATALYST)), (digested,))
    ligase = graph.input("proximity_ligase", "proximity-ligation DNA ligase",
                         MaterialKind.CATALYST)
    contact_state = ThreeCLibrary("DpnII", ("viewpoint fragment", "reporter fragment")).scene()
    contact = graph.product("contact_product", "proximity-ligated 3C contact",
                            MaterialKind.MOLECULAR, state=contact_state)
    graph.react("proximity_ligation", "Proximity-ligate restriction fragments",
                StepKind.PROXIMITY_LIGATION,
                ((digested, InputRole.TEMPLATE),
                 (ligase, InputRole.CATALYST)), (contact,))
    proteinase = graph.input("crosslink_reversal", "proteinase/cross-link reversal condition",
                             MaterialKind.CONDITION)
    deproteinized = graph.product("deproteinized_3c_dna", "deproteinized 3C DNA",
                                  MaterialKind.MOLECULAR, state=contact_state)
    graph.react("reverse_crosslinks", "Reverse cross-links and recover 3C DNA",
                StepKind.DEPROTEINIZATION,
                ((contact, InputRole.TEMPLATE),
                 (proteinase, InputRole.CONDITION)), (deproteinized,))
    sonication = graph.input("sonication", "DNA sonication condition",
                             MaterialKind.CONDITION, source=SUPP_FIG1A)
    sonicated = graph.product("sonicated_3c_dna", "sonicated 3C DNA",
                              MaterialKind.MOLECULAR,
                              state=contact_fragment_scene("Sheared contact DNA, ends unassigned"),
                              source=SUPP_FIG1A)
    graph.react("sonicate", "Shearing creates the genomic endpoint used as the UMI", StepKind.FRAGMENTATION,
                ((deproteinized, InputRole.TEMPLATE),
                 (sonication, InputRole.CONDITION)), (sonicated,), source=SUPP_FIG1A)
    repair = graph.input("end_repair_enzymes", "End-repair mix (NEB E6050L in GSM2037356)",
                         MaterialKind.CATALYST, source=SAMPLE_METHOD)
    repaired = graph.product("end_repaired_dna", "end-repaired sonicated 3C DNA",
                             MaterialKind.MOLECULAR,
                             state=contact_fragment_scene("INFERRED — blunt ends after end repair"),
                             inferred=True, source=SAMPLE_METHOD)
    graph.react("end_repair", "INFERRED — repair of the sheared fragment ends", StepKind.END_REPAIR,
                ((sonicated, InputRole.TEMPLATE),
                 (repair, InputRole.CATALYST)), (repaired,), source=SAMPLE_METHOD)
    tailing = graph.input("a_tailing_enzyme", "Klenow (NEB M0212M in GSM2037356)",
                          MaterialKind.CATALYST, source=SAMPLE_METHOD)
    tailed = graph.product("da_tailed_dna", "dA-tailed 3C DNA",
                           MaterialKind.MOLECULAR, state=tailed_scene(), inferred=True)
    graph.react("da_tail", "INFERRED — both 3′ ends gain a dA for adapter contact", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE),
                 (tailing, InputRole.CATALYST)), (tailed,), reason=TAIL_GEOMETRY, source=SAMPLE_METHOD)
    phosphatase = graph.input("alkaline_phosphatase", "Alkaline phosphatase (NEB M0290S in deposited preparation)",
                              MaterialKind.CATALYST, source=SAMPLE_METHOD)
    dephos = graph.product("dephosphorylated_dna", "5-prime-dephosphorylated dA-tailed 3C DNA",
                           MaterialKind.MOLECULAR, state=dephosphorylated_scene(),
                           source=SAMPLE_METHOD, inferred=True)
    graph.react("dephosphorylate", "INFERRED product view — genomic 5′ ends lose their phosphates",
                StepKind.DEPHOSPHORYLATION,
                ((tailed, InputRole.TEMPLATE),
                 (phosphatase, InputRole.CATALYST)), (dephos,), source=SAMPLE_METHOD,
                reason="GSM2037356 directly reports dephosphorylation in the defining study. "
                       "The example draws the resulting end class; individual fragment conversion is open.")
    adapters = graph.input("illumina_adapters", "printed forked adapter (strand 2 5-prime phosphate, six-base index window)",
                           MaterialKind.ADAPTER, state=adapter_scene(), source=SUPPLEMENT)
    adapter_ligase = graph.input("adapter_ligase", "adapter DNA ligase",
                                 MaterialKind.CATALYST)
    ligation_view = released_adapter_template()
    reporter = ligation_view.strands["reporter"].segs
    paired_core = Segment("Strand 2 paired fork core", FORK_STRAND_2_5P[:12])
    reporter_parts = (*reporter[:-3], paired_core,
                      Segment("Strand 2 unpaired Read 2 arm", FORK_STRAND_2_5P[12:]),
                      *reporter[-2:])
    adapted_view = Scene()
    adapted_view.strand("reporter", reporter_parts, label="INFERRED — sealed reporter-side strand")
    fork_strand = adapter_scene().strands["strand 1"].segs
    adapted_view.anneal("fork companion", fork_strand, to="reporter",
                        pair=("paired fork core", paired_core.name),
                        unpaired=(fork_strand[0].name,), label="Annealed strand 1, covalent seal absent in this model")
    genomic = complement_segments(contact_parts())
    adapted_view.anneal("genomic opposite", genomic, to="reporter",
                        pair=(genomic[-1].name, contact_parts()[0].name),
                        unpaired=tuple(part.name for part in genomic if part.is_role_token()),
                        mod5="OH", label="Genomic opposite strand")
    adapted_view.junction("reporter", reporter[-4].name, paired_core.name,
                          "INFERRED seal to the phosphorylated adapter strand")
    adapted = graph.product("adapter_ligated_dna", "adapter-ligated 3C DNA",
                            MaterialKind.MOLECULAR, state=adapted_view, inferred=True)
    graph.react("adapter_ligation", "The forked adapter supplies the Read 2 arm",
                StepKind.LIGATION,
                ((dephos, InputRole.TEMPLATE),
                 (adapters, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", dephos.state, adapters.state,
                    statement="Adapter end source-known: fork pairing (12-bp core) and the single unpaired 3-prime T are computed from the two Supplementary Table 4 strands, strand 2 printed 5-prime (PO4). The defining study’s GSM2037356 preparation reports A tailing and removal of the substrate 5-prime phosphates. The complementary single dA is inferred from the printed adapter. With those ends, only adapter strand 2 can be sealed (to the substrate 3-prime dA)."))
    polymerase = graph.input("pcr_polymerase", "library PCR polymerase",
                             MaterialKind.CATALYST)
    heat = graph.input("strand_release", "Denaturation and SPRI cleanup (GSM2037356)",
                       MaterialKind.CONDITION, source=SAMPLE_METHOD)
    released = graph.product("ligated_strand_template", "single-stranded template carrying ligated adapter strand 2",
                             MaterialKind.MOLECULAR, state=released_adapter_template(),
                             inferred=True, source=SAMPLE_METHOD)
    free_strand = graph.product("released_adapter_strand1", "released non-ligated adapter strand 1",
                                MaterialKind.WASTE, source=SAMPLE_METHOD)
    graph.react("release_unligated_strand", "INFERRED — the ligated template remains after strand release",
                StepKind.STRAND_SEPARATION,
                ((adapted, InputRole.TEMPLATE),
                 (heat, InputRole.CONDITION)), (released, free_strand), source=SAMPLE_METHOD,
                reason="GSM2037356 reports denaturing and removing the unligated strand. "
                       "The strand retained in the drawing is inferred from the compatible ends.")
    graph.discard(free_strand, "GSM2037356 reports cleanup after denaturation to retain the ligated template")
    universal = graph.input("universal_primer_2", "Universal Primer 2 (reverse primer in all reactions)",
                            MaterialKind.OLIGO,
                            state=Construct([Segment("Universal Primer 2", UNIVERSAL_PRIMER_2, "p7")]),
                            source=SUPPLEMENT)
    first_forward = graph.input("nested1_viewpoint_primer", "G1p1 upstream (US) bait primer",
                                MaterialKind.OLIGO, state=Segment("G1p1 US", G1P1_US),
                                source=SUPPLEMENT)
    nested = graph.product("nested_amplicon", "first-round UMI-4C amplicon",
                           MaterialKind.MOLECULAR,
                           state=g1p1_first_amplicon(), inferred=True, source=SUPPLEMENT)
    graph.react("nested_pcr1", "The first PCR enriches fragments with a viewpoint and adapter", StepKind.PCR,
                ((released, InputRole.TEMPLATE),
                 (first_forward, InputRole.STRUCTURAL),
                 (universal, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (nested,),
                geometry=StrandPCRGeometry(
                    released.state,
                    (PCRStrandContact("reporter", universal.id, universal.state,
                                      len(UNIVERSAL_PRIMER_2)),),
                    "Supplementary Table 4 supports the Universal Primer 2 contact on the "
                    "adapter end of the released strand. The printed G1p1 US primer has "
                    "the same sense as this strand's viewpoint DNA, so it anneals only to "
                    "the copy that Universal Primer 2 extends; that copy is drawn in the "
                    "first-round amplicon."),
                source=SUPPLEMENT)
    second_forward = graph.input("nested2_viewpoint_primer", "G1p1 downstream (DS) bait primer with printed P5/Read 1 prefix",
                                 MaterialKind.OLIGO,
                                 state=Segment("G1p1 DS", DS_PREFIX + G1P1_DS),
                                 source=SUPPLEMENT)
    library = graph.product("sequencing_library", "UMI-4C sequencing library",
                            MaterialKind.LIBRARY, state=final, inferred=True)
    linear = graph.product("linear_universal_products", "candidate linear Universal-Primer-2 extension products",
                           MaterialKind.MOLECULAR, source=SUPP_FIG1, inferred=True)
    graph.react("nested_pcr2", "INFERRED — second G1p1 bait PCR on the first-round duplex", StepKind.PCR,
                ((nested, InputRole.TEMPLATE),
                 (second_forward, InputRole.STRUCTURAL),
                 (universal, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (library, linear),
                geometry=PCRGeometry.exact(
                    nested.state,
                    PCRPrimer("G1p1 DS", DS_PREFIX + G1P1_DS, len(G1P1_DS), inferred=True),
                    PCRPrimer("Universal Primer 2", UNIVERSAL_PRIMER_2, len(UNIVERSAL_PRIMER_2)),
                    statement="Supplementary Table 4 prints the G1p1 US/DS pair and Universal Primer 2. "
                              "The observed US/DS sequence overlap supports the inferred nested site "
                              "on first-round product."))
    graph.mark_terminal(Terminal(linear.id, Disposition.UNRESOLVED,
        "Supplementary Figure 1c quantifies linear (Universal-Primer-2-only) amplification in the final library and states such products are not compatible with Illumina sequencing; no physical separation is represented."))
    analytical = graph.product("size_profile_aliquot", "Analytical aliquot for the source library-size trace",
                               MaterialKind.QC,state=library.state)
    retained = graph.product("retained_library", "Amplified library retained for sequencing",
                             MaterialKind.LIBRARY,state=library.state,inferred=library.inferred)
    graph.react("allocate_size_profile", "Reserve a separate library aliquot for sizing",
                StepKind.SPLIT,((library,InputRole.TEMPLATE),),(retained,analytical),
                changes_molecule=False,source=SUPP_FIG1)
    tapestation = graph.input("tapestation", "Agilent TapeStation", MaterialKind.CONDITION,
                              source=SUPP_FIG1)
    profile = graph.product("library_size_profile", "Measured UMI-4C library size profile", MaterialKind.QC)
    graph.react("measure_library_size", "Measure the library size distribution",
                StepKind.GENERIC,((analytical,InputRole.TEMPLATE),(tapestation,InputRole.CONDITION)),
                (profile,),changes_molecule=False,source=SUPP_FIG1)
    graph.mark_terminal(Terminal(profile.id,Disposition.QC,"Separate analytical material."))
    graph.declare_reviewed_scope(("allocate_size_profile",tapestation.id,"measure_library_size",retained.id),
                                 SUPP_FIG1)
    graph.sequence(retained, SequencingPlan(
        final, tuple(primers), acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "include", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation=definition.sequencing))
    graph.declare_reviewed_scope((
        "fixed_chromatin", "primary_restriction_enzyme", "primary_digest",
        "proximity_ligase", "proximity_ligation", "crosslink_reversal",
        "reverse_crosslinks", "sonication", "sonicate", "end_repair_enzymes",
        "end_repair", "a_tailing_enzyme", "da_tail", "alkaline_phosphatase",
        "dephosphorylate", "illumina_adapters", "adapter_ligase", "adapter_ligation",
        "strand_release", "release_unligated_strand", "universal_primer_2",
        "pcr_polymerase", "nested1_viewpoint_primer", "nested_pcr1",
        "nested2_viewpoint_primer", "nested_pcr2", "sequencing_library",
    ), source)
    return graph.require_publishable()


from types import SimpleNamespace

def workflow():
    contact = ThreeCLibrary("DpnII", ("viewpoint fragment", "reporter fragment"))
    one_end = molecule("single-end-adapter 3C fragment",
                       ("viewpoint", "contact junction", "reporter", "random sonication endpoint",
                        "single-end Illumina adapter"),
                       junctions=(("viewpoint", "contact junction", "proximity ligation"),
                                  ("random sonication endpoint", "single-end Illumina adapter", "adapter ligation")))
    return chain(molecule("formaldehyde-fixed chromatin", ("viewpoint", "proximal chromatin")), (
        ("Digest with DpnII, proximity-ligate and reverse crosslinks", contact.scene(),
         "This is a linear 3C library; UMI-4C does not perform 4C recircularization."),
        ("Sonicate, end-repair and add one 3-prime dA to each end (inferred)",
         tailed_scene(),
         "INFERRED — end repair and dA tailing are not stated in the inspected defining supplement; the single 3-prime dA is inferred from the printed adapter's unpaired 3-prime T. The random shearing coordinate is already fixed before adapter ligation."),
        ("Ligate the single-end adapter", one_end,
         "The random shearing coordinate acts as the molecular identifier; it is not a synthesized random barcode."),
        ("Amplify with two nested viewpoint PCRs", one_end,
         "The nested viewpoint primer and universal adapter primer create the sequencing library."),
    ))

d = DEFINITION
# Final library assembled from the printed oligos: the DS primer's P5/Read 1 prefix on
# the left; the ligated adapter strand 2 (Read 2 arm, six-base window, P7) on the right
# after the sonication endpoint. Reporter, pad and bait bodies are locus-specific roles.
FINAL_LIBRARY = Construct([
    Segment("P5 (DS prefix)", il.P5[:-4], "p5"),
    Segment("Read 1 primer site (DS prefix)", il.TRUSEQ_READ1, "r1"),
    Segment("DS bait primer", "[locus-specific DS bait sequence]", "gene", placeholder=True),
    Segment("bait pad", "[bait-specific pad]", "gene", placeholder=True),
    Segment("DpnII site", "GATC", "gene"),
    Segment("contact reporter", "[DpnII-ligated reporter DNA]", "insert", placeholder=True),
    ENDPOINT,
    Segment("dA junction", "A", inferred=True),
    Segment("Index 1 / Read 2 arm (adapter strand 2)", il.INDEX1_PRIMER, "r2"),
    SAMPLE_INDEX,
    Segment("P7 reverse complement (adapter strand 2)", il.P7_RC, "p7"),
], name=d.title + " final library")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("UMI-4C final library: " + "; ".join(_problems))
read2_landing = sp.locate(FINAL_LIBRARY, sp.TRUSEQ["R2"])
if (read2_landing is None or read2_landing.reads_from != ENDPOINT.name
        or "dA junction" not in read2_landing.covers):
    raise ValueError("UMI-4C Read 2 must start at the sonication endpoint after the modeled dA contact")
OLIGOS = (
    "<b>Forked adapter, strand 1 (Supplementary Table 4)</b> — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT-3′",
    "<b>Forked adapter, strand 2 (Supplementary Table 4)</b> — 5′-(PO4)-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC(NNNNNN)ATCTCGTATGCCGTCTTCTGCTTG-3′ (N6: adapter index window)",
    "<b>Universal Primer 2 (Supplementary Table 4)</b> — 5′-CAAGCAGAAGACGGCATACGA-3′ (reverse primer in all reactions)",
    "<b>G1p1 example viewpoint primers (Supplementary Table 4)</b> — upstream 5′-CATCCCCTCAACTCCACCTTAC-3′; downstream (DS) 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCTCAACTCCACCTTACCCACCAT-3′ (all DS primers carry this Illumina prefix); pad gatc",
)
SPEC = SimpleNamespace(
    TITLE=d.title, NOTES="01_umi_4c.html",
    SOURCE=f'Defining source: <a href="https://doi.org/{d.doi}">{d.citation}</a>.',
    SUMMARY=("The view starts with the retained proximity-ligated DNA. Earlier DpnII "
             "digestion and ligation established the GATC contact junction. Sonication "
             "then creates the molecular endpoint used as the identifier."),
    CAVEAT=d.caveat, FINAL_LIBRARY=FINAL_LIBRARY,
    SEQ_PRIMERS=SEQ_PRIMERS, FINAL_CAPTION=d.sequencing,
    SEQUENCING_INTRO=d.sequencing, READ_LENGTHS=None,
    SEQUENCING_ENDING=d.sequencing,
    SEQUENCING_UNAVAILABLE=("The defining protocol uses locus-specific or custom primer sequence that cannot be represented by one universal binding sequence."
                            if not SEQ_PRIMERS else ""),
    workflow=workflow, oligos=lambda: OLIGOS,
)
SPEC.protocol_graph = protocol_graph
