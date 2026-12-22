"""Private Ucaps-seq workflow for endogenous mammalian genomic DNA."""
from copy import deepcopy
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import (NEBNEXT_UNIVERSAL_PRIMER, P5_RC, P7, TRIM_SEEN_IN_READ1,
                      TRIM_SEEN_IN_READ2, TRUSEQ_READ1, TRUSEQ_READ2)
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (
    AnnotationSlot, DetailView, Disposition, InputRole as R, MaterialKind as K, ProtocolGraph,
    DepositedReadLayout, SequencingPlan, SourceCoverage, SourceItem, StepKind as S, Terminal,
)
from protocol_model import molecule, role
import seqprimers as sp

PAGE_FILE = "ucaps-seq.html"
TITLE = "Ucaps-seq — uracil mapping in mammalian genomic DNA"
ARTICLE = "https://doi.org/10.1021/jacs.1c11269"
SUPPLEMENT = "https://ndownloader.figshare.com/files/33287658"
AUTHORITY = "Jiang et al. (2022), Figure 1c–d and ACS Supporting Information, pp. 9–11 and Table S1."
AD1_F = TRIM_SEEN_IN_READ1[1:]
AD1_R = "NNNNNGACTGGTTCCAATTGAAAGTGCTCTTCCGATCT"
AD2_F = TRIM_SEEN_IN_READ2
AD2_R = TRUSEQ_READ1 + "NNNNN"
O3P = TRUSEQ_READ2[1:]
SH = "NNGACTGGTTCCAATTGAAAGTGCTCTTCCG"
INSERT = Segment("Genomic duplex interval", "N", placeholder=True)
BLOCK_FLANK = Segment("Genomic window immediately 3′ of the original dU",
                      "N" * 5, placeholder=True,
                      note="Representative terminal window for the five-base Ad2-R splint")


# NEBNext single-index primer as ordered: P7, a 6-nt i7 window, then the TruSeq Read 2 arm.
# The study names only "NEBNext Multiplex Oligos for Illumina"; the index member is a per-sample value.
INDEX_WINDOW = "N" * 6
INDEX_PRIMER = P7 + INDEX_WINDOW + TRUSEQ_READ2

PCR_PRIMER_EXCEPTIONS = {
    "amplify_ligation_qc": (
        "Supporting Information p. 11 says only that 2% of the Adaptor 2 ligation products were "
        "PCR-amplified and run on a 5% native gel for inspection. It names no primers or polymerase "
        "for this analytical aliquot; the separately named NEBNext stock is stated for the remaining "
        "ligation products only."),
}

NEB_REFERENCE = ('https://www.neb.com/en/-/media/nebus/files/manuals/'
                 'manuale7335_e7500_-e7710_e7730.pdf?rev=2e735fd18b544d46b36ee0e88353ef5c#page=5')


def ad1_duplex():
    core = AD1_F[:14]
    forward = (Segment("Ad1-F paired core", core), Segment("Ad1-F arm", AD1_F[len(core):]))
    reverse = (
        Segment("Ad1-R variable end", AD1_R[:5], placeholder=True),
        Segment("Ad1-R nonpaired arm", AD1_R[5:-15]),
        Segment("Ad1-R paired core", AD1_R[-15:-1]),
        Segment("Ad1-R terminal dT", AD1_R[-1:], note="Preceding phosphorothioate bond"),
    )
    scene = Scene()
    scene.strand("F", forward, mod5="P", mod3="C3 block")
    scene.anneal("R", reverse, to="F", pair=(reverse[2].name, forward[0].name),
                 unpaired=(reverse[0].name, reverse[1].name))
    scene.ligation_end("R", reverse[-1].name, kind="cohesive", polarity="3-prime", owner="adapter")
    return scene


def extension_view(template):
    """The O3p terminal T is paired to the selected insert's added dA."""
    scene = Scene()
    captured = template.strands["molecule"]
    scene.strand("captured DNA", captured.segs, mod3=captured.mod3,
                 label="Selected bead-associated template")
    primer = Segment("O3p", O3P)
    copied, = complement_segments([BLOCK_FLANK])
    scene.anneal("extension", (primer, copied), to="captured DNA", pair=(primer.name, "top 3-prime dA"),
                 label="INFERRED — O3p copy stops before the adduct", mod3="OH")
    return scene


def ad2_view(retained_copy=None):
    """The Ad2-R five-base degeneracy splints the free end of the selected copy."""
    scene = Scene()
    adapter = Segment("Ad2-F", AD2_F)
    complement = Segment("Ad2-R paired core", AD2_R[:-5])
    splint = Segment("Ad2-R five-base splint", AD2_R[-5:], placeholder=True)
    if retained_copy is not None:
        scene.strand("product", (*retained_copy, adapter), mod3="C3 block",
                     label="INFERRED — Ad2-F joined to the selected copy")
        scene.junction("product", retained_copy[-1].name, adapter.name, "Extension 3′ end to Ad2-F 5′ end")
    else:
        scene.strand("product", (adapter,), mod5="P", mod3="C3 block", label="Ad2-F")
    scene.anneal("splint", (complement, splint), to="product", pair=(complement.name, adapter.name),
                 mod3="C3 block", label="Ad2-R")
    if retained_copy is None:
        scene.ligation_end("product", adapter.name, kind="splinted", polarity="5-prime",
                            owner="adapter", text="Ad2-F 5′ phosphate supplies the seal")
        scene.overhang("splint", splint.name, polarity="3-prime", owner="adapter",
                       text="Degenerate annealing window on the C3-blocked Ad2-R strand")
    return scene


def indexed_library_reference(adapted):
    # A single-index NEBNext example, conditional on copying both adapter regions.
    copied = adapted.strands['product'].segs
    adapter = Segment('Adaptor 2 and complementary Read 1 arm', copied[-1].top, inferred=True)
    return Construct([
        Segment('P7 arm', P7, inferred=True),
        Segment('Unassigned example i7', 'N' * 6, placeholder=True, inferred=True,
                feature=feature('ucaps_i7', 'sample_index', 'unknown')),
        Segment('Read 2 arm including O3p', TRUSEQ_READ2, inferred=True),
        *copied[1:-1],
        adapter,
        Segment('P5 extension beyond Adaptor 2', P5_RC[4:], inferred=True),
    ], name='Conditional single-index NEBNext library duplex')


def library_pcr_template(adapted):
    """The retained Ad2-ligated copy as the top strand of the PCR template."""
    return Construct(adapted.strands['product'].segs, name='Selected Ad2-ligated copy')


def index_primer_state():
    return Construct([
        Segment('P7', P7, 'p7', inferred=True),
        Segment('i7 index (sample-specific member)', INDEX_WINDOW, placeholder=True, inferred=True,
                feature=feature('ucaps_i7', 'sample_index', 'unknown')),
        Segment('Read 2 arm', TRUSEQ_READ2, 'r2', inferred=True,
                note='Phosphorothioate bond before the terminal T'),
    ], name='INFERRED — NEBNext index primer')


def universal_primer_state():
    return Construct([Segment('NEBNext universal primer', NEBNEXT_UNIVERSAL_PRIMER, 'p5', inferred=True,
                              note='P5 and the TruSeq Read 1 arm; phosphorothioate bond before the terminal T')],
                     name='INFERRED — NEBNext universal primer')


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=AUTHORITY, representation="published_instance")
    sample = graph.input("cell_sample", "HeLa cell preparation for genomic DNA isolation",
                         K.BIOLOGICAL, primary=True)

    def convert(key, label, material, kind, extra=(), state=None, *, inferred=False, **options):
        product = graph.product(key + "_product", label, K.MOLECULAR, state=state, inferred=inferred)
        graph.react(key, label, kind, ((material, R.TEMPLATE), *extra), (product,), **options)
        return product

    def cleanup(key, label, material, *, retained_kind=K.MOLECULAR, state=None, extra=()):
        kept = graph.product(key + "_kept", label, retained_kind, state=state)
        removed = graph.product(key + "_removed", "Separated fraction", K.WASTE)
        graph.react(key, label, S.CLEANUP, ((material, R.TEMPLATE), *extra), (kept, removed))
        graph.discard(removed, "Physical separation in the published preparation.")
        return kept

    extraction_source = ("Supporting Information, Ucaps-seq library preparation; "
                         "Thermo Fisher DNAzol 10503 instructions, steps 1 and 3–5")
    dnazol = graph.input("dnazol", "DNAzol genomic DNA isolation reagent", K.CONDITION, source=extraction_source)
    lysate = convert("dnazol_lysis", "INFERRED — lyse cells in DNAzol", sample, S.EXTRACTION,
                     ((dnazol, R.CONDITION),), source=extraction_source)
    ethanol = graph.input("dnazol_ethanol", "DNAzol reference precipitation ethanol", K.CONDITION,
                          source=extraction_source)
    pellet = graph.product("dnazol_pellet", "Precipitated genomic DNA", K.MOLECULAR)
    supernatant = graph.product("dnazol_supernatant", "Removed precipitation supernatant", K.WASTE)
    graph.react("dnazol_precipitate", "INFERRED — precipitate genomic DNA from the lysate", S.CLEANUP,
                ((lysate, R.TEMPLATE), (ethanol, R.CONDITION)), (pellet, supernatant),
                source=extraction_source)
    graph.discard(supernatant, "Removed while the DNA precipitate is retained.")
    wash = graph.input("dnazol_wash_ethanol", "DNAzol reference ethanol wash", K.CONDITION,
                       source=extraction_source)
    washed = cleanup("dnazol_wash", "INFERRED — wash the genomic DNA precipitate", pellet,
                     extra=((wash, R.CONDITION),))
    solvent = graph.input("dnazol_solvent", "DNAzol reference solubilization conditions; study solvent unassigned",
                          K.CONDITION, source=extraction_source)
    dna = convert("genomic_dna", "INFERRED — solubilize the recovered genomic DNA", washed,
                  S.GENERIC, ((solvent, R.CONDITION),), changes_molecule=False, source=extraction_source)
    graph.declare_reviewed_scope(("cell_sample", "dnazol", "dnazol_lysis", "dnazol_ethanol",
                                  "dnazol_precipitate", "dnazol_wash_ethanol", "dnazol_wash",
                                  "dnazol_solvent", "genomic_dna"), extraction_source)
    sonication = graph.input("sonication", "Physical sonication", K.CONDITION)
    end_prep = graph.input("end_prep_mix", "NEBNext Ultra II End Prep mix", K.CATALYST)
    sheared = convert("shear", "Sonicate the genomic DNA", dna, S.FRAGMENTATION, ((sonication, R.CONDITION),))
    shear_source = "Published Supporting Information, Ucaps-seq library preparation, p. 9."
    fragment_beads = graph.input("fragment_beads", "Equal volume of DNA FragSelect XP Magnetic Beads",
                                 K.SELECTION, source=shear_source)
    purified = cleanup("fragment_cleanup", "Recover sheared DNA after DNA FragSelect XP cleanup",
                       sheared, extra=((fragment_beads, R.SELECTION),))
    graph.declare_reviewed_scope((fragment_beads.id,), shear_source)
    repaired = convert("end_repair", "Repair the sheared fragment ends", purified, S.END_REPAIR,
                       ((end_prep, R.CATALYST),),
                       state=Scene.duplex((INSERT,), label="Selected repaired duplex"))
    tailed = convert("tail", "Add opposing 3′ dA overhangs", repaired, S.TAILING,
                     ((end_prep, R.CATALYST),),
                     state=dA_tailed_scene(EndPreparedDuplex(Construct([INSERT]),
                                                             five_prime_phosphate=False)))
    ad1 = graph.input("ad1", "Annealed Adaptor 1", K.ADAPTER, state=ad1_duplex())
    ad1_ligase = graph.input("ad1_ligase", "NEBNext Ultra II ligation master mix", K.CATALYST)
    junction = Scene()
    tail = next(segment for segment in tailed.state.strands['top'].segs if segment.name == 'top 3-prime dA')
    forward = ad1.state.strands['F'].segs
    junction.strand('Selected joined strand', (INSERT, tail, *forward),
                    mod3='C3 block', label='INFERRED — retained Ad1-F local seal')
    reverse = ad1.state.strands['R'].segs
    junction.anneal('Retained Ad1-R', reverse, to='Selected joined strand',
                    pair=('Ad1-R paired core', 'Ad1-F paired core'),
                    unpaired=('Ad1-R variable end', 'Ad1-R nonpaired arm'))
    junction.junction('Selected joined strand', tail.name, forward[0].name,
                      'DNA 3′ hydroxyl to Ad1-F 5′ phosphate')
    junction.note('Retained Ad1-R', 'The opposite genomic backbone and any second seal remain unassigned.')
    joined = convert(
        "ad1_ligation", "Ligate Adaptor 1 to the end-prepared DNA", tailed, S.LIGATION,
        ((ad1, R.STRUCTURAL), (ad1_ligase, R.CATALYST)),
        geometry=AdapterLigationGeometry.known("cohesive", tailed.state, ad1.state,
            statement="The Ad1-R terminal dT is opposite the Ad1-F 5′ phosphate. The selected DNA carries a 3′ dA."),
        state=junction, inferred=True,
    )
    recovered = cleanup("ad1_cleanup", "Recover adaptor-ligated DNA with beads", joined,
                        state=joined.state)
    heat = graph.input("denaturation", "Heat denaturation", K.CONDITION)
    selected_parts = (role("Genomic 5′ flank"),
                      Segment("Original lesion", "U", note="Deoxyuridine in DNA"),
                      BLOCK_FLANK, tail, *forward)
    selected = Scene()
    selected.strand("molecule", selected_parts, mod3="C3 block",
                    label="Selected uracil-bearing original strand")
    single = convert("denature", "Denature the adaptor-ligated DNA", recovered, S.THERMAL_TREATMENT,
                     ((heat, R.CONDITION),), state=selected)
    udgx = graph.input("udgx", "Biotinylated UdgX for DNA labeling", K.CATALYST)
    captured = Scene()
    captured.strand("molecule",
                    (selected_parts[0], role("UdgX-bound deoxyribose at the original dU site"),
                     *selected_parts[2:]),
                    mod3="C3 block", label="Selected covalent DNA–UdgX complex")
    trapped = convert("capture_adduct", "Excise uracil and trap the deoxyribose with UdgX",
                      single, S.CHEMICAL_CONVERSION, ((udgx, R.CATALYST),),
                      state=captured)
    stop_conditions = graph.input("stop_conditions", "Source reaction stop conditions", K.CONDITION)
    stopped = convert("stop", "Terminate the labeling reaction", trapped, S.QUENCHING,
                      ((stop_conditions, R.CONDITION),), state=trapped.state)
    bead_recovered = cleanup("remove_free_udgx", "Recover DNA after the first FragSelect bead cleanup",
                             stopped, state=stopped.state)
    phenol_recovered = cleanup("udgx_phenol", "Recover the aqueous fraction after phenol extraction",
                              bead_recovered, state=bead_recovered.state)
    organic_recovered = cleanup("udgx_phenol_chloroform",
                                "Recover the aqueous fraction after phenol/chloroform extraction",
                                phenol_recovered, state=phenol_recovered.state)
    cleaned = cleanup("udgx_precipitation", "Recover DNA by ethanol precipitation before capture",
                      organic_recovered, state=organic_recovered.state)
    capture = graph.input("streptavidin", "Streptavidin C1 beads", K.SELECTION)
    bound = cleanup("retain_complex", "Retain the DNA–UdgX complexes on streptavidin beads",
                    cleaned, state=cleaned.state, extra=((capture, R.SELECTION),))

    o3p = graph.input("o3p", "Ordered O3p primer", K.OLIGO,
                      state=Construct([Segment("O3p", O3P)]))
    kapal = graph.input("kapa", "KAPA HiFi extension catalyst in ReadyMix", K.CATALYST)
    extended = graph.product("extend_product", "Selected O3p copy ending before the original dU site",
                             K.MOLECULAR, state=extension_view(bound.state), inferred=True)
    unused_o3p = graph.product("unused_o3p", "Unincorporated O3p in the extension mixture",
                               K.OLIGO, state=o3p.state)
    graph.react("extend", "INFERRED — selected O3p copy stops before the original dU site",
                S.EXTENSION, ((bound, R.TEMPLATE), (o3p, R.STRUCTURAL), (kapal, R.CATALYST)),
                (extended, unused_o3p))
    exo = graph.input("exoi", "Exonuclease I for residual primer digestion", K.CATALYST)
    digested = convert("digest_primer", "Digest excess O3p", extended, S.DIGESTION,
                       ((unused_o3p, R.TEMPLATE), (exo, R.CATALYST)), state=extended.state)
    washed = cleanup("extension_wash", "Wash bead-associated extension products", digested,
                     state=digested.state)
    alkali = graph.input("alkali", "Alkaline elution followed by neutralization", K.CONDITION)
    residual = graph.product("residual_template", "Beads and remaining captured template", K.MOLECULAR)
    copies = Scene()
    extension = extended.state.strands["extension"].segs
    copies.strand("molecule", extension,
                  label="Selected released extension", mod3="OH")
    copies.ligation_end("molecule", extension[-1].name, kind="splinted", polarity="3-prime",
                        owner="substrate", text="Copied strand provides the 3′ hydroxyl")
    probe_parts = (Segment("Variable SH bases", SH[:2], placeholder=True),
                   Segment("Fixed SH bases", SH[2:]))
    target_fixed, target_variable = complement_segments(probe_parts)
    full_copy = (Segment("Unblocked extension interval", "XXXX", placeholder=True),
                 target_fixed, target_variable)
    released_mixture = deepcopy(copies)
    released_mixture.strand("full-length copy", full_copy,
                            label="INFERRED — read-through copy reaching the Adaptor 1 SH target")
    eluate = graph.product("extension_eluate", "Released stopped and read-through copies",
                           K.MOLECULAR, state=released_mixture)
    graph.react("release", "Release extension DNA from its bead-associated template",
                S.STRAND_SEPARATION, ((washed, R.TEMPLATE), (alkali, R.CONDITION)), (eluate, residual))
    graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                 "Residual captured template and bead fate remain open."))

    sh = graph.input("sh", "Biotinylated SH depletion probe", K.OLIGO,
                     state=molecule("SH depletion probe", probe_parts))
    sh_buffer = graph.input("sh_buffer", "Published SH hybridization buffer", K.MOLECULAR)
    sh_annealed = deepcopy(released_mixture)
    sh_annealed.anneal("SH", probe_parts, to="full-length copy",
                       pair=(probe_parts[1].name, target_fixed.name),
                       label="Biotinylated SH probe")
    sh_mixture = graph.product("sh_mixture", "SH probe and extension DNA after annealing",
                               K.MOLECULAR, state=sh_annealed, inferred=True)
    graph.react("sh_hybridize", "Denature with SH and cool before bead capture", S.BINDING,
                ((eluate, R.TEMPLATE), (sh, R.STRUCTURAL), (sh_buffer, R.STRUCTURAL)),
                (sh_mixture,), changes_molecule=False,
                source="ACS early-release article, Figure 1d and Discussion; Supporting Information pp. S10 and S27–S28.")
    sh_beads = graph.input("sh_beads", "Streptavidin 6FF for removal of SH complexes", K.SELECTION)
    after_sh = cleanup("sh_depletion", "Remove SH-bound full-length copies and collect the supernatant",
                       sh_mixture, state=copies, extra=((sh_beads, R.SELECTION),))
    ready = cleanup("extension_precip", "Recover extension DNA from the SH supernatant", after_sh,
                    state=after_sh.state)
    ad2 = graph.input("ad2", "Annealed Adaptor 2", K.ADAPTER, state=ad2_view())
    ligase = graph.input("ad2_ligase", "Instant Stick Ends Ligase Master Mix", K.CATALYST)
    terminal_view = ad2_view(ready.state.strands["molecule"].segs)
    adapted = convert(
        "ad2_ligation", "INFERRED — add Adaptor 2 to the released extension product",
        ready, S.LIGATION, ((ad2, R.STRUCTURAL), (ligase, R.CATALYST)), state=terminal_view,
        geometry=AdapterLigationGeometry.known("splinted", ready.state, ad2.state,
            statement="The blocked Ad2-R strand presents its variable 3′ region. The inferred substrate joins to the Ad2-F 5′ phosphate."),
    )
    assay = graph.product("ligation_qc", "2% ligation aliquot for PCR and native PAGE", K.QC,
                          state=adapted.state)
    productive = graph.product("pcr_input", "Remaining Ad2-ligated products", K.MOLECULAR,
                               state=adapted.state)
    graph.react("pcr_allocation", "Separate the analytical aliquot and production PCR input",
                S.SPLIT, ((adapted, R.TEMPLATE),), (assay, productive))
    qc_pcr = graph.input("qc_pcr_reagents", "PCR reagents for the analytical aliquot; exact orders unassigned",
                         K.CONDITION)
    qc_forward = graph.input("qc_forward", "Analytical forward primer role; exact oligo unassigned",
                             K.OLIGO, inferred=True)
    qc_reverse = graph.input("qc_reverse", "Analytical reverse primer role; exact oligo unassigned",
                             K.OLIGO, inferred=True)
    qc_products = graph.product("qc_pcr_products", "Amplified analytical aliquot", K.QC)
    graph.react("amplify_ligation_qc", "Amplify the separate ligation inspection aliquot",
                S.PCR, ((assay, R.TEMPLATE), (qc_pcr, R.CONDITION), (qc_forward, R.STRUCTURAL),
                        (qc_reverse, R.STRUCTURAL)), (qc_products,),
                geometry=PCRGeometry.unavailable(assay.state,
                    reason="The small ligation-inspection aliquot has its own PCR before native PAGE. The source does not assign its primer and enzyme identities or the occupied contacts."))
    qc_gel = graph.input("qc_native_gel", "5% native polyacrylamide gel", K.CONDITION)
    assessed = graph.product("qc_assessed", "Analyzed ligation QC material", K.QC)
    graph.react("inspect_ligation_qc", "Inspect the analytical PCR products by native PAGE",
                S.GENERIC, ((qc_products, R.TEMPLATE), (qc_gel, R.CONDITION)), (assessed,),
                changes_molecule=False)
    graph.mark_terminal(Terminal(assessed.id, Disposition.QC, "Source ligation inspection material."))

    pcr_source = 'Published uCAPS-seq Supporting Information, p. 11'
    primer_stock = graph.input("pcr_primer_stock", "NEBNext Multiplex Oligos for Illumina",
                               K.MOLECULAR, source=pcr_source)
    forward = graph.product("pcr_forward", "INFERRED — NEBNext universal PCR primer", K.OLIGO,
                            state=universal_primer_state(), inferred=True)
    reverse = graph.product("pcr_reverse", "INFERRED — NEBNext index primer (i7 member per sample)", K.OLIGO,
                            state=index_primer_state(), inferred=True)
    graph.react("pcr_primer_inventory", "Identify the primer contributions of the named NEBNext stock",
                S.GENERIC, ((primer_stock, R.TEMPLATE),), (forward, reverse), changes_molecule=False,
                source="Published uCAPS-seq Supporting Information, p. 11; NEB Index Primers Sets 1–4 "
                       "manual, stock-role comparator")
    q5 = graph.input("q5", "NEBNext Ultra II Q5 Master Mix", K.MOLECULAR, source=pcr_source)
    polymerase = graph.product("q5_polymerase", "Polymerase from that Q5 Master Mix", K.CATALYST)
    dntps = graph.product("q5_dntps", "Nucleotides from that Q5 Master Mix", K.MOLECULAR)
    buffer = graph.product("q5_buffer", "Buffer from that Q5 Master Mix", K.CONDITION)
    graph.react("q5_components", "Identify co-present Q5 Master Mix contributions", S.GENERIC,
                ((q5, R.TEMPLATE),), (polymerase, dntps, buffer),
                changes_molecule=False, source=pcr_source)
    graph.declare_reviewed_scope(("q5_components",),
        pcr_source + "; NEBNext Ultra II guide, PCR Enrichment mix")
    amplified = convert("pcr", "Amplify the Adaptor 2-ligated library", productive, S.PCR,
                        ((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                         (polymerase, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION)),
                        state=indexed_library_reference(productive.state),
                        geometry=PCRGeometry.exact(
                            library_pcr_template(productive.state),
                            PCRPrimer("NEBNext index primer", INDEX_PRIMER, inferred=True),
                            PCRPrimer("NEBNext universal primer", NEBNEXT_UNIVERSAL_PRIMER, inferred=True),
                            statement="INFERRED — standard NEBNext Multiplex Oligos for Illumina. The index "
                                      "primer's Read 2 arm repeats O3p at the 5′ end of the retained copy and "
                                      "primes on its complement; the universal primer's Read 1 arm anneals to "
                                      "Ad2-F at the 3′ end. The sample's i7 member is not reported."))
    library = cleanup("library_cleanup", "Recover purified library after DNA FragSelect XP cleanup",
                      amplified, retained_kind=K.LIBRARY, state=amplified.state)
    concentration_source = 'Published uCAPS-seq Supporting Information, p. 11'
    concentration_sample = graph.product('concentration_sample', 'Purified DNA sample for Qubit',
                                         K.QC, state=library.state)
    sequencing_stock = graph.product('sequencing_stock', 'Library retained for sequencing',
                                     K.LIBRARY, state=library.state)
    graph.react('allocate_concentration_sample', 'Allocate purified DNA for Qubit and sequencing',
                S.SPLIT, ((library, R.TEMPLATE),), (concentration_sample, sequencing_stock),
                changes_molecule=False, source=concentration_source)
    kit = graph.input('qubit_hs', 'Qubit dsDNA HS assay kit', K.CONDITION, source=concentration_source)
    measurement = graph.product('qubit_concentration', 'Analytical dsDNA concentration result', K.QC)
    graph.react('measure_concentration', 'Measure concentration of the analytical DNA sample',
                S.GENERIC, ((concentration_sample, R.TEMPLATE), (kit, R.CONDITION)),
                (measurement,), changes_molecule=False, source=concentration_source)
    graph.mark_terminal(Terminal(measurement.id, Disposition.QC, 'The analytical sample is separate from sequencing.'))
    run_source = 'Jiang et al., ACS Supporting Information, uCaps-seq library preparation, p. 11'
    platform = graph.input('novaseq_6000', 'Illumina NovaSeq 6000 at Mingma Technologies',
                           K.CONDITION, source=run_source)
    submitted = graph.product('submitted_library', 'Purified uCaps-seq library submitted for sequencing',
                              K.LIBRARY, state=sequencing_stock.state)
    graph.react('submit_library', 'Submit the retained library to NovaSeq 6000', S.GENERIC,
                ((sequencing_stock, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, 'submit_library', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        library=submitted.state, primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"]),
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
        read_lengths={"Read 1": 150, "Read 2": 150},
        deposited_reads=(DepositedReadLayout(
            "SRR14477842", (("Read 1", 150), ("Read 2", 150)),
            "https://www.ncbi.nlm.nih.gov/sra/SRR14477842",
        ),),
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation="The supplement reports paired 150-base reads on NovaSeq 6000. The NEBNext single-index "
                   "layout and TruSeq read primers are inferred from the named oligo stock; the sample's i7 "
                   "member and the index read are not reported.",
    ))
    graph.declare_reviewed_scope((
        "sonication", "end_prep_mix", "ad1_ligase",
        "denaturation", "stop_conditions", "shear", "fragment_cleanup", "end_repair", "tail", "ad1", "ad1_ligation",
        "ad1_cleanup", "denature", "udgx", "capture_adduct", "stop", "remove_free_udgx",
        "udgx_phenol", "udgx_phenol_chloroform", "udgx_precipitation",
        "streptavidin", "retain_complex", "o3p", "kapa", "extend", "unused_o3p", "exoi", "digest_primer",
        "extension_wash", "alkali", "release", "sh", "sh_buffer", "sh_hybridize", "sh_beads", "sh_depletion",
        "extension_precip", "ad2", "ad2_ligase", "ad2_ligation", "pcr_allocation",
        "qc_pcr_reagents", "qc_forward", "qc_reverse", "amplify_ligation_qc", "qc_native_gel", "inspect_ligation_qc",
        "pcr_primer_stock", "pcr_primer_inventory", "pcr_forward", "pcr_reverse", "q5", "pcr", "library_cleanup", "library_cleanup_kept", "allocate_concentration_sample",
        "qubit_hs", "measure_concentration", "sequencing_stock",
    ), AUTHORITY)
    graph.add_source_item(SourceItem(
        "complete_library", "Remaining library assembly and original-source review",
        "Read 2026-12-22 from the user-supplied published JACS article (Results with Figure 1d, Discussion, "
        "Associated Content): it confirms the SI route and defers all procedures to the SI. SI p. 11 names "
        "NEBNext Multiplex Oligos for Illumina with Ultra II Q5 Master Mix; these standard primers are drawn "
        "as inferred under the 2026-12-20 standard-chemistry rule. The i7 member is a per-sample value.",
    ))
    graph.cover_source_item(SourceCoverage("complete_library", "modelled", "pcr"))
    return graph


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    plan = graph.sequencing["submitted_library"]
    states = graph.materials
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    route = Workflow(MolecularState("Selected adaptor-ligated genomic strand with an original dU",
                                    tuple(states["denature_product"].state.rows())),
                     track_graph=False)
    route.react("Excise dU and trap the remaining deoxyribose",
                states["capture_adduct_product"].state.rows(), name="DNA–UdgX adduct")
    route.react("Retain the adduct on streptavidin and copy up to the block",
                states["extend_product"].state.rows(), name="Selected extension before the original lesion")
    route.react("SH binds the read-through copies that reached Adaptor 1",
                states["sh_mixture"].state.rows(), name="Released copies before SH capture",
                note="The stopped copy lacks the SH target and remains separate.")
    route.react("Capture SH-bound copies and retain the supernatant",
                states["extension_precip_kept"].state.rows(), name="Selected released extension DNA")
    route.react("Ligate Adaptor 2 at the stopped end",
                states["ad2_ligation_product"].state.rows(), name="Selected sequencing precursor")
    route.react("Amplify with NEBNext universal and index primers",
                graph.steps["pcr"].geometry.rows(),
                name="INFERRED — NEBNext primer contacts on the retained copy",
                note="The index primer's Read 2 arm repeats O3p; the universal primer anneals to Ad2-F.")
    library = states["submitted_library"].state
    route.react("Amplified single-index library", Scene.duplex(library.segments).rows(),
                name="INFERRED — NEBNext single-index library")
    readout = SequencingReadout(
        "submitted_library",
        caption="INFERRED — NEBNext single-index uCaps-seq library (i7 member per sample)",
        note="Read 1 starts in the genomic base copied immediately before the trapped dU; the dU is "
             "placed one base upstream of the Read 1 alignment start (positive strand) or one base "
             "downstream of its end (negative strand). Both mates align to hg19 as proper unique pairs. "
             "The P5/P7 arms, index window and read primers are standard NEBNext/TruSeq chemistry, "
             "inferred from the named oligo stock.")
    return "\n".join((
        head(TITLE), f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p><a href="01_ucaps-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('Ucaps-seq traps genomic deoxyuridine with biotinylated UdgX, which forms a covalent bond '
             'to the deoxyribose left after excision. A primer on Adaptor 1 is extended on the '
             'bead-captured strand and stops one base before the trapped site; read-through copies are '
             'removed with the SH probe, and the stopped copies receive Adaptor 2. Oligo orders are from '
             'Table S1 of the published Supporting Information. INFERRED: the library PCR primers, index '
             'and read primers are drawn as standard NEBNext Multiplex Oligos for Illumina (single-index '
             'family), because the study names only that stock.'),
        '<h2>From the adaptor-ligated genomic strand to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full extraction, adaptor ligation, capture and sequencing preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")), '</details>',
        readout.render(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        f'<p><a href="{ARTICLE}">Article</a> · <a href="{SUPPLEMENT}">Supporting Information</a> · '
        f'<a href="{NEB_REFERENCE}">NEB primer reference</a></p></main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("O3p pairs to the A-tailed and adapter-linked region", O3P, revcomp("A" + AD1_F))
    check("SH fixed region matches the first adaptor", SH[2:] in AD1_R, True)
    mixed = graph.materials["sh_mixture"].state.strands
    kept = graph.materials["sh_depletion_kept"].state.strands
    check("SH pairs to the read-through copy and the supernatant carries the selected stopped copy",
          (mixed["SH"].partner, mixed["molecule"].partner, tuple(kept)),
          ("full-length copy", None, ("molecule",)))
    extended = graph.materials["extend_product"].state.strands["extension"].segs
    ligated = graph.materials["ad2_ligation_product"].state.strands["product"].segs
    check("Adaptor 2 joins the stopped extension without adding a copied interval",
          tuple(ligated[:-1]), tuple(extended))
    check("Production PCR uses the output of the ligation allocation", graph.steps["pcr"].inputs[0].material, "pcr_input")
    check("Graph is publishable", graph.publication_problems(), [])
    check("Index primer Read 2 arm repeats O3p at the copy's 5' end", INDEX_PRIMER.endswith(O3P), True)
    check("Universal primer 3' arm pairs to Ad2-F", revcomp(NEBNEXT_UNIVERSAL_PRIMER[-len(AD2_F):]), AD2_F)
    check("Page carries the finished marker", 'data-protocol-complete="true"' in render_page(), True)
    check.report()
