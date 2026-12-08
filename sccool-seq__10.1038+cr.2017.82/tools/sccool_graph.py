"""Source-owned reaction graph for scCOOL-seq."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scnome-seq__10.7554+eLife.23203" / "tools"))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nomecool as N
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from chemdraw import Construct, Scene, Segment, revcomp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role


SCBS_PE1 = ('Same-named PE1.0 in Smallwood et al. 2014, Single-cell Library Preparation, '
            'https://doi.org/10.1038/nmeth.3035, cited by scCOOL-seq. Exact commercial lot unassigned.')


def pe1_extension() -> PrimerExtension:
    primer1, _ = N.primer1_segments()
    target = Construct([
        *N.primer2_segments(),
        role("interior second-strand sequence; span unassigned"),
        Segment("copied first-primer N9", "N" * N.RANDOM_NT, placeholder=True),
        Segment("copied first-primer handle", revcomp(primer1.top), inferred=True),
    ], name="INFERRED second strand copied through the first-primer handle")
    primer = Construct([Segment("PE1.0 from cited scBS-seq", N.SOURCE_FORWARD_P5, inferred=True)])
    return PrimerExtension(target, primer, len(primer1.top),
        "Conditional on second-strand synthesis reaching the first-primer handle. "
        "The same-named PE1.0 sequence is printed by the cited scBS-seq source.")


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/cr.2017.82"
    graph = ProtocolGraph(N.SCCOOL, authority=source)
    converted = N.mark_and_convert_graph(graph)

    primer1 = graph.input("random_primer1", "biotinylated random primer 1",
                          MaterialKind.OLIGO, state=tuple(N.primer1_segments()))
    polymerase = graph.input("extension_polymerase", "Klenow fragment (3-prime to 5-prime exo-minus)",
                             MaterialKind.CATALYST)
    first_strand = Scene()
    first_strand.strand("first strand", [*primer1.state, role("copied bisulfite-converted insert")],
                        label="retained biotinylated first strand", mod5="biotin")
    first = graph.product("first_strands", "biotinylated first-strand products",
                          MaterialKind.MOLECULAR, state=first_strand)
    excess_primer = graph.product("unused_random_primer1", "Unincorporated biotinylated random primer",
                                   MaterialKind.OLIGO, state=primer1.state)
    graph.react("first_priming", "Random-prime the first strand", StepKind.EXTENSION,
                ((converted, InputRole.TEMPLATE), (primer1, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (first, excess_primer))

    exoi = graph.input("exonuclease_i", "Exonuclease I", MaterialKind.CATALYST)
    treated = graph.product("exoi_treated", "First-strand products and primer digestion products before AMPure recovery",
                            MaterialKind.MOLECULAR, state=first_strand)
    graph.react("primer_digestion", "Digest residual primers with Exonuclease I",
                StepKind.DIGESTION,
                ((first, InputRole.TEMPLATE), (excess_primer, InputRole.TEMPLATE),
                 (exoi, InputRole.CATALYST)), (treated,))
    ampure = graph.input("ampure", "Agencourt AMPure XP beads", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_first", "purified biotinylated first strands",
                            MaterialKind.MOLECULAR, state=first_strand)
    cleanup_waste = graph.product("cleanup_waste", "material not recovered in first AMPure purification",
                                  MaterialKind.WASTE)
    graph.react("first_cleanup", "Purify first-strand products with AMPure XP",
                StepKind.CLEANUP,
                ((treated, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (cleaned, cleanup_waste))
    graph.discard(cleanup_waste, "removed during AMPure recovery; molecular composition not assigned")

    beads = graph.input("streptavidin_beads", "streptavidin capture beads",
                        MaterialKind.SELECTION)
    captured = graph.product("captured_strands", "bead-bound first strands",
                             MaterialKind.MOLECULAR, state=first_strand)
    waste = graph.product("uncaptured_material", "uncaptured material", MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated first strands and wash",
                StepKind.AFFINITY_CAPTURE,
                ((cleaned, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, waste))
    graph.discard(waste, "unbound material and removed converted templates are washed away")

    primer2 = graph.input("random_primer2", "random primer 2", MaterialKind.OLIGO,
                          state=tuple(N.primer2_segments()))
    opening = pe1_extension()
    template = graph.product("dual_handle_products", "representative second strand; reached first-primer handle",
                             MaterialKind.MOLECULAR, state=opening.template, inferred=True)
    graph.react("second_priming", "Random-prime the captured second strand",
                StepKind.EXTENSION,
                ((captured, InputRole.TEMPLATE), (primer2, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (template,))

    wash = graph.input("second_strand_wash", "Wash after on-bead second-strand synthesis",
                       MaterialKind.SELECTION, source=source)
    washed = graph.product("washed_second_strands", "Washed on-bead second-strand preparation",
                           MaterialKind.MOLECULAR, state=template.state, inferred=True)
    wash_waste = graph.product("second_strand_wash_waste", "Excluded second-strand wash fraction",
                               MaterialKind.WASTE)
    graph.react("wash_second_strands", "Wash the second-strand preparation before on-bead PCR",
                StepKind.CLEANUP, ((template, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (washed, wash_waste), changes_molecule=False, source=source)
    graph.discard(wash_waste, "Outside the retained on-bead PCR preparation.")

    forward = graph.input("forward_pe1", "Forward PE1.0 PCR primer", MaterialKind.OLIGO,
                          state=opening.primer, inferred=True, source=SCBS_PE1)
    reverse = graph.input("indexed_reverse", "NEB indexed reverse PCR primer",
                          MaterialKind.OLIGO, inferred=True,
                          source=source + " (exact primer sequence unavailable)")
    reviewed = ("genome", "mcvi", "gpc_marking", "bisulfite", "bisulfite_conversion",
                "random_primer1", "extension_polymerase", "first_priming",
                "streptavidin_beads", "capture", "random_primer2", "second_priming",
                "forward_pe1", "indexed_reverse")
    polymerase_pcr = graph.input("pcr_polymerase", "KAPA HiFi HotStart DNA polymerase",
                                MaterialKind.CATALYST)
    copied = opening.product("representative PE1.0-extended strand")
    pcr_input = Scene()
    pcr_input.strand("second strand", list(opening.template),
                     label="second-strand template shown independently")
    pcr_input.strand("PE1 copy", list(copied),
                     label="new PE1.0-extended strand shown independently")
    seeded = graph.product("pe1_extended", "representative PE1.0 extension in the indexing PCR",
                           MaterialKind.MOLECULAR, state=pcr_input, chemical_state=copied, inferred=True)
    carried_forward = graph.product("pe1_forward_carried", forward.label, forward.kind,
                                    state=forward.state,inferred=True,source=forward.source)
    carried_reverse = graph.product("indexed_reverse_carried", reverse.label, reverse.kind,
                                    inferred=True,source=reverse.source)
    carried_polymerase = graph.product("pcr_polymerase_carried", polymerase_pcr.label,
                                       MaterialKind.CATALYST)
    graph.react("pe1_first_copy", "INFERRED local copy — PE1.0 extends within the indexing PCR",
                StepKind.EXTENSION, ((washed, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                     (reverse, InputRole.STRUCTURAL), (polymerase_pcr, InputRole.CATALYST)),
                (seeded,carried_forward,carried_reverse,carried_polymerase),geometry=opening)

    final = N.cool_library()
    amplified = graph.product("amplified", "amplified scCOOL-seq library",
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react("indexed_pcr", "Continue the on-bead PCR within the main-article 13-cycle program",
                StepKind.PCR,
                ((seeded, InputRole.TEMPLATE), (carried_forward, InputRole.STRUCTURAL),
                 (carried_reverse, InputRole.STRUCTURAL), (carried_polymerase, InputRole.CATALYST)),
                (amplified,), geometry=StrandPCRGeometry(
                    seeded.state, (PCRStrandContact(
                        "second strand", carried_forward.id, opening.primer,
                        opening.anneal_nt,
                    ),),
                    "The carried forward PE1.0 primer can repeat its source-qualified contact "
                    "on the retained second-strand class. The PCR product and the exact "
                    "NEB indexed reverse contact remain unresolved.",
                ))
    def recover_pcr_product(step_id, label, material, product_id, kind):
        selection = graph.input(step_id + "_beads", "AMPure XP for " + label.lower(),
                                MaterialKind.SELECTION, source=source)
        recovered = graph.product(product_id, label, kind, state=final, inferred=True)
        excluded = graph.product(step_id + "_waste", "Excluded AMPure workup material",
                                 MaterialKind.WASTE)
        graph.react(step_id, label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                    (recovered, excluded), changes_molecule=False, source=source)
        graph.discard(excluded, "Outside the retained AMPure fraction.")
        return recovered

    first_recovery = recover_pcr_product("first_indexed_cleanup", "First post-PCR recovery", amplified,
                                         "first_indexed_recovery", MaterialKind.MOLECULAR)
    library = recover_pcr_product("final_cleanup", "Second post-PCR recovery", first_recovery,
                                  "library", MaterialKind.LIBRARY)
    graph.sequence(library, SequencingPlan(
        library=final, primers=tuple(N.SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 150, "Read 2": 150},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        limitation="PCR primer identity and index width remain inferred; two 150-base reads are source-stated."))
    graph.annotate(SourceDiscrepancy(
        "indexed_pcr", "Published PCR settings differ",
        (SourceClaim("Main article, Methods: Single-cell COOL-seq library preparation (PMC5539349 JATS153)",
                     "13 cycles; Forward PE1.0 and Illumina reverse indexed primer"),
         SourceClaim("Supplementary Data S1, p3 PCR amplification steps1–2 (x22.pdf.txt114–120)",
                     "12 cycles; NEB Universal PCR Primer and PCR Index Primer")),
        "The graph follows the main article's 13-cycle route with named primers and infers PE1.0 from the cited scBS-seq original. The indexed primer remains unresolved.",
        "Both settings are printed in the published article/supplement.",
        "The sources do not resolve whether these are alternate implementations; no universal corrected cycle count is asserted."))
    graph.annotate(SourceDiscrepancy(
        "gpc_marking", "Published methyltransferase heat-inactivation durations differ",
        (SourceClaim("Main article, Methods: Preparation and in vitro methylation (JATS145)",
                     "65 C for 20 min"),
         SourceClaim("Supplementary Data S1, p1 Day1 step3 (x22.pdf.txt35)",
                     "65 C for 25 min")),
        "The compact graph leaves the heat-inactivation duration unassigned.",
        "Both published originals specify 65 C but give different durations.",
        "No corrected duration is established by this capped pass."))
    graph.declare_reviewed_scope((*reviewed, "exonuclease_i", "primer_digestion", "ampure",
                                 "first_cleanup", "pcr_polymerase", "pe1_first_copy", "indexed_pcr",
                                 "second_strand_wash", "wash_second_strands",
                                 "first_indexed_cleanup_beads", "first_indexed_cleanup",
                                 "final_cleanup_beads", "final_cleanup", "library"), source)
    return graph.require_publishable()
