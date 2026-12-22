"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import seqprimers as sp
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from restriction import Digest, MBOI
from pcr import PCRGeometry, PCRPrimer
from protocol_model import Drawing, molecule, role
from protocol_graph import SequencingPlan, SourceClaim, SourceDiscrepancy
from protocol_graph import Disposition
from protocol_graph import InputRole
from protocol_graph import Terminal
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import StepKind

DEFINITION = SimpleNamespace(
    title='PLAC-seq — proximity ligation-assisted ChIP-seq',
    doi='10.1038/cr.2016.137',
    source_label='Fang et al., Cell Research (2016)',
    summary='In-nucleus restriction digestion and proximity ligation precede shearing and chromatin immunoprecipitation, enriching contacts anchored at a chosen protein or mark.',
    sequencing='Paired-end Illumina reads identify both genomic sides of a protein-anchored proximity-ligation product. Data S1 maps each end separately with BWA-MEM, keeps uniquely mapped cis pairs within 500 bp of an MboI site and removes PCR duplicates.',
    caveat='The MboI fill-in and contact junction are derived from the specified digest and nucleotide mix. Data S1 delegates library construction to Rao et al. 2014, with 20 µL T1 beads and a qPCR-chosen minimal PCR cycle number. The cited procedure uses indexed Illumina adapters and delegates PCR to the 2007 Oligo Only guide. The standard TruSeq single-index Y adapter and TruSeq-compatible P5/P7 enrichment primers are drawn as inferred standard Illumina chemistry. The study adapter stock, sample-index bases, index width and primer stocks remain open.',
)

PCR_REFERENCE = "Illumina Genomic DNA Sample Prep Oligo Only Kit, 1003492 Rev. A, pp. 5 and 15"
# Hodges et al. 2009, Table 1, prints these genomic DNA orders. Rao names an
# indexed ligation adapter but does not state that it used these stock sequences.
REFERENCE_PCR_ORDERS = {
    "Primer 1.1": "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    "Primer 2.1": "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT",
}
ARCHIVE_RUN = "SRR4081395"
ARCHIVE_DESCRIPTOR = "https://www.ebi.ac.uk/ena/browser/api/xml/SRR4081395"
ORIGINAL_ARCHIVE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=3053920&retmode=xml"
NOMINAL_MATE_SPANS = {"Read 1": 101, "Read 2": 100}
ADAPTER_REFERENCE = ("Illumina Adapter Sequences (TruSeq LT Universal and Index Adapters); standard "
                     "vendor chemistry drawn as inferred for the delegated Rao “Illumina indexed adapter”")
PCR_STATEMENT = (
    "INFERRED — TruSeq-compatible P5 and P7 enrichment primers. The P7 primer copies the top strand "
    "from the indexed arm; the P5 primer then copies that daughter through the Read 1 arm. The cycle "
    "count is chosen by qPCR. The primer stocks actually used remain open."
)
I7 = feature("plac_seq_i7", "sample_index", "unknown",
             note="Delegated Rao step 54 records a sample index; the GSM2295898 member, width and acquisition are unassigned")
INDEX_PLACEHOLDER_NT = 8
P5_OUTER = il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)]
P7_PRIMER = il.P7
TRUSEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
FORK_ONLY = ("P5 adapter end", "Read 1 fork", "Read 2 / index-primer fork",
             "i7 sample index", "P7 adapter end")


def adapter_forks():
    """Standard TruSeq single-index Y-adapter strands, each given 5′→3′ (inferred)."""
    if il.TRUSEQ_READ1[-len(il.STEM) - 1:-1] != il.STEM_COMPLEMENT:
        raise ValueError("TruSeq Read 1 arm must end in the adapter stem and 3′ dT")
    universal = (
        Segment("P5 adapter end", P5_OUTER, "p5", inferred=True),
        Segment("Read 1 fork", il.TRUSEQ_READ1[:-len(il.STEM) - 1], "r1", inferred=True),
        Segment("Read 1 stem", il.STEM_COMPLEMENT, "r1", inferred=True),
        Segment("Adapter-derived dT", "T", "r1", inferred=True),
    )
    indexed = (
        Segment("indexed-arm stem", il.STEM, "r2", inferred=True),
        Segment("Read 2 / index-primer fork", il.CANONICAL_ARM_READ2[len(il.STEM):], "r2", inferred=True),
        Segment("i7 sample index", "I" * INDEX_PLACEHOLDER_NT, "cbc", placeholder=True,
                inferred=True, feature=I7),
        Segment("P7 adapter end", il.P7_RC, "p7", inferred=True),
    )
    return universal, indexed


def adapter_scene() -> Scene:
    universal, indexed = adapter_forks()
    sc = Scene()
    sc.strand("universal strand", universal, label="INFERRED — TruSeq universal adapter strand")
    sc.anneal("indexed strand", indexed, to="universal strand",
              pair=("indexed-arm stem", "Read 1 stem"), mod5="P",
              unpaired=FORK_ONLY, label="INFERRED — TruSeq indexed adapter strand")
    sc.ligation_end("universal strand", "Adapter-derived dT", kind="cohesive",
                    polarity="3-prime", owner="adapter", text="3′ dT")
    return sc


def pcr_primers() -> tuple[PCRPrimer, PCRPrimer]:
    return (PCRPrimer("TruSeq-compatible P5 enrichment primer", il.TRUSEQ_P5_FULL,
                      anneal_nt=len(il.TRUSEQ_READ1), inferred=True),
            PCRPrimer("TruSeq-compatible P7 enrichment primer", P7_PRIMER,
                      anneal_nt=len(P7_PRIMER), inferred=True))


# Data S1 specifies MboI and biotin-14-dATP during fill-in.
DIGEST = Digest(MBOI, "X" * 16, "X" * 16)
FILLED = DIGEST.fill_in(biotin_base="A")
JUNCTION_TOP_BIOTIN = FILLED.junction_biotin_top[0]
JUNCTION_BOTTOM_BIOTIN = FILLED.junction_biotin_bottom[0]
BOUNDARY = MBOI.bottom_cut
CONTACT = Construct([
    Segment("locus A", "XXX...XXX", placeholder=True),
    Segment("left fill prefix", FILLED.junction[:JUNCTION_TOP_BIOTIN]),
    Segment("top biotin-dA", FILLED.junction[JUNCTION_TOP_BIOTIN:JUNCTION_TOP_BIOTIN + 1], "w1"),
    Segment("left fill suffix", FILLED.junction[JUNCTION_TOP_BIOTIN + 1:BOUNDARY]),
    Segment("right fill prefix", FILLED.junction[BOUNDARY:JUNCTION_BOTTOM_BIOTIN]),
    Segment("opposite bottom biotin-dA", FILLED.junction[JUNCTION_BOTTOM_BIOTIN:JUNCTION_BOTTOM_BIOTIN + 1], "w1"),
    Segment("right fill suffix", FILLED.junction[JUNCTION_BOTTOM_BIOTIN + 1:]),
    Segment("locus B", "XXX...XXX", placeholder=True),
], name="representative biotinylated MboI contact")
INSERT_DA = Segment("Insert-derived dA", "A", inferred=True)
FINAL_LIBRARY = Construct([
    Segment("P5 adapter end", P5_OUTER, "p5", inferred=True),
    Segment("Read 1 site", il.TRUSEQ_READ1, "r1", inferred=True),
    *(replace(part, name="copied junction " + part.name.split(" biotin")[0], tag=None)
      if "biotin" in part.name else part for part in CONTACT),
    INSERT_DA,
    Segment("Index 1 / Read 2 arm", il.CANONICAL_ARM_READ2, "r2", inferred=True),
    adapter_forks()[1][2],
    Segment("P7 adapter end", il.P7_RC, "p7", inferred=True),
], name="PLAC-seq contact library (inferred TruSeq single-index arms)")
_ERRORS = sp.verify(FINAL_LIBRARY, TRUSEQ_PRIMERS,
                    required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
if _ERRORS:
    raise ValueError("invalid PLAC-seq library: " + "; ".join(_ERRORS))
SPEC = SimpleNamespace(
    TITLE=DEFINITION.title, NOTES="01_plac_seq.html",
    SOURCE=('<a href="https://doi.org/10.1038/cr.2016.137">Fang et al. 2016</a>, Data S1. '
            '<a href="https://doi.org/10.1016/j.cell.2014.11.021">Rao et al. 2014</a>, '
            'Extended Experimental Procedures I.a.1 steps 37–70.'),
    SUMMARY=DEFINITION.summary, CAVEAT=DEFINITION.caveat,
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=TRUSEQ_PRIMERS,
    FINAL_CAPTION=DEFINITION.sequencing, SEQUENCING_INTRO=DEFINITION.sequencing,
    SEQUENCING_ENDING=DEFINITION.sequencing,
    SEQUENCING_UNAVAILABLE="The TruSeq Read 1, Index 1 and Read 2 contacts are inferred from the standard indexed adapter. The ENA spot descriptor gives nominal archived mate spans. Actual instrument cycles, clipping and index acquisition remain unassigned.",
    READ_LENGTHS=None, oligos=lambda: (),
)


def digested_ends_scene():
    """Two MboI-cut ends before the recessed 3′ strands are filled."""
    scene = Scene()
    left, right = CONTACT.segments[0], CONTACT.segments[-1]
    overhang = MBOI.overhang
    left_overhang = Segment("locus A 5′ overhang", revcomp(overhang))
    right_overhang = Segment("locus B 5′ overhang", overhang)
    scene.strand("locus A", [left], label="separate cut locus A end")
    scene.anneal("locus A bottom", [left_overhang, *complement_segments([left])],
                 to="locus A", pair=(left.name + "'", left.name), unpaired=(left_overhang.name,),
                 label="separate cut locus A end")
    scene.strand("locus B", [right_overhang, right], label="separate cut locus B end")
    scene.anneal("locus B bottom", complement_segments([right]), to="locus B",
                 pair=(right.name + "'", right.name), label="separate cut locus B end")
    scene.overhang("locus A bottom", left_overhang.name, polarity="5-prime", owner="substrate")
    scene.overhang("locus B", right_overhang.name, polarity="5-prime", owner="substrate")
    return scene


def filled_ends_scene():
    """Separate restriction-fragment ends before proximity ligation."""
    scene = Scene()
    left = CONTACT.segments[:4]
    right = CONTACT.segments[4:]
    for name, segments in (("locus A", left), ("locus B", right)):
        bottom = complement_segments(segments)
        scene.strand(name, segments, label=f"separate filled {name} end")
        scene.anneal(name + " bottom", bottom, to=name,
                     pair=(segments[0].name + "'", segments[0].name),
                     label=f"separate filled {name} end")
    scene.mark("locus A", "top biotin-dA", "new biotin-dA")
    scene.mark("locus B bottom", "opposite bottom biotin-dA'", "new biotin-dA")
    return scene


def contact_scene(*, repaired=False, adapted=False):
    if repaired:
        scene = blunt_duplex_scene(CONTACT, label=CONTACT.name,
                                   five_prime_phosphates=(True, True))
    elif adapted:
        universal, indexed = adapter_forks()
        insert = list(CONTACT)
        suffix = " (opposite strand)"
        scene = Scene()
        scene.strand("top", (*universal, *insert, INSERT_DA, *indexed),
                     label="INFERRED — adapter-ligated contact strand")
        scene.anneal("bottom", tuple(replace(part, name=part.name + suffix) for part in (
                         *universal, *complement_segments(insert), INSERT_DA, *indexed)),
                     to="top", pair=(insert[0].name + "'" + suffix, insert[0].name),
                     unpaired=tuple(name + suffix for name in FORK_ONLY),
                     label="INFERRED — opposite ligated strand; distal adapter arms stay unpaired")
        for strand, first, tail in (("top", insert[0].name, ""),
                                    ("bottom", insert[-1].name + "'" + suffix, suffix)):
            scene.junction(strand, "Adapter-derived dT" + tail, first, "Inferred dT seal")
            scene.junction(strand, INSERT_DA.name + tail, "indexed-arm stem" + tail, "Inferred dA seal")
        scene.junction("top", "left fill suffix", "right fill prefix", "proximity ligation")
        scene.mark("top", "top biotin-dA", "biotin-dA")
        scene.mark("bottom", "opposite bottom biotin-dA'" + suffix, "biotin-dA")
        return scene
    else:
        scene = Scene.duplex(list(CONTACT), label=CONTACT.name)
    scene.junction("top", "left fill suffix", "right fill prefix", "proximity ligation")
    scene.mark("top", "top biotin-dA", "biotin-dA")
    scene.mark("bottom", "opposite bottom biotin-dA'", "biotin-dA")
    return scene


def _local_graph(d, final, primers):
    source = f"{d.source_label}; doi:{d.doi}"
    data_s1 = f"{source}; Supplementary information Data S1 (Methods & Materials)"
    graph = ProtocolGraph(d.title, authority=data_s1)
    nuclei = graph.input("nuclei", "Formaldehyde-fixed, SDS-permeabilized nuclei",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("crosslinked nuclei", (role("chromatin contacts"),)), primary=True)
    restriction = graph.input("restriction_enzyme", "MboI, 100 U in NEBuffer 2 (37 °C, 2 h; inactivated 62 °C, 20 min)",
                              MaterialKind.CATALYST)
    digested = graph.product("digested", "restriction-digested chromatin contacts",
                             MaterialKind.MOLECULAR, state=digested_ends_scene())
    nucleus_prep = graph.input("nucleus_preparation",
                               "0.5–5 M cells fixed in 1% formaldehyde, lysed, SDS-permeabilized at 62 °C "
                               "and Triton-quenched", MaterialKind.CONDITION)
    graph.react("digest", "MboI-digest chromatin in nuclei, then heat-inactivate MboI", StepKind.DIGESTION,
                ((nuclei, InputRole.TEMPLATE), (restriction, InputRole.CATALYST),
                 (nucleus_prep, InputRole.CONDITION)), (digested,))
    fill_nucleotides = graph.input("biotin_nucleotides", "15 nmol each dCTP, dGTP, dTTP and biotin-14-dATP",
                                   MaterialKind.MOLECULAR)
    polymerase = graph.input("fill_polymerase", "Klenow fragment, 40 U (37 °C, 1.5 h)",
                             MaterialKind.CATALYST)
    filled = graph.product("filled", "biotin-filled restriction fragment ends",
                           MaterialKind.MOLECULAR,
                           state=filled_ends_scene())
    graph.react("fill", "Fill restriction ends with biotinylated nucleotides",
                StepKind.EXTENSION,
                ((digested, InputRole.TEMPLATE), (fill_nucleotides, InputRole.NUCLEOTIDES),
                 (polymerase, InputRole.CATALYST)), (filled,))
    ligase = graph.input("proximity_ligase", "T4 DNA ligase, 4000 U in 1.2 mL with 1% Triton X-100 and BSA (RT)", MaterialKind.CATALYST)
    contacts = graph.product("contacts", "biotinylated proximity-ligation products",
                             MaterialKind.MOLECULAR,
                             state=contact_scene())
    graph.react("proximity_ligation", "Proximity-ligate inside intact nuclei",
                StepKind.PROXIMITY_LIGATION,
                ((filled, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contacts,))
    recovery_condition = graph.input("post_ligation_spin", "Post-ligation nuclei centrifugation", MaterialKind.CONDITION)
    ligated_nuclei = graph.product("ligated_nuclei", "Pelleted nuclei with ligated chromatin",
                                  MaterialKind.MOLECULAR, state=contacts.state)
    ligation_supernatant = graph.product("ligation_supernatant", "Post-ligation supernatant",
                                        MaterialKind.WASTE)
    graph.react("recover_ligated_nuclei", "Recover the ligated nuclei before RIPA lysis", StepKind.CLEANUP,
                ((contacts, InputRole.TEMPLATE), (recovery_condition, InputRole.CONDITION)),
                (ligated_nuclei, ligation_supernatant), changes_molecule=False, source=data_s1)
    graph.discard(ligation_supernatant, "Data S1 discards the supernatant after pelleting the nuclei.")
    shear = graph.input("shear_condition", "RIPA lysis on ice, Covaris M220 sonication (75 W, 10% duty, 200 cycles/burst, 10 min, 7 °C)",
                        MaterialKind.CONDITION)
    sheared = graph.product("sheared", "soluble sheared contact chromatin", MaterialKind.MOLECULAR,
                            state=contacts.state)
    insoluble = graph.product("insoluble_chromatin", "pellet after 14,000 rpm clearing", MaterialKind.WASTE)
    graph.react("shear", "Lyse the recovered nuclei in RIPA, sonicate and clear the lysate", StepKind.FRAGMENTATION,
                ((ligated_nuclei, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (sheared, insoluble))
    graph.discard(insoluble, "is pelleted; the cleared supernatant is collected")
    preclear_beads = graph.input("preclear_beads", "Protein G Sepharose for lysate pre-clearing",
                                MaterialKind.SELECTION)
    precleared = graph.product("precleared", "Recovered pre-cleared lysate",
                               MaterialKind.MOLECULAR, state=sheared.state)
    preclear_waste = graph.product("preclear_waste", "Removed pre-clearing beads and associated material",
                                   MaterialKind.WASTE)
    graph.react("preclear", "Pre-clear the lysate on Protein G Sepharose and retain the supernatant",
                StepKind.CLEANUP, ((sheared, InputRole.TEMPLATE),(preclear_beads, InputRole.SELECTION)),
                (precleared, preclear_waste), changes_molecule=False)
    graph.discard(preclear_waste, "Removed while collecting the pre-cleared supernatant.")
    input_control = graph.product("input_control", "~5% pre-cleared lysate saved as input control",
                                  MaterialKind.MOLECULAR, state=precleared.state)
    chip_input = graph.product("chip_input", "Remaining pre-cleared lysate for immunoprecipitation",
                               MaterialKind.MOLECULAR, state=precleared.state)
    graph.react("allocate_chip_input", "Save the input control before antibody addition",
                StepKind.SPLIT, ((precleared, InputRole.TEMPLATE),),
                (input_control, chip_input), changes_molecule=False)
    graph.mark_terminal(Terminal(input_control.id, Disposition.STORED,
                                 "Data S1 saves it as an input control without describing its library processing."))
    antibody = graph.input("antibody", "Selected H3K27ac antibody (ab4729), overnight binding; alternative source targets H3K4me3 or Pol II",
                           MaterialKind.MOLECULAR)
    immune_complex = graph.product("immune_complex", "Antibody-bound chromatin in the lysate",
                                   MaterialKind.MOLECULAR, state=chip_input.state)
    graph.react("bind_chip_antibody", "Bind antibody to the remaining lysate",
                StepKind.BINDING, ((chip_input, InputRole.TEMPLATE), (antibody, InputRole.STRUCTURAL)),
                (immune_complex,))
    capture_beads = graph.input("chip_capture_beads", "BSA-blocked Protein G Sepharose for immunoprecipitation",
                                MaterialKind.SELECTION)
    chip = graph.product("chip", "Washed bead-bound protein-anchored contact chromatin",
                         MaterialKind.MOLECULAR, state=sheared.state)
    chip_waste = graph.product("chip_waste", "Unbound lysate and RIPA, LiCl and TE washes", MaterialKind.WASTE)
    graph.react("chip_capture", "Capture the antibody complexes on Protein G, then wash the beads",
                StepKind.AFFINITY_CAPTURE,
                ((immune_complex, InputRole.TEMPLATE), (capture_beads, InputRole.SELECTION)),
                (chip, chip_waste))
    graph.discard(chip_waste, "Removed during recovery and washing of the immunoprecipitated fraction.")
    rnase = graph.input("chip_rnase", "RNase A in extraction buffer for the washed ChIP fraction",
                        MaterialKind.CATALYST, source=data_s1)
    rna_digested = graph.product("rna_digested_chip", "Captured chromatin after RNA digestion",
                                MaterialKind.MOLECULAR, state=chip.state, source=data_s1)
    graph.react("digest_chip_rna", "Digest RNA in the washed ChIP fraction",
                StepKind.DIGESTION, ((chip, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (rna_digested,), changes_molecule=False, source=data_s1)
    reversal = graph.input("reverse_crosslinking", "Proteinase K with heat for crosslink reversal",
                           MaterialKind.CATALYST, source=data_s1)
    released = graph.product("released_chip_dna", "Contact DNA released from ChIP chromatin",
                            MaterialKind.MOLECULAR, state=sheared.state, source=data_s1)
    graph.react("reverse_crosslink", "Reverse crosslinks and release the contact DNA",
                StepKind.DEPROTEINIZATION,
                ((rna_digested, InputRole.TEMPLATE), (reversal, InputRole.CATALYST)),
                (released,), source=data_s1)
    solvent = graph.input("chip_extraction_solvent", "Phenol/chloroform/isoamyl alcohol for DNA extraction",
                         MaterialKind.CONDITION, source=data_s1)
    aqueous = graph.product("aqueous_chip_dna", "Aqueous fraction carrying contact DNA",
                            MaterialKind.MOLECULAR, state=released.state, source=data_s1)
    protein_waste = graph.product("protein_waste", "Excluded extraction fractions, including beads and organic phase",
                                 MaterialKind.WASTE, source=data_s1)
    graph.react("extract_chip_dna", "Transfer the aqueous fraction containing the released DNA",
                StepKind.EXTRACTION, ((released, InputRole.TEMPLATE), (solvent, InputRole.CONDITION)),
                (aqueous, protein_waste), changes_molecule=False, source=data_s1)
    graph.discard(protein_waste, "Excluded during the phase transfer.")
    ethanol = graph.input("chip_precipitation_supplies", "Ethanol precipitation for the extracted DNA",
                         MaterialKind.SELECTION, source=data_s1)
    purified = graph.product("purified_chip_dna", "purified ChIP contact DNA",
                             MaterialKind.MOLECULAR, state=aqueous.state, source=data_s1)
    precipitation_waste = graph.product("chip_precipitation_waste", "Excluded precipitation liquid",
                                        MaterialKind.WASTE, source=data_s1)
    graph.react("precipitate_chip_dna", "Recover the extracted DNA by ethanol precipitation",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (purified, precipitation_waste), changes_molecule=False, source=data_s1)
    graph.discard(precipitation_waste, "The precipitated DNA is retained for streptavidin capture.")
    graph.declare_reviewed_scope(
        (rnase.id, rna_digested.id, "digest_chip_rna", released.id, solvent.id, aqueous.id,
         "extract_chip_dna", ethanol.id, "precipitate_chip_dna"),
        data_s1,
    )
    streptavidin = graph.input("streptavidin", "Dynabeads MyOne Streptavidin T1, 20 µL per sample",
                               MaterialKind.SELECTION)
    captured = contact_scene()
    captured.strand("terminal-biotin carryover", [role("possible unligated DNA with terminal biotin")],
                    label="Another class that can bind streptavidin")
    enriched = graph.product("enriched", "Biotin-bearing fraction of the purified ChIP DNA",
                             MaterialKind.MOLECULAR, state=captured)
    unbound = graph.product("unbound_chip_dna", "ChIP DNA in the unbound fraction", MaterialKind.WASTE)
    graph.react("junction_capture", "Enrich biotinylated contact junctions on streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((purified, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (enriched, unbound))
    graph.discard(unbound, "The delegated bead capture removes the unbound solution.")
    # Fang Data S1 delegates this branch to Rao 2014, Extended Experimental
    # Procedures I.a.1 steps 43–60, with its own bead volume and PCR cycle rule.
    endprep_source = ("Fang et al. Data S1, Biotin pull-down and library construction; "
                      "Rao et al. Extended Experimental Procedures I.a.1 steps 39–53")
    def recover_beads(key, substrate, label, *, recovered_state=None):
        buffers = graph.input(key + "_buffers", label, MaterialKind.CONDITION, source=endprep_source)
        recovered = graph.product(key + "_retained", label + " — retained contact-bearing beads",
                                  MaterialKind.MOLECULAR, state=recovered_state or substrate.state)
        removed = graph.product(key + "_removed", "Separated bead-workup solutions", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((substrate, InputRole.TEMPLATE), (buffers, InputRole.CONDITION)),
                    (recovered, removed), changes_molecule=False, source=endprep_source)
        graph.discard(removed, "Separated from the retained bead-bound contact library.")
        graph.declare_reviewed_scope((buffers.id, key), endprep_source)
        return recovered

    enriched = recover_beads("capture_workup", enriched, "Wash captured DNA beads into end-repair buffer")
    end_repair = graph.input("end_repair_enzymes", "T4 PNK, T4 DNA polymerase and Klenow",
                             MaterialKind.CATALYST)
    retained_repaired = contact_scene(repaired=True)
    repair_mixture = contact_scene(repaired=True)
    repair_mixture.strand("repair carryover", [role("Possible products of terminal biotin removal")],
                          label="Repair products outside the retained contact class")
    repaired = graph.product("end_repaired", "Blunt 5′-phosphorylated contacts and end repair products",
                             MaterialKind.MOLECULAR, state=repair_mixture)
    graph.react("end_repair", "Repair sheared ends and remove biotin from unligated ends", StepKind.END_REPAIR,
                ((enriched, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)), (repaired,),
                source=endprep_source)
    repaired = recover_beads("end_repair_workup", repaired, "Recover the blunt DNA beads into dA-tailing buffer",
                            recovered_state=retained_repaired)
    tail_polymerase = graph.input("tail_polymerase", "Klenow exo-minus", MaterialKind.CATALYST)
    datp = graph.input("datp", "dATP", MaterialKind.OLIGO)
    tailed_scene = dA_tailed_scene(repair_and_dA_tail(CONTACT), label=CONTACT.name)
    tailed_scene.junction("top", "left fill suffix", "right fill prefix", "proximity ligation")
    tailed_scene.mark("top", "top biotin-dA", "biotin-dA")
    tailed_scene.mark("bottom", "opposite bottom biotin-dA'", "biotin-dA")
    tailed = graph.product("a_tailed", "contact DNA bearing opposed 3′ dA overhangs",
                           MaterialKind.MOLECULAR, state=tailed_scene)
    graph.react("a_tail", "Add 3′ dA to repaired contact DNA", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (datp, InputRole.STRUCTURAL),
                 (tail_polymerase, InputRole.CATALYST)), (tailed,))
    tailed = recover_beads("tailing_workup", tailed, "Recover the dA-tailed beads into Quick Ligation buffer")
    adapter_view = adapter_scene()
    adapter_geometry = AdapterLigationGeometry.known(
        "cohesive", tailed.state, adapter_view,
        statement="INFERRED — the delegated Rao protocol specifies dA-tailing before indexed "
                  "adapter ligation. The standard TruSeq Y adapter carries the compatible 3′ dT "
                  "and a 5′-phosphorylated indexed strand.")
    adapter = graph.input("indexed_adapter", "Illumina indexed adapter (inferred TruSeq single-index Y adapter)",
                          MaterialKind.ADAPTER, state=adapter_view, inferred=True,
                          source=ADAPTER_REFERENCE)
    quick_ligase = graph.input("quick_ligase", "NEB DNA Quick Ligase", MaterialKind.CATALYST)
    adapted = graph.product("adapter_ready", "bead-bound PLAC-seq contacts with inferred TruSeq adapter forks",
                            MaterialKind.MOLECULAR, state=contact_scene(adapted=True))
    graph.react("adapter_ligation", "INFERRED — ligate the TruSeq-type indexed adapter on beads", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (quick_ligase, InputRole.CATALYST)), (adapted,),
                geometry=adapter_geometry)
    wash_buffer = graph.input(
        "post_ligation_buffers", "TWB washes and final Tris resuspension",
        MaterialKind.CONDITION,
    )
    washed_contacts = graph.product(
        "washed_contacts", "Washed T1 beads bearing adapter-ligated contacts",
        MaterialKind.MOLECULAR, state=adapted.state,
    )
    post_ligation_liquid = graph.product(
        "post_ligation_liquid", "Separated ligation supernatant and bead washes",
        MaterialKind.WASTE,
    )
    graph.react("post_ligation_wash", "Recover T1 beads, wash and resuspend in Tris",
                StepKind.CLEANUP,
                ((adapted, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
                (washed_contacts, post_ligation_liquid),
                source="Fang Data S1, lines 57–61; Rao 2014 Extended Experimental "
                       "Procedures I.a.1 steps 55–60, standard direct-on-bead route.")
    graph.discard(post_ligation_liquid, "Rao steps 55–58 discard these liquids after magnetic separation.")
    reviewed = ["nuclei", "nucleus_preparation", "restriction_enzyme", "digest", "biotin_nucleotides",
                "fill_polymerase", "fill", "proximity_ligase", "proximity_ligation",
                "post_ligation_spin", "recover_ligated_nuclei", "shear_condition", "shear",
                "preclear_beads", "preclear", "allocate_chip_input",
                "antibody", "bind_chip_antibody", "chip_capture_beads", "chip_capture",
                "reverse_crosslinking", "reverse_crosslink", "streptavidin",
                "junction_capture", "end_repair_enzymes", "end_repair", "tail_polymerase",
                "datp", "a_tail", "indexed_adapter", "quick_ligase", "adapter_ligation",
                "post_ligation_buffers", "post_ligation_wash"]
    qpcr_source = "Fang Data S1, Biotin pull-down and library construction, lines 57–61"
    minimum = graph.input("minimum_enrichment_cycles", "Minimal amplification cycles determined by qPCR",
                          MaterialKind.CONDITION, source=qpcr_source)
    graph.declare_reviewed_scope((minimum.id,), qpcr_source)
    forward_primer, reverse_primer = pcr_primers()
    forward = graph.input("library_forward", "TruSeq-compatible P5 enrichment primer", MaterialKind.OLIGO,
                          state=Construct([Segment("P5 adapter end", P5_OUTER, "p5", inferred=True),
                                           Segment("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True)]),
                          inferred=True, source=ADAPTER_REFERENCE)
    reverse = graph.input("library_reverse", "TruSeq-compatible P7 enrichment primer", MaterialKind.OLIGO,
                          state=Construct([Segment("P7 primer", P7_PRIMER, "p7", inferred=True)]),
                          inferred=True, source=ADAPTER_REFERENCE)
    polymerase = graph.input("library_polymerase", "Phusion HF master mix (inferred from the cited PCR)",
                             MaterialKind.CATALYST, source=PCR_REFERENCE, inferred=True)
    ligated_strand = Construct(washed_contacts.state.strands["top"].segs, name="adapter-ligated contact strand")
    if ligated_strand.top().upper() != final.top().upper():
        raise ValueError("the amplified PLAC-seq library must copy the ligated strand base for base")
    copied_contact = Scene.duplex(
        list(final), on="left fill prefix",
        label="INFERRED — P5/P7 copies of the junction without the original biotin labels",
    )
    copied_contact.junction("top", "left fill suffix", "right fill prefix",
                            "Copied proximity-ligation junction")
    mixture = Drawing(tuple((*washed_contacts.state.rows(), *copied_contact.rows())))
    amplified = graph.product("library_amplified", "PCR mixture with amplified contacts and T1 beads",
                              MaterialKind.MOLECULAR, state=mixture)
    graph.react("library_pcr", "Amplify PLAC-seq contacts with a qPCR-chosen minimal cycle number", StepKind.PCR,
                ((washed_contacts, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (minimum, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.exact(
                    ligated_strand, forward_primer, reverse_primer, statement=PCR_STATEMENT))
    graph.annotate(SourceDiscrepancy(
        "library_pcr", "Delegated PCR primers serve a different adapter",
        (SourceClaim("Rao et al. 2014 Document S1, I.a.1 step 54 (delegated by Fang Data S1)",
                     "ligate “an Illumina indexed adapter” and record the sample-index combination"),
         SourceClaim("Rao et al. 2014 Document S1, I.a.1 step 60; Illumina 1003492 Rev. A, pp. 5 and 15",
                     "amplify with “Illumina primers and protocol (Illumina, 2007)”: PCR Primers 1.1 "
                     "and 2.1 for the non-indexed Genomic Adapter Oligo Mix")),
        "Draw TruSeq-compatible P5 and P7 enrichment primers that match the indexed adapter, "
        "marked inferred.",
        "Hodges et al. 2009 Table 1 prints Primer 2.1 as " + REFERENCE_PCR_ORDERS["Primer 2.1"]
        + ". Its 3′ CTCTTCCGATCT would sit opposite the index and Read 2 arm of a TruSeq "
        "indexed adapter and cannot extend there.",
        "Rao may cite the 2007 guide for its PCR procedure only. The primer stocks actually used "
        "with the indexed adapter remain unassigned."))
    cleanup_source = "Fang Data S1 lines 57–61; delegated Rao I.a.1 steps 61–70."
    dilute_condition = graph.input("post_pcr_dilution_condition", "Adjust total library volume to 250 µL",
                                   MaterialKind.CONDITION, source=cleanup_source)
    diluted = graph.product("diluted_pcr_library", "Diluted PCR mixture with T1 beads",
                            MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("dilute_pcr_library", "Adjust the PCR mixture volume before separating the T1 beads",
                StepKind.GENERIC, ((amplified, InputRole.TEMPLATE), (dilute_condition, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=cleanup_source)
    supernatant = graph.product("amplicon_solution", "Amplified contacts transferred from the T1 beads",
                                MaterialKind.MOLECULAR, state=copied_contact)
    spent_t1 = graph.product("spent_t1", "T1 beads separated after amplification", MaterialKind.WASTE)
    graph.react("remove_t1", "Separate T1 beads and collect the PCR solution", StepKind.CLEANUP,
                ((diluted, InputRole.TEMPLATE),), (supernatant, spent_t1),
                changes_molecule=False, source=cleanup_source)
    graph.discard(spent_t1, "The delegated procedure discards the T1 beads after transferring the solution.")
    spri = graph.input("library_spri_supplies", "AMPure XP beads for library PCR cleanup",
                       MaterialKind.SELECTION, source=cleanup_source)
    bound = graph.product("spri_retained_library", "Amplified contacts retained on AMPure XP beads",
                          MaterialKind.MOLECULAR, state=supernatant.state)
    removed = graph.product("library_spri_reject", "Separated AMPure-binding supernatant", MaterialKind.WASTE)
    graph.react("bind_library_spri", "Capture PCR products and remove the clear solution",
                StepKind.CLEANUP, ((supernatant,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),
                (bound,removed), changes_molecule=False, source=cleanup_source)
    graph.discard(removed, "Separated from the retained PCR products.")
    second_spri = graph.input("second_library_spri", "First ethanol wash, Tris resuspension and fresh AMPure XP",
                              MaterialKind.CONDITION, source=cleanup_source)
    rebound = graph.product("spri_rebound_library", "PCR library retained after the second AMPure treatment",
                            MaterialKind.MOLECULAR, state=bound.state)
    short_fraction = graph.product("second_spri_waste", "First wash and second removed supernatant",
                                   MaterialKind.WASTE)
    graph.react("rebind_library_spri", "Recover PCR products again with fresh AMPure to remove short products",
                StepKind.CLEANUP, ((bound,InputRole.TEMPLATE),(second_spri,InputRole.CONDITION)),
                (rebound,short_fraction), changes_molecule=False, source=cleanup_source)
    graph.discard(short_fraction, "The delegated second treatment removes traces of short products.")
    wash = graph.input("library_spri_workup", "Two final ethanol washes and Tris elution",
                       MaterialKind.CONDITION, source=cleanup_source)
    library = graph.product("library_library", "Eluted PLAC-seq contact sequencing library",
                            MaterialKind.LIBRARY, state=rebound.state)
    spent = graph.product("library_spri_waste", "Removed washes and spent AMPure beads", MaterialKind.WASTE)
    graph.react("purify_library", "Wash the AMPure-bound PCR library and transfer the Tris eluate",
                StepKind.CLEANUP, ((rebound, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (library, spent), source=cleanup_source, changes_molecule=False)
    graph.discard(spent, "Separated from the final library.")
    run_source = "Matched GEO sample GSM2295898 and ENA run SRR4081395 (SRX2059713)."
    hi_seq = graph.input("hi_seq", "Illumina HiSeq 4000", MaterialKind.CONDITION, source=run_source)
    loaded = graph.product("sequenced_library", "H3K27ac PLAC-seq library used for paired-end sequencing",
                           MaterialKind.LIBRARY, state=library.state, source=run_source)
    graph.react("sequence_library", "The eluted H3K27ac library goes to the HiSeq 4000",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (hi_seq, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
    loaded_interval = Construct(loaded.state.strands["top"].segs, name=final.name)
    graph.sequence(loaded, SequencingPlan(library=loaded_interval, primers=primers,
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
        read_uses={"Read 1": "include", "Read 2": "include"}, limitation=SPEC.SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(("hi_seq", "sequence_library", "sequenced_library"), run_source)
    reviewed.extend(("library_forward", "library_reverse", "library_polymerase", "library_pcr"))
    graph.declare_reviewed_scope((dilute_condition.id, "dilute_pcr_library", "remove_t1", "library_spri_supplies", "bind_library_spri", second_spri.id, "rebind_library_spri", wash.id, "purify_library", "library_library"), cleanup_source)
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION, SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)

SPEC.protocol_graph = protocol_graph
