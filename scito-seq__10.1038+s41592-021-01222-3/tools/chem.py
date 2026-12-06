from types import SimpleNamespace
from chemdraw import Scene, Construct, Segment, complement_segments, feature, revcomp
import illumina
from multimodal_protocols import Definition
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import chain, molecule, role
import seqprimers as sp

# PMC8643207 Methods: one 10-base secondary-oligo window encodes Ab+PBC.
# These are compound identifiers, not a separate antibody window plus a 10-base pool.
AB_POOL = Segment("compound antibody/staining-pool barcode", "N" * 10, "cbc", placeholder=True,
                  feature=feature("antibody_pool", "feature_barcode", "combinatorial",
                                  note="Joint antibody and staining-pool identity (Ab+PBC)."))
CELL = Segment("10x 3′ v3 droplet barcode", "N" * 16, "cbc", placeholder=True,
               feature=feature("cell_barcode", "cell_barcode", "unknown"))
UMI = Segment("10x 3′ v3 UMI", "N" * 12, "umi", placeholder=True,
              feature=feature("umi", "umi", "random"))
SAMPLE = Segment("i7 sample index", "N" * 8, "idx", placeholder=True,
                 feature=feature("sample_index", "sample_index", "unknown"))
READ_LENGTHS = {"Read 1": 28, "Index 1 (i7)": 8, "Read 2": 98}

DEFINITION = Definition("SCITO-seq — single-cell combinatorial indexed cytometry sequencing", "10.1038/s41592-021-01222-3",
        "Hwang et al., Nature Methods (2021)", "Hybridized splints add antibody and staining-pool barcodes before droplet feature capture adds a second cell barcode and UMI.",
        "Protein identity and staining-pool identity are read with the droplet barcode and UMI.", "01_scito_seq.html")


# CG000185 Rev D Appendix, step 1.5. Hwang et al. specify the
# complementary 22-nt capture region and the 34-nt TruSeq Read 2 handle.
BEAD_CAPTURE = Segment("bead Capture Sequence 1", "TTGCTAGGACCGGCCTTAAAGC", inferred=True)
SPLINT_CAPTURE = Segment("splint complement of Capture Sequence 1",
                         revcomp(BEAD_CAPTURE.top), inferred=True)
SPLINT_READ2 = Segment("splint TruSeq Read 2", illumina.TRUSEQ_READ2, "r2", inferred=True)
SPLINT_HANDLE = Segment("antibody handle complement", "X" * 20, placeholder=True)
SPLINT = (SPLINT_HANDLE, SPLINT_READ2, AB_POOL, SPLINT_CAPTURE)
BEAD_READ1 = Segment("bead Read 1N", "GTCAGATGTGTATAAGAGACAG", "r1", inferred=True)
BEAD_PRIMER = (BEAD_READ1, CELL, UMI, BEAD_CAPTURE)
COPIED_READ2 = Segment("copy of TruSeq Read 2 handle", revcomp(illumina.TRUSEQ_READ2),
                       "r2", inferred=True)


# CG000185 Rev D Appendix: feature amplification (Step 2.2), then sample
# indexing of the feature library (Step 4.1).
FEATURE_PREAMP_FWD = "GCAGC" + BEAD_READ1.top
FEATURE_PREAMP_REV = illumina.TRUSEQ_READ2[:19]
FEATURE_INDEX_FWD = illumina.P5 + "TCGTCG" + FEATURE_PREAMP_FWD
FEATURE_INDEX_REV = illumina.P7 + SAMPLE.top + illumina.TRUSEQ_READ2[:21]
FEATURE_BODY = (CELL, UMI, BEAD_CAPTURE, AB_POOL, COPIED_READ2)
COPIED_TEMPLATE = Construct([BEAD_READ1, *FEATURE_BODY],
                            name="Conserved SCITO feature strand, after bead-primer extension")
PREAMP_TEMPLATE = Construct([
    Segment("extended feature preamplification handle", FEATURE_PREAMP_FWD, "r1", inferred=True),
    *FEATURE_BODY,
], name="Feature preamplification product")
FEATURE_PREAMP = PCRGeometry.exact(
    COPIED_TEMPLATE, PCRPrimer("Feature preamplification forward", FEATURE_PREAMP_FWD,
                              len(BEAD_READ1.top)),
    PCRPrimer("Feature preamplification reverse", FEATURE_PREAMP_REV, len(FEATURE_PREAMP_REV)),
    statement="10x CG000185 Rev D, Step 2.2. The drawn template exposes the "
              "inward-facing conserved ends after the first copying cycle.")
FEATURE_INDEX = PCRGeometry.exact(
    PREAMP_TEMPLATE, PCRPrimer("Feature indexing forward", FEATURE_INDEX_FWD,
                               len(FEATURE_PREAMP_FWD)),
    PCRPrimer("Feature indexing reverse", FEATURE_INDEX_REV, 21),
    statement="10x CG000185 Rev D, Step 4.1. The i7 member is unspecified.")


def hybridized_tag():
    scene = Scene()
    scene.strand("splint", SPLINT, label="Antibody- and pool-identifying splint")
    handle = complement_segments([SPLINT_HANDLE])[0]
    scene.anneal("antibody_handle", [handle], to="splint", pair=(handle.name, SPLINT_HANDLE.name),
                 label="Antibody-conjugated handle", mod3="antibody-linked")
    scene.note("splint", "The shared kit-compatible sequence tracts are shown. "
                         "The antibody-handle sequence and selected barcode remain open.")
    return scene


def feature_capture(retained_splint=SPLINT):
    scene = Scene()
    scene.strand("splint", retained_splint, label="Original noncovalent SCITO splint")
    barcode_copy = complement_segments([AB_POOL], suffix=" (copy)")[0]
    extended = [*BEAD_PRIMER, barcode_copy, COPIED_READ2]
    scene.anneal("copied_tag", extended, to="splint",
                 pair=(BEAD_CAPTURE.name, SPLINT_CAPTURE.name),
                 unpaired=(BEAD_READ1.name, CELL.name, UMI.name),
                 label="Bead-primer extension, known interval")
    scene.note("copied_tag", "The bead primer contributes Read 1N, droplet barcode and UMI. "
                            "The original splint supplies the template, and the daughter extends from the bead primer. "
                            "The exact endpoint beyond the conserved Read 2 tract remains open.")
    return scene


def population_state(label, *populations):
    """Each supplied tuple is one molecule/population, not a shared covalent chain."""
    sc=Scene()
    for index,parts in enumerate(populations):
        sc.strand(f"population {index+1}",parts,label=f"{label}: population {index+1}")
    return sc


def _scito_graph(d, final):
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    cells = graph.input("cell_pools", "cells divided into staining pools",
                        MaterialKind.BIOLOGICAL,
                        state=molecule("cell pools", (role("surface proteins"),)), primary=True)
    # Methods "Primary antibody oligonucleotide conjugation": each clone is
    # ThunderLink-conjugated (1 antibody : 3 oligos) to its own 20-bp 3'-amine,
    # HPLC-purified handle oligo; handle bases are not printed.
    raw_antibodies = graph.input("antibodies", "unconjugated antibody clones",
                                 MaterialKind.MOLECULAR)
    handles = graph.input("handle_oligos", "antibody-specific 20-bp 3'-amine handle oligos",
                          MaterialKind.OLIGO)
    conjugation = graph.input("thunderlink", "ThunderLink antibody-oligo conjugation kit",
                              MaterialKind.CATALYST)
    antibodies = graph.product("handle_conjugates", "antibodies carrying one clone-specific 20-bp handle",
                               MaterialKind.MOLECULAR,
                               state=population_state('handle-conjugated antibody',(role("antibody"),),(role("20-nt antibody handle"),)))
    graph.react("conjugate_handles", "Conjugate each antibody clone to its 3'-amine handle oligo",
                StepKind.CHEMICAL_CONVERSION,
                ((raw_antibodies, InputRole.TEMPLATE), (handles, InputRole.STRUCTURAL),
                 (conjugation, InputRole.CATALYST)), (antibodies,))
    splints = graph.input("splints", "antibody- and pool-identifying splint oligos",
                          MaterialKind.OLIGO, state=Construct(SPLINT))
    tag_state = hybridized_tag()
    hybrids = graph.product("hybridized_tags", "hybridized antibody tags with excess free splints",
                            MaterialKind.MOLECULAR, state=tag_state)
    # Methods "Antibody-specific hybridization design": 1 ug of each antibody
    # pooled, 1 ul of 1 uM secondary oligo, room temperature 15 min, then an
    # Amicon 50K MWCO column removes excess free oligonucleotides.
    graph.react("hybridize_splints", "INFERRED conserved tracts — hybridize pool-specific splints to antibody handles",
                StepKind.HYBRIDIZATION,
                ((antibodies, InputRole.TEMPLATE), (splints, InputRole.STRUCTURAL)), (hybrids,))
    tags = graph.product("antibody_tags", "purified SCITO antibody tags carrying target and pool identity",
                         MaterialKind.SELECTION, state=tag_state)
    free_splints = graph.product("free_splints", "excess free splint oligos", MaterialKind.WASTE)
    amicon = graph.input("amicon_column", "Amicon 50K MWCO centrifugal filter",
                         MaterialKind.CONDITION)
    graph.react("purify_tags", "Remove excess free splints on an Amicon 50K MWCO column",
                StepKind.CLEANUP,
                ((hybrids, InputRole.TEMPLATE), (amicon, InputRole.CONDITION)),
                (tags, free_splints), changes_molecule=False)
    graph.discard(free_splints, "filtrate removed by the 50K MWCO column before staining")
    stained = graph.product("stained_cells", "SCITO-tagged cells", MaterialKind.MOLECULAR,
                            state=tag_state)
    unbound = graph.product("unbound_tags", "unbound antibody tags", MaterialKind.WASTE)
    graph.react("stain", "Stain cells with target- and pool-barcoded antibodies",
                StepKind.BINDING,
                ((cells, InputRole.TEMPLATE), (tags, InputRole.SELECTION)),
                (stained, unbound))
    graph.discard(unbound, "removed by the cell-washing steps before 10x loading")
    peers = graph.input("other_stained_pools", "Other independently stained and washed cell pools",
                        MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_stained_cells", "Combined cells carrying staining-pool tags",
                           MaterialKind.MOLECULAR, state=stained.state)
    graph.react("pool_stained_cells", "Combine independently stained cell pools", StepKind.POOL,
                ((stained, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    droplets = graph.input("droplets", "10x feature-barcoding droplet condition",
                           MaterialKind.CONDITION)
    occupied = graph.product("occupied_droplets", "overloaded droplets containing pool-resolved cells",
                             MaterialKind.MOLECULAR, state=stained.state)
    empty = graph.product("empty_droplets", "empty or unresolved droplets", MaterialKind.MOLECULAR)
    graph.react("partition", "Partition the combined cells into droplets",
                StepKind.PARTITION,
                ((pooled, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)),
                (occupied, empty), changes_molecule=False)
    graph.mark_terminal(Terminal(empty.id, Disposition.UNRESOLVED,
        "Empty or ambiguous droplets may yield sequence; absence of a resolvable combination "
        "is an analysis criterion, not evidence of physical removal."))
    bead_primer = graph.input("bead_primer", "10x cell-barcode/UMI feature-capture primer",
                              MaterialKind.OLIGO, state=Construct(BEAD_PRIMER))
    polymerase = graph.input("extension_polymerase", "feature-tag extension polymerase",
                             MaterialKind.CATALYST)
    captured = graph.product("captured_tags", "droplet-barcoded SCITO feature tags",
                             MaterialKind.MOLECULAR,
                             state=feature_capture(occupied.state.strands["splint"].segs), inferred=True)
    graph.react("capture_tags", "INFERRED conserved tracts — extend the droplet-barcoded bead primer on the antibody tag",
                StepKind.EXTENSION,
                ((occupied, InputRole.TEMPLATE), (bead_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (captured,))
    # The paper delegates the feature-library workflow to the 10x 3′ v3 kit.
    pre_forward = graph.input("feature_pre_forward", "Feature cDNA Primers 2, forward",
                              MaterialKind.OLIGO,
                              state=Construct([Segment("forward primer", FEATURE_PREAMP_FWD)]))
    pre_reverse = graph.input("feature_pre_reverse", "Feature cDNA Primers 2, reverse",
                              MaterialKind.OLIGO,
                              state=Construct([Segment("reverse primer", FEATURE_PREAMP_REV)]))
    pre_mix = graph.input("feature_pre_mix", "Vendor cDNA Amplification Mix", MaterialKind.CATALYST)
    amplified = graph.product("amplified_feature_tags", "Preamplified feature tags",
                              MaterialKind.MOLECULAR, state=PREAMP_TEMPLATE, inferred=True)
    graph.react("feature_preamp", "INFERRED conserved ends — amplify feature tags before indexing",
                StepKind.PCR, ((captured, InputRole.TEMPLATE), (pre_forward, InputRole.STRUCTURAL),
                               (pre_reverse, InputRole.STRUCTURAL), (pre_mix, InputRole.CATALYST)),
                (amplified,), geometry=StrandPCRGeometry(
                    captured.state,
                    (PCRStrandContact("copied_tag", pre_reverse.id, pre_reverse.state,
                                      len(FEATURE_PREAMP_REV)),),
                    "The conserved reverse primer contacts the bead-derived copy. The opposite "
                    "forward contact requires a daughter carrying the complementary Read 1 arm."),
                source=source + "; Feature Barcoding workflow, 10x CG000185 Rev D step 2.2")
    graph.annotate(DetailView("feature_preamp", "INFERRED — paired feature contacts after copying",
                              FEATURE_PREAMP.statement, state=FEATURE_PREAMP.rows()))
    forward = graph.input("feature_forward", "Feature SI Primers 2", MaterialKind.OLIGO,
                          state=Construct([Segment("feature indexing forward", FEATURE_INDEX_FWD)]))
    reverse = graph.input("feature_reverse", "Chromium i7 sample-index primer", MaterialKind.OLIGO,
                          state=Construct([Segment("P7", illumina.P7), SAMPLE,
                                           Segment("partial Read 2", illumina.TRUSEQ_READ2[:21])]))
    polymerase = graph.input("feature_polymerase", "kit index-PCR polymerase", MaterialKind.CATALYST)
    library = graph.product("feature_library", "SCITO feature-tag sequencing library",
                            MaterialKind.LIBRARY, state=final)
    graph.react("feature_pcr", "INFERRED conserved ends — index PCR for the 10x 3′ v3 feature library",
                StepKind.PCR,
                ((amplified, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (library,), geometry=FEATURE_INDEX)
    graph.sequence(library, SequencingPlan(read_lengths=READ_LENGTHS,
                   acquired_roles=tuple(READ_LENGTHS), limitation=d.endpoint))
    reviewed = ["cell_pools", "antibodies", "handle_oligos", "thunderlink",
                "conjugate_handles", "splints", "hybridize_splints", "amicon_column",
                "purify_tags", "stain", "other_stained_pools", "pool_stained_cells", "droplets", "partition", "bead_primer",
                "extension_polymerase", "capture_tags", "feature_forward",
                "feature_reverse", "feature_polymerase", "feature_pcr", "feature_library",
                "feature_pre_forward", "feature_pre_reverse", "feature_pre_mix", "feature_preamp"]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    d = DEFINITION
    final = FINAL_LIBRARY
    primers = SEQ_PRIMERS
    key = 'scito-seq'
    return _scito_graph(d, final)

def _scito():
    return chain(population_state('universally oligo-conjugated antibody',(role("antibody"),),(role("20-nt antibody handle"),)), (
        ("Hybridize a pool-specific splint carrying antibody and pool identity",
         molecule("SCITO antibody tag", (role("antibody handle complement"),
                                          role("TruSeq Read 2 handle"), AB_POOL, role("10x feature-capture sequence"))),
         "One conjugation per clone is reused; the splint supplies both target and staining-pool identity. "
         "Excess free splints are removed on an Amicon 50K MWCO column before staining."),
        ("Stain split cell pools, combine them and overload droplets",
         population_state('tagged cell',(AB_POOL,),(role("surface-protein counts"),)),
         "Pool identity makes many otherwise colliding cells distinguishable."),
        ("Capture tags on gel beads and copy droplet barcode plus UMI",
         molecule("SCITO-seq library", (role("P5 end"), CELL, UMI,
                                         AB_POOL, role("Read 2 / P7 end"))),
         "Antibody-plus-pool barcode and droplet barcode form the combinatorial cell identity."),
    ))

d = DEFINITION
FINAL_LIBRARY = Construct([
    Segment("P5 and Read 1N", FEATURE_INDEX_FWD, "r1", inferred=True),
    *FEATURE_BODY, SAMPLE, Segment("P7 complement", revcomp(illumina.P7), "p7", inferred=True),
], name="SCITO-seq library with inferred conserved tracts")
SPEC = SimpleNamespace(
    TITLE=d.title,
    NOTES=d.notes,
    SOURCE=f'Defining source: <a href="https://doi.org/{d.doi}">{d.citation}</a>.',
    SUMMARY=d.summary,
    CAVEAT="INFERRED — shared Read 2 and Capture Sequence 1 tracts are shown from the matched 10x 3′ v3 guide. The defining paper fixes the splint architecture and lengths, "
                       "including a 20-nt antibody handle, TruSeq Read 2 region, 10-nt "
                       "compound antibody/pool barcode and 22-nt 10x feature-capture "
                       "region. Handle/barcode member bases remain unassigned in this model, and the "
                       "completed library follows the commercial 10x 3′ v3 Feature "
                       "Barcoding workflow.",
    FINAL_LIBRARY=FINAL_LIBRARY,
    SEQ_PRIMERS=(),
    FINAL_CAPTION=d.endpoint,
    SEQUENCING_INTRO=d.endpoint,
    READ_LENGTHS=READ_LENGTHS,
    READ_SPECS=(
        sp.read_spec("Read 1", 28, "droplet barcode and UMI from the 10x 3′ v3 gel bead",
                     "extract"),
        sp.read_spec("Index 1 (i7)", 8, "10x sample index", "demultiplex"),
        sp.read_spec("Read 2", 98, "antibody-plus-pool barcode after the TruSeq Read 2 site; "
                     "the paper notes this read can be shortened", "extract"),
    ),
    SEQUENCING_ENDING=(d.endpoint + " Methods (10x Genomics run for SCITO-seq): NovaSeq 6000, "
                       "Read 1 28, i7 index 8 and Read 2 98 cycles."),
    SEQUENCING_UNAVAILABLE=("The drawn conserved tracts follow 10x CG000185 Rev D. "
                            "Selected SCITO handle, compound barcode and sample-index values, "
                            "and any study-specific read-primer differences, remain open."),
    workflow=_scito,
    oligos=lambda: (),
)
SPEC.protocol_graph = protocol_graph
globals().update(vars(SPEC))
