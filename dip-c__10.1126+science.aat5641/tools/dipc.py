"""Tan et al. 2018 Dip-C chemistry."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from restriction import MBOI
from chemdraw import Construct, Scene, Segment
from single_cell_hic import ContactWorkflow, unresolved_illumina_library
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role
from pcr import PCRGeometry
WORKFLOW = ContactWorkflow("Dip-C", MBOI, "after ligation", "none", "META")
TITLE = "Dip-C — contact ligation followed by META amplification"
NOTES = "01_dip-c.html"
CITATION = 'Defining source: <a href="https://doi.org/10.1126/science.aat5641">Tan et al., <i>Science</i> (2018)</a>; detailed protocol: <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8225968/">Tan et al. (2021)</a>.'
SUMMARY = "Dip-C omits biotin capture and uses multiplex end-tagging amplification (META), a transposon-based single-cell WGA route."
STEPS = (("Digest and ligate", "Process fixed chromatin with a compatible restriction workflow (MboI is drawn) and proximity-ligate without biotin fill-in."),
         ("Isolate one nucleus", "Sort a single ligated nucleus, lyse it and reverse crosslinks."),
         ("META", "Tag many molecule ends by transposition and extend/amplify them as whole-genome material."),
         ("Sequencing library", "Sequence META-amplified contacts for haplotype imputation; exact preparation and run choices remain unassigned in this bounded pass."))
READOUT = "Reads spanning proximity-ligated contacts support diploid haplotype reconstruction; exact acquired run layout is deferred to detailed-source review."
JUNCTION_CAPTION = "Dip-C retains ligation products without a biotin-selected fill junction. ** marks ligation."
LIBRARY_CAPTION = "A representative contact molecule after META. Original Figure 1A explicitly permits linear and circular ligation products; this drawing illustrates one product. The 39-base META prefix is a read boundary. The physical lengths and sequences of the outer arms remain unresolved."
LIBRARY_CAVEAT = (
    "INFERRED — the defining article establishes META and omission of biotin pulldown. "
    "The 2021 detailed protocol identifies the 39-base META read prefix. Exact MboI and sorting "
    "implementation, native outer library strands and off-product fates remain open. "
    'The related <a href="https://patents.google.com/patent/WO2018217912A1/en">META disclosure</a> '
    "depicts two separate single-cycle primer-family additions before final amplification in Example X "
    "and Figure 8. Example XI identifies META-C applied to chromatin contacts. Correspondence with the "
    "exact Science preparation remains unresolved."
)
SEQUENCING_UNAVAILABLE = "Exact study primers, transposon strands and acquisition geometry remain unassembled pending original supplementary/detailed methods. No publication-wide absence is established by this main-article pass."
def contact_product(): return WORKFLOW.junction()
META_READ_PREFIX_NT = 39
META_PATENT = "WO2018217912A1, shared priority US 62/509,981, Examples X–XI and Figure 8"
def meta_tagged_contact(parts):
    return Construct([
        Segment("left META end", "[META END]", "me", placeholder=True, inferred=True),
        *parts,
        Segment("right META end", "[META END]", "me", placeholder=True, inferred=True),
    ], name="META-tagged contact")


def final_library():
    return unresolved_illumina_library(contact_product(), "Dip-C META-derived library", indexed=None)


def protocol_graph() -> ProtocolGraph:
    """Dip-C ligates before nucleus isolation, then uses META without biotin capture."""
    g = ProtocolGraph(TITLE, authority=CITATION)
    sample = g.input("sample", "fixed chromatin nuclei", MaterialKind.BIOLOGICAL,
                     state=molecule("fixed chromatin", (role("chromosomal DNA"),)),
                     primary=True)
    mboi = g.input("mboi", "MboI restriction enzyme", MaterialKind.CATALYST)
    cut = g.product("cut", "MboI-cut chromatin", MaterialKind.MOLECULAR,
                    state=sample.state, chemical_state=WORKFLOW.digest())
    g.react("digest", "Digest chromatin with MboI", StepKind.DIGESTION,
            ((sample, InputRole.TEMPLATE), (mboi, InputRole.CATALYST)), (cut,))
    ligase = g.input("contact_ligase", "contact-ligation DNA ligase",
                     MaterialKind.CATALYST)
    parts = list(contact_product())
    sealed = Scene.duplex(parts, label="Representative sealed contact for the depicted digest")
    sealed.junction("top", parts[0].name, parts[1].name, "Top-strand ligation")
    sealed.junction("bottom", parts[2].name + "'", parts[1].name + "'", "Opposite-strand ligation")
    contacts = g.product("contacts", "proximity-ligated contacts",
                         MaterialKind.MOLECULAR, state=sealed)
    g.react("contact_ligation", "Ligate compatible ends without biotin fill-in",
            StepKind.PROXIMITY_LIGATION,
            ((cut, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contacts,))
    isolation = g.input("isolation", "single-nucleus sorting", MaterialKind.CONDITION)
    nucleus = g.product("nucleus", "one ligated nucleus", MaterialKind.MOLECULAR,
                        state=contacts.state)
    excluded = g.product("excluded", "other ligated nuclei", MaterialKind.WASTE)
    g.react("isolate", "Isolate a nucleus after contact ligation", StepKind.SAMPLING,
            ((contacts, InputRole.TEMPLATE), (isolation, InputRole.CONDITION)),
            (nucleus, excluded), changes_molecule=False)
    g.discard(excluded, "outside the retained single-nucleus reaction")
    transposon = g.input("meta_transposon", "META transposon adapter",
                         MaterialKind.ADAPTER, inferred=True,
                         source=LIBRARY_CAVEAT)
    transposase = g.input("meta_transposase", "META transposase",
                          MaterialKind.CATALYST)
    retained_contact = nucleus.state.strands["top"].segs
    tagged_view = Scene.duplex(
        list(meta_tagged_contact(retained_contact)),
        label="INFERRED — retained contact duplex with unresolved META end geometry",
        unpaired=("left META end", "right META end", "left META end'", "right META end'"),
    )
    tagged_view.junction("top", retained_contact[0].name, retained_contact[1].name,
                         "Representative proximity ligation retained through META")
    tagged = g.product("tagged", "META-tagged contact molecules",
                       MaterialKind.MOLECULAR, state=tagged_view, inferred=True)
    offproducts = g.product("meta_offproducts", "candidate META off-products; identities and fate unassigned",
                            MaterialKind.MOLECULAR, inferred=True, source=LIBRARY_CAVEAT)
    g.react("meta_tag", "Tag contact DNA as part of META",
            StepKind.TAGMENTATION,
            ((nucleus, InputRole.TEMPLATE), (transposon, InputRole.STRUCTURAL),
             (transposase, InputRole.CATALYST)), (tagged, offproducts))
    g.mark_terminal(Terminal(offproducts.id, Disposition.UNRESOLVED, "This is a model candidate class, not a source-observed inventory. No physical removal, yield or complete carryover is assigned without the original detailed method."))
    precursor = tagged
    for stage in (1, 2, 3):
        prefix = f"meta_pcr_{stage}"
        forward = g.input(prefix + "_left", f"META round {stage} left-end primer class; order unassigned",
                          MaterialKind.OLIGO)
        reverse = g.input(prefix + "_right", f"META round {stage} right-end primer class; order unassigned",
                          MaterialKind.OLIGO)
        polymerase = g.input(prefix + "_mix", f"META round {stage} amplification mix; recipe unassigned",
                             MaterialKind.CATALYST)
        # Only the depicted retained contact interval is known here.
        copied_contact = precursor.state.strands["top"].segs[1:-1]
        if stage == 3:
            state = unresolved_illumina_library(
                Construct(copied_contact), "Dip-C META-derived library", indexed=None,
            )
        else:
            state = Scene.duplex(
                list(meta_tagged_contact(copied_contact)),
                label=f"INFERRED — round {stage} daughter with retained contact interval",
                unpaired=("left META end", "right META end", "left META end'", "right META end'"),
            )
            state.junction("top", copied_contact[0].name, copied_contact[1].name,
                           "Copied proximity-ligation boundary")
        product = g.product("library" if stage == 3 else prefix + "_product",
                            f"Representative META round {stage} product",
                            MaterialKind.LIBRARY if stage == 3 else MaterialKind.MOLECULAR,
                            state=state, inferred=True, source=LIBRARY_CAVEAT)
        label = "Copy the retained contact into the sequencing library" if stage == 3 else f"META PCR round {stage}"
        g.react(prefix, label, StepKind.PCR,
                ((precursor, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (product,),
                geometry=PCRGeometry.unavailable(
                    precursor.state, reason=(
                        "The first PCR consumes META-tagged genomic DNA. " if stage == 1 else
                        "This PCR consumes the preparation after the preceding primer-removal step. "
                    ) + "Round-specific primer orders and occupied contacts remain unresolved. "
                    + META_PATENT + " identifies a staged single-copy comparator. The precise 2018 "
                    "workflow depends on the linked NIHMS1005600-supplement-All.pdf, which remains open."))
        if stage == 3:
            library = product
            continue
        removal = g.input(prefix + "_removal", "Inter-round exonuclease treatment; exact original mix unresolved",
                          MaterialKind.CATALYST)
        removed = g.product(prefix + "_primer_products", "Primer-derived digestion products in the same tube",
                            MaterialKind.MOLECULAR)
        cleaned = g.product(prefix + "_retained", "META DNA after primer removal",
                            MaterialKind.MOLECULAR, state=product.state)
        g.react(prefix + "_remove_primers", "Remove primers before the next META PCR",
                StepKind.DIGESTION, ((product, InputRole.TEMPLATE),
                                     (removal, InputRole.CATALYST)), (cleaned, removed))
        g.mark_terminal(Terminal(removed.id, Disposition.UNRESOLVED,
                                 "Primer digestion does not specify a physical separation or recovery."))
        precursor = cleaned
    g.sequence(library, SequencingPlan(
        acquired_roles=("Read 1","Read 2"),
        limitation=SEQUENCING_UNAVAILABLE + f" The later Dip-C protocol assigns the first "
                   f"{META_READ_PREFIX_NT} bases of each mate to META transposon DNA. NCBI RunInfo for the 61 SRP149125 runs records "
                   "paired Illumina HiSeq 2500 acquisition with a mean 500 bases per spot. "
                   "Individual mate cycle counts and index acquisition remain open."))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), CITATION)
    return g.require_publishable()
