"""Construct model for the individual dscATAC-seq and dsciATAC-seq pages."""
from __future__ import annotations
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

C1="TATGCATGAC"; C2="AGTCACTGAG"; BC_NT=7
REP_TN5_BC="AAAGAA"
BEAD_PHASE = "CG"  # One phase listed in Supplementary Table 6 and both GEO BarcodeLogic workbooks.
RUN_ARCHIVE = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=sra&id=6938207,6938135&retmode=xml"
)
# Label from each original FASTQ inventory, matched to the i7 field in Table 6.
SAMPLE_INDEXES = {
    "dscATAC-seq": ("GSM3507342", "N721", "GCAGCGTA"),
    "dsciATAC-seq": ("GSM3507392", "N701", "TCGCCTTA"),
}
BEAD_V21_HANDLE = "GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC"
BEAD_V21_SOURCE = (
    "Original BAP biorad-paper1 tag, 20171216 ATAC Bead Structure, v2 Beads, "
    "ATAC-v2.1. The published s5 contact agrees with the worksheet's per-block row."
)
READ1_COMPARATOR = (
    "Bio-Rad, Second strand direct, WO2018027048A1, paragraph [0022], SEQ ID NO: 9. "
    "This cDNA comparator gives a first sequencing primer that matches the study workbook handle."
)
CANDIDATE_READ1 = sp.custom(
    "Read 1", "Candidate 37-base Read 1 contact", BEAD_V21_HANDLE,
    BEAD_V21_SOURCE + " " + READ1_COMPARATOR,
    "The 3′ end abuts the first called barcode base. The ordered Bio-Rad 16005986 stock remains open.",
)

def _s(n,t,g=None,**kw): return Segment(n,t,g,**kw)

def bead_published_segments():
    return [_s("BC1","N"*BC_NT,"cbc",placeholder=True,feature=feature("cell_bc1","cell_barcode","whitelist",whitelist="published bead barcode set",group="cell_id",part="BC1")),
            _s("representative phase block",BEAD_PHASE),_s("constant 1",C1),
            _s("BC2","N"*BC_NT,"cbc",placeholder=True,feature=feature("cell_bc2","cell_barcode","whitelist",whitelist="published bead barcode set",group="cell_id",part="BC2")),_s("constant 2",C2),
            _s("BC3","N"*BC_NT,"cbc",placeholder=True,feature=feature("cell_bc3","cell_barcode","whitelist",whitelist="published bead barcode set",group="cell_id",part="BC3")),_s("s5 primer",nx.S5,"s5")]

def bead_outer_regions():
    return [
        _s("Candidate bead P5", il.P5, "p5", inferred=True),
        _s("Candidate pre-BC1 handle", BEAD_V21_HANDLE, "r1", inferred=True),
    ]

def released_bead_parts():
    return [
        role("Released 5′ boundary upstream of P5", inferred=True),
        *bead_outer_regions(), *bead_published_segments(),
    ]

def bead_tether_view(*, tagged=None):
    view = Scene()
    view.strand("bead-linked oligo", [
        role("Bead-side linkage chemistry open"),
        _s("Candidate uracil-bearing tether", "TTTTTTTUUUTTTTT", inferred=True),
        *bead_outer_regions(),
        *bead_published_segments(),
    ], label="Barcode oligo and candidate ATAC-v2.1 bead-side sequence")
    if tagged is not None:
        view.strand("co-present DNA", tagged.segments,
                    label="Representative transferred end in the same droplet")
    return view


def tn5_r1(protocol):
    if protocol=="dscATAC-seq": return [_s("s5",nx.S5,"s5"),_s("ME",nx.ME,"me")]
    if protocol=="dsciATAC-seq": return [_s("s5",nx.S5,"s5"),
        _s("Tn5 barcode",REP_TN5_BC,"cbc",feature=feature("cell_tn5","cell_barcode","whitelist",whitelist="published Tn5 barcode set",group="cell_id",part="Tn5")),_s("ME",nx.ME,"me")]
    raise ValueError(protocol)

def bead_priming_scene():
    template=[_s("s5'",nx.S5_RC,"s5"),_s("ME'",nx.ME_RC,"me"),
              _s("insert","XXXXXXXX...",placeholder=True)]
    bead = released_bead_parts()
    sc=Scene(); sc.strand("tagmented strand",template,label="fragment")
    sc.anneal("released bead oligo",bead,to="tagmented strand",
              pair=("s5 primer","s5'"),label="bead primer",
              unpaired=tuple(part.name for part in bead[:-1]))
    sc.arrow("released bead oligo","polymerase")
    return sc

def filled_fragment(protocol):
    return Construct([*tn5_r1(protocol),_s("genomic insert","XXXXXXXX...XXXXXXXX",placeholder=True),
                      _s("ME'",nx.ME_RC,"me"),_s("s7'",nx.S7_RC,"s7")],
                     name=f"{protocol} gap-filled fragment")


def transferred_end(transfer_arm):
    return Construct([*transfer_arm, role("Adjacent genomic DNA")],
                     name="Representative strand carrying the transferred Tn5 end before gap fill")

def bead_extension_for(protocol):
    """Conditional first copy of the selected s5/s7 end class."""
    reference = Construct(complement_segments(list(filled_fragment(protocol))),
                          name=f"INFERRED {protocol} gap-filled strand carrying terminal s5 complement")
    primer = Construct(released_bead_parts(), name=f"released {protocol} bead oligo")
    return PrimerExtension(reference,primer,len(nx.S5),
        "Table 6 prints the bead s5 end. The selected gapped Nextera class must first "
        "copy through the s5 arm to expose its complement. The original workbook "
        "supplies the candidate P5 and pre-BC1 intervals.")


def final_library(protocol):
    inner=[*bead_published_segments()]
    if protocol=="dsciATAC-seq": inner.append(tn5_r1(protocol)[1])
    elif protocol!="dscATAC-seq": raise ValueError(protocol)
    _, index_name, index_seq = SAMPLE_INDEXES[protocol]
    inner += [_s("ME",nx.ME,"me"),_s("genomic insert","XXXXXXXX...XXXXXXXX",placeholder=True),
              _s("ME'",nx.ME_RC,"me"),_s("s7'",nx.S7_RC,"s7"),
              _s("i7'", revcomp(index_seq), "cbc", inferred=True,
                 feature=feature("sample_i7", "sample_index", "fixed", note=f"Candidate {index_name}")),
              _s("P7'",il.P7_RC,"p7")]
    return Construct([*bead_outer_regions(), *inner], name=f"{protocol} final library")


def indexed_droplet_interval(index_copy):
    """Keep the conditional Table 6 N7 architecture on the tracked route."""
    parts = complement_segments(list(index_copy))
    return Scene.duplex(
        parts, on="s7'", label="INFERRED — indexed s5/s7 class with the Table 6 N7 architecture",
        unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()),
    )

def second_pcr_interval(index_copy):
    """Library after the second PCR, with the candidate standard P5 terminus.

    The ATAC Primer Mix 16005990 order is not disclosed. The outer 5' end is drawn
    inferred at the first base of the candidate P5, the terminus of a standard
    P5-containing library; the released bead oligo's native 5' boundary upstream
    of P5 is not carried into the re-amplified product.
    """
    parts = [part for part in complement_segments(list(index_copy)) if not part.is_role_token()]
    return Scene.duplex(
        parts, on="s7'",
        label="INFERRED — second-PCR library with candidate P5 and N7 termini")


def _validate():
    if "".join(s.top for s in tn5_r1("dsciATAC-seq")) != nx.S5+REP_TN5_BC+nx.ME:
        raise ValueError("barcoded Tn5 adaptor no longer matches Supplementary Table 6")
    bead_priming_scene().rows()
_validate()

SOURCE = "Defining source: https://doi.org/10.1038/s41587-019-0147-6"
METHODS = SOURCE + " (author manuscript PMC10299900, Methods 'Droplet library preparation and sequencing')"
SUPP_NOTE = SOURCE + " (Supplementary Note, MOESM1: bead oligos are cleaved from the bead and prime by PCR)"
TABLE6 = SOURCE + " (Supplementary Table 6, MOESM8)"
PCR_PRIMER_EXCEPTIONS = {
    "second_pcr": (
        "The defining Droplet library preparation Methods describe a second PCR. "
        "Bio-Rad guide 10000106678 Ver A Table 18 names ATAC Primer Mix "
        "16005990 for this PCR on AMPure-recovered droplet amplicons. "
        "Bio-Rad prints the stock identity but not its oligo sequences."
    ),
}

# Graph targets shared by the dscATAC and dsciATAC assemblies (from partition on).
DROPLET_SCOPE = (
    "beads", "droplet_loading", "partition", "bead_release_condition", "bead_release",
    "pcr_polymerase", "gap_fill", "bead_oligo", "index_primer", "droplet_bead_first_copy", "droplet_pcr",
    "cleanup_beads", "second_pcr_forward",
    "second_pcr_reverse", "second_pcr", "ampure_2", "allocate_library_qc", "library")


def protocol_graph(protocol):
    """The defining dscATAC-seq graph; dsciATAC owns its assembly locally."""
    if protocol != "dscATAC-seq":
        raise ValueError("dsciATAC-seq assembles its graph in its own directory")
    graph = ProtocolGraph(protocol, authority=SOURCE)
    nuclei = graph.input("nuclei", "intact cells or nuclei", MaterialKind.BIOLOGICAL,
                         primary=True)
    tagged = tagment_cells(graph, nuclei, protocol=protocol)
    droplet_library(graph, tagged, protocol=protocol)
    graph.declare_reviewed_scope(("nuclei", "transposome", "transposome_roles", "tagment",
                                  *DROPLET_SCOPE), SOURCE)
    return graph.require_publishable()


def tagment_cells(graph: ProtocolGraph, nuclei, *, protocol: str):
    """Bulk tagmentation with the kit Tn5 (37 C 30 min, ThermoMixer); cells stay intact."""
    transposome = graph.input("transposome", "Tn5 transposome (kit ATAC Tagmentation Enzyme)",
                              MaterialKind.ADAPTER, state=tuple(tn5_r1(protocol)), inferred=True,
                              source=METHODS + "; kit enzyme adaptor bases are not printed, the Nextera s5-ME "
                                     "arm is inferred from the Table 6 bead 3' s5 primer")
    adapter = graph.product("transposome_adapter", "Inferred adapter arm of the kit transposome",
                            MaterialKind.ADAPTER, state=transposome.state, inferred=True)
    enzyme = graph.product("transposome_enzyme", "Tn5 activity of the same kit transposome",
                           MaterialKind.CATALYST)
    graph.react("transposome_roles", "Identify the adapter and catalyst roles of the kit transposome",
                StepKind.GENERIC, ((transposome, InputRole.TEMPLATE),), (adapter, enzyme),
                changes_molecule=False, source=METHODS)
    tagged = graph.product("tagmented_cells", "intact cells containing tagmented chromatin",
                           MaterialKind.MOLECULAR, state=transferred_end(adapter.state),
                           inferred=True, source=transposome.source)
    tag_program = graph.input("tagmentation_program", "37 °C for 30 min (ThermoMixer)", MaterialKind.CONDITION,
                              source=METHODS)
    graph.declare_reviewed_scope((tag_program.id,), METHODS)
    graph.react("tagment", "Tagment accessible chromatin in bulk while retaining intact cells",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST), (tag_program, InputRole.CONDITION)),
                (tagged,), source=METHODS)
    return tagged


def droplet_library(graph: ProtocolGraph, tagged, *, protocol: str):
    """Partition, in-droplet programme, emulsion break, cleanups and second PCR.

    Order follows the Methods PCR programme: 37 C 30 min, 85 C 10 min, 72 C 5 min,
    98 C 30 s, 8 cycles, 72 C 5 min; then emulsion break, AMPure XP, 7-9 cycle second
    PCR, AMPure XP.  Bead-release chemistry, the 85 C purpose and the 72 C purpose are
    not stated in the article. The supplement directly identifies bead-oligo cleavage,
    while the 72 C gap fill is inferred.
    """
    sci = protocol == "dsciATAC-seq"
    beads = graph.input("beads", "super-loaded barcode beads with an ATAC-v2.1 candidate 5′ arm",
                        MaterialKind.OLIGO, state=bead_tether_view(), inferred=True,
                        source=TABLE6 + "; " + BEAD_V21_SOURCE)
    loading = graph.input("droplet_loading",
                          "ddSEQ Single-Cell Isolator co-encapsulation with PCR mix; beads super-loaded",
                          MaterialKind.CONDITION, source=METHODS)
    cell_label = ("droplets with several Tn5-barcoded cells and one or more beads" if sci else
                  "droplets with a tagmented cell and one or more beads")
    droplets = graph.product("cell_droplets", cell_label, MaterialKind.MOLECULAR,
                             state=bead_tether_view(tagged=tagged.state))
    cell_free = graph.product("cell_free_droplets", "droplets without a cell (beads and PCR mix only)",
                              MaterialKind.MOLECULAR)
    graph.react("partition",
                ("Co-encapsulate pooled Tn5-barcoded cells above Poisson loading with super-loaded beads"
                 if sci else "Co-encapsulate tagmented cells with super-loaded barcode beads"),
                StepKind.PARTITION,
                ((tagged, InputRole.TEMPLATE), (beads, InputRole.STRUCTURAL),
                 (loading, InputRole.CONDITION)), (droplets, cell_free), source=METHODS)
    release_condition = graph.input("bead_release_condition", "37 C 30 min then 85 C 10 min in droplets",
                                    MaterialKind.CONDITION, source=METHODS)
    bead_extension = bead_extension_for(protocol)
    bead = graph.product("bead_oligo", "Released barcode oligos in the same droplets",
                         MaterialKind.OLIGO, state=bead_extension.primer, inferred=True,
                         source=SUPP_NOTE + "; " + BEAD_V21_SOURCE)
    remnants = Scene()
    remnants.strand("co-present DNA", tagged.state.segments,
                    label="Retained transferred end after bead-oligo release")
    remnants.strand("bead material", [role("Beads and unresolved products of the attachment cleavage")])
    released = graph.product("released_droplets", "Co-present tagmented fragments and bead material",
                             MaterialKind.MOLECULAR, state=remnants, source=SUPP_NOTE)
    graph.react("bead_release", "Cleave bead-linked barcode oligos in the droplets",
                StepKind.CHEMICAL_CONVERSION,
                ((droplets, InputRole.TEMPLATE), (release_condition, InputRole.CONDITION)),
                (released, bead), source=SUPP_NOTE,
                reason="The Supplementary Note specifies bead-oligo cleavage and later priming. "
                       "The two outputs are co-present in the same droplets. The cleavage "
                       "chemistry and precise thermal stage of release remain unresolved.")
    polymerase = graph.input("pcr_polymerase", "kit droplet PCR polymerase (not named in the article)",
                             MaterialKind.CATALYST)
    selected_reference = bead_extension.template
    selected_strand = Scene()
    selected_strand.strand("selected template", list(selected_reference),
                           label=selected_reference.name)
    filled = graph.product("gap_filled_droplets", "droplets with gap-filled tagmented fragments",
                           MaterialKind.MOLECULAR, state=selected_strand, inferred=True,
                           chemical_state=selected_reference,
                           source=METHODS + "; 72 C 5 min before denaturation modelled as Tn5 gap fill (purpose not stated)")
    sample, index_name, index_seq = SAMPLE_INDEXES[protocol]
    index = graph.input("index_primer", f"Candidate {index_name} sample-index primer (P7-i7-s7)",
                        MaterialKind.OLIGO,
                        state=Construct((_s("P7",il.P7,"p7"),
                               _s("i7", index_seq, "cbc", inferred=True,
                                  feature=feature("sample_i7", "sample_index", "fixed", note=f"Candidate {index_name}")),
                               _s("s7",nx.S7,"s7")), name=f"Supplementary Table 6 {index_name} reference"),
                        inferred=True,
                        source=f"{TABLE6}, N70X sheet. Original SRA filenames for {sample} "
                               f"consistently carry {index_name}. {RUN_ARCHIVE}")
    fill_program = graph.input("gap_fill_program", "72 °C for 5 min before the first denaturation",
                               MaterialKind.CONDITION, source=METHODS)
    graph.declare_reviewed_scope((fill_program.id,), METHODS)
    graph.react("gap_fill", "INFERRED: fill the Tn5 9-nt gaps", StepKind.EXTENSION,
                ((released, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (index, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (fill_program, InputRole.CONDITION)), (filled,),
                source=METHODS)
    final = final_library(protocol)
    copy = bead_extension.product("INFERRED first bead-primer copy")
    n7_candidate = PrimerExtension(
        copy, index.state,
        len(nx.S7),
        "The first bead daughter carries a copied s7 complement opposite its bead barcode. "
        f"The Table 6 {index_name} architecture fits that site. The archive label does not "
        "establish the complete shipped kit order.")
    recovered_interval = indexed_droplet_interval(n7_candidate.product())
    final_interval = second_pcr_interval(n7_candidate.product())
    amplicons = graph.product("droplet_amplicons", "bead-barcoded s5/s7 amplicons in droplets",
                              MaterialKind.MOLECULAR, state=recovered_interval, inferred=True,
                              source=SUPP_NOTE + "; " + BEAD_V21_SOURCE)
    same_end = graph.product("same_end_amplicons",
                             "s5/s5 (bead primer only) and s7/s7 (index primer only) products",
                             MaterialKind.MOLECULAR, inferred=True,
                             source="Derived from Tn5 end combinations; not reported in the article")
    duplex = Scene.duplex(list(selected_reference), label="INFERRED — selected filled duplex",
                          unpaired=("genomic insert''",))
    duplex.mark("top", "s5'", "newly copied bead-primer contact")
    graph.annotate(DetailView("gap_fill", "INFERRED — copied bead-primer site",
                              "The selected fill-in makes the complement of the transferred "
                              "s5 sequence. Primer occupancy remains conditional.", state=duplex))
    precursor = Scene()
    parent_parts = filled.state.strands["selected template"].segs
    precursor.strand("co-retained input", parent_parts,
                     label="Selected gap-filled parent retained after primer extension")
    precursor.anneal("first bead copy", list(copy), to="co-retained input",
                     pair=("s5 primer", parent_parts[-1].name), label=copy.name)
    cycle_template = graph.product("first_bead_copy",copy.name,MaterialKind.MOLECULAR,
                                   state=precursor,chemical_state=copy,inferred=True)
    graph.react("droplet_bead_first_copy","INFERRED — extend the bead primer within droplet PCR",
                StepKind.EXTENSION,((filled,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                                    (polymerase,InputRole.CATALYST)),(cycle_template,),
                geometry=bead_extension)
    graph.annotate(DetailView(cycle_template.id, "INFERRED — opposing N7xx site on the first bead copy",
                              n7_candidate.statement, state=n7_candidate.rows()))
    cycle_geometry = StrandPCRGeometry(
        precursor,
        (PCRStrandContact("co-retained input", bead.id, bead.state, len(nx.S5)),
         PCRStrandContact("first bead copy", index.id, n7_candidate.primer, len(nx.S7))),
        "Supplementary Table 6 gives the released bead primer's 3′ s5 footprint. "
        "It pairs to the selected gap-filled parent retained with its first copy. "
        "The Table 6 N7 candidate pairs to the first copy. The model carries the candidate "
        "P5 and pre-BC1 handle through copying. Bio-Rad does not print the released bead-oligo "
        "end or the shipped index primer; the Table 6 N7 oligo is the candidate.",
    )
    graph.react("droplet_pcr", "Bead barcoding and sample indexing PCR in droplets (8 cycles)" if sci else
                "Bead barcoding and sample indexing within the eight-cycle droplet PCR",
                StepKind.PCR,
                ((cycle_template, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (index, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplicons, same_end), source=METHODS, geometry=cycle_geometry)
    reamp_view = amplicons.state
    released_view = deepcopy(reamp_view)
    released_view.strand("co-released classes", [
        role("Same-end candidate amplicons and cell-free droplet contents"),
    ])
    emulsion_guide = "Bio-Rad SureCell ATAC-Seq User Guide 10000106678 Ver A, §7.1 and Figs. 13–15"
    disruptor = graph.input("droplet_disruptor", "Bio-Rad Droplet Disruptor 12008761",
                            MaterialKind.CONDITION, source=emulsion_guide)
    emulsion_water = graph.input("emulsion_water", "Water added after Droplet Disruptor",
                                 MaterialKind.CONDITION, source=emulsion_guide)
    broken = graph.product("broken_emulsion", "DNA-containing upper aqueous layer over the lower oil phase",
                           MaterialKind.MOLECULAR, state=released_view)
    graph.react("break_emulsion", "Release the amplified DNA into the aqueous layer",
                StepKind.GENERIC,
                ((amplicons, InputRole.TEMPLATE), (same_end, InputRole.TEMPLATE),
                 (cell_free, InputRole.TEMPLATE), (disruptor, InputRole.CONDITION),
                 (emulsion_water, InputRole.CONDITION)), (broken,),
                source=emulsion_guide, changes_molecule=False)
    ampure = graph.input("cleanup_beads", "AMPure XP beads", MaterialKind.SELECTION, source=METHODS)
    captured_amplicons = graph.product("bead_captured_amplicons", "Barcoded amplicons retained on AMPure XP",
                                       MaterialKind.MOLECULAR, state=reamp_view)
    clean1 = graph.product("cleaned_amplicons", "AMPure-purified barcoded amplicons",
                           MaterialKind.MOLECULAR, state=reamp_view)
    waste1 = graph.product("ampure_1_waste", "Discarded oil, unbound aqueous phase and bead washes",
                           MaterialKind.WASTE)
    graph.react("ampure_1", "Capture DNA from the upper aqueous layer on AMPure XP", StepKind.CLEANUP,
                ((broken, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (captured_amplicons, waste1),
                source=emulsion_guide)
    graph.discard(waste1, "Both liquid layers are discarded after bead capture. Wash liquids are also removed.")
    elution_source = "Bio-Rad SureCell ATAC-Seq User Guide 10000106678 Ver A, §7.1.18–7.1.24"
    resuspension = graph.input("ampure_1_resuspension", "Resuspension Buffer for eluting the washed beads",
                              MaterialKind.CONDITION, source=elution_source)
    spent_beads = graph.product("ampure_1_spent_beads", "Magnet-retained AMPure beads",
                               MaterialKind.WASTE, source=elution_source)
    graph.react("recover_ampure_1_eluate", "Elute the barcoded DNA and transfer the cleared liquid",
                StepKind.CLEANUP,
                ((captured_amplicons, InputRole.TEMPLATE), (resuspension, InputRole.CONDITION)),
                (clean1, spent_beads), changes_molecule=False, source=elution_source)
    graph.discard(spent_beads, "The guide keeps the beads on the magnet during eluate transfer.")
    graph.declare_reviewed_scope((disruptor.id, emulsion_water.id, "break_emulsion", "ampure_1"),
                                 emulsion_guide)
    graph.declare_reviewed_scope((resuspension.id, captured_amplicons.id, spent_beads.id,
                                  "recover_ampure_1_eluate"), elution_source)
    guide = "Bio-Rad SureCell ATAC-Seq User Guide 10000106678 Ver A, Tables 18–19"
    second_mix = graph.input("second_pcr_primer_stock", "ATAC Primer Mix PN-16005990",
                             MaterialKind.MOLECULAR, source=guide)
    fwd = graph.product("second_pcr_forward", "Forward priming role in ATAC Primer Mix",
                        MaterialKind.OLIGO, inferred=True)
    rev = graph.product("second_pcr_reverse", "Reverse priming role in the same stock",
                        MaterialKind.OLIGO, inferred=True)
    graph.react("second_pcr_components", "Identify the co-present ATAC Primer Mix contributions",
                StepKind.GENERIC, ((second_mix, InputRole.TEMPLATE),), (fwd, rev),
                changes_molecule=False, source=guide)
    graph.declare_reviewed_scope((second_mix.id, "second_pcr_components"), guide)
    second_pol = graph.input("second_pcr_polymerase", "ATAC PCR Supermix PN-12008782",
                             MaterialKind.CATALYST, source=guide)
    graph.declare_reviewed_scope((second_pol.id,), guide)
    amplified = graph.product("amplified_library", "re-amplified library", MaterialKind.MOLECULAR,
                              state=final_interval, inferred=True, source=METHODS + "; " + BEAD_V21_SOURCE)
    second_cycles = graph.input("second_pcr_cycles", "7–9 cycles, chosen by cell input", MaterialKind.CONDITION,
                                source=METHODS)
    graph.declare_reviewed_scope((second_cycles.id,), METHODS)
    graph.react("second_pcr", "Re-amplify the barcoded amplicons", StepKind.PCR,
                ((clean1, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
                 (rev, InputRole.STRUCTURAL), (second_pol, InputRole.CATALYST),
                 (second_cycles, InputRole.CONDITION)),
                (amplified,), source=METHODS, geometry=PCRGeometry.unavailable(
                    clean1.state, reason="The Guide names a single ATAC Primer Mix for this PCR on AMPure-recovered droplet amplicons. The drawn interval tracks the candidate bead and N7 features. Bio-Rad does not print the oligo sequences in ATAC Primer Mix 16005990 (guide Ver A Tables 18–19), so the two primer contacts on the recovered amplicons are not drawn."))
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final_interval, inferred=True,
                            source=SOURCE + "; " + BEAD_V21_SOURCE)
    purified = graph.product("purified_library", "Indexed library after AMPure recovery",
                             MaterialKind.MOLECULAR, state=final_interval, inferred=True, source=METHODS)
    waste2 = graph.product("ampure_2_waste", "material not retained by AMPure XP", MaterialKind.WASTE)
    graph.react("ampure_2", "AMPure XP cleanup of the indexed library", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (purified, waste2),
                source=METHODS)
    graph.discard(waste2, "AMPure XP supernatant is removed")
    qc = graph.product("library_qc", "Analytical library sample for Bioanalyzer HS",
                       MaterialKind.QC, source=METHODS)
    graph.react("allocate_library_qc", "Separate the Bioanalyzer sample from the sequencing library",
                StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (qc, library),
                source=METHODS, changes_molecule=False)
    chip = graph.input("library_qc_chip", "Agilent Bioanalyzer High Sensitivity DNA kit 5067-4626",
                       MaterialKind.CONDITION, source=METHODS)
    result = graph.product("library_qc_result", "Measured analytical aliquot", MaterialKind.QC)
    concentration = graph.product("measured_library_concentration", "Measured library concentration",
                                  MaterialKind.CONDITION)
    graph.react("quantify_library", "Quantify the separate library aliquot on the Bioanalyzer",
                StepKind.GENERIC, ((qc,InputRole.TEMPLATE),(chip,InputRole.CONDITION)),
                (result,concentration),changes_molecule=False,source=METHODS)
    graph.mark_terminal(Terminal(result.id,Disposition.QC,"Published final library analysis."))
    primer_source = METHODS + "; Bio-Rad guide 10000106678 Ver A, Tables 23 and 25"
    read1 = graph.input("custom_read1_primer", "Bio-Rad ATAC Sequencing Primer 16005986",
                        MaterialKind.OLIGO, source=primer_source)
    next_seq = graph.input("next_seq", "Illumina NextSeq 550 and High Output 150-cycle kit",
                           MaterialKind.CONDITION, source=METHODS)
    acquisition = graph.product("loaded_library", "Selected library on the NextSeq 550",
                                MaterialKind.LIBRARY, state=final_interval, inferred=True, source=METHODS)
    graph.react("present_custom_read1", "The 1.5 pM library goes to the NextSeq 550 with the custom Read 1 primer",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (read1, InputRole.STRUCTURAL),
                 (concentration,InputRole.CONDITION), (next_seq, InputRole.CONDITION)),
                (acquisition,), changes_molecule=False, source=METHODS)
    graph.declare_reviewed_scope((read1.id, chip.id, "quantify_library", next_seq.id,
                                  "present_custom_read1", acquisition.id), primer_source)
    graph.sequence(acquisition, SequencingPlan(
        library=final,
        primers=(CANDIDATE_READ1, sp.NEXTERA["I1"], sp.NEXTERA["R2"]),
        limitation="Read 1 starts at the first bead barcode. The original workbook places a candidate "
                   "P5 and fixed handle upstream. The Read 1 drawing shows the candidate handle-matched "
                   "contact. Bio-Rad does not print the oligo sequences of ATAC Sequencing Primer 16005986 "
                   "or ATAC Primer Mix 16005990. The outer "
                   "5′ end after the second PCR is drawn inferred at the first base of the candidate P5, "
                   "the standard P5 terminus; the native upstream bead-oligo boundary is not carried "
                   f"into that product. Read 2 and i7 show compatible contacts on the Table 6 {index_name} candidate.",
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 118, "Index 1 (i7)": 8, "Read 2": 40},
        read_uses={"Read 1": "extract_then_include", "Index 1 (i7)": "demultiplex",
                   "Read 2": "include"}))
    return acquisition
