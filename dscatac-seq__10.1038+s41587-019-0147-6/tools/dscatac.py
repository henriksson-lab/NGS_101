"""Construct model for the individual dscATAC-seq and dsciATAC-seq pages."""
from __future__ import annotations
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

C1="TATGCATGAC"; C2="AGTCACTGAG"; BC_NT=7; TN5_BC_NT=6
REP_TN5_BC="AAAGAA"

def _s(n,t,g=None,**kw): return Segment(n,t,g,**kw)

def bead_published_segments():
    return [_s("BC1","N"*BC_NT,"cbc",placeholder=True,feature=feature("cell_bc1","cell_barcode","whitelist",whitelist="published bead barcode set",group="cell_id",part="BC1")),
            _s("phase block","NN",placeholder=True),_s("constant 1",C1),
            _s("BC2","N"*BC_NT,"cbc",placeholder=True,feature=feature("cell_bc2","cell_barcode","whitelist",whitelist="published bead barcode set",group="cell_id",part="BC2")),_s("constant 2",C2),
            _s("BC3","N"*BC_NT,"cbc",placeholder=True,feature=feature("cell_bc3","cell_barcode","whitelist",whitelist="published bead barcode set",group="cell_id",part="BC3")),_s("s5 primer",nx.S5,"s5")]

def bead_tether_view(*, with_template=False):
    view = Scene()
    view.strand("bead-linked oligo", [
        role("Bead-side attachment, linker chemistry unresolved"),
        *bead_published_segments(),
    ], label="Barcode oligo attached to the bead through its unresolved 5′ region")
    if with_template:
        view.strand("co-present DNA", [role("Tagmented chromatin in the same droplet")])
    return view


def tn5_r1(protocol):
    if protocol=="dscATAC-seq": return [_s("s5",nx.S5,"s5"),_s("ME",nx.ME,"me")]
    if protocol=="dsciATAC-seq": return [_s("s5",nx.S5,"s5"),
        _s("Tn5 barcode",REP_TN5_BC,"cbc",feature=feature("cell_tn5","cell_barcode","whitelist",whitelist="published Tn5 barcode set",group="cell_id",part="Tn5")),_s("ME",nx.ME,"me")]
    raise ValueError(protocol)

def bead_priming_scene():
    template=[_s("s5'",nx.S5_RC,"s5"),_s("ME'",nx.ME_RC,"me"),
              _s("insert","XXXXXXXX...",placeholder=True)]
    bead=[_s("unpublished bead 5' arm","XXXXXXXXXXXX",inferred=True,placeholder=True),
          *bead_published_segments()]
    sc=Scene(); sc.strand("tagmented strand",template,label="fragment")
    sc.anneal("released bead oligo",bead,to="tagmented strand",
              pair=("s5 primer","s5'"),label="bead primer",
              unpaired=("unpublished bead 5' arm","BC1","phase block","constant 1",
                        "BC2","constant 2","BC3"))
    sc.arrow("released bead oligo","polymerase")
    return sc

def filled_fragment(protocol):
    return Construct([*tn5_r1(protocol),_s("genomic insert","XXXXXXXX...XXXXXXXX",placeholder=True),
                      _s("ME'",nx.ME_RC,"me"),_s("s7'",nx.S7_RC,"s7")],
                     name=f"{protocol} gap-filled fragment")

def dsc_bead_extension():
    """Conditional first copy of the selected s5/s7 end class."""
    reference = Construct(complement_segments(list(filled_fragment("dscATAC-seq"))),
                          name="INFERRED dscATAC gap-filled strand carrying terminal s5 complement")
    primer = Construct([role("bead link and 5′ handle; bases unassigned", inferred=True),
                        *bead_published_segments()],name="released dscATAC bead oligo")
    return PrimerExtension(reference,primer,len(nx.S5),
        "Table 6 prints the bead s5 end. The selected gapped Nextera class must first "
        "copy through the s5 arm to expose its complement. The 5′ bead arm stays unresolved.")


def final_library(protocol):
    inner=[*bead_published_segments()]
    if protocol=="dsciATAC-seq": inner.append(_s("Tn5 barcode", "N"*TN5_BC_NT,"cbc",placeholder=True,feature=feature("cell_tn5","cell_barcode","whitelist",whitelist="published Tn5 barcode set",group="cell_id",part="Tn5")))
    elif protocol!="dscATAC-seq": raise ValueError(protocol)
    inner += [_s("ME",nx.ME,"me"),_s("genomic insert","XXXXXXXX...XXXXXXXX",placeholder=True),
              _s("ME'",nx.ME_RC,"me"),_s("s7'",nx.S7_RC,"s7"),
              _s("i7'","N"*8,"cbc",placeholder=True,feature=feature("sample_i7","sample_index","unknown")),_s("P7'",il.P7_RC,"p7")]
    return Construct([_s("unpublished bead/P5 arm","[BEAD RELEASE / P5 / R1 ARM]",inferred=True,
                         placeholder=True),*inner],name=f"{protocol} final library")

def _validate():
    if "".join(s.top for s in tn5_r1("dsciATAC-seq")) != nx.S5+REP_TN5_BC+nx.ME:
        raise ValueError("barcoded Tn5 adaptor no longer matches Supplementary Table 6")
    bead_priming_scene().rows()
_validate()

SOURCE = "Defining source: https://doi.org/10.1038/s41587-019-0147-6"
METHODS = SOURCE + " (author manuscript PMC10299900, Methods 'Droplet library preparation and sequencing')"
SUPP_NOTE = SOURCE + " (Supplementary Note, MOESM1: bead oligos are cleaved from the bead and prime by PCR)"
TABLE6 = SOURCE + " (Supplementary Table 6, MOESM8)"

# Graph targets shared by the dscATAC and dsciATAC assemblies (from partition on).
DROPLET_SCOPE = (
    "beads", "droplet_loading", "partition", "bead_release_condition", "bead_release",
    "pcr_polymerase", "gap_fill", "bead_oligo", "index_primer", "droplet_pcr",
    "break_emulsion", "ampure_1", "cleanup_beads", "second_pcr_forward",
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
                                  "droplet_bead_first_copy", *DROPLET_SCOPE), SOURCE)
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
                           MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment accessible chromatin in bulk (37 C 30 min) while retaining intact cells",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)),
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
    beads = graph.input("beads", "super-loaded barcode beads (published 3' bead-oligo portion; 5' arm unpublished)",
                        MaterialKind.OLIGO, state=bead_tether_view(), inferred=True,
                        source=TABLE6 + "; bead linker cell is empty")
    loading = graph.input("droplet_loading",
                          "ddSEQ Single-Cell Isolator co-encapsulation with PCR mix; beads super-loaded",
                          MaterialKind.CONDITION, source=METHODS)
    cell_label = ("droplets with several Tn5-barcoded cells and one or more beads" if sci else
                  "droplets with a tagmented cell and one or more beads")
    droplets = graph.product("cell_droplets", cell_label, MaterialKind.MOLECULAR,
                             state=bead_tether_view(with_template=True))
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
    bead_extension = None if sci else dsc_bead_extension()
    bead_state = tuple(bead_published_segments()) if sci else bead_extension.primer
    bead = graph.product("bead_oligo", "Released barcode oligos in the same droplets",
                         MaterialKind.OLIGO, state=bead_state, inferred=True,
                         source=SUPP_NOTE + "; 5-prime bead/P5 arm is unpublished")
    remnants = Scene()
    remnants.strand("co-present DNA", [
        role("Already tagmented genomic DNA with well-specific indexes" if sci else
             "Already tagmented genomic DNA"),
    ], label="Retained template stock after bead-oligo release")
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
    selected_reference = None if sci else bead_extension.template
    selected_strand = filled_fragment(protocol)
    if selected_reference:
        selected_strand = Scene()
        selected_strand.strand("selected template", list(selected_reference),
                               label=selected_reference.name)
    filled = graph.product("gap_filled_droplets", "droplets with gap-filled tagmented fragments",
                           MaterialKind.MOLECULAR, state=selected_strand, inferred=True,
                           chemical_state=selected_reference,
                           source=METHODS + "; 72 C 5 min before denaturation modelled as Tn5 gap fill (purpose not stated)")
    index = graph.input("index_primer",
                        "N7xx sample-index primer (P7-i7-s7; Table 6 lists N701-N729, kit 12009360 identity not stated)",
                        MaterialKind.OLIGO,
                        state=(_s("P7",il.P7,"p7"),
                               _s("i7","N"*8,"cbc",placeholder=True,feature=feature("sample_i7","sample_index","unknown")),
                               _s("s7",nx.S7,"s7")),
                        inferred=True,
                        source=TABLE6 + " N70X sheet; the Methods name only SureCell ATAC-Seq Index Kit 12009360")
    graph.react("gap_fill", "INFERRED: fill Tn5 9-nt gaps at 72 C 5 min", StepKind.EXTENSION,
                ((released, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (index, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (filled,),
                source=METHODS)
    final = final_library(protocol)
    recovered_interval = None
    if not sci:
        copy = bead_extension.product("INFERRED first bead-primer copy")
        recovered_interval = Scene.duplex(
            list(copy),
            label="INFERRED — recovered droplet amplicon interval derived from the first bead copy",
            unpaired=tuple(part.name + "'" for part in copy if part.is_role_token()),
        )
    amplicons = graph.product("droplet_amplicons", "bead-barcoded s5/s7 amplicons in droplets",
                              MaterialKind.MOLECULAR, state=recovered_interval, inferred=True,
                              source=SUPP_NOTE + "; bead/P5 arm unresolved")
    same_end = graph.product("same_end_amplicons",
                             "s5/s5 (bead primer only) and s7/s7 (index primer only) products",
                             MaterialKind.MOLECULAR, inferred=True,
                             source="Derived from Tn5 end combinations; not reported in the article")
    if sci:
        cycle_template = filled
        cycle_geometry = PCRGeometry.unavailable(
            filled.state, reason="The custom Read-1 and library-primer bases are unresolved from the checked "
                          "article, Supplementary Table 6 and Bio-Rad guide.")
    else:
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
        n7_candidate = PrimerExtension(
            copy, Construct(index.state, name="Supplementary Table 6 N7xx reference"),
            len(nx.S7),
            "The first bead daughter carries a copied s7 complement opposite its bead barcode. "
            "The Table 6 N7xx architecture fits that site; the actual kit primer member remains open.")
        graph.annotate(DetailView(cycle_template.id, "INFERRED — opposing N7xx site on the first bead copy",
                                  n7_candidate.statement, state=n7_candidate.rows()))
        cycle_geometry = StrandPCRGeometry(
            precursor,
            (PCRStrandContact("co-retained input", bead.id, bead.state, len(nx.S5)),),
            "Supplementary Table 6 gives the released bead primer's 3′ s5 footprint. "
            "It pairs to the selected gap-filled parent retained with its first copy. "
            "The 5′ bead arm, study-specific index primer and its contact remain unresolved.",
        )
    graph.react("droplet_pcr", "Bead barcoding and sample indexing PCR in droplets (8 cycles)" if sci else
                "Bead barcoding and sample indexing within the eight-cycle droplet PCR",
                StepKind.PCR,
                ((cycle_template, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (index, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplicons, same_end), source=METHODS, geometry=cycle_geometry)
    reamp_view = amplicons.state
    if reamp_view is None:
        reamp_view = Scene()
        reamp_view.strand("barcoded amplicons", [role("Recovered droplet amplicon class; ends unresolved")])
    released_view = deepcopy(reamp_view)
    released_view.strand("co-released classes", [
        role("Same-end candidate amplicons and cell-free droplet contents"),
    ])
    broken = graph.product("broken_emulsion", "Released droplet contents before AMPure recovery",
                           MaterialKind.MOLECULAR, state=released_view)
    graph.react("break_emulsion", "Disrupt the droplet emulsions before AMPure recovery",
                StepKind.GENERIC,
                ((amplicons, InputRole.TEMPLATE), (same_end, InputRole.TEMPLATE),
                 (cell_free, InputRole.TEMPLATE)), (broken,),
                source=METHODS, changes_molecule=False)
    ampure = graph.input("cleanup_beads", "AMPure XP beads", MaterialKind.SELECTION, source=METHODS)
    clean1 = graph.product("cleaned_amplicons", "AMPure-purified barcoded amplicons",
                           MaterialKind.MOLECULAR, state=reamp_view)
    waste1 = graph.product("ampure_1_waste", "material not retained by AMPure XP", MaterialKind.WASTE)
    graph.react("ampure_1", "AMPure XP cleanup", StepKind.CLEANUP,
                ((broken, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (clean1, waste1),
                source=METHODS)
    graph.discard(waste1, "AMPure XP supernatant is removed")
    guide = "Bio-Rad SureCell ATAC-Seq User Guide 10000106678, Table 22"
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
                              inferred=True, source=METHODS + "; bead/P5 arm unresolved")
    graph.react("second_pcr", "Re-amplify barcoded amplicons (7-9 cycles by cell input)", StepKind.PCR,
                ((clean1, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
                 (rev, InputRole.STRUCTURAL), (second_pol, InputRole.CATALYST)),
                (amplified,), source=METHODS, geometry=PCRGeometry.unavailable(
                    clean1.state, reason="The Guide names a single ATAC Primer Mix for this PCR on AMPure-recovered droplet amplicons. The drawn retained interval follows the first bead copy through its opposing s7-complement site. The individual primer sequences and their founding contacts on the recovered population remain unassigned."))
    library = graph.product("library", final.name, MaterialKind.LIBRARY, inferred=True,
                            source=SOURCE + " (bead/P5 arm unresolved from checked sources)")
    purified = graph.product("purified_library", "Indexed library after AMPure recovery",
                             MaterialKind.MOLECULAR, inferred=True, source=METHODS)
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
    primer_source = METHODS + "; Bio-Rad guide 10000106678 Ver E, Sequencing Guidelines (catalog identity)"
    read1 = graph.input("custom_read1_primer", "Bio-Rad ATAC Sequencing Primer 16005986",
                        MaterialKind.OLIGO, source=primer_source)
    acquisition = graph.product("loaded_library", "Selected library and custom Read 1 primer at acquisition",
                                MaterialKind.LIBRARY, inferred=True, source=METHODS)
    graph.react("present_custom_read1", "Present the library at the reported 1.5 pM with its custom Read 1 primer",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (read1, InputRole.STRUCTURAL),
                 (concentration,InputRole.CONDITION)),
                (acquisition,), changes_molecule=False, source=METHODS)
    graph.declare_reviewed_scope((read1.id, chip.id, "quantify_library", "present_custom_read1", acquisition.id), primer_source)
    graph.sequence(acquisition, SequencingPlan(
        limitation="The study mask agrees with the later Bio-Rad Ver E run table. The custom Read 1 stock is 16005986 and its bases and the complete bead/P5 primer bases remain unresolved.",
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 118, "Index 1 (i7)": 8, "Read 2": 40},
        read_uses={"Read 1": "extract_then_include", "Index 1 (i7)": "demultiplex",
                   "Read 2": "include"}))
    return acquisition
