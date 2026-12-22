"""MGI/DNBSEQ ss-circle and DNA-nanoball preparation model."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from batch_ngs import seg
import seqprimers as sp
from chemdraw import Construct, Scene, complement_segments, feature, feature_rows, revcomp, strand_row
from circular import CircularizationGeometry, circularize_ssdna
from protocol_model import Drawing, role
from protocol_graph import (DetailView, Disposition, Highlight, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)

TITLE = "DNBSEQ library circularization and DNA-nanoball preparation"
NOTES = "01_dnbseq.html"
UDB_BARCODE_GUIDE = (
    "https://web.archive.org/web/20250908051456id_/"
    "https://en.mgi-tech.com/Uploads/Temp/file/20240530/66583952cae5b.pdf"
)
PRIMER_SHEET = (
    "https://web.archive.org/web/20251111140944id_/"
    "https://en.mgi-tech.com/Uploads/Temp/file/20210122/600a95a858ddd.pdf"
)
SOURCE = (
    'MGI <a href="https://global-mgitech.com/wp-content/uploads/Documents/'
    'SOP-013-B02-185-7.0-MGIEasy-Dual-Barcode-Circularization-Kit-User-Manual-2.pdf">'
    'Dual Barcode Circularization Kit User Manual 7.0</a> and '
    f'<a href="{UDB_BARCODE_GUIDE}">DNBSEQ Dual Barcode Adapter &amp; Barcode '
    'Sequences 3.0</a>, p. 3, physical PCR product and p. 6, UDB-57.'
)
UDB_PREP_URL = "https://en.mgi-tech.com/Download/download_file_new/id/513"
UDB_PRIMER_KIT_URL = (
    "https://global-mgitech.com/wp-content/uploads/Documents/"
    "SOP-013-B02-210-5.0-MGIEasy-UDB-Primers-Adapter-Kit-User-Manual-2.pdf"
)
UDB_SOURCE = (
    "MGIEasy UDB Universal Library Prep Set 4.0, Cat. 1000022803, contents and §§3.2–3.5. "
    "Matching UDB Primers Adapter Kit 5.0, Cat. 1000022800, Tables 1, 5 and Figure 2."
)
UDB57_BARCODE_FILE = {"Barcode 1": "GACAATGCTC", "Barcode 2": "ATACTCACGC"}
G400_SOFTWARE_GUIDE = (
    "https://global-mgitech.com/wp-content/uploads/Documents/"
    "H-020-000148-00-DNBSEQ-G400-Series-Genetic-Sequencer-Software-Guide_English_RUOIVD_WHSZ-1.pdf"
)
UDB57_COMBINED_CSV = UDB57_BARCODE_FILE["Barcode 1"] + UDB57_BARCODE_FILE["Barcode 2"]
PLATFORM_SOURCE = '<a href="https://us.global-mgitech.com/technologies/dnbseq-technology/">MGI DNBSEQ technology guide</a>'
G400RS_GUIDE = (
    "https://global-mgitech.com/wp-content/uploads/2025/04/"
    "DNBSEQ-G400RS-System-Quick-Start-Guide-1.pdf"
)
G400RS_SOURCE = "MGI DNBSEQ-G400RS System Quick Start Guide v1.0, H-020-000860-00 (March 2024), pp. 1–8, 14 and 19."
G400RS_STOCK_MANUAL = (
    "https://web.archive.org/web/20240716094751id_/"
    "https://en.mgi-tech.com//Uploads/Temp/file/20220616/62aacd2432d7b.pdf"
)
G400RS_IFU_V10 = "https://mgi-tech.com/uploads/files/20250512/11f3ee17a1c898c6b66a4c0921ca1958.pdf"
G400RS_LOAD_QC_SOURCE = "MGI SOP-013-B01-082 v10.0 (May 2024), §§4.4 and 6.2"
G400RS_CARTRIDGE_SOURCE = (
    "MGI G400RS sequencing set SOP-013-B01-082 v7.0 (March 2022), §§7.3–7.4 and 8. "
    "G400RS Quick Start Guide v1.0 (March 2024), printed pp. 14–17."
)
G400RS_COOLMPS_MANUAL = (
    "https://hpst.cz/sites/default/files/download/2020/11/"
    "dnbseq-g400rs-coolmps-high-throughput-sequencing-set-user-manual-a0.pdf"
)
READ_SPECS = (
    sp.read_spec("Read 1", 100, "Insert sequence on the copied repeat in the PE100 example", "include"),
    sp.read_spec("Read 2", 100, "Opposite insert end on the second-strand template in the PE100 example", "include"),
    sp.ReadContent("Barcode 1", "10", "Ten-base sample identifier far from the phosphorylated precursor end",
                   sp.READ_USES["demultiplex"]),
    sp.ReadContent("Barcode 2", "10", "Ten-base sample identifier near the phosphorylated precursor end",
                   sp.READ_USES["demultiplex"]),
)

# The p. 3 PCR-product figure prints the nonphosphorylated strand left-to-right.
# Its opposite strand is the depicted 5′-phosphorylated precursor.
FIGURE_LEFT_END = "GCATGGCGACCTTATCAG"
FIGURE_RIGHT_END = "AACTGCTGACGTACTGAGAG"
FORWARD_FILTER = "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA"
REVERSE_FILTER = "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"


def oligos():
    return [
        "MGI UDB/UMI adapter read-through motifs (manufacturer reference 3.0):",
        f"Forward: 5′-{FORWARD_FILTER}-3′",
        f"Reverse: 5′-{REVERSE_FILTER}-3′",
        "January 2021 MGI platform primer orders, checked as candidate UDB contacts:",
        *(f"{name}: 5′-{sequence}-3′" for name, sequence in INSERT_PRIMERS.items()),
        *(f"{name}: 5′-{sequence}-3′" for name, sequence in REFERENCE_BARCODE_PRIMERS.items()),
    ]

LINEAR = Construct([
    seg("5′ arm from the phosphorylated figure strand", revcomp(FIGURE_RIGHT_END)),
    seg("Barcode 2", "N" * 10, "cbc", placeholder=True, inferred=True, length_bp=10,
        feature=feature("udb_near", "sample_index", "whitelist", group="udb_pair",
                        part="Barcode 2", whitelist="MGI UDB/UMI Table 1")),
    seg("Reverse filter in forward-read orientation", revcomp(REVERSE_FILTER), "r2", inferred=True),
    role("DNA insert"),
    seg("Forward filter in forward-read orientation", FORWARD_FILTER, "r1", inferred=True),
    seg("Barcode 1", "N" * 10, "cbc", placeholder=True, inferred=True, length_bp=10,
        feature=feature("udb_far", "sample_index", "whitelist", group="udb_pair",
                        part="Barcode 1", whitelist="MGI UDB/UMI Table 1")),
    seg("3′ arm from the phosphorylated figure strand", revcomp(FIGURE_LEFT_END)),
], name="Representative phosphorylated MGIEasy UDB library strand")
CIRCLE = circularize_ssdna(LINEAR, five_prime_phosphate=True)

# A complemented unit shows the repeat order without assigning an RCA primer or start.
RCA_REPEAT = Construct(complement_segments(CIRCLE.linear.segments, suffix=""),
                       name="One complementary repeat of the UDB circle")
RCA_VIEW = Drawing((strand_row(RCA_REPEAT, repeat_template=True),
                    *feature_rows(RCA_REPEAT, prefix_width=len("… "))))

# MGI Oligos and primers for BGISEQ/DNBSEQ/MGISEQ library, January 2021, p. 5.
INSERT_PRIMERS = {
    "Read 1": "GCTCACAGAACGACATGGCTACGATCCGACTT",
    "Read 2": "TTGTCTTCCTAAGACCGCTTGGCCTCCGACTT",
}
REFERENCE_BARCODE_PRIMERS = {
    "Barcode SE": "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
    "Barcode PE": "ATGTCGTTCTGTGAGCCAAGGAGTTG",
}


def entry_view(construct, target, name, sequence, template_label):
    """Align a published candidate at the boundary of its local target."""
    parts = list(construct)
    target_index = next(i for i, part in enumerate(parts) if part.name == target)
    arm = parts[target_index + 1]
    primer = seg(f"{name} candidate primer", sequence, "r1", inferred=True)
    site = revcomp(primer.top)
    if not arm.top.startswith(site) or construct.top().count(site) != 1:
        raise ValueError(f"{name} must land once immediately after {target} in the template")
    contact = replace(arm, name=f"{name} template site", top=site)
    window = [parts[target_index], contact]
    if remainder := arm.top[len(site):]:
        window.append(replace(arm, top=remainder))
    scene = Scene()
    scene.strand("template", window, label=template_label, mod5="…", mod3="…")
    scene.anneal("primer", [primer], to="template", pair=(primer.name, contact.name),
                 label=primer.name)
    scene.arrow("primer", f"Candidate entry into {target}")
    return scene


def candidate_insert_contacts():
    return (
        entry_view(RCA_REPEAT, "DNA insert", "Read 1", INSERT_PRIMERS["Read 1"],
                   "Complementary UDB repeat, local window"),
        entry_view(CIRCLE.linear, "DNA insert", "Read 2", INSERT_PRIMERS["Read 2"],
                   "Second-strand template, local window"),
    )


def candidate_barcode_contacts():
    return (
        entry_view(RCA_REPEAT, "Barcode 1", "Barcode SE", REFERENCE_BARCODE_PRIMERS["Barcode SE"],
                   "Complementary UDB repeat, local window"),
        entry_view(CIRCLE.linear, "Barcode 2", "Barcode PE", REFERENCE_BARCODE_PRIMERS["Barcode PE"],
                   "Second-strand template, local window"),
    )


def closure_components(library_strand, splint):
    return Drawing(tuple(library_strand.rows() + splint.rows()))


def linear_library_view():
    scene = Scene()
    scene.strand("library strand", list(LINEAR),
                 label="Inferred representative strand in MGI barcode naming orientation", mod5="P")
    return scene


def splint_view():
    scene = Scene()
    scene.strand("splint", [seg("kit splint", "[Dual Barcode Splint Buffer]",
                                placeholder=True)],
                 label="Splint reagent; sequence and paired register unassigned")
    return scene


def indexed_duplex_view():
    parts = list(LINEAR)
    return Scene.duplex(parts, label="Inferred UDB indexed-library duplex",
                        unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()))


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    ds_library = graph.input("indexed_library", "Purified dual-barcode PCR product with MGIEasy UDB example",
                             MaterialKind.MOLECULAR, primary=True, state=indexed_duplex_view(),
                             chemical_state={"input_class": "MGI Duplex UMI/UDB or MGI dual-barcode standard PCR product",
                                             "strandedness": "double-stranded DNA", "single_barcode_compatible": False,
                                             "upstream_producer": "MGIEasy UDB 1000022803 regional example",
                                             "stage": "purified indexed PCR product before denaturation and circularization"},
                             source=SOURCE + " (Manual 7.0 §§1.1–1.2, 2.1 and 3.1). " + UDB_SOURCE)
    denaturant = graph.input("denaturant", "95 °C, 3 min heat denaturation of 1 pmol PCR product in 48 µL TE, then ice",
                             MaterialKind.CONDITION)
    strand = graph.product("library_strand", LINEAR.name, MaterialKind.MOLECULAR,
                           state=linear_library_view(), chemical_state=LINEAR, inferred=True,
                           source=SOURCE + " (p. 3 supplies the PCR-product terminal sequences; index register remains unassigned)")
    complement = Scene()
    complement.strand("opposite library strand", complement_segments(LINEAR.segments),
                      label="INFERRED complement of the representative denatured strand")
    opposite = graph.product("opposite_strand", "complementary library strand in the same tube",
                             MaterialKind.MOLECULAR, state=complement, inferred=True)
    graph.react("denature", "INFERRED UDB view — the indexed duplex separates",
                StepKind.STRAND_SEPARATION,
                ((ds_library, InputRole.TEMPLATE), (denaturant, InputRole.CONDITION)),
                (strand, opposite))
    splint_source = SOURCE + " (Manual 7.0 §3.1.3, Table 10)"
    splint_stock = graph.input("circle_splint_stock", "Dual Barcode Splint Buffer",
                               MaterialKind.MOLECULAR, source=splint_source)
    splint = graph.product("circle_splint", "Splint oligo contribution from the supplied buffer",
                           MaterialKind.OLIGO, state=splint_view(), inferred=True,
                           source=splint_source)
    splint_buffer = graph.product("circle_splint_buffer", "Buffer contribution from the same stock",
                                  MaterialKind.CONDITION, source=splint_source)
    graph.react("inventory_circle_splint", "Identify the oligo and buffer contributions of the splint stock",
                StepKind.GENERIC, ((splint_stock, InputRole.TEMPLATE),), (splint, splint_buffer),
                changes_molecule=False, source=splint_source)
    ligase = graph.input("circle_ligase", "DNA Rapid Ligase, 0.5 µL; 37 °C for 30 min",
                         MaterialKind.CATALYST)
    circle = graph.product("ss_circle", "splint-ligated ssDNA library circle",
                           MaterialKind.MOLECULAR, state=CIRCLE, inferred=True,
                           source=SOURCE + " (inferred closure of the pictured phosphorylated strand)")
    unclosed = graph.product("unclosed_library", "Residual linear and complementary strand classes; composition unresolved",
                             MaterialKind.MOLECULAR, state=strand.state, inferred=True)
    graph.react("circularize", "INFERRED UDB view — splint ligation closes one library strand",
                StepKind.CIRCULARIZATION,
                ((strand, InputRole.TEMPLATE), (opposite, InputRole.TEMPLATE),
                 (splint, InputRole.STRUCTURAL), (splint_buffer, InputRole.CONDITION),
                 (ligase, InputRole.CATALYST)), (circle, unclosed),
                geometry=CircularizationGeometry.known(
                    "splinted single-strand ligation",
                    statement="Manual 7.0 §3.1 combines a denatured dual-barcode PCR product, "
                              "Dual Barcode Splint Buffer and DNA Rapid Ligase to produce ssCir. "
                              "Both denatured strands enter in the same tube. The representative 5′-phosphorylated strand supplies both termini. The native splint register and recovery of other strands remain open."),
                relations=(MolecularRelation.CIRCLE_CLOSURE,))
    graph.annotate(DetailView(strand.id, "Closure substrate and splint reagent",
                              "Both terminal arms are printed in the UDB product structure. The kit splint sequence and paired register remain open.",
                              state=closure_components(strand.state, splint.state)))
    digestion_stock = graph.input("digestion_stock", "Prepared 4 µL digestion mix (Table 13)",
                                  MaterialKind.MOLECULAR)
    digestion = graph.product("digestion_enzyme", "Kit Digestion Enzyme contribution (2.6 µL)",
                              MaterialKind.CATALYST, inferred=True)
    digestion_buffer = graph.product("digestion_buffer", "Kit Digestion Buffer contribution (1.4 µL)",
                                     MaterialKind.CONDITION)
    graph.react("digestion_components", "Identify the two contributions of the prepared digestion mix",
                StepKind.GENERIC, ((digestion_stock, InputRole.TEMPLATE),),
                (digestion, digestion_buffer), changes_molecule=False)
    selected = graph.product("digested_mixture_circle", "ssDNA circle in the digestion mixture",
                             MaterialKind.MOLECULAR, state=CIRCLE, inferred=True,
                             source=SOURCE + " (retains the p. 3 strand’s closure sequence)")
    residual = graph.product("digestion_products", "Digestion products and any residual linear material",
                             MaterialKind.MOLECULAR)
    graph.react("digest_linear", "The circle remains in the digestion mixture",
                StepKind.DIGESTION, ((circle, InputRole.TEMPLATE), (unclosed, InputRole.TEMPLATE),
                                     (digestion, InputRole.CATALYST), (digestion_buffer, InputRole.CONDITION)),
                (selected, residual))
    stop = graph.input("digestion_stop_buffer", "7.5 µL kit Digestion Stop Buffer",
                       MaterialKind.CONDITION)
    quenched = graph.product("quenched_digestion", "Stopped mixture containing circle and digestion products",
                             MaterialKind.MOLECULAR, state=CIRCLE, inferred=True)
    graph.react("stop_digestion", "Stop digestion and transfer the whole stopped mixture",
                StepKind.QUENCHING, ((selected, InputRole.TEMPLATE), (residual, InputRole.TEMPLATE),
                                    (stop, InputRole.CONDITION)), (quenched,))
    beads = graph.input("clean_beads",
                        "MGIEasy DNA Clean Beads, 170 µL, two 80% ethanol washes, eluted in 22 µL TE (20 µL recovered)",
                        MaterialKind.SELECTION)
    pure_circle = graph.product("clean_circle", "purified ssCir library",
                                MaterialKind.MOLECULAR, state=CIRCLE, inferred=True,
                                source=SOURCE + " (retains the p. 3 strand’s closure sequence)")
    bead_waste = graph.product("cleanup_waste", "digestion reagents and short products in the discarded supernatant and washes",
                               MaterialKind.WASTE)
    graph.react("clean_up", "Bead cleanup recovers the single-stranded circle", StepKind.CLEANUP,
                ((quenched, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (pure_circle, bead_waste))
    graph.discard(bead_waste, "is removed with the supernatant and ethanol washes")
    qc_aliquot = graph.product("circle_qc_aliquot", "Purified ssCir aliquot for Qubit ssDNA QC",
                               MaterialKind.MOLECULAR, state=pure_circle.state)
    circle_stock = graph.product("retained_circle", "Purified ssCir stock at the kit endpoint",
                                 MaterialKind.MOLECULAR, state=pure_circle.state,
                                 chemical_state=pure_circle.chemical_state)
    graph.react("allocate_circle_qc", "Withdraw a purified ssCir aliquot for quantification", StepKind.SPLIT,
                ((pure_circle, InputRole.TEMPLATE),), (qc_aliquot, circle_stock), changes_molecule=False)
    qubit = graph.input("ssdna_qubit", "Qubit ssDNA assay and 80 fmol minimum product-yield criterion",
                        MaterialKind.CONDITION, source="Manual 7.0 section 3.4")
    assayed = graph.product("circle_qc_assayed", "Qubit-assayed ssCir aliquot", MaterialKind.QC)
    graph.react("measure_circle_yield", "Measure purified ssCir yield by Qubit", StepKind.GENERIC,
                ((qc_aliquot, InputRole.ANALYTE), (qubit, InputRole.CONDITION)), (assayed,),
                changes_molecule=False, source="Manual 7.0 section 3.4")
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent kit endpoint yield measurement."))
    rca_primer = graph.input("dnb_primer", "Primer contribution of the Make DNB Buffer, bases and site open",
                             MaterialKind.OLIGO, inferred=True, source=G400RS_SOURCE)
    rca_buffer = graph.input("dnb_hybridization_buffer", "Make DNB Buffer with Low TE",
                             MaterialKind.CONDITION, source=G400RS_SOURCE)
    primed = graph.product("primed_circle", "Purified circle after DNB primer hybridization",
                           MaterialKind.MOLECULAR, state=circle_stock.state, inferred=True)
    graph.react("prime_circle", "Hybridize the DNB primer to the purified circle",
                StepKind.HYBRIDIZATION,
                ((circle_stock, InputRole.TEMPLATE), (rca_primer, InputRole.STRUCTURAL),
                 (rca_buffer, InputRole.CONDITION)), (primed,), source=G400RS_SOURCE)
    polymerase = graph.input("dnb_polymerase", "Make DNB Enzyme Mix I and Enzyme Mix II (LC)",
                             MaterialKind.CATALYST, source=G400RS_SOURCE)
    made_dnb = graph.product("formed_nanoball", "DNA nanoball formed by rolling-circle copying",
                             MaterialKind.MOLECULAR, state=RCA_VIEW, inferred=True, source=PLATFORM_SOURCE)
    graph.react("rolling_circle", "INFERRED UDB view — tandem circle copies form a nanoball",
                StepKind.EXTENSION, ((primed, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)),
                (made_dnb,), source=G400RS_SOURCE)
    rca_stop = graph.input("stop_dnb_buffer", "Stop DNB Reaction Buffer", MaterialKind.CONDITION,
                           source=G400RS_SOURCE)
    stopped = graph.product("stopped_nanoball", "Nanoball in the stopped RCA mixture",
                            MaterialKind.MOLECULAR, state=made_dnb.state, inferred=True)
    graph.react("stop_rolling_circle", "Stop rolling-circle copying before loading",
                StepKind.QUENCHING, ((made_dnb, InputRole.TEMPLATE), (rca_stop, InputRole.CONDITION)),
                (stopped,), changes_molecule=False, source=G400RS_SOURCE)
    dnb_test_sample = graph.product("dnb_test_sample", "2 µL of stopped DNBs for concentration QC",
                                    MaterialKind.MOLECULAR, state=stopped.state, inferred=True)
    dnb_stock = graph.product("retained_dnb_stock", "Stopped DNB stock retained for concentration check",
                              MaterialKind.MOLECULAR, state=stopped.state, inferred=True)
    graph.react("allocate_dnb_qc", "Withdraw a DNB aliquot and retain the loading stock", StepKind.SPLIT,
                ((stopped, InputRole.TEMPLATE),), (dnb_test_sample, dnb_stock),
                changes_molecule=False, source=G400RS_SOURCE)
    dnb_qubit = graph.input("dnb_ssdna_qubit", "Qubit ssDNA assay and 8 ng/µL DNB qualification criterion",
                            MaterialKind.CONDITION, source=G400RS_SOURCE)
    tested_dnb = graph.product("dnb_assayed", "Qubit-assayed DNB aliquot", MaterialKind.QC)
    dnb_concentration = graph.product("dnb_concentration", "Measured DNB concentration",
                                     MaterialKind.CONDITION)
    graph.react("measure_dnb_concentration", "Measure DNB concentration by Qubit", StepKind.GENERIC,
                ((dnb_test_sample, InputRole.ANALYTE), (dnb_qubit, InputRole.CONDITION)),
                (tested_dnb, dnb_concentration),
                changes_molecule=False, source=G400RS_SOURCE)
    graph.mark_terminal(Terminal(tested_dnb.id, Disposition.QC, "DNB concentration measured before loading."))
    dilution_buffer = graph.input("dnb_load_buffer_i", "DNB Load Buffer I if dilution is needed",
                                  MaterialKind.CONDITION, source=G400RS_LOAD_QC_SOURCE)
    qualified_dnb = graph.product("qualified_dnb_stock", "Qualified G400RS DNB stock for loading",
                                  MaterialKind.MOLECULAR, state=dnb_stock.state, inferred=True)
    graph.react("qualify_dnb_stock", "Qualify the retained DNB stock and adjust its concentration if needed",
                StepKind.GENERIC, ((dnb_stock, InputRole.TEMPLATE),
                                   (dnb_concentration, InputRole.CONDITION),
                                   (dilution_buffer, InputRole.CONDITION)),
                (qualified_dnb,), changes_molecule=False, source=G400RS_LOAD_QC_SOURCE,
                reason="FCL PE100 requires at least 8 ng/µL. If above 40 ng/µL, the guide allows "
                       "dilution to 20 ng/µL with DNB Load Buffer I.")
    graph.declare_reviewed_scope((dnb_concentration.id, dilution_buffer.id, qualified_dnb.id,
                                  "qualify_dnb_stock"), G400RS_LOAD_QC_SOURCE)
    load_reagents = graph.input("dnb_load_reagents", "DNB Load Buffer II and Make DNB Enzyme Mix II (LC)",
                                MaterialKind.CONDITION, source=G400RS_SOURCE)
    loading_mix = graph.product("dnb_loading_mix", "Stopped nanoballs in the G400RS loading mixture",
                                MaterialKind.MOLECULAR, state=stopped.state, inferred=True)
    graph.react("prepare_nanoball_loading", "Allocate stopped nanoballs to the flow-cell loading mixture",
                StepKind.GENERIC, ((qualified_dnb, InputRole.TEMPLATE), (load_reagents, InputRole.CONDITION)),
                (loading_mix,), changes_molecule=False, source=G400RS_SOURCE)
    patterned_array = graph.input("patterned_array", "Patterned G400RS flow cell for the PE100 example",
                                  MaterialKind.CONDITION, source=G400RS_SOURCE)
    loaded_array = graph.product("array_loaded_nanoball", "Loaded nanoball with complementary UDB repeats",
                                 MaterialKind.LIBRARY, state=loading_mix.state, inferred=True,
                                 source=PLATFORM_SOURCE)
    graph.react("load_nanoball", "Load the retained nanoball onto the patterned array",
                StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE),
                                   (patterned_array, InputRole.CONDITION)), (loaded_array,),
                changes_molecule=False, source=G400RS_SOURCE)
    cartridge = graph.input("pe100_cartridge", "FCL PE100 sequencing cartridge 1000016949",
                            MaterialKind.CONDITION, source=G400RS_CARTRIDGE_SOURCE)
    barcode_primer = graph.input("ad153_barcode_primer_3", "AD153 Barcode Primer 3, 1000020834 V2.0 kit",
                                 MaterialKind.OLIGO, source=G400RS_CARTRIDGE_SOURCE)
    mda_reagent = graph.input("pe100_mda_reagent", "MDA Reagent prepared with MDA Enzyme Mix II",
                               MaterialKind.CONDITION, source=G400RS_CARTRIDGE_SOURCE)
    prepared_cartridge = graph.product("pe100_dual_barcode_cartridge", "Prepared dual-barcode PE100 cartridge",
                                        MaterialKind.CONDITION, source=G400RS_CARTRIDGE_SOURCE)
    graph.react("prepare_pe100_cartridge", "Place Barcode Primer 3 and MDA reagent in separate cartridge wells",
                StepKind.GENERIC, ((cartridge, InputRole.CONDITION), (barcode_primer, InputRole.STRUCTURAL),
                                   (mda_reagent, InputRole.CONDITION)), (prepared_cartridge,),
                changes_molecule=False, source=G400RS_CARTRIDGE_SOURCE,
                reason="The guide places Barcode Primer 3 in well 4 and the MDA mixture in well 15.")
    dnb = graph.product("dna_nanoball", "Loaded UDB nanoball at dual-barcode PE100 acquisition",
                        MaterialKind.LIBRARY, state=loaded_array.state, inferred=True, source=PLATFORM_SOURCE)
    graph.react("start_pe100_acquisition", "Bring the loaded array and prepared cartridge into the PE100 run",
                StepKind.GENERIC, ((loaded_array, InputRole.TEMPLATE),
                                   (prepared_cartridge, InputRole.CONDITION)), (dnb,),
                changes_molecule=False, source=G400RS_CARTRIDGE_SOURCE)
    graph.declare_reviewed_scope((cartridge.id, barcode_primer.id, mda_reagent.id,
                                  prepared_cartridge.id, "prepare_pe100_cartridge",
                                  "start_pe100_acquisition"), G400RS_CARTRIDGE_SOURCE)
    graph.sequence(dnb, SequencingPlan(
        acquisition="declared",
        acquired_roles=("Read 1", "Read 2", "Barcode 1", "Barcode 2"),
        limitation="Compatible G400RS PE100 dual-barcode example. Each insert read has 100 cycles, each barcode "
                   "has 10 and the instrument runs one additional correction cycle per insert read. "
                   "The January 2021 insert-primer contacts remain candidates. The actual occupied registers and "
                   "complete read intervals remain open."))
    graph.annotate(Highlight(
        "clean_circle", "The checked kit manual ends here",
        "Manual 7.0 (sections 3.1–3.4) covers denaturation, splint ligation, digestion, bead cleanup and Qubit ssDNA QC of the purified ssCir library, with a specified yield of at least 80 fmol. It contains no DNB, rolling-circle or sequencing-primer text; the downstream steps use a compatible G400RS reference workflow. The exact RCA primer register remains open."))
    graph.annotate(Highlight(
        "indexed_library", "Only dual-barcode libraries are accepted",
        "Sections 1.1–1.2 restrict the input to PCR products carrying MGI Duplex UMI or UDB adapters, or an &ldquo;MGI Dual-barcode standard product&rdquo;, and state that the kit is not suitable for circularizing single-barcode libraries. The recommended input is 1 pmol, with 0.5 pmol as the stated minimum."))
    graph.declare_reviewed_scope((
        "indexed_library", "denaturant", "denature", "opposite_strand", "circle_splint_stock", "inventory_circle_splint",
        "circle_splint", "circle_splint_buffer",
        "circle_ligase", "circularize", "digestion_stock", "digestion_components",
        "digestion_enzyme", "digestion_buffer", "digest_linear", "digestion_stop_buffer",
        "stop_digestion",
        "clean_beads", "clean_up", "clean_circle", "allocate_circle_qc", "circle_qc_aliquot",
        "ssdna_qubit", "measure_circle_yield", "circle_qc_assayed", "retained_circle"), SOURCE)
    graph.declare_reviewed_scope((rca_primer.id, rca_buffer.id, "prime_circle", primed.id,
                                  polymerase.id, "rolling_circle", rca_stop.id, stopped.id,
                                  "stop_rolling_circle", "allocate_dnb_qc", dnb_test_sample.id,
                                  dnb_stock.id, dnb_qubit.id, "measure_dnb_concentration", tested_dnb.id,
                                  load_reagents.id, loading_mix.id,
                                  "prepare_nanoball_loading", patterned_array.id, "load_nanoball"), G400RS_SOURCE)
    graph.declare_reviewed_scope((made_dnb.id, loaded_array.id, dnb.id), PLATFORM_SOURCE)
    return graph.require_publishable()
