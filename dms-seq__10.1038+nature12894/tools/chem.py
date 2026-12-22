"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from copy import deepcopy

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, Workflow, revcomp
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import chain, molecule, role
import illumina

DMS_LINKER = Segment("microRNA cloning linker-1", "CTGTAGGCACCATCAAT", "r2")
DMS_BLOCK = Segment("terminal dideoxyC", "C", note="/3ddC/: terminal nucleotide lacks 3′ OH")
LINKER_STOCK_BASES = len(DMS_LINKER.top) + len(DMS_BLOCK.top)
# Directly observed in five linker-bearing reads from two SRR815612 spot windows.
P7_READ_THROUGH = "TCGTATGCCGTCTTCTGCTTG"
# Eight bases retained in 37 reads with enough sequence to show this overlap
# and a pre-linker interval compatible with the selected cDNA band.
POST_LINKER_WINDOW = "TCGTATGC"
POST_LINKER_COUNTS = (20, 17)
POST_LINKER_COMPLEMENT = Segment(
    "Observed post-linker interval, complement", revcomp(POST_LINKER_WINDOW), "r2",
    inferred=True, note="RNA-sense reads with 25 upstream bases support this eight-base interval. "
                        "A compatible historical design contains it in both the RT and PCR orders.",
)
RUN_ACCESSION = "SRR815612"
RUN_URL = "https://www.ebi.ac.uk/ena/browser/view/" + RUN_ACCESSION
ORIGINAL_RUN_FILENAME = "TGACCA2July12Fu.txt.gz"
REPLICATE_2_RUN_XML_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=365926&retmode=xml"
)
REPLICATE_2_FILENAME = "TGACCA1une12Yea.txt.gz"
RUN_XML_URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra"
               "&id=SRR815612&rettype=full&retmode=xml")
STORED_READ_BASES = 50
MAX_PREFIX_BEFORE_OBSERVED_LINKER = STORED_READ_BASES - len(DMS_LINKER.top) - len(P7_READ_THROUGH)
SELECTED_CDNA_MIN = 25
RPL33A_WINDOW = Segment("RPL33A internal example", "GGUUCUAAGA",
                       note="Rouskin final Fig. 3a, positions 3–12. Fragment ends remain schematic.")
INGOLIA_2011_PDF = (
    "https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/Ingolia2011.pdf#page=16"
)
# Ingolia 2012 Reagents, terminal DNA block of its spacer-containing RT primer.
INGOLIA_RT_TERMINAL_BLOCK = "TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG"
INGOLIA_POST_LINKER_COMPARATOR = revcomp(INGOLIA_RT_TERMINAL_BLOCK)[len(DMS_LINKER.top):]
assert revcomp(P7_READ_THROUGH) == illumina.P7[:len(P7_READ_THROUGH)]
# Standard Illumina flow-cell ends, drawn inferred. The read-through observation fixes the
# P7 side at the 21 bases oNTI231-like prefix directly after the linker (no index window).
P7_OUTER = Segment("P7 flow-cell sequence, outer part (inferred)", illumina.P7[:len(P7_READ_THROUGH) - len(POST_LINKER_WINDOW)],
                   "r2", inferred=True,
                   note="Standard Illumina P7. The 21 bases directly after the linker are observed in reads; "
                        "the bases beyond them and any index are not.")
P5_SIDE_OUTER = Segment("TruSeq Read 1 site and P5 flow-cell sequence (inferred)", revcomp(illumina.NEBNEXT_UNIVERSAL_PRIMER),
                        "r2", inferred=True,
                        note="Reverse complement of the standard Illumina P5/TruSeq Read 1 primer. The cited Ingolia "
                             "2012 RT primer prints its first 49 bases and its forward PCR primer the P5 tail.")
# RT primer reconstruction for the drawn cDNA (inferred). Rouskin et al. print only the linker.
# 5' block: first 49 bases of the cited Ingolia 2012 RT primer (Reagents), the same block whose
# reverse complement forms the inferred P5-side library end. Spacer order Sp18-CACTCA-Sp18 is
# printed identically in Ingolia 2012 and Ingolia 2011 (oNTI225-Link1). The 21-base block before
# the linker contact is oNTI225-Link1's (Ingolia 2011, p. S2) and is observed as read-through in
# SRR815612; the 2012 primer would instead place a TruSeq adapter there.
INGOLIA_2012_RT_5PRIME = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC"
ONTI225_P7_BLOCK = "CAAGCAGAAGACGGCATACGA"
assert ONTI225_P7_BLOCK == revcomp(P7_READ_THROUGH)
assert revcomp(illumina.NEBNEXT_UNIVERSAL_PRIMER).startswith(INGOLIA_2012_RT_5PRIME)
RT_PRIMER_5PRIME = Segment(
    "RT primer 5′ block (inferred; Ingolia 2012 RT primer bases 1–49)", INGOLIA_2012_RT_5PRIME, "r1",
    inferred=True, note="Cited predecessor's RT primer 5′ block; its reverse complement is the stop-side "
                        "Read 1 site of the library. The Rouskin order is not printed.")
RT_PRIMER_SPACER_1 = Segment("RT-primer internal spacer 1 (inferred)", "[iSp18]", placeholder=True, inferred=True,
                             note="Non-nucleotide spacer in both Ingolia predecessor RT primers.")
RT_PRIMER_MID = Segment("RT-primer inter-spacer bases (inferred)", "CACTCA", inferred=True,
                        note="Printed between the two Sp18 spacers in Ingolia 2011 and 2012.")
RT_PRIMER_SPACER_2 = Segment("RT-primer internal spacer 2 (inferred)", "[iSp18]", placeholder=True, inferred=True,
                             note="Non-nucleotide spacer in both Ingolia predecessor RT primers.")
RT_PRIMER_P7_BLOCK = Segment(
    "RT primer P7 block (inferred; oNTI225-Link1, read-through observed)", ONTI225_P7_BLOCK, "r2",
    inferred=True, note="Ingolia 2011 oNTI225-Link1 terminal block; its reverse complement follows the "
                        "linker in SRR815612 reads. RT versus PCR origin of those read bases is not resolved.")
PARTIAL_LIBRARY_CAPTION = ("Yeast DMS-seq library: Illumina ends inferred from the cited predecessor and standard "
                           "flow-cell sequences; study-specific primers and index unassigned")
PCR_PRIMER_EXCEPTIONS = {
    "library_pcr": (
        "Rouskin final Library Generation describes 8–10 cycles with Illumina adapter primers "
        "after CircLigase. The cited Ingolia Reagents give primer orders for the predecessor. "
          "Ingolia 2011 gives an older compatible linker-side RT and PCR sequence. "
          "The selected yeast DMS-seq primer orders and their sites on the circle remain open."
    ),
}


TITLE = 'DMS-seq — in-vivo RNA structure probing'
NOTES = '01_dms_seq.html'
SOURCE = ('<a href="https://doi.org/10.1038/nature12894">Rouskin et al., Nature (2014)</a>, '
          'Figure 1a and Library Generation. Cited library method '
          '<a href="https://doi.org/10.1038/nprot.2012.086">Ingolia et al. (2012)</a>, Reagents and steps 45–46.')
SUMMARY = 'DMS marks solvent-accessible A and C in living cells; reverse-transcriptase termination sites report nucleotide accessibility after adapter ligation and cDNA circularization.'
CAVEAT = ("The graph follows the source yeast in-vivo 30 °C branch: DMS probing precedes "
          "quenching, RNA extraction and poly(A) selection. Refolded/denatured controls and "
          "mammalian preparations are separate source conditions. Figure 1a labels the selections "
          "60–70 bp for fragments and 25–45 bp for inserts. The final published Library Generation "
          "Methods specify the same ranges in nucleotides, with the cDNA size measured above the RT "
          "primer. The associated manuscript gives wider intervals. Exact RT/PCR primer orders remain open.")
FINAL_LIBRARY = Construct((P7_OUTER,
                           POST_LINKER_COMPLEMENT,
                           Segment('Linker complement', revcomp(DMS_LINKER.top), 'r2', inferred=True),
                           role('DMS-stop cDNA'), P5_SIDE_OUTER), name='DMS-seq library')
FINAL_CAPTION = 'Role-level PCR product; linker-1 is source-published; selected PCR and sequencing-primer geometry remains unverified.'
SEQ_PRIMERS = ()
READ_LENGTHS = None
SEQUENCING_INTRO = ''
SEQUENCING_ENDING = (
    "The defining experiment sequenced RT-termination libraries on an Illumina HiSeq 2000."
)
SEQUENCING_UNAVAILABLE = 'PCR and sequencing-primer geometry is not assigned in this role-level model.'

def oligos():
    return ('microRNA cloning linker-1 — 5′-/5rApp/CTGTAGGCACCATCAAT/3ddC/-3′',)

def workflow() -> Workflow:
    return chain(molecule("cells for in-vivo probing", (role("native cellular RNA structure"),)), (
        ("Probe accessible A and C with DMS",
         molecule("DMS-modified RNA", (role("RNA"), role("methylated exposed A/C"))),
         "Parallel in-vivo, refolded in-vitro and denatured samples separate cellular structure from intrinsic reactivity."),
        ("Quench and extract poly(A)-selected DMS-modified RNA",
         molecule("DMS-modified mRNA", (role("poly(A)-selected modified RNA"),)),
         "In-vivo probing occurs before RNA extraction; in-vitro controls are separate preparations."),
        ("Fragment with Zn²⁺, select 60–70 nt, and repair 3′ phosphates",
         molecule("end-repaired DMS RNA fragment", (role("60–70-nt modified RNA"), role("3-prime hydroxyl"))),
         "T4 PNK resolves the 3′ phosphates left by chemical fragmentation."),
        ("Ligate preadenylated cloning linker-1",
         molecule("linker-ligated DMS RNA", (role("modified RNA fragment"), DMS_LINKER, DMS_BLOCK),
                  junctions=(("modified RNA fragment", "microRNA cloning linker-1", "Rnl2tr K227Q ligation"),)),
         "The linker is 5′ preadenylated and 3′ ddC-blocked, so ligation proceeds without ATP."),
        ("Reverse-transcribe and isolate prematurely terminated cDNA",
         molecule("DMS-stop cDNA", (role("adapter-primed cDNA ending before modified A/C"),)),
         "A gel band 25–45 nt above RT-primer size enriches SuperScript III termination products."),
        ("Circularize cDNA and add Illumina adapters by PCR",
         molecule("DMS-seq library", tuple(FINAL_LIBRARY)),
         "CircLigase precedes eight to ten PCR cycles and HiSeq 2000 sequencing."),
    ))



DMS_METHODS = (
    "Rouskin et al. 2014 final Nature reprint, Methods: DMS Modifications and Library "
    "Generation; associated manuscript PMC3966492 for source comparison"
)


def _gel(graph, identifier, template, label, retained_state, excluded_label, *, excluded_state=None):
    gel = graph.input(identifier + "_gel", label, MaterialKind.SELECTION, source=DMS_METHODS)
    kept = graph.product(identifier + "_product", label + " retained fraction", MaterialKind.MOLECULAR,
                         state=retained_state)
    excluded = graph.product(identifier + "_excluded", excluded_label, MaterialKind.WASTE,
                             state=excluded_state)
    graph.react(identifier, label, StepKind.SELECTION,
                ((template, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (kept, excluded),
                changes_molecule=False, source=DMS_METHODS)
    graph.discard(excluded, "physically excluded when the selected gel slice is recovered")
    return kept


def _recover_rna_band(graph, identifier, band):
    elution = graph.input(identifier + "_elution_buffer", "Water for crushed gel-slice elution",
                          MaterialKind.CONDITION, source=DMS_METHODS)
    eluate = graph.product(identifier + "_eluate", "RNA eluted from the selected gel slice",
                           MaterialKind.MOLECULAR, state=band.state)
    residual = graph.product(identifier + "_gel_residue", "Spent gel material", MaterialKind.WASTE)
    graph.react(identifier + "_elute", "Elute the RNA from the crushed gel slice", StepKind.EXTRACTION,
                ((band, InputRole.TEMPLATE), (elution, InputRole.CONDITION)), (eluate, residual),
                changes_molecule=False, source=DMS_METHODS)
    graph.discard(residual, "excluded during recovery of the RNA eluate")

    reagents = graph.input(identifier + "_precipitation_reagents", "Sodium acetate, GlycoBlue and ethanol",
                           MaterialKind.SELECTION, source=DMS_METHODS)
    recovered = graph.product(identifier + "_recovered", "Precipitated and resuspended RNA",
                              MaterialKind.MOLECULAR, state=band.state)
    supernatant = graph.product(identifier + "_supernatant", "RNA precipitation supernatant", MaterialKind.WASTE)
    graph.react(identifier + "_precipitate", "Precipitate and resuspend the RNA", StepKind.CLEANUP,
                ((eluate, InputRole.TEMPLATE), (reagents, InputRole.SELECTION)), (recovered, supernatant),
                changes_molecule=False, source=DMS_METHODS)
    graph.discard(supernatant, "removed during precipitation recovery")
    return recovered


def linker_reagent():
    sc = Scene()
    sc.strand("adapter", [DMS_LINKER, DMS_BLOCK], label="microRNA cloning linker-1",
              mod5="rApp", mod3="ddC (blocked)")
    sc.ligation_end("adapter", DMS_LINKER.name, kind="single-strand", polarity="5-prime",
                    owner="adapter")
    return sc


def dms_ligation_geometry(donor, acceptor):
    return AdapterLigationGeometry.known("single-strand", donor, acceptor,
        statement="Rouskin2014 Library Generation: 3′ dephosphorylation then ligation to /5rApp/ linker-1 "
                  "with Rnl2tr K227Q; linker terminates in /3ddC/.")


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    cells = graph.input("input", "exponentially growing yeast cells (in-vivo 30 °C branch)",
                         MaterialKind.BIOLOGICAL, primary=True,
                         state=molecule("cells before probing", (role("cellular RNA structures"),)))
    dms = graph.input("probe_condition", "300–600 µL DMS in 15 mL yeast culture; 2–4 min at 30 °C",
                       MaterialKind.CONDITION, source=DMS_METHODS)
    probed = graph.product("probe_product", "DMS-probed cells", MaterialKind.BIOLOGICAL,
                           state=molecule("probed cells", (role("RNA with DMS-modified exposed A/C"),)))
    graph.react("probe", "Probe exposed A/C inside living cells", StepKind.CHEMICAL_CONVERSION,
                ((cells, InputRole.TEMPLATE), (dms, InputRole.CONDITION)), (probed,))
    recovery = graph.input("rna_recovery", "BME/isoamyl-alcohol quench, cold washes, hot acid phenol and poly(A)+ Dynal beads",
                            MaterialKind.CONDITION, source=DMS_METHODS)
    mrna = graph.product("mrna", "poly(A)-selected DMS-modified mRNA", MaterialKind.MOLECULAR,
                         state=molecule("modified mRNA", (role("DMS-modified poly(A) RNA"),)))
    removed = graph.product("rna_recovery_waste", "cell debris and fractions excluded during extraction/poly(A) selection",
                            MaterialKind.WASTE)
    graph.react("recover_rna", "Quench, extract RNA and select poly(A) mRNA", StepKind.EXTRACTION,
                ((probed, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (mrna, removed))
    graph.discard(removed, "removed by source extraction and poly(A)-selection procedures")
    zinc = graph.input("fragment_condition", "95 °C denature 2 min; Ambion Zn²⁺ fragmentation buffer, 95 °C 2 min",
                        MaterialKind.CONDITION, source=DMS_METHODS)
    fragments = graph.product("fragment_product", "randomly fragmented modified RNA", MaterialKind.MOLECULAR,
                              state=molecule("RNA fragments", (role("RNA upstream flank"), RPL33A_WINDOW,
                                                               role("RNA downstream flank with 3′ phosphate"))))
    graph.react("fragment", "Fragment the selected DMS-modified mRNA", StepKind.FRAGMENTATION,
                ((mrna, InputRole.TEMPLATE), (zinc, InputRole.CONDITION)), (fragments,))
    stop = graph.input("fragment_stop_solution", "Commercial RNA fragmentation Stop solution and immediate chill",
                       MaterialKind.CONDITION, source=DMS_METHODS)
    stopped = graph.product("stopped_fragments", "Quenched RNA fragmentation mixture",
                            MaterialKind.MOLECULAR, state=fragments.state)
    graph.react("stop_fragmentation", "Stop RNA fragmentation and chill", StepKind.QUENCHING,
                ((fragments, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped,),
                changes_molecule=False, source=DMS_METHODS)
    rna_band = _gel(graph, "rna_size", stopped, "10% TBU PAGE: select 60–70-nt RNA",
                    stopped.state, "RNA outside the 60–70-nt gel fraction")
    selected = _recover_rna_band(graph, "rna_size", rna_band)
    pnk = graph.input("repair_enzyme", "T4 PNK in 1× PNK buffer, 37 °C 1 h, no ATP addition specified",
                       MaterialKind.CATALYST, source=DMS_METHODS)
    rnase_inhibitor = graph.input("repair_rnase_inhibitor", "SUPERase Inhibitor in the PNK reaction",
                                  MaterialKind.CONDITION, source=DMS_METHODS)
    rna_end = role("unassigned RNA fragment 3′ end")
    rna_parts = (role("RNA upstream flank"), RPL33A_WINDOW, rna_end)
    ready = Scene()
    ready.strand("RNA", rna_parts, label="Representative RNA acceptor", mod3="OH")
    ready.ligation_end("RNA", rna_end.name, kind="single-strand", polarity="3-prime", owner="substrate")
    repaired = graph.product("repair_product", "3′-dephosphorylated modified RNA", MaterialKind.MOLECULAR,
                             state=ready)
    graph.react("repair", "Remove fragmentation-derived RNA 3′ phosphates", StepKind.DEPHOSPHORYLATION,
                ((selected, InputRole.TEMPLATE), (pnk, InputRole.CATALYST),
                 (rnase_inhibitor, InputRole.CONDITION)), (repaired,))
    adapter = graph.input("ligate_adapter", "1 µg /5rApp/ linker-1 /3ddC/", MaterialKind.ADAPTER,
                           state=linker_reagent(), source=DMS_METHODS)
    ligase = graph.input("ligate_ligase", "T4 RNA ligase 2 truncated K227Q; DTT, PEG, ligase2 buffer; RT 1.5 h",
                          MaterialKind.CATALYST, source=DMS_METHODS)
    tagged_state = Scene()
    linker = adapter.state.strands["adapter"]
    tagged_state.strand("tagged RNA", [*rna_parts, *linker.segs], label="RNA with DNA linker",
                        mod3=linker.mod3)
    tagged_state.junction("tagged RNA", rna_end.name, DMS_LINKER.name, "RNA-linker ligation")
    tagged = graph.product("ligate_product", "linker-ligated DMS RNA", MaterialKind.MOLECULAR, state=tagged_state)
    graph.react("ligate", "Linker-1 joins the RNA 3′ end", StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (tagged,), geometry=dms_ligation_geometry(adapter.state, repaired.state),
                reason="The published method adds the linker and ligation reagents directly to the repaired RNA.")
    tagged_band = _gel(graph, "ligation_gel", tagged, "The 10% TBU PAGE fraction retains linker-tagged RNA",
                       tagged_state, "unligated excess linker and RNA outside the recovered band")
    purified = _recover_rna_band(graph, "ligation_gel", tagged_band)
    primer = graph.input("rt_primer", "DMS-seq RT primer, inferred from Ingolia 2012/2011 predecessors and read-through",
                          MaterialKind.OLIGO, source=DMS_METHODS)
    enzyme = graph.input("rt_enzyme", "SuperScript III, 20 µL reaction at 52 °C", MaterialKind.CATALYST,
                          source=DMS_METHODS)
    linker_contact = Segment("Inferred RT primer contact", revcomp(DMS_LINKER.top), inferred=True)
    reference = deepcopy(purified.state)
    template = next(iter(reference.strands))
    reference.anneal("reference RT primer", [linker_contact], to=template,
                     pair=(linker_contact.name, DMS_LINKER.name))
    cdna_parts = (RT_PRIMER_5PRIME, RT_PRIMER_SPACER_1, RT_PRIMER_MID, RT_PRIMER_SPACER_2,
                  RT_PRIMER_P7_BLOCK,
                  linker_contact,
                  Segment("Antisense cDNA terminating at a DMS-dependent stop", "N" * SELECTED_CDNA_MIN,
                          placeholder=True, note="Representative width at the selection limit. "
                          "The selected extension spans 25–45 nt above the primer."))
    cdna_state = Scene()
    cdna_state.strand("cdna", cdna_parts, label="stop-defined single-strand cDNA", mod5="P", mod3="OH")
    rt_mixture = deepcopy(purified.state)
    rt_mixture.strand("cdna", cdna_parts, label="New stop-defined cDNA", mod5="P", mod3="OH")
    rt_mixture.note("cdna", "Schematic first strand. The original RNA–DNA-linker template "
                    "is shown separately; hybrid occupancy is unassigned.")
    cdna = graph.product("rt_product", "Stop cDNA and input RNA–DNA-linker template",
                         MaterialKind.MOLECULAR, state=rt_mixture)
    graph.react("rt", "New stop-defined cDNA is present alongside the tagged RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((purified, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (cdna,))
    graph.annotate(DetailView("rt", "INFERRED — linker-complementary RT contact",
                             "The cited Ingolia primer ends with this complement to the same "
                             "published linker. This local reference leaves the selected "
                             "Rouskin primer order and its extent open.", state=reference))
    short = _gel(graph, "cdna_size", cdna, "Gel selection retains cDNA 25–45 nt longer than the RT primer",
                  cdna_state, "RNA–DNA-linker template and other material outside the cDNA band",
                  excluded_state=purified.state)
    recovery = graph.input("cdna_recovery_condition", "Recovery from the selected cDNA gel band",
                           MaterialKind.SELECTION, source=DMS_METHODS)
    recovered = graph.product("recovered_stop_cdna", "Extracted truncated cDNA for circularization",
                              MaterialKind.MOLECULAR, state=short.state)
    residual = graph.product("cdna_band_remainder", "Gel and residual material outside the recovered cDNA",
                             MaterialKind.MOLECULAR)
    graph.react("recover_stop_cdna", "Extract the selected stop products from the excised gel",
                StepKind.CLEANUP, ((short, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
                (recovered, residual), changes_molecule=False, source=DMS_METHODS)
    graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                 "Detailed recovery chemistry and excluded component fates remain open."))
    strand = recovered.state.strands["cdna"]
    circ = graph.input("circle_enzyme", "CircLigase (Epicentre)", MaterialKind.CATALYST, source=DMS_METHODS)
    circle = graph.product("circle_product", "covalently closed DMS-stop cDNA",
                            MaterialKind.MOLECULAR,
                            state=circularize_ssdna(Construct(strand.segs), five_prime_phosphate=strand.mod5 == "P"))
    graph.react("circle", "Join the selected first strand’s 3′ OH and 5′ phosphate", StepKind.CIRCULARIZATION,
                ((recovered, InputRole.TEMPLATE), (circ, InputRole.CATALYST)), (circle,),
                geometry=CircularizationGeometry.known("single-strand intramolecular ligation",
                    statement="Rouskin Figure 1a and Library Generation show direct closure of the selected "
                    "first strand with CircLigase. The cited Ingolia Reagents and Steps 45–46 identify the "
                    "5′-phosphorylated primer and first-strand closure. The drawn primer bases are inferred from those predecessors and the read-through; the Rouskin order is not printed."))
    forward = graph.input("library_forward", "DMS-seq library forward PCR primer (member unassigned)", MaterialKind.OLIGO)
    reverse = graph.input("library_reverse", "DMS-seq library reverse PCR primer (indexing unassigned)", MaterialKind.OLIGO)
    polymerase = graph.input("library_polymerase", "DMS-seq library PCR mix (identity unassigned)", MaterialKind.CATALYST)
    linker_interval, stop_insert = circle.state.linear.segments[-2:]
    parts = (
        P7_OUTER,
        POST_LINKER_COMPLEMENT,
        linker_interval,
        stop_insert,
        P5_SIDE_OUTER,
    )
    product = Scene.duplex(parts, label="Selected-library model, Illumina ends inferred")
    product.mark("bottom", stop_insert.name + "'", "← Read 1 from the stop toward the linker")
    library = graph.product("library_library", "DMS-seq Illumina sequencing library",
                            MaterialKind.LIBRARY, state=product, inferred=True,
                            source=DMS_METHODS + "; SRR815612 spots 1–4096, selected-band-compatible overlap")
    residual_circle = graph.product(
        "pcr_original_circles", "Possible remaining original cDNA circles",
        MaterialKind.MOLECULAR, state=circle.state,
    )
    graph.react("library_pcr", "Amplify the selected cDNA and add Illumina adapter sequences", StepKind.PCR,
                ((circle, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (library, residual_circle), geometry=PCRGeometry.unavailable(circle.state,
                    reason="The study-specific PCR primer orders are not printed, and the drawn RT primer "
                           "and its spacer-interrupted circle are inferred, so landing sites stay unverified."))
    graph.mark_terminal(Terminal(
        residual_circle.id, Disposition.UNRESOLVED,
        "PCR can copy the circle. Its later recovery and the fates of other PCR products remain open.",
    ))
    run_source = "Rouskin final Sequencing and sequence alignment; GEO GSM1115749; ENA SRX261045/SRR815612"
    platform = graph.input("hiseq_2000", "Illumina HiSeq 2000", MaterialKind.CONDITION,
                           source=run_source)
    loaded = graph.product("library_submitted", "In-vivo yeast library at acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "The retained library reaches HiSeq 2000", StepKind.GENERIC,
                ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)), (loaded,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", loaded.id), run_source)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=("Read 1",), read_uses={"Read 1": "include"},
        deposited_reads=(DepositedReadLayout(RUN_ACCESSION, (("Read 1", STORED_READ_BASES),), RUN_URL),),
        limitation="The deposited read count and length describe the stored sequence. "
                   "The original acquisition cycles, index read, occupied primer site and "
                   "complete physical library ends remain open."))
    graph.declare_reviewed_scope(("input", "probe_condition", "probe", "rna_recovery", "recover_rna", "fragment_condition", "fragment",
        "fragment_stop_solution", "stop_fragmentation", "rna_size_gel", "rna_size",
        "rna_size_elution_buffer", "rna_size_elute", "rna_size_precipitation_reagents", "rna_size_precipitate",
        "repair_enzyme", rnase_inhibitor.id, "repair", "ligate_adapter", "ligate_ligase", "ligate",
        "ligation_gel_gel", "ligation_gel",
        "ligation_gel_elution_buffer", "ligation_gel_elute", "ligation_gel_precipitation_reagents", "ligation_gel_precipitate",
        "rt_primer", "rt_enzyme", "rt", "cdna_size_gel", "cdna_size", "cdna_recovery_condition", "recover_stop_cdna", "circle_enzyme", "circle", "library_forward", "library_reverse",
        "library_polymerase", "library_pcr", "library_library"), DMS_METHODS)
    return graph.require_publishable()
