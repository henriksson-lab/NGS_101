"""Source-owned DRIP-seq declaration for Ginno et al.2012.

The later2019 DRIP/DRIPc protocol supplies no reaction choices to this graph.
"""
import seqprimers as sp
from chemdraw import Scene,Segment,revcomp
from restriction import ECORI
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (DepositedReadLayout,Highlight,InputRole,MaterialKind,ProtocolGraph,
                            Disposition,SequencingPlan,StepKind,Terminal)
from protocol_model import role

TITLE="DRIP-seq — DNA:RNA immunoprecipitation sequencing"
NOTES="01_drip_seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1016/j.molcel.2012.01.017">'
        'Ginno et al., Molecular Cell (2012)</a>; Experimental Procedures, '
        'Genome-wide R-loop profiling using DRIP-seq and DRIVE-seq.')
MEDIP_REFERENCE = ("Ginno et al. 2012, Genome-wide R-loop profiling, citing "
                   "Weber et al. 2005, doi:10.1038/ng1598, Methods: MeDIP. "
                   "DRIP substitutes S9.6 and omits denaturation.")
SUMMARY = ("The view starts with extracted nucleic acid that retains RNA:DNA hybrids. "
           "Restriction digestion and S9.6 capture precede sonication. The earlier "
           "restriction-enzyme contact does not assign the later sonicated library ends.")
CAVEAT = ("Immunoprecipitation retains the RNA:DNA hybrid. Its subsequent RNA fate "
          "and final library ends and index remain unassigned. The EcoRI example is a "
          "local digest substrate at an unspecified locus. The 2019 workflow is separate.")
FINAL_LIBRARY=None
SEQ_PRIMERS=()
FINAL_CAPTION="2012 barcoded-adaptor DNA library; molecular ends and lengths remain unassigned."
SEQUENCING_INTRO = ("Two NT2 DRIP-seq runs in the original submission SRA048940 contain one "
                    "application read per spot. Instrument cycles, index acquisition and native "
                    "primer assignments remain unassigned.")
DEPOSITED_READS = tuple(
    DepositedReadLayout(run, (("Read 1", length),),
                        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={run}&rettype=full&retmode=xml")
    for run, length in (("SRR393964", 41), ("SRR393965", 58))
)
READ_LENGTHS=None
SEQUENCING_ENDING=SEQUENCING_INTRO
READ_SPECS = (sp.read_spec("Read 1", None, "DNA from captured hybrids in the matched single-read runs", "include"),)
READ_SPECS_NOTE = ("The source reports barcoded Illumina adaptors, with physical barcode "
                   "width and acquired index roles unassigned. The EcoRI recognition duplex "
                   "belongs to the earlier restriction reaction, upstream of sonication.")
SEQUENCING_UNAVAILABLE=""  # No fictitious final Construct is supplied to the primer diagram.


def rloop_scene(*, ecori_uncut=False, ecori_cut=False):
    """Three source-described components; no sequence or molecular length is assigned.

    The paired role tokens identify the hybrid relationship rather than claiming
    base-resolved pairing. The displaced DNA is a separate strand in the assembly.
    """
    sc=Scene()
    sc.strand("template DNA",[role("DNA in RNA:DNA hybrid")],label="hybrid template DNA")
    sc.anneal("hybrid RNA",[role("RNA in RNA:DNA hybrid")],to="template DNA",
        pair=("RNA in RNA:DNA hybrid","DNA in RNA:DNA hybrid"),
        unpaired=("RNA in RNA:DNA hybrid",),label="hybrid RNA (bases unassigned)")
    sc.strand("displaced DNA",[role("displaced single-stranded DNA")],label="displaced DNA")
    sc.note("hybrid RNA","S9.6 recognizes the RNA:DNA hybrid; capture does not remove RNA")
    if ecori_uncut:
        site = Segment("EcoRI recognition site", ECORI.site)
        partner = Segment("Complementary EcoRI site", revcomp(site.top))
        sc.strand("EcoRI substrate top", [site], label="Representative uncut duplex window outside the hybrid")
        sc.anneal("EcoRI substrate bottom", [partner], to="EcoRI substrate top",
                  pair=(partner.name, site.name), label="Complementary local DNA")
    if ecori_cut:
        tip = Segment("EcoRI 5′ overhang", ECORI.overhang)
        boundary = Segment("Paired portion of EcoRI site", ECORI.site[ECORI.bottom_cut:])
        sc.strand("EcoRI cut top", [tip, boundary, Segment("Genomic flank", "XXXXXX", placeholder=True)],
                  label="Representative EcoRI-cut DNA end outside the hybrid", mod5="P")
        sc.anneal("EcoRI cut bottom",
                  [Segment("Complementary flank", "xxxxxx", placeholder=True), Segment("Paired base", revcomp(boundary.top))],
                  to="EcoRI cut top", pair=("Paired base", boundary.name), mod3="OH")
        sc.overhang("EcoRI cut top", tip.name, polarity=ECORI.end)
    return sc


def recovered_material():
    sc=Scene()
    sc.strand("DNA population",[role("recovered hybrid-associated DNA")],
              label="DNA fragments; lengths and ends unassigned")
    sc.strand("RNA component",[role("co-captured RNA; physical persistence and hybrid integrity unresolved")],
              label="RNA component retained in model scope; subsequent fate unresolved")
    return sc


def unknown_library(selected, donor):
    sc = Scene()
    sc.strand("sequencing library DNA", selected.strands["DNA population"].segs,
              label="Reported adapter-bearing DNA with retained sonicated interior")
    sc.strand("ligated adaptor region", donor.strands["Illumina adaptor stock"].segs,
              label="Barcoded Illumina adaptor; physical connection unassigned")
    sc.note("ligated adaptor region", "The source reports ligation, but occupied DNA ends, "
            "barcode position and seals remain open.")
    sc.strand("RNA component", selected.strands["RNA component"].segs,
              label="Independent possible RNA carryover; final recovery unresolved")
    return sc



def oligos():
    return ()


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    sample=g.input("rloop_chromatin","Ntera2 cells containing genomic R-loop nucleic acids",
        MaterialKind.BIOLOGICAL,state=rloop_scene(),primary=True)
    extraction=g.input("gentle_extraction","SDS/proteinase K37°C; phenol–chloroform; ethanol precipitation",
        MaterialKind.CONDITION)
    extracted=g.product("extracted_nucleic_acid","gently extracted R-loop-containing nucleic acid",
        MaterialKind.MOLECULAR,state=rloop_scene(ecori_uncut=True))
    g.react("extract","Gently extract nucleic acid",StepKind.EXTRACTION,
        ((sample,InputRole.TEMPLATE),(extraction,InputRole.CONDITION)),(extracted,))
    enzymes=g.input("restriction_cocktail","HindIII, EcoRI, BsrGI, XbaI and SspI",MaterialKind.CATALYST)
    digest=g.product("restriction_fragments","restriction-fragmented RNA:DNA-hybrid material",
        MaterialKind.MOLECULAR,state=rloop_scene(ecori_cut=True))
    g.react("restriction_digest","Restriction-fragment genomic DNA while preserving hybrid capture substrate",
        StepKind.DIGESTION,((extracted,InputRole.TEMPLATE),(enzymes,InputRole.CATALYST)),(digest,))
    antibody = g.input("s96_antibody", "S9.6 antibody", MaterialKind.MOLECULAR)
    antibody_mix = g.product("antibody_mix", "RNA:DNA hybrid and S9.6 incubation mixture",
                             MaterialKind.MOLECULAR, state=digest.state)
    g.react("bind_s96", "Incubate the undenatured restriction digest with S9.6",
            StepKind.BINDING, ((digest, InputRole.TEMPLATE), (antibody, InputRole.STRUCTURAL)),
            (antibody_mix,))
    capture_support = g.input("capture_beads", "MeDIP anti-mouse IgG magnetic bead support",
                              MaterialKind.SELECTION, inferred=True, source=MEDIP_REFERENCE)
    captured=g.product("captured_rloops","S9.6-captured RNA:DNA hybrids with displaced DNA",
        MaterialKind.MOLECULAR,state=digest.state)
    rejected=g.product("uncaptured_nucleic_acid","nucleic acid not retained by S9.6 immunoprecipitation",
        MaterialKind.WASTE)
    g.react("immunoprecipitate","Immunoprecipitate RNA:DNA hybrids without denaturation",
        StepKind.AFFINITY_CAPTURE,((antibody_mix,InputRole.TEMPLATE),
        (capture_support,InputRole.SELECTION)),(captured,rejected))
    g.discard(rejected,"non-retained material is excluded by the immunoprecipitation separation; detailed genomic-IP washes remain unassigned")
    wash_buffer = g.input("capture_wash_buffer", "MeDIP IP wash buffer",
                           MaterialKind.CONDITION, inferred=True, source=MEDIP_REFERENCE)
    washed = g.product("washed_rloops", "Washed S9.6 capture fraction", MaterialKind.MOLECULAR,
                       state=captured.state, inferred=True, source=MEDIP_REFERENCE)
    washes = g.product("capture_washes", "Removed IP washes", MaterialKind.WASTE)
    g.react("wash_capture", "INFERRED — wash the retained beads three times following the cited MeDIP method",
            StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
            (washed, washes), changes_molecule=False, source=MEDIP_REFERENCE)
    g.discard(washes, "Physical wash fraction separated from the bead-associated material.")

    protease = g.input("recovery_protease", "Proteinase K for post-IP recovery",
                         MaterialKind.CATALYST, inferred=True, source=MEDIP_REFERENCE)
    digested = g.product("digested_capture", "Deproteinized captured nucleic acids",
                         MaterialKind.MOLECULAR, state=recovered_material(),
                         inferred=True, source=MEDIP_REFERENCE)
    g.react("deproteinize_capture", "INFERRED — digest capture-associated protein",
            StepKind.DEPROTEINIZATION, ((washed, InputRole.TEMPLATE), (protease, InputRole.CATALYST)),
            (digested,), source=MEDIP_REFERENCE)
    extraction = g.input("recovery_workup", "Phenol–chloroform extraction and ethanol precipitation",
                         MaterialKind.SELECTION, inferred=True, source=MEDIP_REFERENCE)
    recovered = g.product("recovered_capture", "Recovered captured nucleic acids",
                          MaterialKind.MOLECULAR, state=digested.state,
                          inferred=True, source=MEDIP_REFERENCE)
    recovery_waste = g.product("recovery_waste", "Removed workup fractions", MaterialKind.WASTE)
    g.react("recover_capture", "INFERRED — recover the captured nucleic acid fraction",
            StepKind.CLEANUP, ((digested, InputRole.TEMPLATE), (extraction, InputRole.SELECTION)),
            (recovered, recovery_waste), changes_molecule=False, source=MEDIP_REFERENCE)
    g.discard(recovery_waste, "Physical workup fractions; RNA carryover remains unassigned.")
    assay_source = "Ginno et al. 2012, Genome-wide R-loop profiling, PMC3319272 JATS line 113"
    retained = g.product("capture_for_library", "Recovered capture stock for library production",
                         MaterialKind.MOLECULAR, state=recovered.state)
    assay = g.product("capture_validation_sample", "Separate captured-material qPCR sample",
                      MaterialKind.QC, state=recovered.state)
    g.react("allocate_capture_qc", "Reserve an analytical sample to check enrichment",
            StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (retained, assay),
            changes_molecule=False, source=assay_source)
    qpcr = g.input("capture_qpcr_assay", "Reported enrichment-validation qPCR",
                   MaterialKind.CONDITION, source=assay_source)
    report = g.product("capture_qpcr_result", "Enrichment-validation result", MaterialKind.QC)
    g.react("assess_capture_qc", "Check enrichment in the separate analytical sample",
            StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (qpcr, InputRole.CONDITION)),
            (report,), changes_molecule=False, source=assay_source)
    g.mark_terminal(Terminal(report.id, Disposition.QC,
                             "Analytical validation; primer orders and aliquot size are unassigned."))
    g.declare_reviewed_scope(("allocate_capture_qc", qpcr.id, "assess_capture_qc"), assay_source)
    library_source = "Ginno et al. 2012, Genome-wide R-loop profiling, PMC3319272 JATS line 113"
    sonication=g.input("sonication","post-pull-down sonication condition (settings unassigned)",
                       MaterialKind.CONDITION, source=library_source)
    sonicated = Scene()
    sonicated.strand("DNA population", [role("fragments of the recovered hybrid-associated DNA")],
                     label="Sonicated DNA fragments; terminal geometry unassigned")
    carried_rna = retained.state.strands["RNA component"]
    sonicated.strand("RNA component", carried_rna.segs,
                     label="Possible continued RNA or its fragments; fate unassigned")
    fragmented=g.product("captured_dna_fragments","sonicated captured material; RNA fate unresolved",
        MaterialKind.MOLECULAR,state=sonicated)
    g.react("fragment_captured_dna","Sonicate the pulled-down material",StepKind.FRAGMENTATION,
        ((retained,InputRole.TEMPLATE),(sonication,InputRole.CONDITION)),(fragmented,),source=library_source)
    size_rule=g.input("size_selection","physical size selection; numeric window unassigned",MaterialKind.SELECTION)
    selected=g.product("size_selected_dna","size-selected hybrid-associated material",
        MaterialKind.MOLECULAR,state=fragmented.state)
    off_size=g.product("out_of_range_fragments","material outside the physically selected size fraction",MaterialKind.WASTE)
    g.react("select_size","Size-select the sonicated material",StepKind.SELECTION,
        ((fragmented,InputRole.TEMPLATE),(size_rule,InputRole.SELECTION)),(selected,off_size),changes_molecule=False)
    g.discard(off_size,"material outside the recovered size fraction is not retained; numeric cutoffs are unassigned")
    adapter_view = Scene()
    adapter_view.strand("Illumina adaptor stock", [role("barcoded adaptor strands and ends unassigned")])
    adapters=g.input("library_adapters","2012 Illumina barcoded adaptors",
        MaterialKind.ADAPTER,state=adapter_view,source=library_source)
    ligase=g.input("dna_ligase","adaptor-ligation activity (enzyme formulation unassigned)",MaterialKind.CATALYST)
    library=g.product("sequencing_library","2012 DRIP-seq DNA-fragment sequencing library",
        MaterialKind.LIBRARY,state=unknown_library(selected.state, adapters.state))
    g.react("adapter_ligation","Ligate the source-named barcoded Illumina adaptors",StepKind.LIGATION,
        ((selected,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
        (library,),source=library_source,geometry=AdapterLigationGeometry.unavailable(
            "The Methods separately process captured material and the input DNA control. This route carries the selected sonicated DRIP "
            "material into ligation. The earlier digestion sites do not identify the later "
            "ligation-ready ends. The exact adaptor stock, RNA carryover and sealed junction remain open.",
            selected.state, adapters.state))
    g.sequence(library, SequencingPlan(limitation=SEQUENCING_INTRO, acquisition="unspecified",
                                       deposited_reads=DEPOSITED_READS))
    g.annotate(Highlight("restriction_digest", "Representative EcoRI substrate and cut end",
        "EcoRI is one of the source's five enzymes. The input shows the intact GAATTC recognition duplex outside the RNA:DNA hybrid. Its cleavage produces the illustrated 5′ AATT overhang. Its genomic locus and survival during later sonication are unassigned."))
    g.annotate(Highlight("immunoprecipitate","Control samples are separate libraries",
        "The2012 Methods process RNaseH-pretreated material and input DNA as parallel controls. Their sequencing is not a fate of the captured experimental hybrid population. FigS5A's agaroseA/G experiment is an in-vitro validation, not an independently established genomic-IP bead recipe."))
    g.annotate(Highlight("adapter_ligation","RNA fate is an unresolved boundary",
        "Capture preserves the hybrid in this graph. Subsequent RNA fate, DNA-end processing and complete library structure remain unassigned; the2019 protocol is not represented as2012 chemistry."))
    g.declare_reviewed_scope(("rloop_chromatin","gentle_extraction","extract","restriction_cocktail",
        "restriction_digest","s96_antibody","bind_s96","capture_beads","immunoprecipitate",
        "capture_wash_buffer","wash_capture","recovery_protease","deproteinize_capture",
        "recovery_workup","recover_capture","sonication",
        "fragment_captured_dna","size_selection","select_size",
        "library_adapters","dna_ligase","adapter_ligation","sequencing_library"),SOURCE)
    return g.require_publishable()
