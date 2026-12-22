"""Source-owned DRIP-seq declaration for Ginno et al.2012.

The later2019 DRIP/DRIPc protocol supplies no reaction choices to this graph.
"""
from dataclasses import replace

import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from restriction import ECORI
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P7_RC, PE_PCR_PRIMER_2, PE_READ2_ARM, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DepositedReadLayout,DetailView,Highlight,InputRole,MaterialKind,ProtocolGraph,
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
READ_EVIDENCE = "Original NT2 DRIP-seq ENA reads SRR393964 and SRR393965; SRA048940."
COMPARATOR = "Wong, Jin and Moqtaderi, Current Protocols in Molecular Biology (2013), doi:10.1002/0471142727.mb0711s101, Table 7.11.1."
LIBRARY_SCOPE = ("Inferred legacy Illumina PE candidate from the barcode-phased archived read-through "
                 "and the published inline-barcode Y-adapter comparator. Actual stock and processing remain open.")
DRIP_BARCODE = "CACAGT"
CONTROL_BARCODE = "ATGGCT"
READ_THROUGH_ARM = revcomp(PE_READ2_ARM)
READ_THROUGH_FINISHED = revcomp(PE_READ2_PRIMER)
GENOMIC_DNA = Segment("Selected sonicated DNA fragment", "X" * 24, placeholder=True,
                      note="Schematic width; fragment length and sequence vary.")
BARCODE = feature("drip_barcode", "sample_index", "fixed", note="CACAGT is the reported NT2 DRIP barcode.")
SEQ_PRIMERS = (
    sp.custom("Read 1", "Candidate legacy PE Read 1 footprint", TRUSEQ_READ1,
              f"{COMPARATOR} and {READ_EVIDENCE}"),
)
FINAL_CAPTION = "Inferred P5/P7-ended library for the NT2 DRIP barcode and observed legacy PE read-through"
SEQUENCING_INTRO = ("The two original NT2 runs deposit one genomic read per spot. The archive reports sample "
                    "barcode CACAGT, which is also present at the start of archived reads. The inferred "
                    "library follows the observed legacy PE adapter interval. The loaded primer, run cycles "
                    "and any separate index acquisition remain open.")
DEPOSITED_READS = tuple(
    DepositedReadLayout(run, (("Read 1", length),),
                        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={run}&rettype=full&retmode=xml")
    for run, length in (("SRR393964", 41), ("SRR393965", 58))
)


def candidate_adapter():
    sc = Scene()
    sc.strand("long", (
        Segment("Read 1 fork", TRUSEQ_READ1[:-13], inferred=True),
        Segment("Adapter stem", TRUSEQ_READ1[-13:], inferred=True),
        Segment("NT2 DRIP barcode", DRIP_BARCODE, feature=BARCODE),
        Segment("Adapter dT", "T", inferred=True),
    ), label="Inferred inline-barcode Y adapter")
    sc.anneal("short", (
        Segment("Barcode complement", revcomp(DRIP_BARCODE), inferred=True),
        Segment("Adapter stem complement", READ_THROUGH_ARM[:13], inferred=True),
        Segment("Legacy PE fork", READ_THROUGH_ARM[13:], inferred=True),
    ), to="long", pair=("Adapter stem complement", "Adapter stem"), mod5="P",
        unpaired=("Legacy PE fork",))
    sc.overhang("long", "Adapter dT", polarity="3-prime", owner="adapter")
    return sc


def candidate_ligated(adapter):
    sc = Scene()
    top_parts, bottom_parts = adapter.strands["long"].segs, adapter.strands["short"].segs
    for name, insert in (("top", GENOMIC_DNA), ("bottom", complement_segments([GENOMIC_DNA])[0])):
        parts = (*top_parts, insert, Segment("Insert 3′ dA", "A", inferred=True), *bottom_parts)
        if name == "top":
            sc.strand(name, parts, label="Inferred ligated DNA strand")
        else:
            sc.anneal(name, parts, to="top", pair=(insert.name, GENOMIC_DNA.name),
                      unpaired=("Read 1 fork", "Legacy PE fork"), label="Inferred ligated DNA opposite strand")
        sc.junction(name, "Adapter dT", insert.name, "Candidate dT-to-insert seal")
        sc.junction(name, "Insert 3′ dA", "Barcode complement", "Candidate dA-to-adapter seal")
    return sc


def candidate_pcr_primers():
    return (Construct((Segment("Legacy P5 PCR primer", TRUSEQ_P5_FULL, inferred=True),)),
            Construct((Segment("Legacy P7 PCR primer", PE_PCR_PRIMER_2, inferred=True),)))


def candidate_products(ligated, rp5, rp7):
    top = Construct(ligated.strands["top"].segs, name="Inferred Y-ligated DNA")
    first = PrimerExtension(top, rp7, len(READ_THROUGH_ARM), LIBRARY_SCOPE)
    daughter = first.product("Copy after the P7 primer extends")
    second = PrimerExtension(daughter, rp5, len(TRUSEQ_READ1), LIBRARY_SCOPE)
    sense = second.product()
    opposing = PrimerExtension(sense, rp7, len(PE_READ2_PRIMER), LIBRARY_SCOPE).product()
    if Construct(complement_segments(list(sense))).top().upper() != opposing.top().upper():
        raise ValueError("The reciprocal legacy PE PCR products must complement each other")
    parts = [Segment("P5 prefix", TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)], "p5", inferred=True),
             Segment("Read 1 binding region", TRUSEQ_READ1, "r1", inferred=True)]
    names = ("NT2 DRIP barcode", "Candidate ligation T", GENOMIC_DNA.name,
             "Candidate ligation A", "Distal barcode complement")
    parts.extend(replace(part, name=name) for part, name in zip(sense.segments[1:-1], names, strict=True))
    distal = sense.segments[-1].top
    arm, terminal = distal[:-len(P7_RC)], distal[-len(P7_RC):]
    parts.extend((Segment("Legacy PE read-through", arm, "r2", inferred=True),
                  Segment("P7 complement", terminal, "p7", inferred=True)))
    return second, Construct(parts, name="Inferred legacy PE-form DRIP-seq library")


def rloop_scene(*, ecori_uncut=False, ecori_cut=False):
    """Three source-described components; no sequence or molecular length is assigned.

    The paired role tokens identify the hybrid relationship rather than claiming
    base-resolved pairing. The displaced DNA is a separate strand in the assembly.
    """
    sc=Scene()
    sc.strand("template DNA",[role("DNA in RNA:DNA hybrid")],label="hybrid template DNA")
    sc.anneal("hybrid RNA",[role("RNA in RNA:DNA hybrid")],to="template DNA",
        pair=("RNA in RNA:DNA hybrid","DNA in RNA:DNA hybrid"),
        unpaired=("RNA in RNA:DNA hybrid",),label="hybrid RNA (locus-specific bases)")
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
              label="DNA fragments; locus-specific lengths and ends")
    sc.strand("RNA component",[role("co-captured RNA; persistence and hybrid integrity are not reported")],
              label="RNA component retained in model scope; later fate not reported")
    return sc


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
    g.discard(rejected,"non-retained material is excluded by the immunoprecipitation separation; the paper gives no genomic-IP wash details")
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
    g.discard(recovery_waste, "Physical workup fractions; RNA carryover is not reported.")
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
                             "Analytical validation; the paper says the qPCR primers are \"available upon request\" and prints neither them nor the aliquot size."))
    g.declare_reviewed_scope(("allocate_capture_qc", qpcr.id, "assess_capture_qc"), assay_source)
    library_source = "Ginno et al. 2012, Genome-wide R-loop profiling, PMC3319272 JATS line 113"
    sonication=g.input("sonication","post-pull-down sonication condition (settings not given in the paper)",
                       MaterialKind.CONDITION, source=library_source)
    sonicated = Scene()
    sonicated.strand("DNA population", [role("fragments of the recovered hybrid-associated DNA")],
                     label="Sonicated DNA fragments; terminal geometry follows from sonication")
    carried_rna = retained.state.strands["RNA component"]
    sonicated.strand("RNA component", carried_rna.segs,
                     label="Possible continued RNA or its fragments; fate not reported")
    fragmented=g.product("captured_dna_fragments","sonicated captured material; RNA fate not reported",
        MaterialKind.MOLECULAR,state=sonicated)
    g.react("fragment_captured_dna","Sonicate the pulled-down material",StepKind.FRAGMENTATION,
        ((retained,InputRole.TEMPLATE),(sonication,InputRole.CONDITION)),(fragmented,),source=library_source)
    size_rule=g.input("size_selection","physical size selection; numeric window not given",MaterialKind.SELECTION)
    selected=g.product("size_selected_dna","size-selected hybrid-associated material",
        MaterialKind.MOLECULAR,state=fragmented.state)
    off_size=g.product("out_of_range_fragments","material outside the physically selected size fraction",MaterialKind.WASTE)
    g.react("select_size","Size-select the sonicated material",StepKind.SELECTION,
        ((fragmented,InputRole.TEMPLATE),(size_rule,InputRole.SELECTION)),(selected,off_size),changes_molecule=False)
    g.discard(off_size,"material outside the recovered size fraction is not retained; numeric cutoffs are not given")
    endprep_source = f"{READ_EVIDENCE} {COMPARATOR}"
    ends = dA_tailed_scene(EndPreparedDuplex(Construct((GENOMIC_DNA,)), overhang_inferred=True),
                          label="Inferred ligation-compatible DNA end")
    tailed = g.product("candidate_ligation_substrate", "Candidate 5′-P, 3′-dA DNA ends",
                       MaterialKind.MOLECULAR, state=ends, inferred=True)
    end_activity = g.input("candidate_end_activity", "Reference end preparation and A-tailing activities",
                           MaterialKind.CATALYST, source=COMPARATOR, inferred=True)
    g.react("candidate_end_prep", "Inferred candidate ends for adaptor ligation",
            StepKind.END_REPAIR, ((selected, InputRole.TEMPLATE), (end_activity, InputRole.CATALYST)),
            (tailed,), source=endprep_source)
    adapters = g.input("library_adapters", "Inferred legacy PE Y adapter with inline CACAGT",
                       MaterialKind.ADAPTER, state=candidate_adapter(), source=endprep_source)
    ligase = g.input("dna_ligase", "Adaptor-ligation activity; formulation open", MaterialKind.CATALYST)
    ligated = g.product("candidate_ligated_dna", "Inferred Y-ligated DRIP DNA",
                        MaterialKind.MOLECULAR, state=candidate_ligated(adapters.state), inferred=True)
    g.react("adapter_ligation", "Ligate the barcoded adaptors to the selected DNA",
            StepKind.LIGATION, ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                                 (ligase, InputRole.CATALYST)), (ligated,), source=library_source,
            geometry=AdapterLigationGeometry.known("cohesive", tailed.state, adapters.state,
                                                    statement=LIBRARY_SCOPE))
    rp5, rp7 = candidate_pcr_primers()
    p5 = g.input("candidate_p5_primer", "Legacy PE P5 primer candidate",
                 MaterialKind.OLIGO, state=rp5, source=COMPARATOR, inferred=True)
    p7 = g.input("candidate_p7_primer", "Legacy PE P7 primer candidate",
                 MaterialKind.OLIGO, state=rp7, source=COMPARATOR, inferred=True)
    polymerase = g.input("candidate_polymerase", "Reference PCR polymerase; study stock open",
                         MaterialKind.CATALYST, source=COMPARATOR, inferred=True)
    second, final = candidate_products(ligated.state, rp5, rp7)
    library = g.product("sequencing_library", "Inferred NT2 DRIP sequencing library",
                        MaterialKind.LIBRARY, state=final, inferred=True)
    g.react("candidate_pcr", "Inferred amplification supplies P7 and P5",
            StepKind.PCR, ((ligated, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                           (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
            (library,), source=endprep_source,
            geometry=StrandPCRGeometry(ligated.state,
                (PCRStrandContact("top", p7.id, rp7, len(READ_THROUGH_ARM)),), LIBRARY_SCOPE))
    g.annotate(DetailView("candidate_pcr", "Inferred P5 contact on the P7 daughter",
                          "The complementary copy supplies the P5 priming site.", second))
    g.sequence(library, SequencingPlan(library=final, primers=SEQ_PRIMERS,
                                       acquired_roles=("Read 1",), limitation=SEQUENCING_INTRO,
                                       deposited_reads=DEPOSITED_READS))
    g.declare_reviewed_scope(("candidate_end_prep", end_activity.id, p5.id, p7.id, polymerase.id, "candidate_pcr"), endprep_source)
    g.annotate(Highlight("restriction_digest", "Representative EcoRI substrate and cut end",
        "EcoRI is one of the source's five enzymes. The input shows the intact GAATTC recognition duplex outside the RNA:DNA hybrid. Its cleavage produces the illustrated 5′ AATT overhang. Its genomic locus and survival during later sonication are not reported."))
    g.annotate(Highlight("immunoprecipitate","Control samples are separate libraries",
        "The2012 Methods process RNaseH-pretreated material and input DNA as parallel controls. Their sequencing is not a fate of the captured experimental hybrid population. FigS5A's agaroseA/G experiment is an in-vitro validation, not an independently established genomic-IP bead recipe."))
    g.annotate(Highlight("adapter_ligation","RNA fate is not reported",
        "The experimental capture preserves the hybrid. Later RNA carryover and the study’s exact DNA-end processing remain open. The ligated DNA represents the read-supported adapter candidate."))
    g.declare_reviewed_scope(("rloop_chromatin","gentle_extraction","extract","restriction_cocktail",
        "restriction_digest","s96_antibody","bind_s96","capture_beads","immunoprecipitate",
        "capture_wash_buffer","wash_capture","recovery_protease","deproteinize_capture",
        "recovery_workup","recover_capture","sonication",
        "fragment_captured_dna","size_selection","select_size",
        "library_adapters","dna_ligase","adapter_ligation","sequencing_library"),SOURCE)
    return g.require_publishable()
