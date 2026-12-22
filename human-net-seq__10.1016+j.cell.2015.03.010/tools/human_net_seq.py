"""Human NET-seq library model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import seqprimers as sp
from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment, feature, revcomp
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Highlight, Disposition, Terminal)

TITLE = "Human NET-seq — nascent RNA 3′ ends"
NOTES = "01_human-net-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.03.010">Mayer et al., <i>Cell</i> (2015)</a>; '
          '<a href="https://www.cecerelab.com/_files/ugd/594009_59c7fec32bcc42cf8c824804675fe319.pdf">original Extended Experimental Procedures</a>; '
          '<a href="https://doi.org/10.1002/0471142727.mb0414s98">inherited 2012 procedure</a>; '
          '<a href="https://doi.org/10.1038/nprot.2016.047">2016 successor protocol</a>.')
SUMMARY = ("Ligate a pre-adenylated, six-base-barcoded DNA linker to nascent RNA 3′ ends, fragment and select the linked RNA, reverse-transcribe, circularize the cDNA, deplete abundant mature-RNA products, and amplify for single-read sequencing.")
CAVEAT = ("The inherited PCR procedure supports the inferred oMHL-family forward arm and oNTI231 reverse arm. "
          "The original experiment’s exact forward primer, sequencer index acquisition and selected index remain open. "
          "The 2015 Methods describes nineteen mature RNA targets. Table S1 lists twenty probe orders.")
READ_LENGTHS = {"Read 1": 75}
ACQUIRED_ROLES = ("Read 1",)
READ_SPECS = (sp.read_spec("Read 1", 75, "N6 molecular barcode, then nascent-RNA-end cDNA", "include"),
              sp.read_spec("Index 1 (i7)", None, "acquisition and selected index unassigned", "undetermined"),
              sp.read_spec("Index 2 (i5)", None, "acquisition and selected index unassigned", "undetermined"))

LINKER = "N" * 6 + "CTGTAGGCACCATCAAT"
RT_PRIMER_5 = "ATCTCGTATGCCGTCTTCTGCTTG"
RT_PRIMER_MID = "CACTCA"
RT_PRIMER_3 = "TCCGACGATCATTGATGGTGCCTACAG"
RT_PRIMER_WRITTEN = ("/5Phos/" + RT_PRIMER_5 + "/iSp18/" + RT_PRIMER_MID
                     + "/iSp18/" + RT_PRIMER_3)
REVERSE_PCR = "CAAGCAGAAGACGGCATACGA"
SEQUENCING = "TCCGACGATCATTGATGGTGCCTACAG"
MOLECULAR_BARCODE = feature("molecular_barcode", "umi", "random")
FORWARD_PREFIX = "AATGATACGGCGACCACCGAGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
FORWARD_FOOT = "TCCGACGATCATTGATGG"
PCR_SOURCE = ("Mayer et al. 2015, Extended Experimental Procedures; inherited "
              "Churchman and Weissman 2012, Table 4.14.1 and PCR amplification steps.")
FORWARD_PRIMER = Construct([
    Segment("oMHL-family 5′ adapter arm", FORWARD_PREFIX, "p5", inferred=True),
    Segment("Sample index", "N" * 6, "cbc", placeholder=True, inferred=True,
            feature=feature("sample_index_region", "sample_index", "fixed",
                            note="Six bases in the inherited primer family. The 2015 selected index is open.")),
    Segment("oMHL 3′ PCR footprint", FORWARD_FOOT, "r1", inferred=True),
], name="Inferred oMHL-family indexed forward primer")
REVERSE_PRIMER = Construct([Segment("Reverse PCR primer", REVERSE_PCR, inferred=True)], name="oNTI231")
DEPLETION_SOURCE = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415002639-mmc1.pdf"
DEPLETION_OLIGOS = (
    ("RNVU1-1", "CAGGGGAAAGCGCGAACGCAGTCCCCCACTACC"),
    ("RNVU1-7", "CAGGGGAAAGCGCGGACGCAGTCCCCCACT"),
    ("RNU2-1", "TGCACCGTTCCTGGAGGTACTGCAATACCAGGTCGATG"),
    ("RNU4-1", "GCCTACAGCAGTCTCCGTAGAGACTGTCAAAAATTGCCA"),
    ("RNU5B-1", "AGCCTTGTCGGAACAAGGCCTCAAAAAATTAGCTTAAGAC"),
    ("RNU5E-1", "AGCCTTGCCAAAGCAAGGCCTCAAAAAATTGGGTTAAG"),
    ("SNORD3D", "CCACTCAGACCGCGTTCTCTCCCTCTCACTCCCCAA"),
    ("SNORD12B", "CAGACAGAAACTGGCTTAGAAAAGTTAGATCAACATAGTCGATC"),
    ("SNORD12C", "CTAACTGGCAAAATATAAGACGTCAGCATTGTCGATCTGATG"),
    ("SNORD27", "CTCAGTAGTAAGATGACATCACTTGAAAGTTCAGCCATATGC"),
    ("SNORD29", "CTCAGGTGTTCATGTATTTTCACTGTCGGTCATAGTGAGC"),
    ("SNORD31", "TACCTTTCAGTCACACATTGATCAGACTGGGGCGGTAT"),
    ("SNORD80", "CATCAGATAGGAGCGAAAGACTTAATATTGCTCATCAGCG"),
    ("SNORD81", "TTGTCATCAAGTAATCAGTGAGAGAGTTCAAGTTGG"),
    ("SNORD118", "GGAGCAATCAGGGTGTTGCAAGACCTGATTACGCAGAG"),
    ("RNA5S1", "CACCCGGTATTCCCAGGCGGTCTCCCATCCAAGTAC"),
    ("RNA5-8S5", "AGCGACGCTCAGACAGGCGTAGCCCCGGGAGG"),
    ("RNA28S5", "ACAAACCCTTGTGTCGAGGGCTGACTTTCAATAGATCGCA"),
    ("MT-TM", "GTACGGGAAGGGTATAACCAACATTTTCGGGGTATGGG"),
    ("MT-TV", "TGGTCAGAGCGGTCAAGTTAAGTTGAAATCTCCTAAGTG"),
)

def circular_cdna():
    linear = Construct([
        Segment("RT-primer 5-prime tract", RT_PRIMER_5),
        Segment("RT-primer internal spacer 1", "[iSp18]", placeholder=True),
        Segment("RT-primer middle tract", RT_PRIMER_MID),
        Segment("RT-primer internal spacer 2", "[iSp18]", placeholder=True),
        Segment("custom sequencing-primer site", SEQUENCING, "r1"),
        Segment("six-base molecular barcode", "N" * 6, "umi", placeholder=True,
                feature=MOLECULAR_BARCODE),
        role("variable nascent-RNA-end cDNA"),
    ], name="human NET-seq first-strand cDNA")
    return circularize_ssdna(linear, five_prime_phosphate=True, three_prime_oh=True)

CIRCLE = circular_cdna()


def pcr_copying_reference():
    """Derive the two copy directions across the closed cDNA and its first daughter."""
    rt5, _, _, _, read_site, barcode, insert = CIRCLE.linear.segments
    reverse_site = revcomp(REVERSE_PCR)
    if not rt5.top.endswith(reverse_site):
        raise ValueError("The reverse primer footprint must end at the RT spacer")
    closure_bases = Segment("RT bases copied across the circle closure",
                            rt5.top[:-len(reverse_site)])
    window = Construct([read_site, barcode, insert, closure_bases,
                        Segment("oNTI231 site", reverse_site)],
                       name="Closed template segment from the spacer to the reverse-primer site")
    reverse_copy = PrimerExtension(
        window, REVERSE_PRIMER, len(REVERSE_PCR),
        "oNTI231 copies across the circle closure, retaining RT-derived ATC, the insert, "
        "the six-base barcode and the custom sequencing-primer interval. The shown copied "
        "interval ends at the proximal spacer.",
    )
    forward_copy = PrimerExtension(
        reverse_copy.product("oNTI231 daughter"), FORWARD_PRIMER, len(FORWARD_FOOT),
        "The indexed forward primer can bind the oLSC006-derived site after the first "
        "copy creates its complement.",
    )
    return reverse_copy, forward_copy


def final_library() -> tuple[Construct, tuple]:
    tail = revcomp(REVERSE_PCR)
    lib = Construct([
        *FORWARD_PRIMER.segments[:2],
        Segment("custom sequencing-primer site", SEQUENCING, "r1"),
        Segment("six-base molecular barcode", "N" * 6, "umi", placeholder=True,
                feature=MOLECULAR_BARCODE),
        role("variable nascent-RNA-end cDNA"),
        Segment("retained RT-primer circle-junction tract", RT_PRIMER_5[:-len(tail)]),
        Segment("reverse-primer complement", tail, "p7", inferred=True),
    ], name="human NET-seq library")
    _, forward_copy = pcr_copying_reference()
    if lib.top().upper() != forward_copy.product().top().upper():
        raise ValueError("Both inferred PCR copies must account for the final library")
    primer = sp.custom("Read 1", "oLSC006", SEQUENCING, "Mayer 2015 Extended Experimental Procedures, oLSC006")
    problems = sp.verify(lib, (primer,), required_roles=("Read 1",))
    if problems: raise ValueError("invalid human NET-seq endpoint: " + "; ".join(problems))
    return lib, (primer,)

FINAL_LIBRARY, SEQ_PRIMERS = final_library()
FINAL_CAPTION = "INFERRED — library ends from the inherited oNTI231 and oMHL primer families"
SEQUENCING_INTRO = ("oLSC006 is the published custom sequencing primer. The run is single-read; its first genomic base marks the engaged polymerase.")

def linker_state():
    scene = Scene()
    scene.strand("linker", [Segment("six-base molecular barcode", "N" * 6, "umi", placeholder=True,
                                 feature=MOLECULAR_BARCODE), Segment("linker common region", LINKER[6:])],
                 label="source DNA linker", mod5="App", mod3="ddC")
    return scene


def rt_state():
    scene = Scene()
    scene.strand("RT primer", list(CIRCLE.linear)[:-2], label="oLSC007", mod5="Phos")
    return scene


def oligos():
    return ["2015 linker (5′→3′): /5App/" + LINKER + "/3ddC/",
            "oLSC007 (5′→3′): " + RT_PRIMER_WRITTEN,
            "oLSC006 (5′→3′): " + SEQUENCING]


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    rna=graph.input("nascent_rna","isolated nascent RNA",MaterialKind.MOLECULAR,
                    primary=True, state=Construct([role("variable nascent RNA")], name="isolated nascent RNA"))
    linker=graph.input("linker","pre-adenylated N6 DNA linker with 3-prime ddC block",
                       MaterialKind.ADAPTER, state=linker_state())
    ligase=graph.input("linker_ligase","truncated T4 RNA ligase 2 (inherited 2012 method)",MaterialKind.CATALYST)
    linked_state=Construct([role("variable nascent RNA"), Segment("six-base molecular barcode", "N"*6, "umi", placeholder=True, feature=MOLECULAR_BARCODE), Segment("linker common region", LINKER[6:])], name="linked nascent RNA")
    linked=graph.product("linked","N6-linker-ligated nascent RNA",MaterialKind.MOLECULAR, state=linked_state)
    geometry=reported_adapter_end(
        "NET-seq linker",kind="single-strand",polarity="5-prime",
        terminal_sequence=LINKER,
        statement="The detailed protocol prints the pre-adenylated N6 linker and its blocked 3-prime end; its 5-prime end joins the nascent-RNA 3-prime hydroxyl.")
    graph.react("ligate_linker","Ligate the molecular-barcode linker to RNA 3-prime ends",
                StepKind.LIGATION,
                ((rna,InputRole.TEMPLATE),(linker,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(linked,),geometry=geometry)
    alkali=graph.input("alkaline_hydrolysis","partial alkaline hydrolysis",MaterialKind.CONDITION)
    fragments=Construct((role("fragmented native RNA; unknown upstream break"),
                         *linked_state.segments[1:]),name="Selected linker-bearing RNA class")
    fragmented=graph.product("fragmented_rna","fragmented linker-bearing RNA",MaterialKind.MOLECULAR,
                             state=fragments)
    graph.react("fragment_rna","Partially hydrolyze linker-ligated RNA",StepKind.FRAGMENTATION,
                ((linked,InputRole.TEMPLATE),(alkali,InputRole.CONDITION)),(fragmented,))
    rna_size_rule=graph.input("rna_size_rule","35-to-100-nt RNA gel-selection rule",
                              MaterialKind.SELECTION)
    selected_rna=graph.product("selected_rna","35-to-100-nt linker-bearing RNA",MaterialKind.MOLECULAR,
                               state=fragmented.state)
    rejected_rna=graph.product("rejected_rna_sizes","off-size RNA fragments",MaterialKind.WASTE)
    graph.react("select_rna","Gel-select linker-bearing RNA fragments",StepKind.SELECTION,
                ((fragmented,InputRole.TEMPLATE),(rna_size_rule,InputRole.SELECTION)),
                (selected_rna,rejected_rna))
    graph.discard(rejected_rna,"RNA outside the 35-to-100-nt interval is excised away")
    rt_primer=graph.input("rt_primer","published NET-seq reverse-transcription primer oLSC007 (1.9 uM final, lowered from 10.9 uM)",
                          MaterialKind.OLIGO, state=rt_state())
    linker_common = selected_rna.state.segments[-1]
    primer_tracts = rt_primer.state.strands["RT primer"].segs
    tract = primer_tracts[-1].top
    paired_length = len(linker_common.top)
    primer_tail = Segment("oLSC007 nonpairing 5′ portion of final tract", tract[:-paired_length])
    primer_contact = Segment("oLSC007 3′ linker contact", tract[-paired_length:])
    primer_parts = [*primer_tracts[:-1], primer_tail, primer_contact]
    contact = Scene()
    contact.strand("retained linker-bearing RNA", selected_rna.state.segments)
    contact.anneal("oLSC007", primer_parts, to="retained linker-bearing RNA",
                   pair=(primer_contact.name, linker_common.name),
                   unpaired=tuple(part.name for part in primer_parts[:-1]), mod5="Phos")
    primed = graph.product("primed_linker_rna", "linker-bearing RNA primed with oLSC007",
                           MaterialKind.MOLECULAR, state=contact)
    carried_primer = graph.product("carried_rt_primer", "oLSC007 in the annealed preparation",
                                   MaterialKind.OLIGO, state=rt_primer.state)
    graph.react("bind_rt_primer", "Pair oLSC007 with the linker common region",
                StepKind.HYBRIDIZATION,
                ((selected_rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)),
                (primed, carried_primer), source="2015 Extended Experimental Procedures, NET-seq library preparation; "
                                  "local contact derived from printed linker and oLSC007")
    rt=graph.input("reverse_transcriptase","SuperScript III (inherited 2012 method)",MaterialKind.CATALYST)
    rt_mixture = Scene()
    rt_mixture.strand("cDNA", tuple(CIRCLE.linear), label="Linker-primed first strand")
    rt_mixture.strand("RNA template", fragments.segments,
                      label="Retained linker-bearing RNA. Pairing register and mispriming are unassigned.")
    cdna=graph.product("cdna","RT preparation containing cDNA and RNA",MaterialKind.MOLECULAR,
                       state=rt_mixture)
    graph.react("reverse_transcribe","Copy linker-ligated nascent RNA",StepKind.REVERSE_TRANSCRIPTION,
                ((primed,InputRole.TEMPLATE),(carried_primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
    rna_removal=graph.input("rna_removal", "NaOH hydrolysis after RT", MaterialKind.CONDITION)
    hydrolyzed = Scene()
    hydrolyzed.strand("cDNA", tuple(CIRCLE.linear), label="First strand after RNA hydrolysis")
    hydrolyzed.strand("RNA hydrolysis products", [role("co-carried RNA fragments and residual linker")],
                      label="Alkaline reaction products. Molecular composition is unassigned.")
    hydrolysate=graph.product("clean_cdna", "cDNA in the alkaline hydrolysate", MaterialKind.MOLECULAR, state=hydrolyzed)
    graph.react("remove_rna", "Hydrolyze RNA after reverse transcription", StepKind.CHEMICAL_CONVERSION,
                ((cdna,InputRole.TEMPLATE),(rna_removal,InputRole.CONDITION)), (hydrolysate,))
    neutralizer = graph.input("cdna_neutralizer", "HCl neutralization followed by cooling",
                              MaterialKind.CONDITION)
    clean_cdna = graph.product("neutralized_cdna", "Neutralized cDNA mixture for gel selection",
                               MaterialKind.MOLECULAR, state=hydrolysate.state)
    graph.react("neutralize_cdna", "Neutralize the hydrolysate before gel selection",
                StepKind.QUENCHING, ((hydrolysate, InputRole.TEMPLATE), (neutralizer, InputRole.CONDITION)),
                (clean_cdna,), changes_molecule=False)
    size_rule=graph.input("size_rule","inherited cDNA gel-selection rule; numerical 2015 bounds unassigned",
                          MaterialKind.SELECTION)
    selected=graph.product("selected","size-selected first-strand cDNA",MaterialKind.MOLECULAR,
                           state=CIRCLE.linear)
    rejected=graph.product("rejected_sizes","off-size cDNA",MaterialKind.WASTE)
    graph.react("size_select","Gel-select informative cDNA sizes",StepKind.SELECTION,
                ((clean_cdna,InputRole.TEMPLATE),(size_rule,InputRole.SELECTION)),
                (selected,rejected))
    graph.discard(rejected,"cDNA outside the chosen informative cDNA gel band is excised away")
    circligase=graph.input("circligase","CircLigase",MaterialKind.CATALYST)
    circle=graph.product("circle","circularized NET-seq cDNA",MaterialKind.MOLECULAR,
                         state=circularize_ssdna(selected.state, five_prime_phosphate=True, three_prime_oh=True))
    graph.react("circularize","Circularize size-selected single-stranded cDNA",
                StepKind.CIRCULARIZATION,
                ((selected,InputRole.TEMPLATE),(circligase,InputRole.CATALYST)),
                (circle,),geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="CircLigase joins the phosphorylated cDNA 5-prime end to its 3-prime hydroxyl."))
    circle_aliquot=graph.product("circle_aliquot", "5 µL of the circularization reaction for depletion",
                                MaterialKind.MOLECULAR,state=circle.state)
    circle_remainder=graph.product("circle_stock_remainder", "Possible untransferred circularization stock",
                                   MaterialKind.MOLECULAR,state=circle.state)
    graph.react("allocate_depletion","Select a circular cDNA aliquot for depletion",
                StepKind.SPLIT,((circle,InputRole.TEMPLATE),),(circle_aliquot,circle_remainder))
    graph.mark_terminal(Terminal(circle_remainder.id,Disposition.UNRESOLVED,
                                 "Total stock volume and fate of any remaining stock are unassigned."))
    probe_pool = Scene()
    for target, sequence in DEPLETION_OLIGOS:
        probe_pool.strand(target,[Segment(target,sequence)],mod5="biotin-TEG")
    depletion=graph.input("depletion_oligos","Table S1 pool of 5′ biotin-TEG mature-RNA depletion probes",
                          MaterialKind.OLIGO,state=probe_pool,source=DEPLETION_SOURCE)
    hybridization=graph.input("depletion_hybridization","2x SSC (1 ul 20x in 10 ul); 99 C 90 s, ramp 0.1 C/s to 37 C, 15 min at 37 C",
                              MaterialKind.CONDITION)
    hybrids=graph.product("depletion_hybrids","Mixture of probe-hybridized and unbound cDNA circles",
                          MaterialKind.MOLECULAR, state=circle_aliquot.state)
    graph.react("hybridize_depletion","Anneal depletion probes to complementary cDNA before bead addition",
                StepKind.HYBRIDIZATION,((circle_aliquot,InputRole.TEMPLATE),
                                       (depletion,InputRole.STRUCTURAL),(hybridization,InputRole.CONDITION)),
                (hybrids,))
    beads=graph.input("streptavidin_beads","MyOne Streptavidin C1 beads resuspended in 15 µL 2× bind/wash buffer",
                      MaterialKind.SELECTION)
    supernatant=graph.product("depletion_supernatant","Transferred 20 µL supernatant from the depletion",
                              MaterialKind.MOLECULAR,state=hybrids.state)
    abundant=graph.product("abundant_cdna","bead-bound probe-hybridized abundant mature-RNA cDNAs",
                           MaterialKind.WASTE)
    capture_conditions = graph.input("depletion_capture_conditions", "15 minutes at 37 °C and 1000 rpm",
                                     MaterialKind.CONDITION)
    graph.react("deplete","Capture probe-bound circles and retain the supernatant",
                StepKind.AFFINITY_CAPTURE,((hybrids,InputRole.TEMPLATE),(beads,InputRole.SELECTION),
                                           (capture_conditions,InputRole.CONDITION)),
                (supernatant,abundant))
    graph.discard(abundant,"Probe-hybridized material remains with the beads on the magnet. Recovery is unquantified.")
    isopropanol=graph.input("depletion_isopropanol","Isopropanol for the transferred supernatant",
                            MaterialKind.SELECTION)
    depleted=graph.product("depleted","Precipitation-recovered cDNA circles for PCR",
                          MaterialKind.MOLECULAR,state=supernatant.state)
    precipitation_waste=graph.product("depletion_precipitation_waste","Removed precipitation supernatant",
                                     MaterialKind.WASTE)
    graph.react("recover_depleted","Precipitate the transferred supernatant and recover cDNA",
                StepKind.CLEANUP,((supernatant,InputRole.TEMPLATE),(isopropanol,InputRole.SELECTION)),
                (depleted,precipitation_waste))
    graph.discard(precipitation_waste,"The supernatant is removed during cDNA recovery. Carryover is unassigned.")
    forward=graph.input("index_forward","Inferred oMHL-family indexed PCR primer",
                        MaterialKind.OLIGO, state=FORWARD_PRIMER, inferred=True, source=PCR_SOURCE)
    reverse=graph.input("reverse_primer","published NET-seq reverse PCR primer",
                        MaterialKind.OLIGO, state=REVERSE_PRIMER, inferred=True, source=PCR_SOURCE)
    polymerase=graph.input("pcr_polymerase","Phusion DNA polymerase (inherited 2012 method)",MaterialKind.CATALYST)
    amplified=graph.product("amplified",
                            "PCR mixture with amplified NET-seq target and possible primer-derived products",
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    selected_library=graph.product("selected_library","Selected NET-seq library gel band",
                                   MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                          state=FINAL_LIBRARY, source=PCR_SOURCE)
    graph.react("library_pcr","INFERRED contact — amplify and index the depleted circles",StepKind.PCR,
                ((depleted,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (amplified,),source=PCR_SOURCE,geometry=StrandPCRGeometry(
                    depleted.state,
                    (PCRStrandContact("circle", reverse.id, reverse.state, len(REVERSE_PCR)),),
                    "The inherited oNTI231 contact is compatible with the closed human cDNA. "
                    "Copying across the closure can create the complementary site for an oMHL-family primer."))
    reverse_copy, forward_copy = pcr_copying_reference()
    graph.annotate(DetailView("library_pcr", "Inferred first copy across the circle closure",
                              reverse_copy.statement, state=reverse_copy.rows()))
    graph.annotate(DetailView("library_pcr", "Inferred indexed copy of the reverse-primer daughter",
                              forward_copy.statement, state=forward_copy.rows()))
    final_gel=graph.input("final_gel", "post-PCR PAGE selection in the inherited 2012 procedure", MaterialKind.SELECTION)
    rejected_pcr=graph.product("rejected_pcr", "gel-excluded PCR products, including primer carryover when present", MaterialKind.WASTE)
    graph.react("select_library", "Excise the informative PCR band; avoid primer-carryover bands", StepKind.SELECTION,
                ((amplified,InputRole.TEMPLATE),(final_gel,InputRole.SELECTION)), (selected_library,rejected_pcr))
    graph.discard(rejected_pcr, "The inherited 2012 procedure physically excludes primer-carryover and undesired PCR gel bands; no complete removal is assumed.")
    gel_source = 'Churchman and Weissman 2012, Purify DNA from gel, steps 60–68'
    gel_buffer = graph.input("final_gel_buffer", "Reference DNA soaking buffer and Spin-X filtration",
                             MaterialKind.CONDITION)
    gel_eluate = graph.product("final_gel_eluate", "DNA-containing liquid recovered from the gel",
                               MaterialKind.MOLECULAR, state=selected_library.state)
    matrix = graph.product("spent_final_gel", "Separated gel matrix and debris", MaterialKind.WASTE)
    graph.react("recover_library_eluate", "INFERRED — recover the DNA-containing eluate from the gel",
                StepKind.CLEANUP, ((selected_library, InputRole.TEMPLATE), (gel_buffer, InputRole.CONDITION)),
                (gel_eluate, matrix), source=gel_source)
    graph.discard(matrix, "The reference procedure filters out the gel matrix.")
    recovery = graph.input("final_precipitation_conditions", "Reference isopropanol precipitation, ethanol wash and Tris",
                           MaterialKind.CONDITION)
    stock = graph.product("final_library_stock", "Recovered DNA resuspended for quality assessment",
                          MaterialKind.MOLECULAR, state=gel_eluate.state)
    wash = graph.product("final_library_wash", "Separated precipitation and wash liquids", MaterialKind.WASTE)
    graph.react("recover_library_stock", "INFERRED — precipitate, wash and resuspend the recovered DNA",
                StepKind.CLEANUP, ((gel_eluate, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (stock, wash), source=gel_source)
    graph.discard(wash, "The reference procedure retains the resuspended pellet.")
    graph.declare_reviewed_scope(("final_gel_buffer", "recover_library_eluate",
                                  "final_precipitation_conditions", "recover_library_stock"), gel_source)
    qubit = graph.product("qubit_aliquot", "Final DNA aliquot reserved for Qubit", MaterialKind.QC, state=stock.state)
    bioanalyzer = graph.product("bioanalyzer_aliquot", "Final DNA aliquot reserved for Bioanalyzer",
                                MaterialKind.QC, state=stock.state)
    graph.react("allocate_final_qc", "Reserve final library material for Qubit and Bioanalyzer",
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE),),
                (library, qubit, bioanalyzer), changes_molecule=False)
    qc_source = "Mayer et al. 2015, Extended Experimental Procedures, NET-seq Library Preparation, lines 1098–1100"
    for key, aliquot, instrument, result in (
        ("qubit", qubit, "Qubit fluorometer and dsDNA HS assay", "Library DNA concentration"),
        ("bioanalyzer", bioanalyzer, "Agilent Bioanalyzer and high-sensitivity DNA kit", "Library size profile"),
    ):
        assay = graph.input(key + "_assay", instrument, MaterialKind.CONDITION)
        measured = graph.product(key + "_qc", result, MaterialKind.QC)
        graph.react(key + "_measure", "Measure " + result.lower(), StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (measured,),
                    changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Analytical measurement."))
        graph.declare_reviewed_scope((assay.id, key + "_measure"), qc_source)
    graph.annotate(Highlight("library_pcr", "Predecessor primers and background are version-specific",
        "The 2011 yeast precursor figure shows reading into the insert from the RNA 3′ linker-derived side. "
        "That precursor uses the same oLSC006 sequencing primer but reports a "
        "different RT primer (oLSC003) and a 40-base Genome Analyser 2 read. The selected "
        "human run length and modified RNA linker come from Mayer et al. 2015. "
        "The 2012 original prints oNTI230/oNTI231 and indexed oMHL001/002 alternatives. "
        "The 2015 oLSC007 omits the precursor tract needed by oNTI230. Both oMHL primers "
        "can pair to the reverse-primer daughter at their shared 18-base footprint. The 2016 "
        "successor independently specifies an indexed forward primer. The selected 2015 order remains open. "
        "The inherited procedure warns about primer carryover in PCR; the 2016 successor explicitly describes empty-circle products near 120 nt. "
        "That successor size is not assigned to the 2015 branch. The retained ATC before the reverse-primer complement comes from the 2015 RT primer across circle closure."))
    platform = graph.input("nextseq", "Illumina NextSeq 500, selected single-end 75-cycle branch",
                           MaterialKind.CONDITION, source=qc_source)
    loaded = graph.product("loaded_library", "Retained production library presented for sequencing",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_library", "Present the retained library for single-end acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=qc_source)
    graph.declare_reviewed_scope((platform.id, "load_library", loaded.id), qc_source)
    graph.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,
        primers=tuple(SEQ_PRIMERS), acquired_roles=ACQUIRED_ROLES, read_lengths=READ_LENGTHS,
        read_uses={"Read 1":"extract_then_include"},
        limitation="The study also reports a 50-base HiSeq 2000 single-read run. "
                   "The physical sample index is an inference from the inherited primer family. "
                   "The index used and index acquisition remain open."))
    graph.annotate(Highlight("library", "Source-selected run and computational filtering",
        "This view selects NextSeq 500 single-read 75 cycles; the same 2015 methods also report HiSeq 2000 single-read 50 cycles. "
        "After removing N6, the first aligned base reports the nascent RNA 3′ end. Mispriming, PCR duplicates and exact splice-junction intermediate positions are filtered computationally; those filters do not discard physical library molecules."))
    graph.declare_reviewed_scope((
        "nascent_rna","linker","linker_ligase","ligate_linker",
        "alkaline_hydrolysis","fragment_rna","rna_size_rule","select_rna","rt_primer",
        "bind_rt_primer","reverse_transcriptase","reverse_transcribe","rna_removal","remove_rna","cdna_neutralizer",
        "neutralize_cdna","size_rule","size_select",
        "circligase","circularize","allocate_depletion","depletion_oligos","depletion_hybridization",
        "hybridize_depletion","streptavidin_beads","depletion_capture_conditions","deplete",
        "depletion_isopropanol","recover_depleted","index_forward",
        "reverse_primer","pcr_polymerase","library_pcr","final_gel","select_library","allocate_final_qc","library"),SOURCE)
    return graph.require_publishable()
