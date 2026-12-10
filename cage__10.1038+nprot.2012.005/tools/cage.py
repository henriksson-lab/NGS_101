"""Takahashi et al. cap-trapper CAGE model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from captrap import CapTrappedHybrid
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      complement_segments, feature, oligo, revcomp)
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph,
                            Disposition, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind, Terminal)

TITLE = "CAGE — cap analysis of gene expression"
NOTES = "01_cage.html"
SOURCE = ('Defining protocol: <a href="https://doi.org/10.1038/nprot.2012.005">'
          'Takahashi et al., <i>Nature Protocols</i> (2012)</a>.')
SUMMARY = ("Select cDNAs that reach a biotinylated RNA cap, ligate a barcoded 5′ linker, "
           "make the second strand, release a 27-nt 5′ tag with EcoP15I, and ligate the "
           "opposite Illumina linker.")

CAVEAT = ("The barcoded 5′ linker is drawn with its AGA representative of the 15 "
          "Table 1 barcodes. Table 1 labels two lower strands '5′SOL-lower-AGT'; the "
          "first (CTGCTGAGTCTG…) is complementary to the ACT upper linker, so its label "
          "appears to be a typographical error. Neither row is drawn here.")

RT_ECOP = "AAGGTCTATCAGCAG" + "N" * 15
LINKER_CORE = "CCACCGACAGGTTCAGAGTTCTACAG"
BARCODE = "AGA"
ECOP_SITE = "CAGCAG"
FWD = "AATGATACGGCGACCACCGACAGGTTCAGAGTTC"
REV = "CAAGCAGAAGACGGCATACGA"
SEQUENCING = "CGGCGACCACCGACAGGTTCAGAGTTCTACAG"
THREE_UPPER = "NN" + revcomp(REV)
FIVE_UPPER_N6 = LINKER_CORE + BARCODE + ECOP_SITE + "N" * 6
FIVE_UPPER_GN5 = LINKER_CORE + BARCODE + ECOP_SITE + "G" + "N" * 5
FIVE_LOWER = revcomp(LINKER_CORE + BARCODE + ECOP_SITE)
SECOND_STRAND_PRIMER = LINKER_CORE
THREE_LOWER = REV
CAPTURED = CapTrappedHybrid(cdna_reaches_cap=True, cap_biotinylated=True)


FWD_TAIL = FWD[:FWD.index(LINKER_CORE[:8])]
TAG_PAIRED_NT = 25   # 27-nt tag window minus the two 3′-linker NN positions


def _tag_parts() -> list:
    """Tag window plus 3′ linker, top strand.

    Table 1 and the stated 96-bp product fix the arithmetic: the 3′ upper linker's
    5′ NN occupies the last two positions of the 27-nt EcoP15I tag window, opposite
    the cDNA-derived two-base overhang.
    """
    return [Segment("cap-derived tag bases", "X" * TAG_PAIRED_NT, placeholder=True),
            Segment("3′-linker NN (tag positions 26–27)", "N" * 2, placeholder=True),
            Segment("P7-side linker / reverse-primer complement", revcomp(REV), "p7")]


def _barcode_segments() -> list:
    return [Segment("3-nt sample barcode", BARCODE, "cbc",
                    feature=feature("sample_inline", "sample_index", "whitelist",
                                    whitelist="published CAGE linker set")),
            Segment("EcoP15I recognition site", ECOP_SITE)]


def pre_pcr_library() -> Construct:
    return Construct([Segment("5′ linker handle", LINKER_CORE, "r1"),
                      *_barcode_segments(), *_tag_parts()],
                     name="dual-linker CAGE tag before PCR")


def final_library() -> tuple[Construct, tuple]:
    # The forward PCR primer adds the P5-side tail; the custom sequencing primer spans
    # the last six tail bases and the 26-base 5′ linker handle.
    if not FWD.endswith(LINKER_CORE[:len(FWD) - len(FWD_TAIL)]):
        raise ValueError("CAGE forward primer no longer overlaps the 5′ linker handle")
    lib = Construct([
        Segment("P5-side PCR tail", FWD_TAIL, "p5"),
        Segment("5′ linker handle (custom sequencing-primer site)", LINKER_CORE, "r1"),
        *_barcode_segments(), *_tag_parts(),
    ], name="96-bp CAGE tag library")
    if len(lib) != 96:
        raise ValueError("CAGE final library no longer matches the published 96 bp")
    primer = sp.custom("Read 1", "CAGE custom sequencing primer", SEQUENCING,
                       "Takahashi et al. 2012, Table 1")
    problems = sp.verify(lib, (primer,), required_roles=("Read 1",))
    if problems:
        raise ValueError("invalid CAGE endpoint: " + "; ".join(problems))
    return lib, (primer,)


FINAL_LIBRARY, SEQ_PRIMERS = final_library()
FINAL_CAPTION = ("The 96-bp single-read product. The custom primer reads the three-base "
                 "sample barcode and EcoP15I site before the 27-position cap-tag window.")
SEQUENCING_INTRO = ("This protocol explicitly uses its Table 1 custom CAGE sequencing "
                    "primer and lists 36-cycle GAIIx and 50-cycle HiSeq 2000 single-read runs.")


def oligos():
    return (
        oligo("RT-N15-EcoP", (Segment("RT-N15-EcoP", RT_ECOP),)),
        oligo("5′ SOL N6, AGA representative",
              (Segment("SOL N6", FIVE_UPPER_N6),), three="/3Phos/-3′"),
        oligo("5′ SOL GN5, AGA representative",
              (Segment("SOL GN5", FIVE_UPPER_GN5),), three="/3Phos/-3′"),
        oligo("5′ SOL lower, AGA", (Segment("SOL lower", FIVE_LOWER),),
              mods="/5Phos/", three="/3AmMO/-3′"),
        oligo("biotinylated second-strand primer",
              (Segment("second-strand primer", SECOND_STRAND_PRIMER),), mods="/5Bio/"),
        oligo("3′ upper linker", (Segment("upper linker", THREE_UPPER),)),
        oligo("3′ lower linker", (Segment("lower linker", THREE_LOWER),)),
        oligo("PCR forward primer", (Segment("PCR forward", FWD),)),
        oligo("PCR reverse primer", (Segment("PCR reverse", REV),)),
        oligo("custom sequencing primer", (Segment("sequencing primer", SEQUENCING),)),
    )


def _rt_scene() -> Scene:
    sc = Scene()
    sc.strand("RNA", [Segment("5-prime cap", "m7G", placeholder=True),
                       Segment("RNA body", "R" * 38, placeholder=True)],
              label="capped RNA")
    sc.anneal("RT primer", [Segment("EcoP15I RT handle", RT_ECOP[:15], "r1"),
                             Segment("random N15", "N" * 15, placeholder=True)],
              to="RNA", pair=("random N15", "RNA body"),
              unpaired=("EcoP15I RT handle",), label="RT-N15-EcoP")
    sc.arrow("RT primer", "reverse transcription toward the cap")
    sc.labels("RT primer")
    return sc


def _cap_hybrid(cap: str, *, exposed_end: str = "", capture: bool = False) -> Scene:
    sc = Scene()
    handle, primer, copied = _released_first_strand()
    rna = [
        Segment(cap, "[m7G cap]", "w1", placeholder=True),
        Segment("RNA copied up to the cap", "N" * len(copied), placeholder=True),
        Segment("RNA under the N15 primer", "N" * len(primer), placeholder=True),
    ]
    if exposed_end:
        rna.append(Segment(exposed_end, "NNNN", placeholder=True,
                           note="Representative unpaired RNA beyond the primer. Length unassigned."))
    sc.strand("RNA", rna, label="Selected cap-complete RNA template")
    sc.anneal("cDNA", [handle, primer, copied], to="RNA",
              pair=(copied.name, "RNA copied up to the cap"),
              unpaired=(handle.name,), label="Cap-complete first-strand cDNA")
    sc.mark("RNA", cap, "Streptavidin-bound cap" if capture else cap)
    sc.labels("cDNA")
    return sc


def _captured_scene() -> Scene:
    return _cap_hybrid("Biotinylated cap", capture=True)


def _five_prime_linker_scene() -> Scene:
    sc = Scene()
    upper = [Segment("upper paired handle", LINKER_CORE),
             Segment("three-base sample barcode", BARCODE, "cbc",
                     feature=feature("sample_inline", "sample_index", "whitelist",
                                     whitelist="published CAGE linker set")),
             Segment("upper EcoP15I site", ECOP_SITE),
             Segment("N6 splint tail", "N" * 6, placeholder=True)]
    sc.strand("upper linker", upper, label="5′ SOL-N6-AGA", mod3="p")
    sc.anneal("lower linker", [Segment("lower ligating strand", FIVE_LOWER)],
              to="upper linker", pair=("lower ligating strand", "upper paired handle"),
              label="5′ SOL-lower-AGA", mod5="p", mod3="/3AmMO/")
    sc.ligation_end("lower linker", "lower ligating strand", kind="splinted",
                    polarity="5-prime", owner="adapter",
                    text="5′-phosphate aligned by the N6/GN5 splint tail")
    sc.mark("upper linker", "N6 splint tail", "randomly anneals at the cDNA terminus")
    sc.labels("upper linker")
    return sc


def _five_prime_geometry(template: Construct | None = None,
                         linker: Scene | None = None) -> AdapterLigationGeometry:
    if template is None:
        template = _released_first_strand()
    sc = Scene()
    sc.strand("cDNA substrate", tuple(template),
              label="Cap-selected single-strand cDNA", mod3="OH")
    sc.ligation_end("cDNA substrate", "captured cDNA", kind="splinted",
                    polarity="3-prime", owner="substrate", text="cDNA 3′-OH")
    return AdapterLigationGeometry.known(
        "splinted", sc, linker if linker is not None else _five_prime_linker_scene(),
        statement="Table 1 prints a 3′-phosphate-blocked N6/GN5 upper strand and a 5′-phosphorylated, 3′-amino-blocked lower strand; the random upper tail splints the lower 5′ phosphate beside the cDNA 3′-OH.")


def _released_first_strand() -> Construct:
    return Construct((
        Segment("RT-primer EcoP15I handle", RT_ECOP[:15], "r1"),
        Segment("RT-primer N15", RT_ECOP[15:], placeholder=True),
        Segment("captured cDNA", "X" * 36, placeholder=True),
    ), name="Recovered cap-selected first cDNA")


def _five_prime_product() -> Scene:
    sc = Scene()
    sc.strand("ligated cDNA", [
        *_released_first_strand(),
        Segment("lower-linker-derived handle", FIVE_LOWER, "r1"),
    ], label="5′-linker-ligated cDNA")
    sc.junction("ligated cDNA", "captured cDNA", "lower-linker-derived handle",
                "splinted ssDNA ligation")
    sc.labels("ligated cDNA")
    return sc


def _second_strand_scene() -> Scene:
    sc = Scene.duplex([
        Segment("custom sequencing handle", LINKER_CORE, "r1"),
        Segment("three-base sample barcode", BARCODE, "cbc",
                feature=feature("sample_inline", "sample_index", "whitelist",
                                whitelist="published CAGE linker set")),
        Segment("EcoP15I site", ECOP_SITE),
        Segment("cap-derived cDNA", "X" * 36, placeholder=True),
        Segment("RT-primer EcoP15I site", RT_ECOP[:15], "r1"),
    ], label="second-strand CAGE duplex")
    sc.mark("top", "custom sequencing handle", "5′-biotinylated second-strand primer")
    sc.labels("top")
    return sc


def _three_prime_linker_scene() -> Scene:
    sc = Scene()
    sc.strand("3′ upper linker", [Segment("two-base 5-prime protrusion", "NN",
                                           placeholder=True),
                                   Segment("upper paired arm", revcomp(REV), "p7")],
              label="3′ upper linker")
    sc.anneal("3′ lower linker", [Segment("lower paired arm", THREE_LOWER, "p7")],
              to="3′ upper linker", pair=("lower paired arm", "upper paired arm"),
              unpaired=("two-base 5-prime protrusion",), label="3′ lower linker")
    sc.overhang("3′ upper linker", "two-base 5-prime protrusion", polarity="5-prime",
                owner="adapter", text="published 5′-NN protrusion")
    return sc


def _ecop15i_tag_end() -> Scene:
    sc = Scene()
    sc.strand("EcoP15I tag", [Segment("two-base EcoP15I end", "NN", placeholder=True),
                               Segment("paired tag bases", "X" * TAG_PAIRED_NT,
                                       placeholder=True)],
              label="EcoP15I-cut tag, overhang strand (27 nt of tag)")
    sc.overhang("EcoP15I tag", "two-base EcoP15I end", polarity="5-prime",
                owner="substrate", text="two-base EcoP15I end")
    return sc


def _three_prime_geometry(tag: Scene | None = None,
                          linker: Scene | None = None) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "cohesive", tag if tag is not None else _ecop15i_tag_end(),
        linker if linker is not None else _three_prime_linker_scene(),
        statement="Table 1 writes NN at the 5′ end of the 3′ upper linker; that two-base protrusion is the cohesive end used at the EcoP15I-cut tag boundary.")


def _final_scene() -> Scene:
    sc = Scene.duplex(list(FINAL_LIBRARY), label="96-bp CAGE tag")
    sc.junction("top", "EcoP15I recognition site", "cap-derived tag bases",
                "5′ linker / cap-tag boundary")
    sc.junction("top", "cap-derived tag bases", "3′-linker NN (tag positions 26–27)",
                "3′ linker ligation")
    sc.labels("top")
    return sc


def workflow() -> Workflow:
    w = Workflow(MolecularState("Capped RNA plus RT-N15-EcoP", tuple(_rt_scene().rows())))
    w.react("Reverse-transcribe toward the RNA cap, oxidize and biotinylate RNA diols, then cap-trap",
            _captured_scene().rows(), name="Cap-complete RNA/cDNA hybrid",
            note="RNase I removes unprotected RNA; only cDNA that protects the biotinylated cap remains attached for streptavidin capture.")
    w.ligate_adapter("Ligate the barcoded 5′ SOL linker to captured cDNA",
                      _five_prime_geometry(), _five_prime_product().rows(),
                      name="5′-linker-ligated cDNA",
                      note="N6 and GN5 upper linkers are mixed; their random tail supplies the transient splint while only the lower strand is covalently joined.")
    w.react("Prime with biotinylated 2nd SOL and synthesize the second strand",
            _second_strand_scene().rows(), name="Double-stranded CAGE construct",
            note="The exact second-strand primer recreates the custom sequencing handle upstream of the sample barcode and EcoP15I site.")
    w.react("Dephosphorylate the 5′ linker and cut 27 nt into cDNA with EcoP15I",
            _second_strand_scene().rows(), name="27-nt EcoP15I cap tag",
            note="Antarctic phosphatase suppresses linker dimers before EcoP15I creates the two-base tag end.")
    w.ligate_adapter("Ligate the exact 3′ linker and PCR-amplify",
                      _three_prime_geometry(), _final_scene().rows(),
                      name="96-bp CAGE tag library",
                      note="The upper strand's leading NN forms the source-written cohesive end; PCR forward/reverse primers complete the flow-cell-compatible product.")
    return w


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    rna=graph.input("capped_rna","5 µg total RNA (capped and uncapped)",MaterialKind.MOLECULAR,
                    primary=True)
    rt_primer=graph.input("rt_primer","RT-N15-EcoP primer",MaterialKind.OLIGO,state=RT_ECOP)
    rt=graph.input("reverse_transcriptase","PrimeScript reverse transcriptase, sorbitol/trehalose",
                   MaterialKind.CATALYST)
    hybrid=graph.product("hybrid","first-strand RNA/cDNA hybrids",
                         MaterialKind.MOLECULAR,
                         state=_cap_hybrid("RNA cap", exposed_end="Unpaired RNA 3′ end"))
    graph.react("reverse_transcribe","Reverse-transcribe toward the RNA cap",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(hybrid,))
    cap_source = "Takahashi et al. 2012, Procedure steps 11–18 and Fig. 1."
    cap_chemistry = graph.input("cap_chemistry", "Periodate diol oxidation",
                               MaterialKind.CONDITION, source=cap_source)
    oxidized = graph.product("oxidized_caps", "Hybrids with oxidized RNA ends",
                              MaterialKind.MOLECULAR,
                              state=_cap_hybrid("Oxidized cap", exposed_end="Oxidized RNA 3′ end"))
    graph.react("oxidize_caps", "Oxidize the cap and exposed RNA 3′ diols",
                StepKind.CHEMICAL_CONVERSION,
                ((hybrid, InputRole.TEMPLATE), (cap_chemistry, InputRole.CONDITION)),
                (oxidized,), source=cap_source)
    oxidation_cleanup = graph.input("oxidation_rnaclean", "RNAClean XP recovery after oxidation",
                                    MaterialKind.SELECTION, source=cap_source)
    oxidized_kept = graph.product("oxidized_kept", "Purified oxidized RNA–cDNA hybrids",
                                   MaterialKind.MOLECULAR, state=oxidized.state)
    oxidation_waste = graph.product("oxidation_waste", "Separated oxidation reagents and washes",
                                    MaterialKind.WASTE)
    graph.react("recover_oxidized", "Recover oxidized hybrids before biotinylation", StepKind.CLEANUP,
                ((oxidized, InputRole.TEMPLATE), (oxidation_cleanup, InputRole.SELECTION)),
                (oxidized_kept, oxidation_waste), source=cap_source)
    graph.discard(oxidation_waste, "Procedure steps 13–14 retain the cleaned hybrids.")
    biotin = graph.input("biotin_hydrazide", "Long-arm biotin hydrazide", MaterialKind.CONDITION,
                         source=cap_source)
    biotinylated=graph.product("biotinylated","hybrids biotinylated at cap and RNA 3′ diols",
                               MaterialKind.MOLECULAR,
                               state=_cap_hybrid("Biotinylated cap", exposed_end="Biotinylated RNA 3′ end"))
    graph.react("biotinylate_cap","Attach biotin to oxidized RNA ends",
                StepKind.CHEMICAL_CONVERSION,
                ((oxidized_kept,InputRole.TEMPLATE),(biotin,InputRole.CONDITION)),
                (biotinylated,), source=cap_source)
    rnase=graph.input("rnase_i","RNase ONE (RNase I)",MaterialKind.CATALYST)
    trimmed=graph.product("rnase_trimmed","hybrids with unprotected single-stranded RNA removed",
                          MaterialKind.MOLECULAR, state=_cap_hybrid("Biotinylated cap"))
    ss_rna=graph.product("ss_rna_fragments","cleaved unprotected RNA, including biotinylated 3′ ends and caps of incomplete cDNAs",
                         MaterialKind.MOLECULAR)
    graph.react("rnase_digest","Digest single-stranded RNA not protected by cDNA",
                StepKind.DIGESTION,((biotinylated,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),
                (trimmed,ss_rna))
    cap_cleanup = graph.input("cap_rnaclean", "RNAClean XP recovery after RNase I",
                              MaterialKind.SELECTION, source=cap_source)
    cleaned = graph.product("trimmed_hybrids_kept", "Cleaned RNA–cDNA hybrids before cap trapping",
                            MaterialKind.MOLECULAR, state=trimmed.state)
    removed = graph.product("trimmed_rna_excluded", "Short RNA products and wash fractions",
                            MaterialKind.WASTE)
    graph.react("recover_trimmed", "Separate short RNA products from the retained hybrids",
                StepKind.CLEANUP, ((trimmed, InputRole.TEMPLATE), (ss_rna, InputRole.TEMPLATE),
                                   (cap_cleanup, InputRole.SELECTION)),
                (cleaned, removed), source=cap_source)
    graph.discard(removed, "Procedure steps 17–18 remove the short fragments before cap trapping.")
    graph.declare_reviewed_scope(("oxidize_caps", "oxidation_rnaclean", "recover_oxidized",
                                  "biotin_hydrazide", "cap_rnaclean", "recover_trimmed"), cap_source)
    streptavidin=graph.input("streptavidin","tRNA-coated MPG Streptavidin beads; four wash buffers",
                            MaterialKind.SELECTION)
    captured=graph.product("captured","bead-bound cap-complete RNA/cDNA hybrids",
                           MaterialKind.MOLECULAR,state=_captured_scene())
    incomplete=graph.product("incomplete","unbound non-cap-complete cDNA",MaterialKind.WASTE)
    graph.react("cap_trap","Capture cDNA that protects a biotinylated RNA cap",
                StepKind.AFFINITY_CAPTURE,
                ((cleaned,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),
                (captured,incomplete))
    graph.discard(incomplete,"left in the cleared solution and washes")
    naoh=graph.input("naoh_release","50 mM NaOH, then Tris neutralization; AMPure XP",
                     MaterialKind.CONDITION)
    released=graph.product("ss_cdna","released cap-selected single-strand cDNA",
                           MaterialKind.MOLECULAR,
                           state=Construct(captured.state.strands["cDNA"].segs,
                                           name=_released_first_strand().name))
    bead_rna=graph.product("bead_rna","beads with biotinylated RNA",MaterialKind.WASTE)
    graph.react("release_cdna","Release cap-selected cDNA from the beads with alkali",
                StepKind.STRAND_SEPARATION,
                ((captured,InputRole.TEMPLATE),(naoh,InputRole.CONDITION)),(released,bead_rna))
    graph.discard(bead_rna,"beads are separated magnetically; only the supernatant is kept")
    linker5=graph.input("five_prime_linker","barcoded 5′ SOL linker, N6:GN5 mixture",
                        MaterialKind.ADAPTER,state=_five_prime_linker_scene())
    graph.annotate(SourceDiscrepancy(
        "five_prime_linker","Published N6:GN5 linker ratio differs",
        (SourceClaim("Takahashi et al. 2012, Introduction, 'Providing a priming site for the second strand cDNA synthesis'",
                     "The GN5 linker is used at a ratio of 5:1 with the random N6."),
         SourceClaim("Takahashi et al. 2012, Box 1, barcoded 5′ linker preparation",
                     "N6 and GN5 linkers are mixed at a final ratio N6:GN5 = 1:4 (3 µg + 3 µg vs 12 µg + 12 µg).")),
        "Draw both linker species without choosing a ratio.",
        "The ratio changes linker composition, not the drawn junction geometry.",
        "Which ratio was used for the reported libraries is not stated."))
    ligase5=graph.input("five_prime_ligase","DNA Ligation Kit Mighty Mix (PEG), 16 h",
                        MaterialKind.CATALYST)
    ligated_view = _five_prime_product()
    ligated_reference = Construct(ligated_view.strands["ligated cDNA"].segs,
                                 name="Recovered 5′-linker-ligated cDNA")
    linked=graph.product("linked","5′-linker-ligated cDNA",MaterialKind.MOLECULAR,
                         state=ligated_view,chemical_state=ligated_reference)
    graph.react("ligate_five_prime","Ligate the barcoded SOL linker to captured cDNA",
                StepKind.LIGATION,
                ((released,InputRole.TEMPLATE),(linker5,InputRole.STRUCTURAL),
                 (ligase5,InputRole.CATALYST)),(linked,),geometry=_five_prime_geometry(released.state, linker5.state))
    recovered = linked
    for pass_number, output_id in enumerate(("first_linker_eluate", "second_linker_eluate"), 1):
        step_id = f"linker_cleanup_{pass_number}"
        beads = graph.input(step_id + "_beads", f"AMPure XP for cleanup {pass_number}",
                            MaterialKind.SELECTION)
        eluate = graph.product(output_id, f"5′-linker-ligated cDNA after cleanup {pass_number}",
                               MaterialKind.MOLECULAR, state=recovered.state,
                               chemical_state=recovered.chemical_state)
        excluded = graph.product(step_id + "_excluded", "Excluded linker and cleanup fractions",
                                 MaterialKind.WASTE)
        graph.react(step_id, f"Recover linker-ligated cDNA by AMPure cleanup {pass_number}",
                    StepKind.CLEANUP, ((recovered, InputRole.TEMPLATE),
                                       (beads, InputRole.SELECTION)), (eluate, excluded),
                    source="CAGE protocol Steps 33–34, repeating Steps 6–10")
        graph.discard(excluded, "Excluded during AMPure cleanup")
        graph.declare_reviewed_scope((step_id, beads.id), SOURCE)
        recovered = eluate
    second_primer=graph.input("second_primer","5′-biotinylated 2nd SOL primer",
                              MaterialKind.OLIGO,state=Construct((Segment("2nd SOL", SECOND_STRAND_PRIMER),)))
    polymerase=graph.input("second_polymerase","TaKaRa LA Taq; 94/42/68 °C",
                           MaterialKind.CATALYST)
    second_copy = PrimerExtension(
        recovered.chemical_state, second_primer.state, len(SECOND_STRAND_PRIMER),
        "The printed 2nd SOL primer pairs with the lower-linker-derived handle on the recovered cDNA.")
    copied_strand = second_copy.product("Source-qualified second CAGE strand")
    duplex_scene = Scene()
    duplex_scene.strand("second CAGE strand", list(copied_strand), mod5="biotin")
    first_parts = list(recovered.chemical_state)
    duplex_scene.anneal("original first cDNA",first_parts,to="second CAGE strand",
                        pair=(first_parts[0].name,copied_strand.segments[-1].name))
    duplex_scene.labels("second CAGE strand")
    duplex=graph.product("duplex","double-stranded CAGE construct",MaterialKind.MOLECULAR,
                         state=duplex_scene,chemical_state=copied_strand)
    graph.react("second_strand","Synthesize the second CAGE strand",StepKind.EXTENSION,
                ((recovered,InputRole.TEMPLATE),(second_primer,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(duplex,),geometry=second_copy)
    phosphatase=graph.input("phosphatase","Antarctic phosphatase",
                            MaterialKind.CATALYST)
    dephosphorylated=graph.product("dephosphorylated","5′-linker-dephosphorylated duplex",
                                   MaterialKind.MOLECULAR,state=duplex.state)
    graph.react("dephosphorylate","Dephosphorylate the 5′ linker",
                StepKind.DEPHOSPHORYLATION,
                ((duplex,InputRole.TEMPLATE),(phosphatase,InputRole.CATALYST)),
                (dephosphorylated,))
    cleanup_source = "Takahashi et al. CAGE Procedure steps 38–39"
    phosphatase_beads = graph.input("post_phosphatase_beads", "AMPure XP for the phosphatase-treated duplex",
                                    MaterialKind.SELECTION, source=cleanup_source)
    recovered_duplex = graph.product("post_phosphatase_eluate", "Recovered 30 µl duplex cDNA eluate",
                                     MaterialKind.MOLECULAR, state=dephosphorylated.state)
    excluded = graph.product("post_phosphatase_waste", "Excluded workup fractions after phosphatase",
                             MaterialKind.WASTE)
    graph.react("recover_dephosphorylated_cdna", "Purify and recover cDNA before EcoP15I digestion",
                StepKind.CLEANUP, ((dephosphorylated, InputRole.TEMPLATE),
                                   (phosphatase_beads, InputRole.SELECTION)),
                (recovered_duplex, excluded), source=cleanup_source)
    graph.discard(excluded, "Excluded during post-phosphatase AMPure recovery.")
    graph.declare_reviewed_scope(("post_phosphatase_beads", "recover_dephosphorylated_cdna"),
                                 cleanup_source)
    ecop=graph.input("ecop15i","EcoP15I with sinefungin, 37 °C 3 h; MgCl2, 65 °C inactivation",
                     MaterialKind.CATALYST)
    tag=graph.product("cap_tag","27-nt EcoP15I cap tag",MaterialKind.MOLECULAR,
                      state=_ecop15i_tag_end())
    long_piece=graph.product("long_piece","distal non-biotinylated EcoP15I cleavage product",
                             MaterialKind.MOLECULAR)
    graph.react("digest","Cut 27 nt into cap-derived cDNA",StepKind.DIGESTION,
                ((recovered_duplex,InputRole.TEMPLATE),(ecop,InputRole.CATALYST)),
                (tag,long_piece))
    graph.annotate(DetailView(
        "cap_tag","27-nt tag window",
        "The paper states a 27-nt tag and a 96-bp final product. With the Table 1 "
        "linkers, that length places the 3′ linker's 5′ NN at tag positions 26–27, "
        "opposite the cDNA-derived two-base overhang; this placement is derived."))
    linker3=graph.input("three_prime_linker","two-base-overhang 3′ linker",
                        MaterialKind.ADAPTER,state=_three_prime_linker_scene())
    ligase3=graph.input("three_prime_ligase","T4 DNA ligase, 16 °C 16 h",
                        MaterialKind.CATALYST)
    ligated=graph.product("ligated","dual-linker CAGE tag",MaterialKind.MOLECULAR,
                          state=pre_pcr_library())
    graph.react("ligate_three_prime","Ligate the exact 3′ linker",
                StepKind.LIGATION,
                ((tag,InputRole.TEMPLATE),(linker3,InputRole.STRUCTURAL),
                 (ligase3,InputRole.CATALYST)),(ligated,),geometry=_three_prime_geometry(tag.state, linker3.state))
    mpg2=graph.input("tag_streptavidin","tRNA-coated MPG Streptavidin beads; four wash buffers and water",
                     MaterialKind.SELECTION)
    bead_tags=graph.product("bead_tags","bead-bound biotinylated CAGE tags (PCR template)",
                            MaterialKind.MOLECULAR,state=pre_pcr_library())
    unbound=graph.product("unbound_linkers","3′-linker dimers, excess 3′ linker and unbiotinylated cleavage products",
                          MaterialKind.WASTE)
    graph.react("remove_three_linker","Capture biotinylated tags; wash away 3′ linkers",
                StepKind.AFFINITY_CAPTURE,
                ((ligated,InputRole.TEMPLATE),(long_piece,InputRole.TEMPLATE),
                 (mpg2,InputRole.SELECTION)),(bead_tags,unbound))
    graph.discard(unbound,"left in solution and washes")
    trial_template = graph.product("trial_template", "bead-bound cDNA aliquots for cycle testing",
                                   MaterialKind.MOLECULAR, state=bead_tags.state)
    bulk_template = graph.product("bulk_template", "remaining 12 µl bead-bound cDNA for bulk PCR",
                                  MaterialKind.MOLECULAR, state=bead_tags.state)
    graph.react("allocate_pcr", "Reserve cycle-test and bulk PCR aliquots of bead-bound cDNA",
                StepKind.SPLIT, ((bead_tags, InputRole.TEMPLATE),),
                (trial_template, bulk_template), changes_molecule=False)
    graph.annotate(DetailView(
        "trial_template", "Cycle testing and bulk amplification",
        "Use separate aliquots of the captured bead-bound cDNA for trial PCRs. "
        "Measure size and concentration on 1 µl from each trial by Bioanalyzer. "
        "Apply the chosen cycle count to the six bulk PCRs using the remaining 12 µl of cDNA."))
    geometry = PCRGeometry.exact(
        bead_tags.state, PCRPrimer("PCR Forward", FWD, anneal_nt=len(FWD) - len(FWD_TAIL)),
        PCRPrimer("PCR Reverse", REV),
        statement="Table 1 primers: the forward primer's 3′ 21 nt match the 5′ linker "
                  "handle and its 5′ tail completes the P5 side; the reverse primer "
                  "equals the 3′ lower linker.")
    def amplify(prefix, template, label, conditions=()):
        forward = graph.input(prefix + "_forward", "Published CAGE forward PCR primer",
                              MaterialKind.OLIGO, state=FWD)
        reverse = graph.input(prefix + "_reverse", "Published CAGE reverse PCR primer",
                              MaterialKind.OLIGO, state=REV)
        polymerase = graph.input(prefix + "_polymerase", "Phusion High-Fidelity DNA polymerase",
                                 MaterialKind.CATALYST)
        product = graph.product(prefix + "_pcr_product", FINAL_LIBRARY.name,
                                MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
        graph.react(prefix + "_pcr", label, StepKind.PCR,
                    ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST), *conditions),
                    (product,), geometry=geometry)
        return product

    trial_product = amplify("trial", trial_template,
                            "Test candidate cycle counts on bead-bound cDNA aliquots")
    trial_qc = graph.product("trial_qc", "1 µl from each cycle-test PCR for Bioanalyzer",
                             MaterialKind.QC, state=FINAL_LIBRARY)
    trial_remainder = graph.product("trial_remainder", "remaining cycle-test PCR product",
                                    MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    chosen_cycles = graph.product("chosen_cycles", "Bulk PCR cycle count determined by Bioanalyzer",
                                  MaterialKind.CONDITION)
    graph.react("allocate_trial_qc", "Measure size and concentration on the test PCR aliquots",
                StepKind.SPLIT, ((trial_product, InputRole.TEMPLATE),),
                (trial_qc, trial_remainder, chosen_cycles), changes_molecule=False)
    graph.mark_terminal(Terminal(trial_qc.id, Disposition.QC,
                                 "The check determines cycle count for bulk PCR in Procedure step 54."))
    graph.mark_terminal(Terminal(trial_remainder.id, Disposition.UNRESOLVED,
                                 "Procedure step 53 permits storage and gives no further transfer."))
    bulk_source = "Takahashi et al. 2012, Procedure steps 54–57"
    bulk_aliquots = tuple(
        graph.product(f"bulk_template_{i}", f"Bead-bound cDNA allocated to bulk PCR tube {i}",
                      MaterialKind.MOLECULAR, state=bulk_template.state)
        for i in range(1, 7)
    )
    graph.react("allocate_bulk_tubes", "Split the remaining bead-bound cDNA across six bulk PCR tubes",
                StepKind.SPLIT, ((bulk_template, InputRole.TEMPLATE),), bulk_aliquots,
                changes_molecule=False, source=bulk_source)
    amplified = [
        amplify(f"bulk_{i}", template, f"Amplify bulk PCR tube {i} at the tested cycle count",
                ((chosen_cycles, InputRole.CONDITION),))
        for i, template in enumerate(bulk_aliquots, 1)
    ]
    pools = []
    for i, batch in enumerate((amplified[:3], amplified[3:]), 1):
        pool = graph.product(f"bulk_pcr_pool_{i}", f"Three-reaction pool {i} from one CAGE library",
                             MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
        graph.react(f"pool_bulk_pcr_{i}", f"Combine three bulk PCRs in tube {i}",
                    StepKind.POOL, tuple((product, InputRole.TEMPLATE) for product in batch),
                    (pool,), changes_molecule=False, source=bulk_source)
        pools.append(pool)
    exo = graph.input("exonuclease_i", "Exonuclease I for each three-reaction PCR pool",
                      MaterialKind.CATALYST)
    exo_condition = graph.input("exonuclease_conditions", "Mix on ice and incubate 30 min at 37 °C",
                                MaterialKind.CONDITION, source=SOURCE)
    treated = graph.product("exo_treated", "Duplex tags and digestion products in the same pooled reactions",
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    partner = graph.product("exo_treated_second_pool",
                            "Second Exonuclease I-treated pool from the same library",
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    for i, (pool, result) in enumerate(zip(pools, (treated, partner)), 1):
        graph.react(f"exo_cleanup_{i}", f"Digest excess PCR primers in tube {i}",
                    StepKind.DIGESTION, ((pool, InputRole.TEMPLATE), (exo, InputRole.CATALYST),
                                         (exo_condition, InputRole.CONDITION)),
                    (result,), source=bulk_source)
    graph.mark_terminal(Terminal(
        partner.id, Disposition.UNRESOLVED,
        "Step 57 describes the same QIAquick workup for a treated tube. "
        "The graph follows the first tube through that parallel workup.",
    ))
    graph.declare_reviewed_scope(
        ("allocate_bulk_tubes", "pool_bulk_pcr_1", "pool_bulk_pcr_2",
         "exo_cleanup_1", "exo_cleanup_2",
         *(f"bulk_{i}_{part}" for i in range(1, 7)
           for part in ("forward", "reverse", "polymerase", "pcr"))),
        bulk_source,
    )
    qiaquick = ("Takahashi et al., Procedure step 57; QIAGEN QIAquick Spin Handbook "
                "07/2002, pp. 18–20, shared PCR-purification steps.")
    column = graph.input("qiaquick", "QIAquick PCR purification membrane",
                         MaterialKind.SELECTION, source=qiaquick)
    binding_buffer = graph.input("qiaquick_binding", "Kit Buffer PB",
                                 MaterialKind.CONDITION, source=qiaquick)
    retained = graph.product("column_bound_tags", "Representative membrane-bound CAGE tag fraction",
                             MaterialKind.MOLECULAR, state=treated.state, inferred=True)
    flow = graph.product("column_flowthrough", "Separated load flow-through",
                         MaterialKind.WASTE, inferred=True)
    graph.react("bind_tags", "Bind tags from the Exonuclease I-treated pool",
                StepKind.AFFINITY_CAPTURE,
                ((treated, InputRole.TEMPLATE), (binding_buffer, InputRole.CONDITION),
                 (column, InputRole.SELECTION)), (retained, flow), source=qiaquick)
    graph.discard(flow, "The reference kit workup removes the flow-through.")
    wash_buffer = graph.input("qiaquick_wash", "Kit Buffer PE",
                              MaterialKind.CONDITION, source=qiaquick)
    washed = graph.product("column_washed_tags", "Representative CAGE tags on the washed membrane",
                           MaterialKind.MOLECULAR, state=retained.state, inferred=True)
    wash = graph.product("column_waste", "Separated column wash and residual buffer",
                         MaterialKind.WASTE, inferred=True)
    graph.react("wash_tags", "Wash the membrane and clear residual Buffer PE",
                StepKind.CLEANUP, ((retained, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
                (washed, wash), source=qiaquick)
    graph.discard(wash, "The reference wash fractions are excluded before the eluate is collected.")
    eb = graph.input("qiaquick_elution", "Procedure step 57 specifies 10 µl Buffer EB",
                     MaterialKind.CONDITION, source=qiaquick)
    eluate = graph.product("purified_tags", "Recovered CAGE tag eluate",
                           MaterialKind.MOLECULAR, state=washed.state)
    residual = graph.product("column_residual", "Used column with possible DNA carryover",
                             MaterialKind.MOLECULAR, inferred=True)
    graph.react("purify_tags", "Recover CAGE tags in the source 10 µl EB eluate",
                StepKind.EXTRACTION, ((washed, InputRole.TEMPLATE), (eb, InputRole.CONDITION)),
                (eluate, residual), source=qiaquick)
    graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                 "The used column lies outside the recovered CAGE library."))
    graph.annotate(SourceDiscrepancy(
        "purify_tags", "CAGE-specific QIAquick conditions",
        (SourceClaim("Takahashi Procedure steps 57–58 and Fig. 5", "96 bp product; 10 µl EB"),
         SourceClaim("QIAGEN QIAquick Spin Handbook 07/2002, pp. 17–20",
                     "Nominal 100 bp lower size limit; 30 or 50 µl elution options")),
        "The schematic follows the CAGE protocol’s 96 bp tag and 10 µl EB recovery.",
        "The kit source establishes binding and wash roles. The CAGE protocol specifies "
        "its own elution volume.", "Recovery efficiency for the 96 bp product remains unassigned."))
    graph.declare_reviewed_scope((
        "qiaquick", "qiaquick_binding", "bind_tags", "qiaquick_wash", "wash_tags",
        "qiaquick_elution", "purify_tags",
    ), qiaquick)
    retained = graph.product("retained_tags", FINAL_LIBRARY.name,
                             MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    aliquot = graph.product("final_qc_aliquot", "1 µl purified eluate for Bioanalyzer DNA 1000",
                           MaterialKind.QC)
    graph.react("allocate_final_qc", "Take the final Bioanalyzer aliquot from purified CAGE tags",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (retained, aliquot))
    assay = graph.input("final_qc_assay", "Agilent Bioanalyzer DNA 1000 assay",
                        MaterialKind.CONDITION, source=SOURCE)
    final_qc = graph.product("final_qc", "Analytical concentration and tag-size trace",
                             MaterialKind.QC)
    graph.react("assess_final_qc", "Measure tag concentration and inspect the size trace",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                (final_qc,), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(final_qc.id, Disposition.QC, "Procedure step 58 concentration check."))
    graph.declare_reviewed_scope(("final_qc_assay", "assess_final_qc"), SOURCE)
    loading_source = "Takahashi et al. 2012, Procedure steps 59–61"
    alkali = graph.input("cluster_denaturant", "HP3 sodium hydroxide in Tris-diluted library",
                         MaterialKind.CONDITION, source=loading_source)
    separated_tags = Scene()
    separated_tags.strand("Tag strand", FINAL_LIBRARY.segments)
    separated_tags.strand("Complementary strand", complement_segments(FINAL_LIBRARY.segments))
    denatured = Scene()
    denatured.strand("Tag strand", FINAL_LIBRARY.segments)
    reciprocal = Scene()
    reciprocal.strand("Complementary strand", complement_segments(FINAL_LIBRARY.segments))
    tag = graph.product("denatured_tag", "Tag strands in the denatured mixture",
                        MaterialKind.MOLECULAR, state=denatured)
    complement = graph.product("denatured_complement", "Reciprocal strands in the same mixture",
                               MaterialKind.MOLECULAR, state=reciprocal)
    graph.react("denature_tags", "Denature the purified CAGE tags for cluster generation",
                StepKind.STRAND_SEPARATION,
                ((retained, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)),
                (tag, complement), source=loading_source)
    hybridization_buffer = graph.input("cluster_buffer", "HT1 hybridization buffer",
                                        MaterialKind.CONDITION, source=loading_source)
    library = graph.product("library", "Denatured CAGE tags in the loading mixture",
                            MaterialKind.LIBRARY, state=separated_tags)
    graph.react("load_tags", "Dilute the separated tags for flow-cell loading",
                StepKind.GENERIC,
                ((tag, InputRole.TEMPLATE), (complement, InputRole.TEMPLATE),
                 (hybridization_buffer, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=loading_source)
    graph.declare_reviewed_scope(("cluster_denaturant", "denature_tags", "cluster_buffer",
                                  "load_tags"), loading_source)
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1",), read_lengths={"Read 1": 50},
        limitation="The selected Step 61 HiSeq 2000 run uses 50 single-read cycles. "
                   "The GAIIx 36-cycle option uses the same Step 59–60 CAGE tag preparation "
                   "and Table 1 custom primer. Step 61 presents alternative instruments "
                   "without assigning a split of this physical stock. "
                   "The duplex reference locates its binding site before strand separation. "
                   "Steps 62–68 process raw reads after acquisition; TagDust filters linker-derived "
                   "artifacts before mapping and tag-start counting.",
    ))
    graph.declare_reviewed_scope((
        "capped_rna","rt_primer","reverse_transcriptase","reverse_transcribe",
        "cap_chemistry","biotinylate_cap","rnase_i","rnase_digest","streptavidin","cap_trap",
        "naoh_release","release_cdna","five_prime_linker","five_prime_ligase","ligate_five_prime",
        "second_primer","second_polymerase","second_strand",
        "phosphatase","dephosphorylate","ecop15i","digest","three_prime_linker",
        "three_prime_ligase","ligate_three_prime","tag_streptavidin","remove_three_linker",
        "allocate_pcr","trial_forward","trial_reverse","trial_polymerase","trial_pcr",
        "allocate_trial_qc","exonuclease_i",
        "exonuclease_conditions","allocate_final_qc","library"),SOURCE)
    return graph.require_publishable()
