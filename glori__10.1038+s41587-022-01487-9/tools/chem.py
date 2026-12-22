"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from copy import deepcopy

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, Workflow, feature, revcomp
import illumina as il
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import chain, molecule, role
import seqprimers as sp
from rna_end_readout import BaseConversionReadout


TITLE = 'GLORI — absolute m6A quantification by A-to-I conversion'
NOTES = '01_glori.html'
SOURCE = 'Liu et al., Nature Biotechnology (2023), <a href="https://doi.org/10.1038/s41587-022-01487-9">doi:10.1038/s41587-022-01487-9</a>; detailed protocol: Shen et al., Nature Protocols (2024), <a href="https://doi.org/10.1038/s41596-023-00937-1">doi:10.1038/s41596-023-00937-1</a>.'
SUMMARY = ('The modified-eCLIP Methods report paired 150-base reads. Analysis uses the '
           'RNA-sense Read 2 after removing its 10-base UMI. The conversion-sensitive '
           'A-to-I signal distinguishes candidate methylated sites.')
CAVEAT = ("Liu’s 2023 modified-eCLIP Methods names P5 and indexed P7. Shen’s 2024 "
          "protocol uses the same three adapter/RT oligos and identifies the E7335S "
          "universal and indexed primers. The diagram draws those E7335 primers as an "
          "inferred stand-in for the 2023 primers, which Liu 2023 names only as “P5 and "
          "Illumina-indexed P7” without sequences or the index used per sample.")
VENDOR = ("NEB E7335 Set 1 primer table, v8.0_6/24 p. 5; Shen 2024 Reagents "
          "and Step 92")
FINAL_CAPTION = "Inferred P5/P7 library from the modified-eCLIP branch · E7335-compatible model"
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"])
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
SEQUENCING_ENDING = 'Liu 2023 Methods: the eCLIP-branch libraries were sequenced on Illumina HiSeq X Ten as paired-end 2 × 150 base reads; the 2024 Nature Protocols Step 121 gives the same paired-end 150-bp setting. Only read R2 was analysed, because R2 is sense to the original RNA; the 10-bp UMI at the 5′ end of R2 is used for duplicate removal and then trimmed. This matches the model, where Read 2 is primed from the UMI adapter arm. The 58 PRJNA866163 RunInfo records report SINGLE layout and mean 150 deposited bases per spot across HiSeq X Ten and NovaSeq 6000. The repeated three-kit GEO preparation field does not identify a kit for each archived sample. Its single deposited read is compatible with the Read 2 analysis, but the archive records do not identify that mate. The NEBNext Small RNA and SMARTer Pico Input libraries have their own construction paths, even though the same HiSeq X Ten 2 × 150 acquisition is reported. This endpoint covers modified eCLIP. The sample-index read length is not stated.'
SEQUENCING_LIMIT = ("The primer contacts follow the E7335 primers named in Shen 2024 (inferred). Liu 2023 "
                    "does not print its P5/indexed P7 sequences, the index used per sample or index-read cycles.")

def oligos():
    return ("Liu 2023 Methods, 3′ linker — 5′rAPP-AGATCGGAAGAGCGTCGTG-3SpC3 (2024 Supplementary Table 1 prints rAppAGATCGGAAGAGCGTCGTG; 2024 Reagents state the 5′ adenylation and 3′ C3 chain)",
            'Liu 2023 Methods, reverse transcription primer — ACACGACGCTCTTCCGATCT',
            "Liu 2023 Methods, 5′ adapter (UMI) — 5′Phos-NNNNNNNNNNAGATCGGAAGAGCACACGTCTG-3SpC3 (2024 '3′ DNA adaptor'; Reagents state the 5′ phosphate and 3′ C3 spacer)")

def workflow() -> Workflow:
    readout = BaseConversionReadout("glyoxal plus nitrite", "adenosine", "inosine", "G", "m6A")
    return chain(molecule("fragmented poly(A) RNA", (role("RNA containing A and m6A"),)), (
        ("Protect guanosines with glyoxal",
         molecule("glyoxal-protected RNA", (role("RNA"), role("protected G"), role("A and m6A exposed"))),
         "G protection suppresses unwanted guanosine deamination during the nitrite reaction."),
        ("Deaminate unmethylated A with nitrite",
         molecule("GLORI-converted RNA population", (role(f"{readout.converted_base} converted to {readout.product}"), role(f"{readout.protected_base} remains chemically unconverted"))),
         "Liu 2023 Methods: 750 mM NaNO2, 40 mM MES pH 6.0 and glyoxal for 8 h at 16 °C (an earlier repository note's extra 4 °C overnight incubation is not in the Methods or 2024 Step 23)."),
        ("Heat-deprotect guanosines and repair RNA ends",
         molecule("deprotected converted RNA", (role("A-to-I converted RNA with intact m6A"), role("ligatable termini"))),
         "Liu 2023 Methods: deprotection buffer (triethylammonium acetate/formamide) at 95 °C for 10 min; T4 PNK then removes 3′ phosphates before linker ligation."),
        ("Ligate the modified-eCLIP 3-prime RNA adapter",
         molecule("GLORI adapter-ligated RNA", (role("converted RNA"),
                  Segment("published 3-prime RNA adapter", "AGATCGGAAGAGCGTCGTG", "r1"))),
         "Liu 2023 Methods: 5′-adenylated, 3′-C3-blocked linker ligated by T4 RNA ligase 2 truncated KQ; excess linker removed with 5′ deadenylase and RecJf."),
        ("Reverse-transcribe with the published RT primer",
         molecule("GLORI cDNA", (Segment("published RT primer", "ACACGACGCTCTTCCGATCT", "r1"),
                  role("cDNA copying converted RNA: C opposite inosine"))),
         "Liu 2023 Methods: SuperScript III with this primer; excess primer digested by exonuclease I."),
        ("Ligate the ten-base-UMI DNA adapter to cDNA",
         molecule("UMI-tagged GLORI cDNA", (Segment("published RT primer", "ACACGACGCTCTTCCGATCT", "r1"),
                  role("cDNA copying converted RNA: C opposite inosine"), UMI,
                  Segment("published 3-prime cDNA adapter arm", "AGATCGGAAGAGCACACGTCTG", "r2"))),
         "Liu 2023 Methods: 5′-phosphorylated, 3′-C3-blocked adapter with ten degenerate UMI bases, ligated to the cDNA 3′ end on silane beads with T4 RNA ligase 1 (high concentration)."),
        ("Amplify with P5 and indexed P7 primers",
         protocol_graph().materials["library_library"].state,
         f"Unmodified A is read as {readout.read_as} in the RNA sense; retained A supports m6A estimates. "
         "The 2023 modified-eCLIP library uses 2 × 150 base paired reads on HiSeq X Ten."),
    ))



M23 = "Liu2023 published Methods, s41587-022-01487-9.pdf.txt lines2614–2659, 2685–2697"
LINKER = Segment("3′ RNA linker", revcomp(il.TRUSEQ_READ1[-19:]), "r1", note="5′ rApp; 3′ SpC3")
RT_PRIMER = Construct([Segment("RT 5′ extra A", "A", "r1"),
                       Segment("RT annealing region", il.TRUSEQ_READ1[-19:], "r1")], name="published RT primer")
UMI = Segment("10-nt UMI", "N"*10, "umi", placeholder=True, length_bp=10,
              feature=feature("umi", "umi", "random"))
DNA_ADAPTER_ARM = Segment("3′ DNA-adapter arm", il.TRIM_SEEN_IN_READ1[:22], "r2", note="3′ SpC3 block")


def _conditional_pcr_extensions(retained_strand):
    """Trace two complete first copies with the Shen 2024 E7335 reference primers."""
    template = Construct(retained_strand.segs, name=retained_strand.label)
    index_primer = Construct((
        Segment("P7", il.P7, "p7", inferred=True),
        Segment("i7", "NNNNNN", "cbc", inferred=True,
                feature=feature("e7335_reference_index", "sample_index", "whitelist", whitelist=VENDOR)),
        Segment("NEBNext index primer 3′ arm", il.TRUSEQ_READ2, "r2", inferred=True,
                note="E7335 Set 1: terminal phosphorothioate bond"),
    ), name="2024 E7335 index-primer family")
    first = PrimerExtension(
        template, index_primer, len(DNA_ADAPTER_ARM),
        statement="The reference NEBNext index-primer family pairs to the published cDNA adapter arm.",
        template_mod3=retained_strand.mod3,
    )
    rt_footprint = RT_PRIMER.top()
    universal_primer = Construct((
        Segment("P5 extension", il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
        Segment("Read 1 priming arm", il.TRUSEQ_READ1, "r1", inferred=True,
                note="E7335 Set 1: terminal phosphorothioate bond"),
    ), name="2024 NEBNext universal PCR primer")
    second = PrimerExtension(
        first.product("Reference indexed first copy"), universal_primer, len(rt_footprint),
        statement="The reference universal primer pairs to the RT-primer region in the computed first copy.",
    )
    return first, second


def _adapter(name, parts, *, mod5):
    sc = Scene()
    sc.strand("adapter", list(parts), label=name, mod5=mod5, mod3="SpC3 (blocked)")
    sc.ligation_end("adapter", parts[0].name, kind="single-strand", polarity="5-prime",
                    owner="adapter", text="5′ " + mod5 + " donor")
    return sc


def rt_priming_scene():
    sc = Scene()
    sc.strand("RNA", [role("converted RNA fragment"), LINKER], label="linker-ligated RNA", mod3="SpC3")
    sc.anneal("primer", list(RT_PRIMER), to="RNA", pair=("RT annealing region", LINKER.name),
              label="published RT primer (extra 5′ A)")
    sc.arrow("primer", "SuperScript III copies the converted RNA")
    return sc


def _digest_excess(graph, identifier, template, enzyme_label, product_label, *, excess=None):
    enzyme = graph.input(identifier+"_enzyme", enzyme_label, MaterialKind.CATALYST, source=M23)
    retained = graph.product(identifier+"_product", product_label, MaterialKind.MOLECULAR, state=template.state)
    substrates = (template,) if excess is None else (template, excess)
    graph.react(identifier, "Digest excess reagent: " + enzyme_label, StepKind.DIGESTION,
                (*((item, InputRole.TEMPLATE) for item in substrates),
                 (enzyme, InputRole.CATALYST)), (retained,),
                reason="Digestion products remain with the preparation until the subsequent purification.")
    return retained


def _purify(graph, identifier, template, label, *, retained_state=None):
    reagent = graph.input(identifier+"_condition", label, MaterialKind.SELECTION, source=M23)
    retained = graph.product(
        identifier+"_product", label+" retained material", MaterialKind.MOLECULAR,
        state=template.state if retained_state is None else retained_state,
        chemical_state=template.chemical_state, inferred=template.inferred,
    )
    removed = graph.product(identifier+"_excluded", "removed purification fraction", MaterialKind.WASTE)
    graph.react(identifier, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (reagent, InputRole.SELECTION)), (retained, removed), changes_molecule=False)
    graph.discard(removed, "physically removed during the named source purification")
    return retained


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input("input", "oligo(dT)-purified mRNA with m6A spike-in probes", MaterialKind.BIOLOGICAL,
                      state=molecule("source RNA", (role("mRNA containing A, G and m6A"),)), primary=True)
    frag = graph.input("fragment_condition", "NEB E6150S fragment buffer, 94 °C 4 min", MaterialKind.CONDITION, source=M23)
    fragments = graph.product("fragment_product", "fragmented mRNA", MaterialKind.MOLECULAR,
                              state=molecule("mRNA fragments", (role("RNA containing A, G and m6A"),)))
    graph.react("fragment", "Fragment the mRNA", StepKind.FRAGMENTATION,
                ((rna, InputRole.TEMPLATE), (frag, InputRole.CONDITION)), (fragments,))
    glyoxal = graph.input("protect_g_condition", "200 ng RNA, 6 µL 8.8 M glyoxal, 20 µL DMSO in 40 µL; "
                         "50 °C 30 min, then 10 µL saturated H₃BO₃, 50 °C 30 min", MaterialKind.CONDITION, source=M23)
    protected = graph.product("protect_g_product", "glyoxal-protected RNA", MaterialKind.MOLECULAR,
                              state=molecule("protected RNA", (role("glyoxal-protected G"), role("A and m6A in RNA"))))
    graph.react("protect_g", "Protect guanosines with glyoxal", StepKind.CHEMICAL_CONVERSION,
                ((fragments, InputRole.TEMPLATE), (glyoxal, InputRole.CONDITION)), (protected,))
    nitrite = graph.input("deaminate_condition", "750 mM NaNO₂, 40 mM MES pH6.0, glyoxal; 8 h 16 °C",
                          MaterialKind.CONDITION, source=M23)
    converted = graph.product("deaminate_product", "A-to-I-converted RNA population", MaterialKind.MOLECULAR,
                              state=molecule("converted RNA", (role("inosine formed from unmethylated A"),
                                            role("m6A remains chemically unconverted"), role("protected G"))))
    graph.react("deaminate", "Deaminate unmethylated adenosines to inosine", StepKind.CHEMICAL_CONVERSION,
                ((protected, InputRole.TEMPLATE), (nitrite, InputRole.CONDITION)), (converted,))
    converted = _purify(graph, "conversion_precipitation", converted,
                        "Ethanol-precipitate RNA after deamination")
    heat = graph.input("deprotect_condition", "triethylammonium acetate pH8.6/formamide; 95 °C 10 min",
                       MaterialKind.CONDITION, source=M23)
    deprotected = graph.product("deprotect_product", "deprotected converted RNA", MaterialKind.MOLECULAR,
                                state=molecule("converted RNA after deprotection", (role("RNA with inosine, m6A and restored G"),)))
    graph.react("deprotect", "Heat-deprotect guanosines", StepKind.THERMAL_TREATMENT,
                ((converted, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (deprotected,))
    deprotected = _purify(graph, "deprotect_precipitation", deprotected,
                          "Ethanol-precipitate RNA after deprotection")
    deprotected = _purify(graph, "deprotect_column", deprotected,
                          "Recover the deprotected RNA with RNA Clean & Concentrator")
    pnk = graph.input("repair_enzyme", "T4 PNK M0201S, 3′ dephosphorylation", MaterialKind.CATALYST, source=M23)
    repaired = graph.product("repair_product", "3′-OH converted RNA", MaterialKind.MOLECULAR,
                             state=molecule("RNA acceptor", (role("converted RNA fragment"),)))
    repaired.state.strands["molecule"].mod3 = "OH"
    graph.react("repair", "Remove RNA 3′ phosphates", StepKind.DEPHOSPHORYLATION,
                ((deprotected, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (repaired,))
    repaired = _purify(graph, "repair_precipitation", repaired, "Ethanol precipitate end-repaired RNA")
    linker = graph.input("ligate_adapter", "published 5′ rApp, 3′ SpC3 RNA linker", MaterialKind.ADAPTER,
                         state=_adapter("GLORI RNA linker", (LINKER,), mod5="rApp"), source=M23)
    rnl2 = graph.input("ligate_ligase", "T4 RNA ligase2 truncated KQ M0373S", MaterialKind.CATALYST, source=M23)
    acceptor = repaired.state.strands["molecule"]
    donor = linker.state.strands["adapter"]
    ligated_parts = (*acceptor.segs, *donor.segs)
    tagged_state = molecule("linker-ligated converted RNA", ligated_parts,
                            junctions=(("converted RNA fragment", LINKER.name, "RNA–linker ligation"),))
    tagged_state.strands["molecule"].mod3 = donor.mod3
    tagged = graph.product("ligate_product", "linker-tagged converted RNA", MaterialKind.MOLECULAR, state=tagged_state)
    graph.react("ligate", "Ligate preadenylated linker to RNA 3′ OH", StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL), (rnl2, InputRole.CATALYST)), (tagged,),
                geometry=AdapterLigationGeometry.known("single-strand", repaired.state, linker.state,
                    statement="Liu2023 Methods: preadenylated 3′-C3-blocked linker, PNK-treated RNA and Rnl2tr KQ. "
                              "Random RNA bases do not change this source-declared single-strand end chemistry."))
    deadenylase = graph.input("linker_deadenylase", "5′ deadenylase M0331S",
                              MaterialKind.CATALYST, source=M23)
    deadenylated = graph.product("linker_deadenylated", "RNA with deadenylated free-linker companions",
                                  MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("deadenylate_linker", "Deadenylate excess linker before RecJf digestion",
                StepKind.CHEMICAL_CONVERSION,
                ((tagged, InputRole.TEMPLATE), (deadenylase, InputRole.CATALYST)),
                (deadenylated,), source="Shen et al. Nature Protocols 2024, steps 47–48")
    tagged = _digest_excess(graph, "linker_cleanup", deadenylated, "RecJf M024S",
                           "Linker-ligated RNA with excess-linker digestion products")
    tagged = _purify(graph, "linker_precipitation", tagged, "Ethanol precipitate linker-ligated RNA")
    primer = graph.input("rt_primer", "ACACGACGCTCTTCCGATCT RT primer, 1 µL 2 µM", MaterialKind.OLIGO,
                          state=molecule("published RT primer", tuple(RT_PRIMER)), source=M23)
    rt = graph.input("rt_enzyme", "SuperScript III 18080093, 20 µL FS-buffer RT reaction", MaterialKind.CATALYST, source=M23)
    cdna_parts = (*tuple(RT_PRIMER), role("cDNA copied from converted RNA: C opposite inosine"))
    cdna_state = molecule("GLORI single-strand cDNA", cdna_parts)
    cdna_state.strands["molecule"].mod3 = "OH"
    cdna = graph.product("rt_product", "cDNA copying converted RNA", MaterialKind.MOLECULAR, state=cdna_state)
    excess_primer = graph.product("excess_rt_primer", "Unincorporated RT primer remaining in the reaction",
                                   MaterialKind.OLIGO, state=primer.state)
    graph.react("rt", "Reverse-transcribe the converted RNA with the printed primer", StepKind.REVERSE_TRANSCRIPTION,
                ((tagged, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (cdna, excess_primer))
    cdna = _digest_excess(graph, "primer_cleanup", cdna, "exonuclease I M0293S", "cDNA with excess-primer digestion products",
                          excess=excess_primer)
    cdna = _purify(graph, "cdna_purification", cdna, "MyOne Silane bead purification before DNA-adapter ligation")
    dna_adapter = graph.input("ligate_cdna_adapter", "5′-phosphorylated N10 DNA adapter, 3′ SpC3", MaterialKind.ADAPTER,
                             state=_adapter("GLORI cDNA adapter", (UMI, DNA_ADAPTER_ARM), mod5="phosphate"), source=M23)
    rnl1 = graph.input("ligate_cdna_ligase", "T4 RNA ligase1 high concentration M0437M, ligation on silane beads",
                       MaterialKind.CATALYST, source=M23)
    acceptor = cdna.state.strands["molecule"]
    donor = dna_adapter.state.strands["adapter"]
    tagged_cdna_parts = (*acceptor.segs, *donor.segs)
    tagged_cdna_state = molecule("UMI-adapter-tagged single-strand cDNA", tagged_cdna_parts,
                        junctions=((cdna_parts[-1].name, UMI.name, "cDNA–adapter ligation"),))
    tagged_cdna_state.strands["molecule"].mod3 = donor.mod3
    adapted = graph.product("ligate_cdna_product", "UMI-tagged GLORI cDNA", MaterialKind.MOLECULAR, state=tagged_cdna_state)
    graph.react("ligate_cdna", "Ligate the UMI DNA adapter to cDNA 3′ OH", StepKind.LIGATION,
                ((cdna, InputRole.TEMPLATE), (dna_adapter, InputRole.STRUCTURAL), (rnl1, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known("single-strand", cdna.state, dna_adapter.state,
                    statement="Liu2023 Methods: 5′-phosphorylated N10 adapter with 3′ C3 block ligated to cDNA on beads with Rnl1."))
    adapted = _purify(graph, "adapted_purification", adapted, "MyOne Silane bead purification after DNA-adapter ligation")
    parental = adapted.state.strands["molecule"]
    first, second = _conditional_pcr_extensions(parental)
    forward = graph.input("library_forward", "P5 universal primer family shown in Shen 2024",
                          MaterialKind.OLIGO, state=second.primer, inferred=True, source=VENDOR)
    reverse = graph.input("library_reverse", "Indexed P7 primer family shown in Shen 2024",
                          MaterialKind.OLIGO, state=first.primer, inferred=True, source=VENDOR)
    pol = graph.input("library_polymerase", "Library PCR polymerase; exact 2023 stock open",
                      MaterialKind.CATALYST, source=M23)
    retained_library = second.product("E7335-compatible GLORI library")
    product = Scene.duplex(
        retained_library.segments,
        label=retained_library.name,
        unpaired=tuple(part.name + "'" for part in retained_library if part.is_role_token()),
    )
    pcr_mixture = deepcopy(product)
    pcr_mixture.strand("parental cDNA", parental.segs,
                       label="Independent parental UMI-tagged cDNA",
                       mod5=parental.mod5, mod3=parental.mod3)
    pcr_mixture.strand("indexed first copy", first.product().segments,
                       label="First indexed copy supplies the universal-primer template")
    amplified = graph.product("library_amplified", "GLORI library PCR product",
                              MaterialKind.MOLECULAR, state=pcr_mixture,
                              chemical_state=retained_library, inferred=True)
    geometry = StrandPCRGeometry(
        adapted.state,
        (PCRStrandContact("molecule", reverse.id, first.primer, first.anneal_nt),),
        "The E7335 indexed primer extends first on the C3-blocked parental cDNA. Its daughter "
        "supplies the universal-primer site. Liu 2023 does not print its primer sequences.",
    )
    graph.react("library_pcr", "Populate both sequencing ends with universal and indexed PCR primers",
                StepKind.PCR, ((adapted, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                               (reverse, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)),
                (amplified,), geometry=geometry)
    cleaned = _purify(graph, "library_cleanup", amplified, "Recover amplified duplexes with XP beads",
                      retained_state=product)
    graph.annotate(Highlight("library_cleanup", "Recovery scope after PCR",
        "Liu 2023 uses 1.8× XP beads. The diagram follows the retained amplified duplex. "
        "Recovery of the original C3-blocked strand remains open."))
    gel = graph.input("library_gel", "8% TBE gel, recover 165–250-bp products (2023 setting)", MaterialKind.SELECTION, source=M23)
    library = graph.product("library_library", "GLORI modified-eCLIP library", MaterialKind.LIBRARY,
                            state=cleaned.state, chemical_state=cleaned.chemical_state, inferred=True)
    off = graph.product("library_gel_excluded", "PCR products outside 165–250-bp band", MaterialKind.WASTE)
    graph.react("library_size_select", "Recover the size-selected amplified library", StepKind.SELECTION,
                ((cleaned, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (library, off), changes_molecule=False)
    graph.discard(off, "excluded when the 165–250-bp gel band is excised")
    acquisition = graph.input("hiseq_xten", "Illumina HiSeq X Ten", MaterialKind.CONDITION,
                              source=M23)
    submitted = graph.product("submitted_library", "Gel-selected modified-eCLIP sequencing input",
                              MaterialKind.LIBRARY, state=library.state,
                              chemical_state=library.chemical_state, inferred=True, source=M23)
    graph.react("submit_library", "Sequence the selected modified-eCLIP library on HiSeq X Ten",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (acquisition, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=M23)
    graph.declare_reviewed_scope((acquisition.id, "submit_library", submitted.id), M23)
    graph.sequence(submitted, SequencingPlan(
        library=submitted.chemical_state, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        read_lengths=READ_LENGTHS, unassigned_roles=("Index 1 (i7)",),
        read_uses={"Read 1": "not_used", "Read 2": "extract_then_include"},
        limitation=SEQUENCING_LIMIT,
    ))
    graph.declare_reviewed_scope(("input", "fragment_condition", "fragment", "protect_g_condition", "protect_g",
        "deaminate_condition", "deaminate", "conversion_precipitation_condition", "conversion_precipitation",
        "deprotect_condition", "deprotect", "deprotect_precipitation_condition", "deprotect_precipitation",
        "deprotect_column_condition", "deprotect_column", "repair_enzyme", "repair",
        "repair_precipitation_condition", "repair_precipitation", "ligate_adapter", "ligate_ligase", "ligate",
        "linker_deadenylase", "deadenylate_linker", "linker_cleanup_enzyme", "linker_cleanup", "linker_precipitation_condition", "linker_precipitation", "rt_primer", "rt_enzyme", "rt",
        "primer_cleanup_enzyme", "primer_cleanup", "cdna_purification_condition", "cdna_purification", "ligate_cdna_adapter", "ligate_cdna_ligase", "ligate_cdna",
        "adapted_purification_condition", "adapted_purification", "library_forward", "library_reverse", "library_polymerase", "library_pcr",
        "library_cleanup_condition", "library_cleanup", "library_gel", "library_size_select", "library_library"), M23)
    graph.annotate(DetailView("rt", "Printed RT-primer landing",
        "The 19-base linker pairs with the RT primer's 19-base 3′ region; the primer's "
        "extra 5′ A remains unpaired. This establishes the declared local pairing, not conversion yield.",
        state=rt_priming_scene()))
    graph.annotate(DetailView("library_pcr", "INFERRED — indexed primer makes the first copy",
        "Shen 2024 Step 92 names the NEBNext index primer from E7335S. Its 22-base 3′ suffix "
        "pairs to the actual adapter arm shown in the 2023 preparation. A complete extension "
        "through the UMI, cDNA and printed RT primer produces the strand used in the next view. "
        "The six-base index window describes the vendor family; Liu 2023 does not name the index used per sample.",
        state=first))
    graph.annotate(DetailView("library_pcr", "Universal-primer extension on the indexed first copy",
        "The reference universal primer in Shen 2024 Step 92 binds a 20-base interval copied "
        "from the printed RT primer. The resulting strand retains P5, the copied i7 and P7 arm, "
        "and the UMI. Liu 2023 names this primer only as “P5”.", state=second))
    return graph.require_publishable()
