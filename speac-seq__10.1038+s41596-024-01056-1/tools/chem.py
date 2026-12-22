"""Protocol-owned source, molecular workflow and reaction graph."""
import illumina as il
import crispr as cr
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from types import SimpleNamespace
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind, Terminal)
from protocol_model import molecule, role

DEFINITION = SimpleNamespace(
    title='SPEAC-seq',
    doi='10.1038/s41596-024-01056-1',
    citation='Faust Akl et al., Nature Protocols (2024)',
    summary='CRISPR-perturbed and reporter cells are paired and cultured in droplets; functional fluorescence sorting precedes guide-cassette PCR and sequencing.',
    endpoint='Guide counts are compared between functionally sorted and control droplet fractions; this is a pooled screen, not a transcriptome library.',
    notes='01_speac_seq.html',
)
# The guide is the biological target insert; no synthetic guide barcode is
# inserted by this assay. Its identity is recovered from the sgRNA sequence.
# Cutadapt -g ACACCG...GTTTTAG extracts it between the hU6 +1 G and the scaffold.
SPACER_NT = 20
GUIDE = role("integrated guide sequence (library-specific)", length_bp=SPACER_NT, inferred=True)

# Verbatim from the defining protocol's "Oligonucleotides" list (Nature Protocols
# author manuscript PMC11805652, extracted lines 153-175; primers synthesized at IDT).
P5_STAGGERED = (
    ("0 nt stagger", "ATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGATGTCCACGAGGTCTCT"),
    ("1 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCGATGTCCACGAGGTCTCT"),
    ("2 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGCGATGTCCACGAGGTCTCT"),
    ("3 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTAGCGATGTCCACGAGGTCTCT"),
    ("4 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCAACGATGTCCACGAGGTCTCT"),
    ("5 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTTGCACCGATGTCCACGAGGTCTCT"),
    ("6 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTACGCAACGATGTCCACGAGGTCTCT"),
    ("7 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGAAGACCCGATGTCCACGAGGTCTCT"),
    ("8 nt stagger", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGAAGACCCTTGTGGAAAGGACGAAACACCG"),
)
P7_INDEX_PRIMER = "CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCCAATTCCCACTCCTTTCAAGACCT"
# Analysis anchor printed in the same protocol (line 703): Cutadapt -g ACACCG ... GTTTTAG.
GRNA_TRIM_ANCHORS = ("ACACCG", "GTTTTAG")

# Vector interior of the integrated lentiCRISPRv2 cassette.  Both SPEAC sources name
# the Brie library in lentiCRISPRv2 (Addgene #73632) and follow the Broad GPP protocol
# "PCR of sgRNAs for Illumina sequencing"; these invariant bases are transcribed from the
# deposited lentiCRISPRv2 backbone map (Addgene 52961, full sequence 244694): hU6 3' end
# (0-based offsets) at 2204-2239, scaffold from 4119, P7-primer site (reverse complement) at 4214-4238.
# The Brie member map itself was not read, so the cloned junction is INFERRED.
U6_SITE_UPSTREAM = cr.U6_UPSTREAM[:-10]          # GGCTTTATATATC, 5' of the primer site
FORWARD_SITE = cr.U6_UPSTREAM[-10:] + cr.U6_3PRIME_WITH_G   # TTGTGGAAAGGACGAAACACCG
SCAFFOLD_TO_P7_SITE = "TTTTTTGAATTCGCTAGCT"      # 52961 map 4195-4213
P7_VECTOR_SITE = "AGGTCTTGAAAGGAGTGGGAATTGG"     # 52961 map 4214-4238
DOWNSTREAM_VECTOR = "CTCCGGTGCCCGTCAGTGGGC"      # 52961 map 4239-4259
if SPACER_NT != cr.SPACER_LEN:
    raise ValueError("Brie spacer length")
# The one printed species whose 3' end has a lentiCRISPRv2 site (see the discrepancy).
FORWARD_SPECIES = dict(P5_STAGGERED)["8 nt stagger"]
FORWARD_STAGGER = FORWARD_SPECIES[len(il.P5) + len(il.TRUSEQ_READ1) - 4:-len(FORWARD_SITE)]
if FORWARD_SPECIES != il.P5 + il.TRUSEQ_READ1[4:] + FORWARD_STAGGER + FORWARD_SITE:
    raise ValueError("printed 8 nt stagger species decomposition")
P7_ANNEAL = P7_INDEX_PRIMER[-len(P7_VECTOR_SITE):]
if revcomp(P7_ANNEAL) != P7_VECTOR_SITE or not P7_INDEX_PRIMER.startswith(il.P7 + "N" * 8 + il.TRUSEQ_READ2):
    raise ValueError("printed P7 index primer decomposition")
# Species 0-7 share this printed 3' end, which has no site on the lentiCRISPRv2 map.
DIVERGENT_3PRIME = "GATGTCCACGAGGTCTCT"

TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a>.'
SUMMARY = ("SPEAC-seq compares guide representation in response-positive and control "
           "droplet pools. The sequence identifies the guide. The library index identifies "
           "the pool, so the comparison concerns pooled responses.")
CAVEAT = ("INFERRED interior: the vector bases between the two primer sites are transcribed from the "
          "deposited lentiCRISPRv2 backbone map (Addgene 52961), the backbone named for the Brie library; "
          "the Brie member map was not read, so the cloned hU6–guide–scaffold junction is inferred and the "
          "20-nt guide stays a placeholder. The drawn forward primer is the printed “8 nt stagger” species, "
          "the only printed species whose 3′ end matches lentiCRISPRv2; the other eight printed species "
          "end in a sequence absent from that vector (source discrepancy below). Read 1 length comes from "
          "the original Wheeler et al. study (1×75 bp); the protocol itself names no run.")


def _gdna_state():
    """Integrated cassette in genomic DNA, between the two printed primer sites."""
    return Construct((
        role("upstream proviral and genomic DNA"),
        Segment("hU6 promoter", U6_SITE_UPSTREAM, inferred=True),
        Segment("hU6 3′ end through +1 G", FORWARD_SITE, inferred=True),
        role("integrated guide sequence (library-specific)", length_bp=SPACER_NT, inferred=True),
        Segment("sgRNA scaffold", cr.SCAFFOLD_V1, inferred=True),
        Segment("Pol III terminator and vector span", SCAFFOLD_TO_P7_SITE, inferred=True),
        Segment("P7-primer vector site", P7_VECTOR_SITE, inferred=True),
        Segment("downstream EFS promoter", DOWNSTREAM_VECTOR, inferred=True),
        role("downstream proviral and genomic DNA"),
    ), name="integrated lentiCRISPRv2 guide cassette in gDNA")


def _final_library():
    return Construct((
        Segment("P5", il.P5),
        Segment("TruSeq Read 1 site", il.TRUSEQ_READ1[4:]),
        Segment("8-nt phasing stagger", FORWARD_STAGGER),
        Segment("hU6 3′ end through +1 G", FORWARD_SITE),
        GUIDE,
        Segment("sgRNA scaffold", cr.SCAFFOLD_V1, inferred=True),
        Segment("Pol III terminator and vector span", SCAFFOLD_TO_P7_SITE, inferred=True),
        Segment("P7-primer vector site", P7_VECTOR_SITE),
        Segment("TruSeq Read 2 site (complement)", revcomp(il.TRUSEQ_READ2)),
        Segment("i7 sample index", "N" * 8, "cbc", length_bp=8,
                feature=feature("speac_sample_index", "sample_index", "unknown")),
        Segment("P7 (complement)", revcomp(il.P7)),
    ), name="SPEAC indexed guide amplicon (8 nt stagger species)")

FINAL_LIBRARY = _final_library()
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])
FINAL_CAPTION = ("INFERRED interior — indexed guide amplicon drawn with the printed 8 nt stagger species: "
                 "Read 1 crosses the stagger and hU6 3′ end into the guide; the i7 index identifies the pool.")
SEQUENCING_INTRO = DEFINITION.endpoint
READ_LENGTHS = {"Read 1": 75}
SEQUENCING_ENDING = DEFINITION.endpoint


def oligos():
    rows = ["<b>P5 staggered primer mix for Illumina sequencing</b> (IDT; one species per stagger, pooled at 100 µM)"]
    rows += [f"{name} — 5′-{seq}-3′" for name, seq in P5_STAGGERED]
    rows.append("<b>P7 index primer for lentiCRISPRv2</b> (unique per reaction; N<sub>8</sub> is the sample index)")
    rows.append(f"5′-{P7_INDEX_PRIMER}-3′")
    return tuple(rows)


def _p5_mix_state():
    """The ordering mix is nine separate species, each transcribed whole."""
    sc = Scene()
    for name, seq in P5_STAGGERED:
        # The "0 nt" row is printed with internal spaces in the author manuscript, so
        # reading it as one continuous 75-mer is this model's transcription, not a
        # verbatim string; it is therefore drawn and checked as inferred.
        spaced = name.startswith("0 ")
        sc.strand(name, [Segment(name, seq, "r1", inferred=spaced)], label=name)
        sc.labels(name)
    return sc


def _p7_state():
    return Construct((
        Segment("P7 and i7 landing", il.P7),
        Segment("eight-base sample index, unassigned per reaction", "N" * 8, "cbc",
                length_bp=8,
                feature=feature("speac_sample_index", "sample_index", "unknown")),
        Segment("TruSeq Read 2 site", il.TRUSEQ_READ2),
        Segment("lentiCRISPRv2-annealing 3′ end", P7_ANNEAL),
    ), name="P7 index primer")


def _screen_population_state(label, effector, reporter):
    """Cellular populations and their integrated target are not one strand."""
    sc = Scene()
    sc.strand("effector population", [role(effector)], label=label+": effector cells")
    sc.strand("integrated guide target", [GUIDE], label="guide target within effector-cell genomic DNA")
    sc.strand("reporter population", [role(reporter)], label=label+": reporter cells")
    return sc


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    final = FINAL_LIBRARY
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    cells = graph.input(
        "cell_pools", "CRISPR-perturbed effector cells and fluorescent reporter cells",
        MaterialKind.BIOLOGICAL,
        state=_screen_population_state("pooled screen cells", "effector cells",
                                       "reporter cells"), primary=True)
    droplets = graph.input("pairing_condition", "picolitre one-to-one droplet pairing condition",
                           MaterialKind.CONDITION)
    paired = graph.product("paired_droplets", "one-effector/one-reporter droplets",
                           MaterialKind.MOLECULAR,
                           state=_screen_population_state("co-culture droplet",
                               "perturbed cell", "fluorescent reporter cell"))
    pairing_failures = graph.product("pairing_failures", "empty or incorrectly paired droplets",
                                     MaterialKind.MOLECULAR)
    graph.react("pair_cells", "Pair one perturbed and one reporter cell per droplet",
                StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)),
                (paired, pairing_failures))
    graph.mark_terminal(Terminal(pairing_failures.id, Disposition.UNRESOLVED,
        "Partitioning does not physically remove unpaired droplets; their collection depends on later fluorescence gates."))
    response_gate = graph.input("response_gate", "functional fluorescence sort gates",
                                MaterialKind.SELECTION)
    positive = graph.product("positive_droplets", "response-positive droplet fraction",
                             MaterialKind.MOLECULAR, state=paired.state)
    control = graph.product("control_droplets", "response-control droplet fraction",
                            MaterialKind.MOLECULAR, state=paired.state)
    graph.react("sort_response", "Sort droplets by functional response",
                StepKind.SELECTION,
                ((paired, InputRole.TEMPLATE), (response_gate, InputRole.SELECTION)),
                (positive, control))
    reviewed = ["cell_pools", "pairing_condition", "pair_cells", "response_gate",
                "sort_response"]

    def recover(prefix: str, template, label: str):
        pfo = graph.input(prefix + "_pfo", "20% (vol/vol) PFO in HFE-7500 droplet-breaking reagent",
                          MaterialKind.CONDITION)
        aqueous = graph.product(prefix + "_aqueous", label + " recovered aqueous cell phase",
                                MaterialKind.MOLECULAR,
                                state=_screen_population_state(label + " broken-droplet cells",
                                               "sorted effector cells", "sorted reporter cells"))
        oil = graph.product(prefix + "_oil", label + " fluorinated oil phase",
                            MaterialKind.WASTE)
        graph.react(prefix + "_break", "Break the emulsion and keep the aqueous cell layer",
                    StepKind.SOLUBILIZATION,
                    ((template, InputRole.TEMPLATE), (pfo, InputRole.CONDITION)),
                    (aqueous, oil))
        graph.discard(oil, "the fluorinated phase is separated from the aqueous cells by a 1,000g spin")
        extraction = graph.input(prefix + "_extraction",
                                 "Qiagen Blood and Tissue DNA isolation kit (two 200 µL elutions)",
                                 MaterialKind.CONDITION)
        dna = graph.product(prefix + "_dna", label + " integrated guide-cassette gDNA",
                            MaterialKind.MOLECULAR, state=_gdna_state())
        graph.react(prefix + "_recover", "Isolate genomic DNA from the recovered cells",
                    StepKind.EXTRACTION,
                    ((aqueous, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                    (dna,))
        beads = graph.input(prefix + "_precleanup", "AMPure XP beads at 2× beads-to-sample, 40 µL elution",
                            MaterialKind.CONDITION)
        concentrated = graph.product(prefix + "_dna_clean", label + " concentrated gDNA template",
                                     MaterialKind.MOLECULAR, state=dna.state)
        preclean_waste = graph.product(prefix + "_preclean_waste",
                                       label + " unbound gDNA cleanup supernatant", MaterialKind.WASTE)
        graph.react(prefix + "_concentrate", "Concentrate the eluted gDNA on AMPure XP beads",
                    StepKind.CLEANUP,
                    ((dna, InputRole.TEMPLATE), (beads, InputRole.CONDITION)),
                    (concentrated, preclean_waste))
        graph.discard(preclean_waste, "removed with the cleanup supernatant")
        reviewed.extend((prefix + "_pfo", prefix + "_break", prefix + "_oil",
                         prefix + "_extraction", prefix + "_recover",
                         prefix + "_precleanup", prefix + "_concentrate"))

        forward = graph.input(prefix + "_forward", "P5 staggered primer mix",
                              MaterialKind.OLIGO, state=_p5_mix_state())
        reverse = graph.input(prefix + "_reverse",
                              "P7 index primer for lentiCRISPRv2, unique per reaction",
                              MaterialKind.OLIGO, state=_p7_state())
        polymerase = graph.input(prefix + "_polymerase", "TaKaRa ExTaq polymerase",
                                 MaterialKind.CATALYST)
        program = graph.input(prefix + "_program",
                              "0.5 µM each primer mix; 28–35 cycles of 95 °C 30 s, 53 °C 30 s, 72 °C 30 s "
                              "(35 cycles below 2,000 sorted droplets); ExTaq printed as 75 mU, unit assignment unresolved",
                              MaterialKind.CONDITION)
        amplicon = graph.product(prefix + "_amplicon", label + " indexed guide amplicon",
                                 MaterialKind.LIBRARY, state=final)
        graph.react(prefix + "_pcr", "INFERRED — One PCR adds both Illumina ends to the guide cassette",
                    StepKind.PCR,
                    ((concentrated, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                     (program, InputRole.CONDITION)),
                    (amplicon,), geometry=PCRGeometry.exact(
                        concentrated.state,
                        PCRPrimer("P5 8 nt stagger species", FORWARD_SPECIES,
                                  anneal_nt=len(FORWARD_SITE)),
                        PCRPrimer("P7 index primer for lentiCRISPRv2", P7_INDEX_PRIMER,
                                  anneal_nt=len(P7_ANNEAL)),
                        statement=("Both printed 3′ ends land on the deposited lentiCRISPRv2 backbone map: "
                                   "the 8 nt stagger species on the hU6 3′ end through the +1 G, and the "
                                   "P7 index primer on the vector 19 bp beyond the scaffold. The drawn "
                                   "forward species is the only printed one with a vector site; the Brie "
                                   "member junction and guide bases are inferred.")))
        postbeads = graph.input(prefix + "_postcleanup",
                                "AMPure XP beads at 2× beads-to-sample, 40 µL elution",
                                MaterialKind.CONDITION)
        library = graph.product(prefix + "_library", label + " purified indexed library",
                                MaterialKind.LIBRARY, state=final)
        pcr_waste = graph.product(prefix + "_pcr_waste",
                                  label + " unincorporated primers and PCR buffer", MaterialKind.WASTE)
        graph.react(prefix + "_cleanup", "Purify the amplified library on AMPure XP beads",
                    StepKind.CLEANUP,
                    ((amplicon, InputRole.TEMPLATE), (postbeads, InputRole.CONDITION)),
                    (library, pcr_waste))
        graph.discard(pcr_waste, "removed with the AMPure supernatant before quantification")
        graph.sequence(library, SequencingPlan(
            library=final, primers=SEQ_PRIMERS, acquired_roles=("Read 1",),
            unassigned_roles=("Index 1 (i7)",), read_lengths=READ_LENGTHS,
            read_uses={"Read 1": "include"},
            limitation=(label + ": " + d.endpoint + " The protocol states a Bioanalyzer size of about "
                        "285 bp for the Brie library, KAPA quantification, 4 nM pooling and at least 100 "
                        "reads per gRNA, but no instrument or read length. The original Wheeler et al. "
                        "(2023) screens were sequenced 1×75 bp on a MiSeq Micro or NextSeq 550; Read 1 "
                        "uses that run. Pooling uniquely indexed libraries implies an i7 index read, "
                        "but neither source states one.")))
        reviewed.extend((prefix + "_forward", prefix + "_reverse", prefix + "_polymerase", prefix + "_program",
                         prefix + "_pcr", prefix + "_amplicon", prefix + "_postcleanup",
                         prefix + "_cleanup", prefix + "_library", prefix + "_pcr_waste"))

    recover("positive", positive, "response-positive")
    recover("control", control, "control")
    graph.annotate(Highlight(
        "positive_pcr", "One PCR installs both Illumina ends",
        "There is no separate adapter ligation or second indexing PCR: the P5 staggered mix adds P5 plus the "
        "TruSeq Read 1 sequence and a variable stagger, and the per-reaction P7 index primer adds the eight-base "
        "sample index plus P7, directly onto the integrated lentiCRISPRv2 cassette amplified from genomic DNA.",
        slot=AnnotationSlot.AFTER_WORKFLOW))
    graph.annotate(Highlight(
        "positive_forward", "The stagger is a phasing device, not an identifier",
        "The mix exists to offset the gRNA position between clusters on a low-diversity amplicon. The model "
        "attaches no identifier feature to it; only the eight N positions of the P7 primer carry a sample index.",
        slot=AnnotationSlot.AFTER_WORKFLOW))
    graph.annotate(SourceDiscrepancy(
        "positive_forward", "Eight printed P5 species end in a sequence absent from lentiCRISPRv2",
        (SourceClaim("Nature Protocols author manuscript PMC11805652, Oligonucleotides list (P5 staggered primer); "
                     "Wheeler et al. 2023 Science supplementary Materials and Methods, “Amplification and analysis "
                     "of sgRNA sequences from sorted droplets”",
                     "Both print the same nine species. Those labelled 0–7 nt end in GATGTCCACGAGGTCTCT after "
                     "staggers of 0, C, GC, AGC, CAA, TGCACC, ACGCAA and GAAGACCC; only the “8 nt” species ends "
                     "in TTGTGGAAAGGACGAAACACCG. The “0 nt” row also lacks the first A of P5 in both."),
         SourceClaim("Broad GPP “PCR of sgRNAs for Illumina sequencing” (Addgene mirror), PCR primers, which both "
                     "SPEAC sources say they follow; deposited lentiCRISPRv2 map (Addgene 52961)",
                     "All eight Broad P5 species carry the same staggers but end in TTGTGGAAAGGACGAAACACCG, "
                     "the hU6 3′ end present once in lentiCRISPRv2; GATGTCCACGAGGTCTCT has no site on either "
                     "strand of that map.")),
        "Draw the library with the printed 8 nt stagger species, whose 3′ end anneals to lentiCRISPRv2, and show the other species only in the primer mix.",
        "Computed footprint of each printed 3′ end on the deposited lentiCRISPRv2 sequence; the Broad table supplies the staggers paired with the vector-binding end.",
        "Whether the eight divergent rows were ordered as printed is not stated; if so they cannot prime the Brie "
        "cassette and only the 8 nt species would contribute product. The origin of GATGTCCACGAGGTCTCT is unidentified, "
        "and the printed stagger labels (0–8) do not equal the stagger lengths."))
    graph.annotate(SourceDiscrepancy(
        "positive_pcr", "P7 index primer stock concentration is internally inconsistent",
        (SourceClaim("Nature Protocols author manuscript PMC11805652, gRNA amplification PCR table, extracted line 659",
                     "\"P7 index primer (unique per reaction) — 5 mM — 0.5 µM — 10 µL\" per 100 µL reaction"),
         SourceClaim("Same table (P5 row) and the Broad GPP protocol the study follows",
                     "0.5 µL of a 100 µM stock gives the stated 0.5 µM final, so 10 µL would need a 5 µM "
                     "P7 stock; the Broad protocol lists “10 µL of P7 primer 5 µM”")),
        "Model the P7 index primer at the stated 0.5 µM final working concentration and leave the stock unassigned.",
        "Both rows of the printed reaction table were read in the author-manuscript full text.",
        "The Broad protocol supports 5 µM, but whether \"5 mM\" is a typesetting error in this author manuscript "
        "is unresolved; the publisher's typeset version was not inspected and no value is silently repaired."))
    graph.annotate(SourceDiscrepancy(
        "positive_pcr", "ExTaq amount and concentration units are ambiguous",
        (SourceClaim("PMC11805652 gRNA amplification PCR table, extracted line 661",
                     "ExTaq polymerase: 5 U/mL stock, 75 mU under Final concentration, 1.5 µL per 100 µL reaction"),
         SourceClaim("Same table, column headings and stated volumes",
                     "The printed stock and volume would provide 7.5 mU total; bare mU under a concentration heading does not identify the intended per-volume working value.")),
        "Declare ExTaq identity and cycling, and retain the printed 75 mU label without assigning a total amount or repaired stock.",
        "The named enzyme and cycle program are source-positive; the table's units cannot be used to assign one self-consistent dose.",
        "The publisher typeset original remains uninspected; the intended stock unit and meaning of 75 mU remain unresolved."))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
