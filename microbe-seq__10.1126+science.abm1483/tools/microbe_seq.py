"""Microbe-seq molecular model.

Authority: Zheng et al., Science 376, eabm1483 (2022), doi:10.1126/science.abm1483.
The published article is read from the author-lab mirror
(``source_pdf_1c29fef2fbc25eb3129e.pdf``; Materials and methods, text lines 1105–1430).
The published Tables S1–S8 (``science.abm1483_tables_s1_to_s8.xlsx``) supply every
oligo: Table S8 prints the RNS primer, the hydrogel DNA primer, P5PE1, the custom
Read 1 primer and the 96 barcode-1 and 384 barcode-2 oligos.  The bioRxiv v1 preprint
is superseded and is not used for the model.

The Methods name a "Nextera i7 primer (Illumina)" without printing it or the selected
index.  Its structure comes from the Illumina adapter document cited in ``nextera.py``
and is drawn inferred, with an eight-base i7 window whose per-sample index the study does not report.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, feature, revcomp

from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind

TITLE = "Microbe-seq — droplet single-microbe genome sequencing"
NOTES = "01_microbe-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1126/science.abm1483">Zheng et al., <i>Science</i> (2022)</a>.'
METHODS = "Zheng et al. 2022 Science, Materials and methods"
TABLE_S8 = "Zheng et al. 2022 Science, Table S8"
SUMMARY = ("Individual microbes are lysed and MDA-amplified in droplets, tagmented by reagent "
           "fusion, then fused with barcode-bead droplets for barcoding PCR.")

# Table S8 (published), 5′→3′.  Modifications are kept separately from the bases.
RNS_PRIMER = "GTCTCGTGGGCTCGGAGATGT"
HYDROGEL_PRIMER = ("CGATGACGTAATACGACTCACTATA" "GGGACACTCTTTCCCTACACGACGCTCTTCCGATCT")
HYDROGEL_PRIMER_MOD5 = "/5ACryd//iSpPC/"         # acrydite, then the photocleavable spacer
P5PE1_PRIMER = "AATGATACGGCGACCACCGAGATCTACACTCTTTCC" "CTACACGACGCTCTTCCGATCT"
P5PE1_PHOSPHOROTHIOATES = 4                       # G*A*T*C*T: the last four linkages
CUSTOM_READ1 = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
BC1_OLIGO_5P = "AAGGCGTCACAAGCAATCACTC"           # Barcode 1 oligo: 5′ linker arm
BC1_OLIGO_3P = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAG"   # 3′ arm, anneals to the hydrogel oligo
BC2_OLIGO_5P = "TCTCTTATACACATCTGACGCTGCCGACGA"   # Barcode 2 oligo: 5′ Tn5-adapter arm
BC2_OLIGO_3P = BC1_OLIGO_5P                       # 3′ arm anneals to the barcode-1 linker copy
BC1_LENGTHS = (8, 9, 10, 11)                      # 24 oligos of each length
BC2_LENGTH = 8
I7_LENGTH = 8                                     # Methods, Illumina sequencing: index-1, 8 bp

# Interlocks computed from the printed sequences.
if not nx.ADAPTOR_S5.startswith(revcomp(BC2_OLIGO_5P)):
    raise AssertionError("barcode-2 arm does not copy into the Nextera S5/ME adapter strand")
if not HYDROGEL_PRIMER.endswith(revcomp(BC1_OLIGO_3P)):
    raise AssertionError("barcode-1 3′ arm does not pair with the hydrogel oligo 3′ end")
if not (HYDROGEL_PRIMER.endswith(CUSTOM_READ1) and P5PE1_PRIMER.endswith(CUSTOM_READ1)
        and CUSTOM_READ1 == il.TRUSEQ_READ1):
    raise AssertionError("custom Read 1 primer is not the shared hydrogel/P5PE1 3′ interval")
if not RNS_PRIMER.startswith(nx.S7) or not nx.ADAPTOR_S7.startswith(RNS_PRIMER):
    raise AssertionError("RNS primer is not the 5′ part of the Nextera S7 adapter strand")
if P5PE1_PRIMER != il.TRUSEQ_P5_FULL:
    raise AssertionError("P5PE1 bases are not the P5 + TruSeq Read 1 assembly")

BEAD_TN5_ARM = revcomp(BC2_OLIGO_5P)               # bead primer 3′ end
TN5_COPIED = nx.ADAPTOR_S5[len(BEAD_TN5_ARM):]     # copied from the tagmented template
HYDROGEL_STEM = HYDROGEL_PRIMER[:-len(CUSTOM_READ1)]
P5_TAIL = P5PE1_PRIMER[:-len(CUSTOM_READ1)]
I7_PRIMER = nx.n7xx_primer("N" * I7_LENGTH)


def _bead_barcode(part: str, n: int, label: str):
    return seg(label, "B" * n, "cbc", placeholder=True,
               feature=feature(f"microbeseq_bead_{part}", "cell_barcode", "whitelist",
                               whitelist=f"Table S8 barcode-{part[-1]} oligos",
                               group="microbeseq_bead_barcode", part=part))


BC1 = _bead_barcode("bc1", BC1_LENGTHS[0], "barcode 1 (8–11 nt)")
BC2 = _bead_barcode("bc2", BC2_LENGTH, "barcode 2")
HYDROGEL_OLIGO = Construct([
    seg("hydrogel-oligo 5′ stem (T7 promoter)", HYDROGEL_STEM, "t7"),
    seg("Read 1 site", CUSTOM_READ1, "r1"),
], name="Hydrogel DNA primer on the bead")
BC1_OLIGO = Construct([
    seg("linker arm", BC1_OLIGO_5P),
    seg("barcode 1 (complement)", "b" * BC1_LENGTHS[0], "cbc", placeholder=True,
        feature=BC1.feature),
    seg("Read 1 arm", BC1_OLIGO_3P, "r1"),
], name="Barcode-1 oligo (one of 96)")
BC1_EXTENSION = PrimerExtension(
    BC1_OLIGO, HYDROGEL_OLIGO, len(BC1_OLIGO_3P),
    "Table S8 prints the hydrogel and barcode-1 oligos. The barcode-1 3′ arm pairs with "
    "the last 30 bases of the hydrogel oligo, and Bst 2.0 copies barcode 1 and the linker.")
BEAD_AFTER_BC1 = Construct([
    *HYDROGEL_OLIGO, BC1, seg("barcode linker", revcomp(BC1_OLIGO_5P)),
], name="Bead oligo after the barcode-1 extension")
BC2_OLIGO = Construct([
    seg("Tn5-adapter arm", BC2_OLIGO_5P, "me"),
    seg("barcode 2 (complement)", "b" * BC2_LENGTH, "cbc", placeholder=True,
        feature=BC2.feature),
    seg("linker arm", BC2_OLIGO_3P),
], name="Barcode-2 oligo (one of 384)")
BC2_EXTENSION = PrimerExtension(
    BC2_OLIGO, BEAD_AFTER_BC1, len(BC2_OLIGO_3P),
    "The barcode-2 3′ arm pairs with the copied 22-base linker. Extension adds barcode 2 "
    "and the Nextera S5/mosaic-end arm that primes on tagmented DNA.")
BEAD_PRIMER = Construct([
    *BEAD_AFTER_BC1, BC2, seg("bead Tn5-adapter arm", BEAD_TN5_ARM, "me"),
], name="Barcode bead primer")
for _check, _product in ((BC1_EXTENSION, BEAD_AFTER_BC1), (BC2_EXTENSION, BEAD_PRIMER)):
    if not PrimerExtension.matches_reference(_check.product(), _product):
        raise AssertionError(f"{_product.name} is not the copied extension product")

FILLED_TARGET = Construct([
    seg("Nextera S5 adapter", nx.S5, "me"),
    seg("mosaic end", nx.ME, "me"),
    seg("single-microbe genomic DNA", "X" * 40, placeholder=True),
    seg("mosaic end (rc)", nx.ME_RC, "me"),
    seg("Nextera S7 adapter (rc)", nx.S7_RC, "r2"),
], name="Gap-filled S5/S7 tagmentation fragment")

BARCODED = Construct([
    *BEAD_PRIMER,
    seg("remaining mosaic-end bases", TN5_COPIED, "me"),
    *FILLED_TARGET.segments[2:],
], name="Bead-barcoded fragment")
if BARCODED.top()[-len(nx.ADAPTOR_S5) - 40 - len(nx.ADAPTOR_S7):] != FILLED_TARGET.top():
    raise AssertionError("bead copy does not retain the gap-filled fragment")

I7_SEGMENT = seg("i7 sample index", "I" * I7_LENGTH, "cbc", placeholder=True, inferred=True,
                 feature=feature("sample_index_i7", "sample_index", "unknown"))
FINAL_LIBRARY = Construct([
    seg("P5 (P5PE1 tail)", P5_TAIL, "p5"),
    *BARCODED.segments[1:],
    I7_SEGMENT,
    seg("P7 (rc)", il.P7_RC, "p7", inferred=True),
], name="Microbe-seq library")

BARCODE_PCR = PCRGeometry.exact(
    FILLED_TARGET,
    PCRPrimer("released bead primer", BEAD_PRIMER.top().replace("B", "N"), len(BEAD_TN5_ARM)),
    PCRPrimer("RNS primer", RNS_PRIMER, len(RNS_PRIMER)),
    statement="Table S8 prints both primers. The bead arm lands on the S5 adapter and "
              "RNS lands on the S7 adapter, so only S5/S7 fragments amplify with a bead barcode.")
INDEX_PCR = PCRGeometry.exact(
    BARCODED,
    PCRPrimer("P5PE1", P5PE1_PRIMER, len(CUSTOM_READ1)),
    PCRPrimer("Nextera i7 primer", I7_PRIMER, len(nx.S7), inferred=True),
    statement="P5PE1 (Table S8) pairs with the 33-base Read 1 interval of the hydrogel "
              "oligo copy. The Methods call the reverse primer a \"Nextera i7 primer (Illumina)\"; "
              "it is drawn as the standard Illumina Nextera N7xx index primer (P7, 8-base i7 "
              "window, S7 3′ end), INFERRED from the Illumina adapter document. The study does "
              "not report which N7xx index each sample used.")

FINAL_CAPTION = ("Barcode 1, the linker and barcode 2 lie between the custom Read 1 site and "
                 "the Tn5 S5/mosaic-end arm. The Nextera i7 end is INFERRED; its index is not stated.")
READ1 = sp.custom("Read 1", "Custom read-1 primer (Table S8)", CUSTOM_READ1, TABLE_S8)
INDEX1 = sp.custom("Index 1 (i7)", "Nextera Index 1 site (inferred)", nx.INDEX1_PRIMER,
                   "Methods name only the custom Read 1 primer; standard Index 1 primer inferred")
READ2 = sp.custom("Read 2", "Nextera Read 2 site (inferred)", nx.READ2_PRIMER,
                  "Methods name only the custom Read 1 primer; standard Read 2 primer inferred")
SEQ_PRIMERS = (READ1, INDEX1, READ2)
SEQUENCING_ENDING = ("Published Methods, Illumina sequencing. In a 100-base run, Read 1 is 45 bases of "
                     "barcode and Read 2 contains genomic sequence. In a 300-base run, the 150-base "
                     "Read 1 has 45 barcode bases, an adapter interval and 75 genomic bases. Read 2 "
                     "also contains genomic sequence. Index 1 is eight bases for both configurations.")


def protocol_graph():
    graph = ProtocolGraph("Microbe-seq", authority=SOURCE)
    microbes = graph.input("microbes", "microbial suspension (washed stool or mock community)",
                           MaterialKind.BIOLOGICAL, primary=True)
    loading = graph.input("droplet_loading", "single-microbe droplet loading condition", MaterialKind.CONDITION)
    droplets = graph.product("single_microbe_droplets", "droplets containing individual microbes", MaterialKind.BIOLOGICAL)
    excluded = graph.product("excluded_droplets", "empty or multiplet droplets", MaterialKind.WASTE)
    graph.react("partition", "Partition microbes into lysis droplets", StepKind.PARTITION,
                ((microbes, InputRole.TEMPLATE), (loading, InputRole.CONDITION)), (droplets, excluded),
                source=METHODS)
    graph.discard(excluded, "empty and multiplet droplets do not yield accepted single-microbe libraries")
    lysis = graph.input("lysis_mix", "prepGEM lysozyme/lysostaphin lysis reagents; 37 °C 30 min, 75 °C 15 min, 95 °C 5 min",
                        MaterialKind.CONDITION)
    dna = graph.product("released_genomes", "lysed single-microbe genomic DNA", MaterialKind.MOLECULAR)
    debris = graph.product("cell_debris", "insoluble microbial debris", MaterialKind.WASTE)
    graph.react("lysis", "Lyse microbes inside droplets", StepKind.SOLUBILIZATION,
                ((droplets, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (dna, debris),
                source=METHODS)
    graph.discard(debris, "insoluble debris does not contribute to the sequencing library")
    random = graph.input("mda_primers", "random hexamers, last two 3′ linkages phosphorothioate (IDT)",
                         MaterialKind.OLIGO, source=METHODS)
    phi29 = graph.input("phi29", "phi29 DNA polymerase (MDA reagent droplet merge)", MaterialKind.CATALYST)
    mda = graph.product("mda_products", "single-microbe MDA products", MaterialKind.MOLECULAR)
    mda_program = graph.input("mda_program", "30 °C 6–8 h, then 65 °C 10 min", MaterialKind.CONDITION)
    graph.react("mda", "Merge MDA-reagent droplets and amplify each genome",
                StepKind.EXTENSION,
                ((dna, InputRole.TEMPLATE), (random, InputRole.STRUCTURAL), (phi29, InputRole.CATALYST),
                 (mda_program, InputRole.CONDITION)),
                (mda,), source=METHODS)
    transposome = graph.input("transposome", "Nextera TD buffer and TDE1 (Illumina)", MaterialKind.ADAPTER,
                              source=METHODS)
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = graph.product("tagmented_dna", "tagmented MDA fragments with 9-nt gaps", MaterialKind.MOLECULAR)
    tag_program = graph.input("tagment_program", "55 °C 10 min", MaterialKind.CONDITION)
    graph.react("tagment", "Merge Nextera droplets and tagment the MDA products", StepKind.TAGMENTATION,
                ((mda, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST),
                 (tag_program, InputRole.CONDITION)),
                (tagged,), source=METHODS)

    # Bead synthesis: two split-and-pool Bst 2.0 extensions of the hydrogel oligo.
    hydrogel = graph.input("hydrogel_oligo", "hydrogel DNA primer, 5′ acrydite and photocleavable spacer",
                           MaterialKind.OLIGO, state=HYDROGEL_OLIGO, source=TABLE_S8)
    bc1_oligo = graph.input("bc1_oligos", "barcode-1 oligos (96 wells)", MaterialKind.OLIGO,
                            state=BC1_OLIGO, source=TABLE_S8)
    bst = graph.input("bst", "Bst 2.0 DNA polymerase", MaterialKind.CATALYST)
    bead_bc1 = graph.product("bead_bc1", BEAD_AFTER_BC1.name, MaterialKind.OLIGO,
                             state=BEAD_AFTER_BC1, source=TABLE_S8)
    graph.react("extend_bc1", "Anneal barcode-1 oligos and extend the bead oligo", StepKind.EXTENSION,
                ((bc1_oligo, InputRole.TEMPLATE), (hydrogel, InputRole.STRUCTURAL),
                 (bst, InputRole.CATALYST)), (bead_bc1,), source=METHODS, geometry=BC1_EXTENSION)
    bc2_oligo = graph.input("bc2_oligos", "barcode-2 oligos (384 wells)", MaterialKind.OLIGO,
                            state=BC2_OLIGO, source=TABLE_S8)
    bead_primer = graph.product("bead_primer", "bead-bound barcode primer", MaterialKind.OLIGO,
                                state=BEAD_PRIMER, source=TABLE_S8)
    graph.react("extend_bc2", "Pool, split, anneal barcode-2 oligos and extend again", StepKind.EXTENSION,
                ((bc2_oligo, InputRole.TEMPLATE), (bead_bc1, InputRole.STRUCTURAL),
                 (bst, InputRole.CATALYST)), (bead_primer,), source=METHODS, geometry=BC2_EXTENSION)
    uv = graph.input("uv_release", "365 nm UV, 10 min in the merged droplets", MaterialKind.CONDITION)
    released = graph.product("released_bead_primer", "released barcode primer", MaterialKind.OLIGO,
                             state=BEAD_PRIMER, source=METHODS)
    gel = graph.product("spent_bead", "hydrogel with the acrydite remnant of the cleaved spacer",
                        MaterialKind.WASTE)
    graph.react("photocleave", "Release the barcode primers from the bead by UV",
                StepKind.CHEMICAL_CONVERSION, ((bead_primer, InputRole.TEMPLATE), (uv, InputRole.CONDITION)),
                (released, gel), source=METHODS)
    graph.discard(gel, "the gel matrix carries no barcode primer into the PCR")

    rns = graph.input("rns_primer", "RNS primer (S7 side)", MaterialKind.OLIGO,
                      state=Construct([seg("RNS primer", RNS_PRIMER, "r2")], "RNS primer"),
                      source=TABLE_S8)
    polymerase = graph.input("droplet_polymerase", "Phusion PCR reagents", MaterialKind.CATALYST,
                             source=METHODS)
    hold = graph.input("initial_hold", "72 °C 4 min before the first denaturation", MaterialKind.CONDITION)
    cycles = graph.input("barcode_cycles", "98 °C 30 s; 10 cycles of 98 °C 7 s, 60 °C 30 s, 72 °C 40 s; 72 °C 5 min",
                         MaterialKind.CONDITION)
    filled = graph.product("gap_filled", FILLED_TARGET.name, MaterialKind.MOLECULAR,
                           state=FILLED_TARGET, inferred=True, source=METHODS)
    graph.react("gap_fill", "INFERRED — fill the tagmented ends during the initial hold",
                StepKind.EXTENSION, ((tagged, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST), (hold, InputRole.CONDITION)),
                (filled,), source=METHODS)
    barcoded = graph.product("barcoded_fragments", "bead-barcoded genomic amplicons",
                             MaterialKind.MOLECULAR, state=BARCODED, source=METHODS)
    off_target = graph.product("unbarcoded_products", "S7/S7 fragments and unprimed DNA without a bead barcode",
                               MaterialKind.WASTE)
    graph.react("barcode_pcr", "Copy S5/S7 fragments with the bead primer and RNS",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (released, InputRole.STRUCTURAL),
                 (rns, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST), (cycles, InputRole.CONDITION)),
                (barcoded, off_target),
                source=METHODS, geometry=BARCODE_PCR)
    graph.discard(off_target, "lacking the Read 1 site, these products are not amplified by P5PE1")
    size_filter = graph.input("droplet_size_filter", "droplet size-filter device", MaterialKind.SELECTION)
    kept = graph.product("filtered_droplets", "size-filtered barcoded droplets", MaterialKind.MOLECULAR,
                         state=BARCODED, source=METHODS)
    merged = graph.product("merged_droplets", "enlarged post-PCR merged droplets (possible multi-microbe)",
                           MaterialKind.WASTE)
    graph.react("size_filter", "Remove droplets that merged during PCR", StepKind.SELECTION,
                ((barcoded, InputRole.TEMPLATE), (size_filter, InputRole.SELECTION)), (kept, merged),
                source=METHODS)
    graph.discard(merged, "the size-filter device removes most enlarged droplets")
    ampure = graph.input("ampure_1p1x", "PFO emulsion breaking and AMPure beads (1.1×)", MaterialKind.SELECTION)
    pooled = graph.product("purified_amplicons", "purified pooled barcoded amplicons",
                           MaterialKind.MOLECULAR, state=BARCODED, source=METHODS)
    cwaste = graph.product("cleanup_waste", "oil phase and unretained small DNA", MaterialKind.WASTE)
    graph.react("break_purify", "Break the emulsion and purify the aqueous phase", StepKind.CLEANUP,
                ((kept, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (pooled, cwaste), source=METHODS)
    graph.discard(cwaste, "removed by phase separation and bead cleanup")
    p5pe1 = graph.input("p5pe1", "P5PE1 primer (IDT), four 3′ phosphorothioate linkages",
                        MaterialKind.OLIGO, state=Construct([seg("P5PE1", P5PE1_PRIMER, "p5")], "P5PE1"),
                        source=TABLE_S8)
    i7 = graph.input("index_primer_i7", "Nextera i7 index primer (Illumina; index not stated)",
                     MaterialKind.OLIGO, inferred=True,
                     state=Construct([seg("Nextera i7 primer", I7_PRIMER, "p7", inferred=True)],
                                     "Nextera i7 primer"), source=METHODS)
    phusion = graph.input("library_polymerase", "Phusion HF polymerase", MaterialKind.CATALYST)
    index_cycles = graph.input("index_cycles", "98 °C 30 s; 5–10 cycles of 98 °C 7 s, 60 °C 30 s, 72 °C 40 s; 72 °C 5 min",
                               MaterialKind.CONDITION)
    amplified = graph.product("library_raw", "indexed library before cleanup", MaterialKind.MOLECULAR,
                              state=FINAL_LIBRARY, inferred=True, source=METHODS)
    graph.react("index_pcr", "Add P5 and the Nextera i7 sample index by PCR", StepKind.PCR,
                ((pooled, InputRole.TEMPLATE), (p5pe1, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (phusion, InputRole.CATALYST),
                 (index_cycles, InputRole.CONDITION)), (amplified,),
                source=METHODS, geometry=INDEX_PCR)
    ampure2 = graph.input("ampure_0p8x", "0.8× AMPure", MaterialKind.SELECTION)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY,
                            inferred=True, source=METHODS)
    small = graph.product("small_products", "primers and short products below the 0.8× cutoff", MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify the indexed library on AMPure beads", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (ampure2, InputRole.SELECTION)), (library, small),
                source=METHODS)
    graph.discard(small, "not retained by 0.8× AMPure beads")
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 45, "Index 1 (i7)": I7_LENGTH},
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"}))
    graph.declare_reviewed_scope(tuple(graph.materials) + tuple(graph.steps), METHODS + "; " + TABLE_S8)
    return graph.require_publishable()
