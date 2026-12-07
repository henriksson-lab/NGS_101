"""scCARE-seq molecular model."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from assembly_geometry import pcr_product
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

RT_HANDLE = "ACGACGCTCTTCCGATCT"
RT_BARCODES = (
    "CTTAGGAC", "GTTGGAGC", "TCTTACGC", "GATGGTCA",
    "GAGAATCC", "CGCAACGA", "CGGACCTA", "GAATTAAC",
)
UMI = "N" * 8
POLYT = "T" * 30 + "VN"

# Representative members of the three complete index-primer sets printed in
# Supplementary Table 1. Their invariant arms come from the shared Illumina model.
N501_INDEX = "TAGATCGC"
N701_INDEX = "TCGCCTTA"
T501_INDEX = "TATAGCCT"
N501 = nx.n5xx_primer(N501_INDEX)
N701 = nx.n7xx_primer(N701_INDEX)
T501 = il.nebnext_i5_primer(T501_INDEX)
COMMON_PRIMER = nx.S7 + nx.ME[:13]
DNA_PRIMER = nx.S5 + nx.ME[:13]
RNA_PRIMER = "CCCTAC" + RT_HANDLE  # A5-PreA, Supplementary Table 1 (corrected 2026-10-17: was missing the C)
TN5_N5 = nx.ADAPTOR_S5
TN5_N7 = nx.ADAPTOR_S7
TN5_REV = nx.ME_RC
CARRIER = "TCAGGTTTTCCTGAA"

# Article Methods ("scCARE-seq experimental procedure") and GEO GSE211395: RT, MboI
# digestion, ligation and second-strand synthesis happen in intact nuclei *before*
# single nuclei are sorted into wells, so the RT barcode is shared by all
# nuclei of one RT reaction; per-cell identity comes from the well's i5/i7 index pair.
CELL = feature(
    "sccare_rt_barcode", "sample_index", "whitelist",
    whitelist="eight RT barcodes printed in Supplementary Table 1 (one per RT reaction; RT precedes single-nucleus sorting per article Methods and GEO GSE211395)",
)
UMI_FEATURE = feature("sccare_umi", "umi", "random")
I5 = feature("sccare_i5", "sample_index", "whitelist",
             whitelist="N501–N516 or T501–T516 in Supplementary Table 1")
I7 = feature("sccare_i7", "sample_index", "whitelist",
             whitelist="N701–N724 in Supplementary Table 1")


def _preamp_references():
    """Intended duplex PCR products after the mixed preamplification."""
    distal = [
        Segment("right mosaic end reverse complement", nx.ME_RC, "me", inferred=True),
        Segment("S7 reverse complement", nx.S7_RC, "s7", inferred=True),
    ]
    dna = Construct([
        Segment("S5", nx.S5, "s5", inferred=True),
        Segment("left mosaic end", nx.ME, "me", inferred=True),
        Segment("contact-junction DNA", "X" * 46, placeholder=True),
        *distal,
    ], name="DNA-contact preamplification product reference")
    rna = Construct([
        Segment("A5-PreA", RNA_PRIMER, "r1", inferred=True),
        Segment("UMI", UMI, "umi", placeholder=True, feature=UMI_FEATURE),
        Segment("RT barcode", RT_BARCODES[0], "cbc", feature=CELL),
        Segment("oligo(dT)VN / cDNA boundary", POLYT, placeholder=True),
        Segment("cDNA insert", "X" * 42, placeholder=True),
        *distal,
    ], name="cDNA preamplification product reference")
    return dna, rna


DNA_PREAMP, RNA_PREAMP = _preamp_references()


def _indexed_library(template, forward_arm, index, label, name):
    return Construct([
        Segment("P5", il.P5, "p5"),
        Segment(f"i5 ({label})", index, "cbc", feature=I5),
        forward_arm,
        *tuple(template)[1:],
        Segment("i7 (N701) reverse complement", revcomp(N701_INDEX), "cbc", feature=I7),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name=name)


DNA = _indexed_library(DNA_PREAMP, tuple(DNA_PREAMP)[0], N501_INDEX, "N501",
                       "scCARE-seq DNA-contact library (N501/N701 representative)")
RNA = _indexed_library(RNA_PREAMP, Segment("TruSeq Read 1 arm", il.TRUSEQ_READ1, "r1"),
                       T501_INDEX, "T501", "scCARE-seq RNA library (T501/N701 representative)")
DNA_P = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
RNA_P = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.TRUSEQ["I2"], sp.NEXTERA["R2"])
for _library, _primers in ((DNA, DNA_P), (RNA, RNA_P)):
    _problems = sp.verify(_library, _primers, required_roles=tuple(p.role for p in _primers))
    if _problems:
        raise ValueError(f"{_library.name}: " + "; ".join(_problems))

TITLE = "scCARE-seq — chromatin architecture and RNA expression"
NOTES = "01_sccare-seq.html"
SOURCE = '<a href="https://doi.org/10.1038/s41594-023-01066-9">Qu, Sun et al., <i>Nature Structural &amp; Molecular Biology</i> (2023)</a>.'
SUMMARY = ("The view starts with the two mixed aliquots split from one preamplified well. "
           "Earlier oligo(dT)-primed reverse transcription installs the RNA UMI and RT barcode. "
           "MboI digestion and direct ligation create the chromatin GATC contact junction. "
           "Later PCR uses different primers to amplify and index the DNA-contact and RNA libraries.")
CAVEAT = ("Step order, enzymes and conditions come from the published article's Methods "
          "('scCARE-seq experimental procedure', Qu et al. 2023) and oligos from Supplementary Table 1. "
          "Unlike bulk CARE-seq, the single-cell protocol uses the plain oligo(dT) primer, has no "
          "biotin fill-in of the MboI ends and no streptavidin enrichment: the Methods ligate the "
          "digested ends directly with T4 DNA ligase, so the drawn contact junction is a reconstituted "
          "GATC (derived from MboI specificity, not printed). The role of the LIANTI carrier ssDNA in "
          "the lysis buffer is not explained. Pre-amplification uses the printed common (N7-PreA), DNA "
          "(N5-PreA) and RNA (A5-PreA) primers together; Extended Data Fig. 1a shows the intended DNA/Common and RNA/Common pairs. "
          "A5-PreA has a checked local contact on the retained second-strand cDNA class. "
          "The indexing steps show inferred "
          "duplex products of preamplification with checked primer landings; each PCR still receives a mixed aliquot. "
          "The Tn5 preparation text says the transposase was loaded with an 'annealed barcoded "
          "adapter', whereas Supplementary Table 1 prints unbarcoded Tn5-N5/Tn5-N7; the model uses the "
          "printed adapters. Read lengths and index cycles are not stated (Methods: 'sequenced on the "
          "Illumina platform'; GEO lists NovaSeq 6000). ") + ("Supplementary Table 1 prints all eight RT barcodes and the complete N501–N516, N701–N724 and T501–T516 primer sets. The page uses Oligo-dT-1, N501, N701 and T501 as exact representatives; X and N remain variable biological or randomized sequence.")
FINAL_LIBRARIES = (
    ("DNA-contact library", DNA, DNA_P, "N501/N701-amplified, proximity-ligated genomic fragments.", "Paired genomic reads report chromatin contacts; the two sample indices identify the indexed library."),
    ("RNA library", RNA, RNA_P, "T501/N701-amplified well-barcoded UMI cDNA.", "Read 1 encounters the UMI and RT barcode; per-cell identity is inferred to come from the well i5/i7 index pair; Read 2 enters cDNA from the Nextera end."),
)


def oligos():
    yield oligo("Tn5-N5", [Segment("S5", nx.S5, "s5"), Segment("ME", nx.ME, "me")])
    yield oligo("Tn5-N7", [Segment("S7", nx.S7, "s7"), Segment("ME", nx.ME, "me")])
    yield oligo("Tn5-Rev", [Segment("ME reverse complement", TN5_REV, "me")], mods="/5Phos/")
    yield oligo("Carrier ssDNA", [Segment("carrier", CARRIER)])
    yield oligo("Common primer (N7-PreA)", [Segment("common primer", COMMON_PRIMER)])
    yield oligo("DNA primer (N5-PreA)", [Segment("DNA primer", DNA_PRIMER)])
    yield oligo("RNA primer (A5-PreA)", [Segment("RNA primer", RNA_PRIMER)])
    yield oligo("Oligo-dT-1", [
        Segment("RNA handle", RT_HANDLE, "r1"),
        Segment("UMI", UMI, "umi", placeholder=True, feature=UMI_FEATURE),
        Segment("RT barcode 1", RT_BARCODES[0], "cbc", feature=CELL),
        Segment("oligo(dT)VN", POLYT, placeholder=True),
    ], mods="none in scCARE-seq (article Methods RT primer); bulk CARE-seq uses Oligo-biotin-dT with one biotin-dT at position 8, 5'-ACGACGC[BiodT]CTTCCGATCT…")
    yield oligo("N501", [Segment("complete N501 primer", N501)])
    yield oligo("N701", [Segment("complete N701 primer", N701)])
    yield oligo("T501", [Segment("complete T501 primer", T501)])


def _contact_scene() -> Scene:
    """MboI ends re-ligated without fill-in reconstitute one GATC (derived, not printed)."""
    sc = Scene()
    sc.strand("contact", [Segment("locus A", "X" * 22, placeholder=True),
                          Segment("reconstituted MboI site", "GATC"),
                          Segment("locus B", "Y" * 22, placeholder=True)],
              label="contact chimera")
    sc.junction("contact", "locus A", "reconstituted MboI site", "proximity ligation")
    sc.labels("contact")
    return sc


def _rt_parts():
    return [Segment("RT handle", RT_HANDLE), Segment("UMI", UMI, "umi", placeholder=True, feature=UMI_FEATURE),
            Segment("RT reaction barcode", RT_BARCODES[0], "cbc", feature=CELL),
            Segment("oligo(dT)VN", POLYT, placeholder=True), Segment("cDNA; native extent unassigned", "[cDNA]", placeholder=True)]


def population(*, copied=False, ds=False, contact=False, carrier=False, tagged=False, preamp=False):
    sc=Scene()
    dna=[Segment("contact junction" if contact else "chromatin", "[contact DNA]" if contact else "[chromatin DNA]", placeholder=True)]
    if tagged:
        dna=[Segment("Tn5 S5/ME end", TN5_N5), *dna, Segment("opposite Tn5 end; native geometry unassigned", "[Tn5 end]", placeholder=True)]
    sc.strand("dna", dna, label="contact DNA population; duplex/native ends unassigned")
    if copied:
        parts=_rt_parts()
        if tagged:
            parts.append(Segment("native Tn5-derived cDNA end; transferred extent and gap unassigned", "[Tn5-derived cDNA end]", placeholder=True))
        sc.strand("cdna", parts, label="cDNA population; second strand present" if ds else "first-strand cDNA")
        if ds:
            sc.anneal("second",complement_segments(parts),"cdna",pair=(parts[0].name+"'",parts[0].name),label="second strand; native extent unassigned",unpaired=tuple(x.name+"'" for x in parts if x.is_role_token()))
    sc.strand("rna", [Segment("native RNA; retention through nuclear washes unassigned", "[RNA]", placeholder=True)], label="RNA population; not the copied cDNA")
    if carrier:
        sc.strand("carrier", [Segment("carrier ssDNA", CARRIER)], label="independent carrier; recovery/amplification fate unassigned")
    if preamp:
        for name, template in (("dna_preamp", DNA_PREAMP), ("cdna_preamp", RNA_PREAMP)):
            segments = tuple(template)
            sc.strand(name, segments, label=template.name)
            sc.anneal(name + "_complement", complement_segments(segments), name,
                      pair=(segments[0].name + "'", segments[0].name))
            sc.note(name + "_complement", "INFERRED — target duplex from the common preamplification")
    return sc


SHOW_READ_CONTENT=False
READ_SPECS = {
    heading: (
        sp.read_spec("Read 1", "unassigned", first, "undetermined"),
        sp.read_spec("Read 2", "unassigned", second, "undetermined"),
        sp.read_spec("Index 1 (i7)", "unassigned", "Representative physical N701 index",
                     "undetermined"),
        sp.read_spec("Index 2 (i5)", "unassigned", index2, "undetermined"),
    )
    for heading, first, second, index2 in (
        ("DNA-contact library", "Genomic contact insert in the compatible model",
         "Opposite genomic contact end in the compatible model", "Representative physical N501 index"),
        ("RNA library", "UMI and RT barcode before transcript cDNA in the compatible model",
         "Transcript cDNA from the Nextera end in the compatible model",
         "Representative physical T501 index"),
    )
}
READ_SPECS_NOTE="Methods specify Illumina sequencing but do not assign the run cycles in this scoped source pass; physical N8 index primers do not establish index acquisition."


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    nuclei = g.input("nuclei", "cells fixed in 1% formaldehyde 10 min (glycine-quenched), lysed in IGEPAL buffer to nuclei; 1.6 × 10^4 nuclei per RT tube", MaterialKind.BIOLOGICAL, state=population(), primary=True)
    rt_primer = g.input("rt_primer", "UMI/RT-barcode oligo(dT) primer Oligo-dT-1..8, 8 µl of 25 µM (Supplementary Table 1; Methods)", MaterialKind.OLIGO,state=Construct(_rt_parts()[:-1],name="Oligo-dT-1 source primer"),source=SOURCE+" Supplementary Table 1")
    rt = g.input("rt", "SuperScript IV reverse transcriptase; 4→55 °C step programme, 55 °C 10 min", MaterialKind.CATALYST)
    copied = g.product("copied", "nuclei containing barcoded first-strand cDNA and fixed chromatin", MaterialKind.MOLECULAR, state=population(copied=True))
    g.react("reverse_transcribe", "Reverse-transcribe RNA in intact fixed nuclei", StepKind.REVERSE_TRANSCRIPTION, ((nuclei, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (copied,))
    mboi = g.input("mboi", "MboI 25 U/µl in NEBuffer 2, 37 °C 3 h, after 0.6% SDS 62 °C 10 min and Triton X-100 quench", MaterialKind.CATALYST)
    digested = g.product("digested", "nuclei with MboI-digested chromatin (5′-GATC overhangs) and cDNA", MaterialKind.MOLECULAR, state=population(copied=True))
    g.react("digest", "Digest chromatin with MboI in intact nuclei", StepKind.DIGESTION, ((copied, InputRole.TEMPLATE), (mboi, InputRole.CATALYST)), (digested,))
    ligase = g.input("contact_ligase", "T4 DNA ligase in 1× T4 ligase buffer, Triton X-100, BSA; 16 °C 4 h (no end fill-in in the single-cell Methods)", MaterialKind.CATALYST)
    contacts = g.product("contacts", "nuclei containing GATC-junction proximity ligation products and cDNA", MaterialKind.MOLECULAR, state=population(copied=True, contact=True))
    g.react("proximity_ligate", "Ligate digested chromatin ends in intact nuclei", StepKind.PROXIMITY_LIGATION, ((digested, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contacts,))
    ss_enzyme = g.input("second_strand_enzyme", "NEBNext mRNA Second Strand Synthesis module (E6111), 16 °C 180 min", MaterialKind.CATALYST)
    ds = g.product("ds_cdna", "nuclei containing ligated chromatin and double-stranded cDNA", MaterialKind.MOLECULAR, state=population(copied=True, ds=True, contact=True))
    g.react("second_strand", "Synthesize second-strand cDNA in intact nuclei", StepKind.EXTENSION, ((contacts, InputRole.TEMPLATE), (ss_enzyme, InputRole.CATALYST)), (ds,))
    sorter = g.input("facs", "40 µm strainer, DAPI stain, FACS of single nuclei into 96-well plates", MaterialKind.SELECTION)
    well = g.product("well", "one nucleus per well", MaterialKind.MOLECULAR, state=population(copied=True, ds=True, contact=True))
    unsorted = g.product("unsorted", "nuclei not sorted into wells", MaterialKind.WASTE)
    g.react("sort", "Sort single nuclei into wells", StepKind.PARTITION, ((ds, InputRole.TEMPLATE), (sorter, InputRole.SELECTION)), (well, unsorted))
    g.discard(unsorted, "not deposited in a well")
    prok = g.input("reverse_crosslink", "3 µl scReverse Crosslink Buffer with 1 mg/ml proteinase K; 55 °C 2 h, 65 °C 12 h, 70 °C 30 min", MaterialKind.CATALYST)
    carrier = g.input("carrier_ssdna", "carrier ssDNA, 0.5 µM in the lysis buffer ('equally to LIANTI method used'; role not explained)", MaterialKind.OLIGO,
                      state=Construct([Segment("carrier ssDNA", CARRIER)], name="Carrier ssDNA"), source=SOURCE + " Supplementary Table 1")
    lysed = g.product("lysed", "reverse-crosslinked, deproteinized single-nucleus DNA and cDNA", MaterialKind.MOLECULAR, state=population(copied=True, ds=True, contact=True, carrier=True))
    g.react("lyse", "Lyse and reverse-crosslink each sorted nucleus", StepKind.DEPROTEINIZATION, ((well, InputRole.TEMPLATE), (prok, InputRole.CATALYST), (carrier, InputRole.STRUCTURAL)), (lysed,))
    transposome = g.input("transposome", "Tn5-N5/Tn5-N7 + 5′-phosphorylated Tn5-Rev loaded in-house Tn5 (Supplementary Table 1)", MaterialKind.ADAPTER)
    tn5 = g.input("tn5", "0.025 µM in-house Tn5 in TAPS–DMF, 55 °C 10 min, 72 °C 5 min; then proteinase K 55/65/70 °C", MaterialKind.CATALYST)
    tagged = g.product("tagged", "Tn5-tagged ligation products and cDNA in one well", MaterialKind.MOLECULAR, state=population(copied=True, ds=True, contact=True, carrier=True, tagged=True))
    twaste = g.product("tn5_waste", "candidate non-library tagmentation products", MaterialKind.MOLECULAR)
    g.react("tagment", "Tagment each well with Tn5", StepKind.TAGMENTATION, ((lysed, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)), (tagged, twaste))
    src_t1 = SOURCE + " Supplementary Table 1"
    pre_source = SOURCE + " Methods, Preamplification; Supplementary Table 1"
    primer_mix = g.input("preamp_primer_mix", "0.5 µl three-primer premix",
                         MaterialKind.MOLECULAR, source=pre_source)
    common = g.product("preamp_common", "Common primer N7-PreA", MaterialKind.OLIGO,
                       state=Construct([Segment("N7-PreA", COMMON_PRIMER)]), source=src_t1)
    dna_pre = g.product("preamp_dna", "DNA primer N5-PreA", MaterialKind.OLIGO,
                        state=Construct([Segment("N5-PreA", DNA_PRIMER)]), source=src_t1)
    rna_pre = g.product("preamp_rna", "RNA primer A5-PreA", MaterialKind.OLIGO,
                        state=Construct([Segment("A5-PreA", RNA_PRIMER)], name="A5-PreA"), source=src_t1)
    g.react("preamp_primer_inventory", "Identify the three oligos in one premix",
            StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (common, dna_pre, rna_pre),
            changes_molecule=False, source=pre_source)
    q5 = g.input("preamp_q5_mix", "12.5 µl Q5 High-Fidelity 2× Master Mix (M0492L)",
                 MaterialKind.MOLECULAR, source=pre_source)
    pre_pol = g.product("preamp_polymerase", "Polymerase in the Q5 mix", MaterialKind.CATALYST)
    q5_components = g.product("preamp_q5_components", "Other components of the same Q5 mix",
                              MaterialKind.MOLECULAR)
    g.react("preamp_q5_inventory", "Identify co-present master mix contributions",
            StepKind.GENERIC, ((q5, InputRole.TEMPLATE),), (pre_pol, q5_components),
            changes_molecule=False, source=pre_source)
    program = g.input("preamp_program", "72 °C 5 min, then 12–14 cycles with 65 °C annealing",
                      MaterialKind.CONDITION, source=pre_source)
    g.declare_reviewed_scope((primer_mix.id, q5.id, program.id, "preamp_primer_inventory",
                              "preamp_q5_inventory"), pre_source)
    pre_state = population(copied=True, ds=True, contact=True, carrier=True, tagged=True, preamp=True)
    pre = g.product("preamplified", "pre-amplified single-cell library", MaterialKind.MOLECULAR, state=pre_state)
    excess=g.product("excess_preamp_primers","Unincorporated N7-PreA, N5-PreA and A5-PreA",
                     MaterialKind.MOLECULAR)
    g.react("preamplify", "Pre-amplify each well with the three-primer mix", StepKind.PCR, ((tagged, InputRole.TEMPLATE), (twaste, InputRole.TEMPLATE), (common, InputRole.STRUCTURAL), (dna_pre, InputRole.STRUCTURAL), (rna_pre, InputRole.STRUCTURAL), (pre_pol, InputRole.CATALYST),
            (q5_components, InputRole.STRUCTURAL), (program, InputRole.CONDITION)), (pre, excess),
            geometry=StrandPCRGeometry(
                tagged.state, (PCRStrandContact("second", rna_pre.id, rna_pre.state, len(RT_HANDLE)),),
                "Supplementary Table 1 A5-PreA pairs to the copied RT handle on the retained cDNA "
                "second strand. The common N7 contact, DNA-side contacts and complete founding products "
                "remain unresolved.", template_id=tagged.id))
    exo = g.input("exo_i", "Exonuclease I 2 µl of 5 U/µl, 37 °C 60 min, 80 °C 20 min", MaterialKind.CATALYST)
    cleaned = g.product("exo_treated", "pre-amplified library with excess primers degraded", MaterialKind.MOLECULAR, state=pre_state)
    spent = g.product("degraded_primers", "ExoI-degraded pre-amplification primers", MaterialKind.MOLECULAR)
    g.react("exo_digest", "Remove pre-amplification primers with Exonuclease I", StepKind.DIGESTION, ((pre, InputRole.TEMPLATE), (excess, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (cleaned, spent))
    dna = g.product("dna_branch", "12 µl half for Hi-C (DNA-contact) library amplification", MaterialKind.MOLECULAR, state=pre_state)
    rna = g.product("rna_branch", "12 µl half for mRNA library amplification", MaterialKind.MOLECULAR, state=pre_state)
    g.react("split", "Split each well into two new 96-well plates", StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE), (spent, InputRole.TEMPLATE)), (dna, rna))
    # Both aliquots retain the mixed DNA/cDNA/carrier preparation. Primer choice
    # changes amplification eligibility; it is not a physical modality separation.
    for prefix, aliquot, template, library, primers, forward_name, forward, forward_anneal, cycles, anneal in (
        ("dna", dna, DNA_PREAMP, DNA, DNA_P, "N501", N501, nx.S5, 4, 60),
        ("rna", rna, RNA_PREAMP, RNA, RNA_P, "T501", T501, RNA_PRIMER, 10, 65)):
        f=g.input(prefix+"_forward", forward_name, MaterialKind.OLIGO,
                  state=Construct([Segment("indexed forward primer", forward)],name=prefix+" indexed forward primer"),source=src_t1)
        r=g.input(prefix+"_reverse", "N701", MaterialKind.OLIGO,state=Construct([Segment("N701",N701)],name="N701"),source=src_t1)
        pol=g.input(prefix+"_polymerase",f"Q5 High-Fidelity 2× Master Mix; {cycles} cycles, {anneal} °C anneal",MaterialKind.CATALYST)
        amplified=g.product(prefix+"_amplified","indexed target amplification products within mixed well material",MaterialKind.MOLECULAR,state=library)
        residual=g.product(prefix+"_pcr_residual", "unresolved co-carried DNA/cDNA/carrier/RNA and off-target amplification products",MaterialKind.MOLECULAR,state=pre_state)
        geometry = PCRGeometry.exact(
            template, PCRPrimer(forward_name, forward, anneal_nt=len(forward_anneal)),
            PCRPrimer("N701", N701, anneal_nt=len(nx.S7)),
            statement="Supplementary Table 1 and Extended Data Fig. 1a. Inferred target duplex "
                      "from the shared preamplification, present as a reference within the mixed aliquot.",
            amplicon_id=amplified.id,
        )
        expected = pcr_product(geometry, f.state, r.state, name=library.name, whole_placeholders=True)
        if expected.top() != library.top():
            raise ValueError(f"{library.name} differs from its indexed primer product")
        g.react(prefix+"_pcr", f"INFERRED — index-PCR the mixed {prefix}-directed aliquot ({cycles} cycles)",
                StepKind.PCR, ((aliquot,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),
                (r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amplified,residual),
                geometry=geometry)
        g.annotate(DetailView(
            prefix + "_pcr", f"{forward_name}/N701 indexing primers",
            "INFERRED — primer binding on the intended preamplified duplex within the mixed aliquot.",
            state=geometry,
        ))
        peers=g.input(prefix+"_peer_wells", "Other indexed wells for this library branch",
                      MaterialKind.MOLECULAR)
        pool=g.product(prefix+"_pool", "Pooled indexed well products before column cleanup",
                       MaterialKind.MOLECULAR,state=library)
        g.react(prefix+"_pool_wells", "Pool indexed wells for this library branch", StepKind.POOL,
                ((amplified,InputRole.TEMPLATE),(residual,InputRole.TEMPLATE),
                 (peers,InputRole.TEMPLATE)),(pool,),changes_molecule=False)
        column=g.input(prefix+"_column","Pooled DNA Clean and Concentrator-5; fivefold DNA binding buffer",MaterialKind.SELECTION)
        column_out=g.product(prefix+"_column_out","column-recovered pooled indexed material",MaterialKind.MOLECULAR,state=library)
        column_waste=g.product(prefix+"_column_waste","column flowthrough/washes",MaterialKind.WASTE)
        g.react(prefix+"_column_cleanup","Purify the indexed pool on a DCC-5 column",StepKind.CLEANUP,((pool,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(column_out,column_waste),changes_molecule=False)
        g.discard(column_waste,"physical column flowthrough/washes; molecular-class recovery not assigned")
        beads=g.input(prefix+"_beads","0.8× AMPure XP beads",MaterialKind.SELECTION)
        final=g.product(prefix+"_library","recovered indexed "+prefix+" target library",MaterialKind.LIBRARY,state=library)
        waste=g.product(prefix+"_bead_waste","AMPure supernatant/washes",MaterialKind.WASTE)
        g.react(prefix+"_bead_cleanup","Purify pooled library with 0.8× AMPure XP",StepKind.CLEANUP,((column_out,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(final,waste),changes_molecule=False)
        g.discard(waste,"physical bead cleanup; off-target DNA/carrier/RNA class-specific fates remain unassigned")
        qc_source = "Published Methods, Quantification and sequencing"
        qubit=g.product(prefix+"_qubit_aliquot","Library aliquot for Qubit 4",MaterialKind.QC)
        qpcr=g.product(prefix+"_qpcr_aliquot","Library aliquot for qPCR",MaterialKind.QC)
        retained=g.product(prefix+"_loading_stock","Library retained for sequencing",
                           MaterialKind.LIBRARY,state=final.state)
        allocation=prefix+"_allocate_qc"
        g.react(allocation,"Reserve independent quantification aliquots",StepKind.SPLIT,
                ((final,InputRole.TEMPLATE),),(qubit,qpcr,retained),
                changes_molecule=False,source=qc_source)
        for key, aliquot, assay in (("qubit",qubit,"Qubit 4"),("qpcr",qpcr,"quantitative real-time PCR")):
            key=prefix+"_measure_"+key
            instrument=g.input(key+"_assay",assay,MaterialKind.CONDITION,source=qc_source)
            result=g.product(key+"_result",f"{assay} library result",MaterialKind.QC)
            g.react(key,f"Measure the separate aliquot by {assay}",StepKind.GENERIC,
                    ((aliquot,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)),(result,),
                    changes_molecule=False,source=qc_source)
            g.mark_terminal(Terminal(result.id,Disposition.QC,"Published library quantification."))
            g.declare_reviewed_scope((key,instrument.id),qc_source)
        g.declare_reviewed_scope((allocation,retained.id),qc_source)
        g.sequence(retained,SequencingPlan(library=library,primers=tuple(primers),
                                          acquired_roles=(),read_lengths={},acquisition="unspecified"))
    g.declare_reviewed_scope(REVIEWED_TARGETS, SOURCE)
    return g.require_publishable()


REVIEWED_TARGETS=("nuclei","rt_primer","rt","reverse_transcribe","mboi","digest","contact_ligase","proximity_ligate","second_strand_enzyme","second_strand","facs","sort","reverse_crosslink","carrier_ssdna","lyse","transposome","tn5","tagment","preamp_common","preamp_dna","preamp_rna","preamp_polymerase","preamplify","exo_i","exo_digest","split", "dna_forward","dna_reverse","dna_polymerase","dna_pcr","dna_peer_wells","dna_pool_wells","dna_column","dna_column_cleanup","dna_beads","dna_bead_cleanup","dna_library", "rna_forward","rna_reverse","rna_polymerase","rna_pcr","rna_peer_wells","rna_pool_wells","rna_column","rna_column_cleanup","rna_beads","rna_bead_cleanup","rna_library")
