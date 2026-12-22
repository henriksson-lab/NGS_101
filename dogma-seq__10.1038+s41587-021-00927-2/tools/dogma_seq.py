"""DOGMA-seq molecular model.

Authority: Mimitou et al., Nat. Biotechnol. 39:1246 (2021), PMC8763625 Methods
"Cell permeabilization for DOGMA-seq" and "Transposition and barcoding for DOGMA-seq";
publisher supplementary protocol MOESM1 (DOGMA-seq protocol, Jan 2021); and the cited
10x CG000338 Rev A Multiome guide (Introduction pp17-18, Appendix p79, sequencing p68).
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, Terminal, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role

ARTICLE = '<a href="https://doi.org/10.1038/s41587-021-00927-2">Mimitou et al., <i>Nature Biotechnology</i> (2021)</a>'
SOURCE = "Defining source: " + ARTICLE + "."
GUIDE = ('<a href="https://assets.ctfassets.net/an68im79xiti/5tnYerYC4FdDwYK0hlcfWj/cc46120ef02327249b5c42f24f44d699/'
         'CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf">10x CG000338 Rev A, Appendix p. 79</a>')
PCR_PRIMER_EXCEPTIONS = {
    "preamp": "CG000338 Rev A §4.1 identifies the commercial Pre-Amp Primers without ordered "
              "sequences. The DOGMA-seq modification prints the separate ADT additive.",
    "amplify_cdna": "CG000338 Rev A §6.1 identifies cDNA Primers PN-2000089 without listing "
                    "the two oligo orders for this amplification.",
    "rna_pcr": "CG000338 Rev A §7.5 and p. 68 identify the Dual Index Kit TT Set A. The "
               "finished library is drawn in the appendix. 10x does not print the TT primer "
               "oligo sequences, and the article does not report the well used.",
    "atac_pcr": "CG000338 Rev A §5.1 names SI-PCR Primer B and Sample Index N, Set A. "
                "The appendix shows the finished library. 10x does not print these oligo "
                "sequences, and the article does not report the index well used.",
}

ADAPTER_GUIDE = (
    '<a href="https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/'
    'CG000317_ChromiumNextGEMSingleCell3_v3.1_CellSurfaceProtein_RevE.pdf">'
    '10x CG000317 Rev E, Appendix p. 72</a>'
)
# The guide for DOGMA-seq names the reagent by part number. The cross-guide
# diagram supplies the structure for that component only.
ADAPTER_LONG = il.INDEX1_PRIMER
ADAPTER_STEM_COMPLEMENT = il.STEM_COMPLEMENT

CELL = feature("dogma_cell", "cell_barcode", "whitelist", whitelist="10x Multiome gel-bead barcode")
RNA_UMI = feature("dogma_rna_umi", "umi", "random")
ADT_UMI = feature("dogma_adt_umi", "umi", "random")
ANTIBODY = feature("dogma_antibody", "feature_barcode", "whitelist",
                   whitelist="TotalSeq-A antibody barcodes (MOESM3 Supplementary Table 1)")
CD3_BARCODE = "CTCATTGTAACTCCT"  # Published Supplementary Table 1, TSA TBNK, UCHT1.
RNA_I5 = feature("dogma_rna_i5", "sample_index", "unknown")
RNA_I7 = feature("dogma_rna_i7", "sample_index", "unknown")
ATAC_I7 = feature("dogma_atac_i7", "sample_index", "unknown")
ADT_I7 = feature("dogma_adt_i7", "sample_index", "unknown")

# CG000338 Rev A Appendix p79.
PARTIAL_R1 = il.TRUSEQ_READ1[11:]                 # CTACACGACGCTCTTCCGATCT
ATAC_SPACER = "CGCGTCTG"
# Article Methods / MOESM1 Oligos.
ADT_ADDITIVE = "CCTTGGCACCCGAGAATTCC"             # printed CCTTGGCACCCGAGAATT*C*C
SI_PCR = il.P5 + il.TRUSEQ_READ1[4:24]            # AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC
RPI_ARM = "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
TSA_HANDLE = RPI_ARM[12:]                         # small-RNA handle present in TSA tags (Methods)
assert PARTIAL_R1 == "CTACACGACGCTCTTCCGATCT"
assert SI_PCR == "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"
assert TSA_HANDLE.startswith(ADT_ADDITIVE)


def _cell():
    return Segment("cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL)


def rna_bead_primer():
    return Construct([Segment("partial TruSeq Read 1", PARTIAL_R1, "r1"), _cell(),
                      Segment("UMI", "N" * 12, "umi", placeholder=True, feature=RNA_UMI),
                      Segment("poly(dT)", "T" * 30), Segment("VN anchor", "VN", placeholder=True, bottom="BN", length_bp=2)],
                     name="Multiome gel-bead RNA primer PN-2000261")


def atac_bead_primer():
    return Construct([Segment("P5", il.P5, "p5"), _cell(), Segment("10x spacer", ATAC_SPACER)],
                     name="Multiome gel-bead ATAC primer")


def rna_library():
    """CG000338 Rev A p79 Gene Expression Library, transcribed as printed (25-nt P5 prefix)."""
    return Construct([Segment("P5 flank", il.P5[:-4], "p5"),
                      Segment("i5 sample index", "N" * 10, "cbc", placeholder=True, feature=RNA_I5),
                      Segment("TruSeq Read 1", il.TRUSEQ_READ1, "r1"), *rna_bead_primer().segments[1:],
                      Segment("cDNA insert", "X" * 40, placeholder=True),
                      Segment("dA junction", "A"), Segment("TruSeq Read 2 arm", il.INDEX1_PRIMER, "r2"),
                      Segment("i7 reverse complement", "N" * 10, "cbc", placeholder=True, feature=RNA_I7),
                      Segment("P7 reverse complement", il.P7_RC, "p7")], name="DOGMA-seq gene-expression library")



def rna_adapter_scene():
    long = Segment("TruSeq Read 2 arm", ADAPTER_LONG, "r2", inferred=True)
    stem = Segment("short adapter stem", ADAPTER_STEM_COMPLEMENT, "r2", inferred=True)
    tip = Segment("adapter dT", "T", inferred=True)
    scene = Scene()
    scene.strand("long", [long], label="PN-2000094 long strand")
    scene.anneal("short", [stem, tip], to="long", pair=(stem.name, long.name),
                 label="PN-2000094 short strand")
    scene.ligation_end("short", tip.name, kind="cohesive", polarity="3-prime",
                       text="3′ dT overhang")
    return scene


def rna_ligation(prepared, donor, recipient):
    long, = donor.strands["long"].segs
    stem, tip = donor.strands["short"].segs
    da = Segment("dA junction", prepared.three_prime_overhang, inferred=True)
    geometry = AdapterLigationGeometry.known(
        "cohesive", donor, recipient,
        statement="CG000338 Rev A §7.3 names PN-2000094; CG000317 Rev E p. 72 "
                  "prints the same-part adaptor and a matching ligation product. "
                  "The DOGMA-seq pairing is inferred by part number.")
    product = Scene()
    product.strand("top", [*prepared.insert, da, long],
                   label="INFERRED barcode-retaining GEX precursor")
    recipient = complement_segments(prepared.insert.segments)
    product.anneal("bottom", [stem, tip, *recipient], to="top",
                   pair=(stem.name, long.name))
    product.junction("top", da.name, long.name)
    product.junction("bottom", tip.name, recipient[0].name)
    return geometry, product

def atac_precursor():
    return Construct([Segment("P5", il.P5, "p5"), _cell(), Segment("10x spacer", ATAC_SPACER),
                      Segment("Read 1N", nx.READ1_PRIMER, "r1"),
                      Segment("accessible genomic DNA", "X" * 42, placeholder=True),
                      Segment("Read 2N reverse complement", nx.INDEX1_PRIMER, "r2")],
                     name="DOGMA-seq cell-barcoded ATAC fragment")


def atac_library():
    """CG000338 Rev A p79 Multiome ATAC Library."""
    return Construct([*atac_precursor().segments,
                      Segment("i7 reverse complement", "N" * 8, "cbc", placeholder=True, feature=ATAC_I7),
                      Segment("P7 reverse complement", il.P7_RC, "p7")], name="DOGMA-seq ATAC library")


def _adt_core():
    return [Segment("partial TruSeq Read 1", PARTIAL_R1, "r1"), _cell(),
            Segment("UMI", "N" * 12, "umi", placeholder=True, feature=ADT_UMI),
            Segment("poly(dT)", "T" * 30), Segment("VN anchor", "VN", placeholder=True, length_bp=2),
            Segment("CD3 antibody barcode reverse complement", revcomp(CD3_BARCODE), "cbc",
                    feature=ANTIBODY, inferred=True)]


def adt_precursor():
    return Construct([*_adt_core(), Segment("TSA small-RNA handle reverse complement", revcomp(TSA_HANDLE), "r2")],
                     name="DOGMA-seq preamplified TotalSeq-A cDNA")


def adt_library():
    return Construct([Segment("P5 flank", il.P5[:-4], "p5"), Segment("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
                      *_adt_core()[1:], Segment("RPI-x arm reverse complement", revcomp(RPI_ARM), "r2"),
                      Segment("i7 reverse complement", "N" * 8, "cbc", placeholder=True, feature=ADT_I7),
                      Segment("P7 reverse complement", il.P7_RC, "p7")], name="DOGMA-seq TotalSeq-A antibody-tag library")


RNA = rna_library()
ATAC = atac_library()
ADT = adt_library()
RNA_P = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
ATAC_P = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["I2"], sp.NEXTERA["R2"])
ADT_P = (sp.TRUSEQ["R1"],)
for _library, _primers in ((RNA, RNA_P), (ATAC, ATAC_P), (ADT, ADT_P)):
    _problems = sp.verify(_library, _primers, required_roles=tuple(p.role for p in _primers))
    if _problems:
        raise ValueError("; ".join(_problems))

TITLE = "DOGMA-seq — RNA, ATAC and protein from one cell"
NOTES = "01_dogma-seq.html"
SUMMARY = ("Three libraries report transcripts, accessible DNA and antibody-derived tags "
           "from the same cell. The compatible RNA layout puts the cell barcode and UMI in "
           "Read 1. The ATAC layout puts the cell barcode in i5 and genomic DNA in the two "
           "mates. The tag layout has a Read 1 site for the cell barcode and UMI. The DOGMA-seq "
           "sources do not print the run cycle settings or the sequencing primers that read "
           "the tag library's RPI-x arm and index.")
CAVEAT = ("The cited " + GUIDE + " prints both gel-bead primers and the final ATAC and gene-expression libraries; "
          "the article and supplementary protocol print the ADT additive, SI-PCR and RPI-x primers. "
          "<strong>INFERRED:</strong> the TotalSeq-A conjugate sequence is not printed in the inspected sources; the "
          "antibody-tag library places the 15-nt MOESM3 barcode directly after the bead poly(dT)VN and before the "
          "small-RNA handle named in Methods, omitting the conjugate's unresolved poly(A) length and any linker. "
          "The acquired read cycles are not stated in the inspected article sections (the guide's p68 cycle "
          "recommendations are not assumed to be the run), and the tag-library Read 2/Index 1 primers are not printed; "
          "no cycle counts are assigned. The GEX ligation view uses the same-part adaptor drawing in "
          + ADAPTER_GUIDE + "; the prepared end and barcode-retaining fragment are representative. "
          "Hashtag (HTO additive/D7xx) libraries and the optional post-cDNA-amplification tag route are not drawn.")
ADT_LIMITATION = ("Read 2 and Index 1 primers for the small-RNA arm of the tag library are not printed in the "
                  "inspected sources, so their binding sites and antibody-barcode cycles are not asserted.")
FINAL_LIBRARIES = (
    ("RNA library", RNA, RNA_P, "CG000338 Rev A gene-expression library (dual 10-nt sample indexes).",
     "Compatible TruSeq Read 1 covers the cell barcode and UMI; TruSeq Read 2 reads the cDNA insert."),
    ("ATAC library", ATAC, ATAC_P, "CG000338 Rev A ATAC library: cell barcode and 8-nt spacer lie between P5 and Read 1N.",
     "Read 1N/Read 2N read the insert; the i5 read covers the spacer and cell barcode."),
    ("Antibody-tag library", ADT, ADT_P,
     "INFERRED — TotalSeq-A anti-CD3 (UCHT1) example. The printed antibody barcode is shown; "
     "its placement beside the bead poly(dT)VN is inferred.",
     "Compatible TruSeq Read 1 covers the cell barcode and UMI."),
)

# GSE166188 digitonin control. SRA gives block lengths in archive order.
DIG_CONTROL_RUNS = {
    "atac": (("SRR13632719", "SRR13632720"), (61, 24, 121)),
    "rna": (("SRR13632721",), (61, 121)),
    "adt": (("SRR13632722",), (28, 30)),
}


def oligos():
    return [
        "<b>Multiome RNA gel-bead primer PN-2000261 (CG000338 Rev A)</b> — 5′-" + PARTIAL_R1 + "-N16-N12-" + "T" * 30 + "VN-3′ (N16: cell barcode; N12: UMI)",
        "<b>Multiome ATAC gel-bead primer (CG000338 Rev A)</b> — 5′-" + il.P5 + "-N16-" + ATAC_SPACER + "-3′",
        "<b>ADT additive, preamplification spike (Methods; MOESM1)</b> — 5′-CCTTGGCACCCGAGAATT*C*C-3′ (*: phosphorothioate)",
        "<b>SI-PCR forward (Methods; MOESM1)</b> — 5′-" + SI_PCR + "-3′",
        "<b>RPI-x, TotalSeq-A tag index primer (Methods)</b> — 5′-" + il.P7 + "xxxxxxxx" + RPI_ARM + "-3′ (x: sample index)",
    ]


def _endpoint(g, prefix, template, final, primers, reviewed, *, geometry, forward_state=None,
              reverse_state=None, limitation="", relations=(), indexing_source=None,
              forward_label=None, reverse_label=None, catalyst_label=None, primer_stock=None):
    if primer_stock is None:
        forward = g.input(prefix + "_forward", forward_label or prefix + " indexing forward primer",
                          MaterialKind.OLIGO, state=forward_state, inferred=forward_state is None,
                          source=indexing_source)
        reverse = g.input(prefix + "_reverse", reverse_label or prefix + " indexing reverse primer",
                          MaterialKind.OLIGO, state=reverse_state, inferred=reverse_state is None,
                          source=indexing_source)
        reviewed.extend((forward.id, reverse.id))
    else:
        stock = g.input(prefix + "_index_stock", primer_stock, MaterialKind.MOLECULAR,
                        source=indexing_source)
        forward = g.product(prefix + "_forward", forward_label, MaterialKind.OLIGO, inferred=True)
        reverse = g.product(prefix + "_reverse", reverse_label, MaterialKind.OLIGO, inferred=True)
        stock_step = prefix + "_index_stock_components"
        g.react(stock_step, "Identify primer contributions of the same selected well",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (forward, reverse),
                changes_molecule=False, source=indexing_source)
        g.declare_reviewed_scope((stock.id, stock_step), indexing_source)
    polymerase = g.input(prefix + "_polymerase", catalyst_label or prefix + " indexing polymerase",
                         MaterialKind.CATALYST, source=indexing_source)
    indexed = g.product(prefix + "_indexed", "Indexed " + prefix + " library preparation",
                        MaterialKind.LIBRARY, state=final)
    g.react(prefix + "_pcr", "Index and amplify the " + prefix + " library", StepKind.PCR,
            ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (indexed,), geometry=geometry, relations=relations, source=indexing_source)
    qc_source = ("Mimitou et al., published Methods, DOGMA-seq library preparation, "
                 "VOR text lines 3454–3456")
    assays = (
        ("qubit", "Qubit dsDNA HS Assay Kit", "library concentration"),
        ("bioanalyzer", "Bioanalyzer 2100 High Sensitivity DNA chip", "library fragment profile"),
    )
    aliquots = tuple(g.product(prefix + "_" + key + "_aliquot", instrument + " analytical sample",
                               MaterialKind.QC, state=final)
                     for key, instrument, _ in assays)
    library = g.product(prefix + "_library", final.name, MaterialKind.LIBRARY, state=final)
    split = prefix + "_allocate_qc"
    g.react(split, "Separate QC aliquots from the " + prefix + " library",
            StepKind.SPLIT, ((indexed, InputRole.TEMPLATE),), (library, *aliquots), source=qc_source)
    g.declare_reviewed_scope((split,), qc_source)
    for (key, instrument, measurement), aliquot in zip(assays, aliquots):
        tag = prefix + "_" + key
        device = g.input(tag + "_instrument", instrument, MaterialKind.CONDITION, source=qc_source)
        result = g.product(tag + "_measurement", measurement + " measured", MaterialKind.QC)
        g.react(tag + "_measure", "Measure " + measurement + " with " + instrument,
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (device, InputRole.CONDITION)),
                (result,), changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, "Separate analytical sample."))
        g.declare_reviewed_scope((device.id, tag + "_measure"), qc_source)
    runs, lengths = DIG_CONTROL_RUNS[prefix]
    blocks = tuple((f"Block {n}", length) for n, length in enumerate(lengths, 1))
    g.sequence(library, SequencingPlan(
        library=final, primers=tuple(primers), acquisition="unspecified", limitation=limitation,
        deposited_reads=tuple(DepositedReadLayout(run, blocks, f"https://www.ncbi.nlm.nih.gov/sra/{run}")
                              for run in runs),
    ))
    reviewed.extend((polymerase.id, prefix + "_pcr", library.id))


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cells = g.input("cells", "single-cell suspension with RNA, chromatin and surface epitopes", MaterialKind.BIOLOGICAL,
                    state=molecule("DOGMA-seq cells", (role("poly(A) RNA"), role("chromatin"), role("surface epitopes"))),
                    primary=True)
    antibodies = g.input("antibodies", "TotalSeq-A antibodies after Fc block", MaterialKind.SELECTION, inferred=True,
                         source=SOURCE + " (conjugate sequences not printed; MOESM3 lists barcodes)")
    stained = g.product("stained", "stained cells retaining antibody tags", MaterialKind.MOLECULAR,
                        state=molecule("stained cells", (role("poly(A) RNA"), role("chromatin"), role("antibody tags"))))
    unbound = g.product("unbound", "unbound antibody conjugates", MaterialKind.WASTE)
    g.react("stain", "Stain cells, wash and FACS-sort live cells", StepKind.BINDING,
            ((cells, InputRole.TEMPLATE), (antibodies, InputRole.SELECTION)), (stained, unbound))
    g.discard(unbound, "removed by washes and sorting")
    lysis = g.input("lysis", "LLL (0.1% formaldehyde 5 min, then LLL lysis) or DIG (0.01% digitonin) permeabilization",
                    MaterialKind.CONDITION)
    permeable = g.product("permeabilized", "permeabilized stained cells", MaterialKind.MOLECULAR, state=stained.state)
    g.react("permeabilize", "Permeabilize stained cells (LLL or DIG)", StepKind.PERMEABILIZATION,
            ((stained, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (permeable,), changes_molecule=False)
    transposome = g.input("transposome", "Multiome ATAC transposition mix", MaterialKind.ADAPTER, inferred=True,
                          source=GUIDE + " (Read 1N/Read 2N ends printed in the library; loaded-complex state undeclared)")
    tn5 = g.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = g.product("tagged", "cells with tagmented chromatin, RNA and antibody tags", MaterialKind.MOLECULAR,
                       state=stained.state)
    twaste = g.product("tn5_waste", "non-library tagmentation products", MaterialKind.WASTE)
    g.react("tagment", "Tagment accessible chromatin", StepKind.TAGMENTATION,
            ((permeable, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)),
            (tagged, twaste))
    g.discard(twaste, "does not retain an amplifiable accessibility fragment")
    droplets = g.input("droplets", "10x Multiome GEM partitioning (Chip J)", MaterialKind.CONDITION)
    occupied = g.product("occupied", "GEMs with cell, gel bead and RT master mix", MaterialKind.MOLECULAR, state=tagged.state)
    failed = g.product("failed", "empty or multiply occupied GEM products", MaterialKind.WASTE)
    g.react("partition", "Partition cells with barcoded gel beads", StepKind.PARTITION,
            ((tagged, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)), (occupied, failed), changes_molecule=False)
    g.discard(failed, "filtered computationally; not a separate library")
    rna_bead = g.input("rna_bead_primer", "Multiome RNA gel-bead primer", MaterialKind.OLIGO, state=rna_bead_primer(), source=GUIDE)
    atac_bead = g.input("atac_bead_primer", "Multiome ATAC gel-bead primer", MaterialKind.OLIGO, state=atac_bead_primer(), source=GUIDE)
    rt = g.input("rt", "RT reagents and barcoding enzyme in master mix", MaterialKind.CATALYST)
    cdna_window = Construct([*rna_bead_primer().segments, role("transcript cDNA")],
                            name="RNA bead-derived end of captured cDNA")
    pool = Scene()
    pool.strand("rna", cdna_window.segments, label=cdna_window.name)
    pool.strand("atac", [*atac_bead_primer().segments, role("barcoded ATAC fragment")],
                label="ATAC bead-derived end")
    pool.strand("adt", [*rna_bead_primer().segments, role("captured antibody-tag cDNA")],
                label="RNA bead-derived end of tag cDNA")
    barcoded = g.product("barcoded", "barcoded cDNA, ATAC DNA and poly(dT)-captured tag cDNA",
                         MaterialKind.MOLECULAR, state=pool, inferred=True, source=GUIDE + " and " + SOURCE)
    g.react("gem_incubation", "GEM incubation: reverse transcription and ATAC barcoding", StepKind.REVERSE_TRANSCRIPTION,
            ((occupied, InputRole.TEMPLATE), (rna_bead, InputRole.STRUCTURAL), (atac_bead, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (barcoded,))
    recovery = g.input("gem_recovery_agent", "Recovery Agent from CG000338 Rev A §3.1",
                       MaterialKind.CONDITION, source=GUIDE)
    aqueous = g.product("gem_aqueous", "Retained aqueous phase with barcoded products",
                        MaterialKind.MOLECULAR, state=pool)
    oil = g.product("gem_oil_phase", "Recovery Agent and partitioning oil phase", MaterialKind.WASTE)
    g.react("recover_gem_phase", "Break GEMs and recover the aqueous phase", StepKind.EXTRACTION,
            ((barcoded, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (aqueous, oil),
            changes_molecule=False, source=GUIDE)
    g.discard(oil, "Remove the oil and Recovery Agent phase before adding Silane beads.")
    silane = g.input("silane", "post-GEM silane bead cleanup", MaterialKind.SELECTION)
    recovered = g.product("recovered", "recovered barcoded products", MaterialKind.MOLECULAR, state=pool)
    spent = g.product("silane_waste", "leftover reagents and primers", MaterialKind.WASTE)
    g.react("silane_cleanup", "Purify aqueous GEM products with Silane beads", StepKind.CLEANUP,
            ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION)), (recovered, spent), changes_molecule=False)
    g.discard(spent, "removed in the silane cleanup")
    preamp_primers = g.input("preamp_primers", "10x pre-amplification primers", MaterialKind.OLIGO, inferred=True,
                             source=GUIDE + " (commercial primer sequences not printed)")
    additive = g.input("adt_additive", "1 µl 0.2 µM ADT additive CCTTGGCACCCGAGAATT*C*C", MaterialKind.OLIGO,
                       state=Construct([Segment("ADT additive (two 3′ phosphorothioates)", ADT_ADDITIVE)]),
                       source=SOURCE + " (Methods step 4.1 modification)")
    preamp_mix = g.input("native_preamp_mix", "Pre-Amp Mix, separate from Pre-Amp Primers",
                         MaterialKind.MOLECULAR, source=GUIDE + ", §4.1")
    preamp_pol = g.product("preamp_polymerase", "Polymerase activity in the supplied Pre-Amp Mix",
                           MaterialKind.CATALYST)
    preamp_components = g.product("preamp_mix_components", "Other components of the same Pre-Amp Mix",
                                  MaterialKind.MOLECULAR)
    g.react("preamp_mix_inventory", "Identify the components supplied by one Pre-Amp Mix",
            StepKind.GENERIC, ((preamp_mix, InputRole.TEMPLATE),),
            (preamp_pol, preamp_components), changes_molecule=False, source=GUIDE + ", §4.1")
    g.declare_reviewed_scope((preamp_mix.id, "preamp_mix_inventory"), GUIDE + ", §4.1")
    preamp_source = GUIDE + " §4.1, with the published ADT additive modification"
    program = g.input(
        "preamp_program", "72 °C for 5 min, then 98 °C for 3 min and 7 cycles of 98 °C "
        "for 20 s, 63 °C for 30 s and 72 °C for 1 min, then 72 °C for 1 min and hold at 4 °C",
        MaterialKind.CONDITION, source=preamp_source,
    )
    g.declare_reviewed_scope((program.id,), preamp_source)
    preamplified = g.product("preamplified", "Mixed post-PCR preparation", MaterialKind.MOLECULAR, state=pool)
    g.react("preamp", "Pre-amplify with spiked ADT additive", StepKind.PCR,
            ((recovered, InputRole.TEMPLATE), (preamp_primers, InputRole.STRUCTURAL), (additive, InputRole.STRUCTURAL),
             (preamp_pol, InputRole.CATALYST), (preamp_components, InputRole.STRUCTURAL),
             (program, InputRole.CONDITION)), (preamplified,),
            geometry=PCRGeometry.unavailable(recovered.state, reason="10x does not print the Pre-Amp Primer sequences (CG000338 Rev A §4.1). The pool holds GEX, ATAC and antibody-tag precursors; only the printed ADT additive contact is drawn."))
    tag_strand = Construct(adt_precursor().segments,
                           name="Representative captured TotalSeq-A cDNA strand before preamplification")
    additive_contact = PrimerExtension(
        tag_strand, additive.state, len(additive.state),
        statement="The printed ADT additive can prime from the copied TotalSeq-A terminal handle "
                  "on a representative recovered strand. Complementary-strand occupancy and the "
                  "commercial primer sites remain open.")
    g.annotate(DetailView(recovered.id, "INFERRED — ADT additive contact before preamplification",
                          additive_contact.statement, state=additive_contact.rows()))
    cleanup = g.input("preamp_cleanup_supplies", "SPRIselect cleanup supplies, CG000338 Rev A §4.3",
                      MaterialKind.SELECTION)
    eluate = g.product("preamp_eluate", "Recovered mixed preamplification preparation in EB",
                       MaterialKind.MOLECULAR, state=preamplified.state)
    waste = g.product("preamp_cleanup_waste", "Excluded supernatant, ethanol washes and residual beads",
                      MaterialKind.WASTE)
    g.react("purify_preamp", "Capture product on beads, wash, and elute with the study’s 100 µL EB",
            StepKind.CLEANUP,
            ((preamplified, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
            (eluate, waste))
    g.discard(waste, "Excluded physical fractions; class-specific recovery remains unresolved.")
    atac = g.product("atac_branch", "25% for ATAC library indexing", MaterialKind.MOLECULAR, state=atac_precursor())
    cdna_in = g.product("cdna_aliquot", "35% for cDNA amplification", MaterialKind.MOLECULAR, state=cdna_window)
    adt = g.product("adt_branch", "35% for tag indexing", MaterialKind.MOLECULAR, state=adt_precursor())
    remainder = g.product("preamp_remainder", "Recovered preparation outside the three allocations",
                          MaterialKind.MOLECULAR, state=pool)
    g.react("allocate", "Allocate recovered pre-amplified sample to three reactions", StepKind.SPLIT,
            ((eluate, InputRole.TEMPLATE),), (atac, cdna_in, adt, remainder),
            changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "The reported allocations total 95%; the remaining fate is open."))
    reviewed = ["cells", "antibodies", "stain", "lysis", "permeabilize", "transposome", "tn5", "tagment", "droplets",
                "partition", "rna_bead_primer", "atac_bead_primer", "rt", "gem_incubation", "gem_recovery_agent", "recover_gem_phase", "silane", "silane_cleanup",
                "preamp_primers", "adt_additive", "preamp_polymerase", "preamp", "preamp_cleanup_supplies", "purify_preamp", "allocate"]
    cdna_stock = g.input("cdna_primer_stock", "10x cDNA Primers stock PN-2000089",
                         MaterialKind.MOLECULAR, source=GUIDE)
    cdna_primers = g.product("cdna_primers", "Forward priming role in the cDNA primer stock",
                             MaterialKind.OLIGO, inferred=True)
    cdna_reverse = g.product("cdna_reverse", "Reverse priming role in the same cDNA primer stock",
                             MaterialKind.OLIGO, inferred=True)
    g.react("cdna_primer_roles", "Account for both priming roles in the supplied cDNA primer mix",
            StepKind.GENERIC, ((cdna_stock, InputRole.STRUCTURAL),),
            (cdna_primers, cdna_reverse), changes_molecule=False, source=GUIDE)
    cdna_pol = g.input("cdna_polymerase", "cDNA amplification mix", MaterialKind.CATALYST)
    cdna = g.product("cdna", "amplified transcript cDNA", MaterialKind.MOLECULAR, state=cdna_window)
    g.react("amplify_cdna", "Amplify cDNA", StepKind.PCR,
            ((cdna_in, InputRole.TEMPLATE), (cdna_primers, InputRole.STRUCTURAL), (cdna_reverse, InputRole.STRUCTURAL), (cdna_pol, InputRole.CATALYST)), (cdna,),
            geometry=PCRGeometry.unavailable(cdna_in.state, reason="10x does not print the sequences of cDNA Primers PN-2000089 (CG000338 Rev A §6.1)."))
    frag = g.input("rna_fragmentation", "fragmentation, end-repair and A-tailing enzymes", MaterialKind.CATALYST)
    fragment = Construct([*rna_bead_primer(),
                          Segment("variable cDNA flank", "X" * 32, placeholder=True, inferred=True)],
                         name="Representative barcode-retaining cDNA fragment")
    prepared = repair_and_dA_tail(fragment, inferred=True)
    tailed = g.product("rna_tailed", "fragmented, end-repaired, A-tailed cDNA",
                       MaterialKind.MOLECULAR, state=dA_tailed_scene(prepared), inferred=True)
    g.react("rna_fragment", "Fragment, end-repair and A-tail cDNA", StepKind.FRAGMENTATION,
            ((cdna, InputRole.TEMPLATE), (frag, InputRole.CATALYST)), (tailed,))
    selection_source = GUIDE + " §7.2"
    size_selector = g.input("rna_fragment_selection_beads", "Double-sided SPRIselect",
                            MaterialKind.SELECTION, source=selection_source)
    selected = g.product("rna_preligation_eluate", "Selected A-tailed cDNA eluate",
                         MaterialKind.MOLECULAR, state=tailed.state, inferred=True)
    excluded = g.product("rna_fragment_selection_waste", "Excluded pre-ligation fractions",
                         MaterialKind.WASTE)
    g.react("select_gex_fragments", "Select A-tailed cDNA fragments before ligation",
            StepKind.CLEANUP, ((tailed, InputRole.TEMPLATE), (size_selector, InputRole.SELECTION)),
            (selected, excluded), changes_molecule=False, source=selection_source)
    g.discard(excluded, "Only the selected eluate enters ligation in the guide workflow.")
    g.declare_reviewed_scope((size_selector.id, "select_gex_fragments"), selection_source)
    adapter = g.input("rna_adapter", "10x Adaptor Oligos PN-2000094", MaterialKind.ADAPTER,
                      state=rna_adapter_scene(), inferred=True, source="CG000338 Rev A §7.3; same-part strands in CG000317 Rev E p. 72")
    ligase = g.input("rna_ligase", "DNA ligase", MaterialKind.CATALYST)
    geometry, sealed = rna_ligation(prepared, adapter.state, selected.state)
    adapted = g.product("rna_adapted", "adaptor-ligated barcode-retaining GEX fragment",
                        MaterialKind.MOLECULAR, state=sealed, inferred=True)
    g.react("rna_ligate", "Ligate the GEX adaptor to the dA-tailed end", StepKind.LIGATION,
            ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (adapted,), geometry=geometry)
    reviewed.extend(("cdna_primer_stock", "cdna_primer_roles", "cdna_primers", "cdna_reverse", "cdna_polymerase", "amplify_cdna", "rna_fragmentation", "rna_fragment",
                     "rna_adapter", "rna_ligase", "rna_ligate"))
    recovery_source = GUIDE + " §7.4–7.5"
    rna_ligation_beads = g.input("rna_ligation_cleanup_beads", "Post-ligation SPRIselect",
                                MaterialKind.SELECTION, source=recovery_source)
    recovered_gex = g.product("rna_postligation_eluate", "Recovered adapter-ligated GEX DNA",
                              MaterialKind.MOLECULAR, state=adapted.state, inferred=True)
    removed_gex = g.product("rna_ligation_cleanup_waste", "Excluded post-ligation SPRI fractions",
                            MaterialKind.WASTE)
    g.react("recover_rna_ligation", "Purify adapter-ligated GEX DNA before sample indexing",
            StepKind.CLEANUP, ((adapted, InputRole.TEMPLATE), (rna_ligation_beads, InputRole.SELECTION)),
            (recovered_gex, removed_gex), changes_molecule=False, source=recovery_source)
    g.discard(removed_gex, "Excluded by the guide's physical post-ligation cleanup.")
    g.declare_reviewed_scope((rna_ligation_beads.id, "recover_rna_ligation"), recovery_source)
    _endpoint(g, "rna", recovered_gex, RNA, RNA_P, reviewed,
              indexing_source=GUIDE + " §7.5 and p. 68",
              primer_stock="One Dual Index Kit TT Set A well, PN-1000215",
              forward_label="i5 indexing primer contribution from the TT Set A well",
              reverse_label="i7 indexing primer contribution from the same TT Set A well",
              catalyst_label="GEX Amp Mix PN-2000047/2000131",
              geometry=PCRGeometry.unavailable(recovered_gex.state, reason="CG000338 Rev A prints "
                  "the finished library and identifies the Dual Index Kit TT Set A stock. 10x "
                  "does not print the TT primer oligo sequences, and the article does not "
                  "report which well each library used."))
    _endpoint(g, "atac", atac, ATAC, ATAC_P, reviewed,
              indexing_source=GUIDE + " §5.1",
              forward_label="SI-PCR Primer B PN-2000128",
              reverse_label="Selected Sample Index N, Set A well",
              catalyst_label="ATAC Amp Mix PN-2000047/2000103",
              geometry=PCRGeometry.unavailable(atac.state, reason="The Multiome guide identifies "
                  "the separate ATAC indexing stocks and prints the finished library. 10x does "
                  "not print the SI-PCR Primer B or Sample Index N Set A oligo sequences, and "
                  "the article does not report the well used."))
    fwd = PCRPrimer("SI-PCR", SI_PCR, anneal_nt=13)
    rev = PCRPrimer("RPI-x", il.P7 + "N" * 8 + RPI_ARM, anneal_nt=len(TSA_HANDLE))
    _endpoint(g, "adt", adt, ADT, ADT_P, reviewed,
              forward_state=Construct([Segment("SI-PCR", SI_PCR)]),
              reverse_state=Construct([Segment("P7", il.P7, "p7"),
                                       Segment("i7 index", "N" * 8, "cbc", placeholder=True, feature=ADT_I7),
                                       Segment("RPI-x arm", RPI_ARM, "r2")]),
              geometry=PCRGeometry.exact(adt.state, fwd, rev,
                                         statement="Methods/MOESM1 print SI-PCR and RPI-x (KAPA, 10 cycles); precursor uses the printed Multiome RNA bead primer."),
              limitation=ADT_LIMITATION, relations=(MolecularRelation.PCR_PRODUCT,))
    g.annotate(SourceDiscrepancy(
        "rna_library", "Two 10x layouts give different GEX P5 flanks for TT Set A",
        (SourceClaim("CG000338 Rev A §7.5 and Appendix p. 79",
                     "TT Set A PN-1000215; the illustrated prefix before i5 is 25 nt."),
         SourceClaim("CG000317 Rev E Appendix p. 72",
                     "TT Set A PN-1000215; the printed primer begins with the 29-nt P5.")),
        "The endpoint uses the 25 bases shown in the DOGMA-seq-cited guide.",
        "The article specifies CG000338 Rev A and reports no change to the GEX indexing procedure.",
        "10x does not print the TT Set A primer sequences that would show which P5 flank is synthesized."))

    g.declare_reviewed_scope(reviewed, SOURCE)
    return g.require_publishable()
