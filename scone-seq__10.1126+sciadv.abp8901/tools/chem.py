"""scONE-seq: one-tube single-cell genomic-DNA and total-RNA preamplification.

Source scope (round 2026-10-17-breadth-first-17): published Sci. Adv. article
PMC9812385 (JATS Results line 111; Materials and Methods lines 211-229) and the
published supplement (Supplementary Text "The molecular design of scONE-seq",
Fig. S1C legend, Table S2).  The preprint is not used.
"""
from types import SimpleNamespace

from chemdraw import Construct, MolecularState, Row, Scene, Segment, feature, revcomp
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind,
                            Terminal)
from protocol_model import chain, molecule, role

PCR_PRIMER_EXCEPTIONS = {
    "index_pcr": ("Table S2 prints both index-primer families in full except their [i5] and "
                  "[i7] windows; the index bases and their length are not printed, so the "
                  "P5 family is declared with a symbolic i5 window."),
}

TITLE = "scONE-seq — one-tube single-cell DNA and RNA sequencing"
DOI = "10.1126/sciadv.abp8901"
CITATION = "Yu et al., Science Advances (2023)"
NOTES = "01_scone_seq.html"
AUTHORITY = f"{CITATION}; doi:{DOI}"
SOURCE = f'Defining source: <a href="https://doi.org/{DOI}">{CITATION}</a>.'
TABLE_S2 = AUTHORITY + ", Supplementary Table S2"
METHODS = AUTHORITY + ", Materials and Methods (PMC9812385)"
SUMMARY = ("One-Tn5 tagmentation provides the DNA branch tag and UMI. Internally primed "
           "reverse transcription and 3′-adaptor copying supply the RNA branch tag and UMI. "
           "Later tagmentation supplies the Read 1 end before index PCR.")

# Table S2, 5'->3', spaces removed (the table prints the handle, tag, N8 and priming
# sequence as separate groups).
SCONE_HANDLE = "GTCTCGTGGGCTCGG"           # shared amplification handle
SCONE_DNA_TAG = "TCATG"                    # printed DNA-branch tag group
SCONE_RNA_TAG = "AACTT"                    # printed RNA-branch tag group
SCONE_ME = "AGATGTGTATAAGAGACAG"           # Tn5 mosaic end in both Tn5 adaptors
SCONE_ONE_TN5 = SCONE_HANDLE + SCONE_DNA_TAG + "NNNNNNNN" + SCONE_ME
SCONE_P5_HANDLE = "TCGTCGGCAGCGTC"
SCONE_P5_TN5 = SCONE_P5_HANDLE + SCONE_ME
SCONE_MOSAIC = "CTGTCTCTTATACACATCT"
SCONE_RT_POLYT = SCONE_HANDLE + SCONE_RNA_TAG + "NNNNNNNN" + "T" * 20 + "VN"
SCONE_RT_GGG = SCONE_HANDLE + SCONE_RNA_TAG + "NNNNNNNN" + "GGGHN"
SCONE_RT_TTT = SCONE_HANDLE + SCONE_RNA_TAG + "NNNNNNNN" + "TTTVN"
SCONE_3P_ADAPTER = SCONE_RT_GGG             # printed identically, without biotin
SCONE_AMP_PRIMER = "GATGTGTGGAG" + SCONE_HANDLE
SCONE_P7_OUTER = "CAAGCAGAAGACGGCATACGAGAT"
SCONE_P7_INNER = "AGATGTGTATAAGAGACAG" + SCONE_HANDLE   # P7 index primer after [i7]
SCONE_P5_OUTER = "AATGATACGGCGACCACCGAGATCTACAC"
SCONE_ILLU_R1 = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
SCONE_ILLU_R2 = "CCGAGCCCACGAGACCTGTCTCTTATACACATCT"   # row labelled "ONE-Illu Read 2"
SCONE_ILLU_I7 = "AGATGTGTATAAGAGACAGGTCTCGTGGGCTCGG"   # row labelled "ONE-Illu I7 Index Primer"
SCONE_ILLU_I5 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"   # row "ONE-Illu I5 Index Primer"

# The two printed custom rows are exact reverse complements; the page discrepancy
# below depends on this relation, so it is enforced at import rather than restated.
assert revcomp(SCONE_ILLU_R2) == SCONE_ILLU_I7 == SCONE_P7_INNER


def oligos():
    """Exact oligos printed in Supplementary Table S2 (index windows stay symbolic)."""
    return (
        "<b>One-Tn5 adaptor</b> — 5′-[biotin]" + SCONE_ONE_TN5 + "-3′",
        "<b>P5-Tn5 adaptor</b> — 5′-" + SCONE_P5_TN5 + "-3′",
        "<b>Mosaic</b> — 5′-[phos]" + SCONE_MOSAIC + "-3′",
        "<b>RT-polyT</b> — 5′-[biotin]" + SCONE_RT_POLYT + "-3′ (mixed 1.5:5:5 with RT-GGG and RT-TTT)",
        "<b>RT-GGG</b> — 5′-[biotin]" + SCONE_RT_GGG + "-3′",
        "<b>RT-TTT</b> — 5′-[biotin]" + SCONE_RT_TTT + "-3′",
        "<b>3′ adaptor</b> — 5′-" + SCONE_3P_ADAPTER + "-3′",
        "<b>Amp-primer</b> — 5′-" + SCONE_AMP_PRIMER + "-3′",
        "<b>P7 index-primer family</b> — 5′-" + SCONE_P7_OUTER + "[i7]" + SCONE_P7_INNER + "-3′",
        "<b>P5 index-primer family</b> — 5′-" + SCONE_P5_OUTER + "[i5]" + SCONE_P5_HANDLE + "-3′",
        "<b>ONE-Illu Read 1</b> — 5′-" + SCONE_ILLU_R1 + "-3′",
        "<b>ONE-Illu Read 2</b> (as labelled) — 5′-" + SCONE_ILLU_R2 + "-3′",
        "<b>ONE-Illu I7 Index Primer</b> (as labelled) — 5′-" + SCONE_ILLU_I7 + "-3′",
        "<b>ONE-Illu I5 Index Primer</b> — 5′-" + SCONE_ILLU_I5 + "-3′",
    )


_TAG_NOTE = ("Table S2 prints this as a five-base group; the main text calls it a "
             "6-nucleotide barcode (see discrepancy notice).")
DNA_TAG = feature("dna_branch", "inline_barcode", "fixed",
                  note="DNA-branch tag on the One-Tn5 adaptor. " + _TAG_NOTE)
RNA_TAG = feature("rna_branch", "inline_barcode", "fixed",
                  note="RNA-branch tag on RT primers and 3′ adaptor. " + _TAG_NOTE)
DNA_UMI = feature("dna_umi", "umi", "random", note="N8 on the One-Tn5 adaptor")
RNA_UMI = feature("rna_umi", "umi", "random", note="N8 on the RT primers")
I5 = feature("i5", "sample_index", "unknown", note="Table S2 [i5] window; length not printed")
I7 = feature("i7", "sample_index", "unknown", note="Table S2 [i7] window; length not printed")


def coamplification_templates() -> tuple[Construct, Construct]:
    """Local source-derived duplexes sharing the Amp-primer landing sites."""
    def reference(name, tag, branch_feature, umi_feature, inner):
        return Construct([
            Segment("Amp-primer handle", SCONE_HANDLE, "r2"),
            Segment("Branch tag", tag, "cbc", feature=branch_feature),
            Segment("Forward UMI", "N" * 8, placeholder=True, feature=umi_feature),
            *inner,
            Segment("Reverse UMI", "N" * 8, placeholder=True, feature=umi_feature),
            Segment("Branch tag reverse complement", revcomp(tag), "cbc", feature=branch_feature),
            Segment("Amp-primer handle reverse complement", revcomp(SCONE_HANDLE), "r2"),
        ], name=name)

    dna = reference("Tagged DNA duplex", SCONE_DNA_TAG, DNA_TAG, DNA_UMI, (
        Segment("Forward mosaic end", SCONE_ME, "me"),
        role("Genomic insert"),
        Segment("Reverse mosaic end", revcomp(SCONE_ME), "me"),
    ))
    rna = reference("Second-strand cDNA duplex", SCONE_RNA_TAG, RNA_TAG, RNA_UMI, (
        role("RT priming tract and cDNA"),
        role("Poly(C)-tail and second-strand priming register"),
    ))
    return dna, rna


def mixed_duplex_state(label, templates):
    rows = []
    for template in templates:
        if rows:
            rows.append(Row())
        view = Scene.duplex(
            list(template), label=template.name,
            unpaired=tuple(part.name + "'" for part in template if part.is_role_token()),
        )
        rows.extend(view.rows())
    return MolecularState(label, tuple(rows))



def one_tn5_adaptor():
    """One-Tn5 adaptor annealed to the phosphorylated Mosaic strand (Methods line 211)."""
    sc = Scene()
    sc.strand("One-Tn5", [Segment("handle", SCONE_HANDLE, "r2"),
                          Segment("DNA tag", SCONE_DNA_TAG, "cbc", feature=DNA_TAG),
                          Segment("DNA UMI", "NNNNNNNN", "umi", feature=DNA_UMI),
                          Segment("ME", SCONE_ME, "me")],
              label="One-Tn5 adaptor (5′ biotin)")
    sc.anneal("Mosaic", [Segment("Mosaic", SCONE_MOSAIC, "me")], to="One-Tn5",
              pair=("Mosaic", "ME"), label="Mosaic", mod5="phos")
    return sc


def p5_tn5_adaptor():
    sc = Scene()
    sc.strand("P5-Tn5", [Segment("P5 handle", SCONE_P5_HANDLE, "r1"),
                         Segment("ME", SCONE_ME, "me")], label="P5-Tn5 adaptor")
    sc.anneal("Mosaic", [Segment("Mosaic", SCONE_MOSAIC, "me")], to="P5-Tn5",
              pair=("Mosaic", "ME"), label="Mosaic", mod5="phos")
    return sc


def amp_primer():
    sc = Scene()
    sc.strand("Amp-primer", [Segment("5′ tail", SCONE_AMP_PRIMER[:11]),
                             Segment("handle", SCONE_HANDLE, "r2")], label="Amp-primer")
    return sc


def rt_primer_mix():
    sc = Scene()
    # V and H are printed IUPAC degenerate positions; they are kept as stand-ins.
    for name, prime, degenerate in (("RT-polyT", "T" * 20, "VN"), ("RT-GGG", "GGG", "HN"),
                                    ("RT-TTT", "TTT", "VN")):
        sc.strand(name, [Segment("handle", SCONE_HANDLE, "r2"),
                         Segment("RNA tag", SCONE_RNA_TAG, "cbc", feature=RNA_TAG),
                         Segment("RNA UMI", "NNNNNNNN", "umi", feature=RNA_UMI),
                         Segment("priming bases", prime),
                         Segment("degenerate 3′ end", degenerate, placeholder=True)],
                  label=name + " (5′ biotin)")
    return sc


def three_prime_adaptor():
    """Table S2 3' adaptor: the RT-GGG bases without the biotin."""
    sc = Scene()
    sc.strand("3′ adaptor", [Segment("handle", SCONE_HANDLE, "r2"),
                             Segment("RNA tag", SCONE_RNA_TAG, "cbc", feature=RNA_TAG),
                             Segment("RNA UMI", "NNNNNNNN", "umi", feature=RNA_UMI),
                             Segment("poly(C)-pairing bases", "GGG"),
                             Segment("degenerate 3′ end", "HN", placeholder=True)],
              label="3′ adaptor")
    return sc


# Derived final library, DNA branch, P5 -> P7 top strand.  Every base comes from a
# Table S2 oligo; the assembly (P5-Tn5 end + insert + tagged preamplification end +
# P7 index primer) follows Fig. S1C legend and the supplement text, and is derived.
FINAL_LIBRARY = Construct([
    Segment("P5", SCONE_P5_OUTER, "p5"),
    role("i5", tag="i5", molecular_feature=I5),
    Segment("P5-Tn5 handle", SCONE_P5_HANDLE, "r1"),
    Segment("ME (P5-Tn5)", SCONE_ME, "me"),
    role("genomic insert (second-tagmentation end)"),
    Segment("ME′ (One-Tn5)", revcomp(SCONE_ME), "me"),
    Segment("DNA UMI′", "NNNNNNNN", "umi", feature=DNA_UMI),
    Segment("DNA tag′", revcomp(SCONE_DNA_TAG), "cbc", feature=DNA_TAG),
    Segment("handle′", revcomp(SCONE_HANDLE), "r2"),
    Segment("P7-primer ME′", revcomp(SCONE_P7_INNER[:19]), "me"),
    role("i7", tag="i7", molecular_feature=I7),
    Segment("P7′", revcomp(SCONE_P7_OUTER), "p7"),
], name="scONE-seq DNA-branch library (derived)")

SEQ_PRIMERS = (
    sp.custom("Read 1", "ONE-Illu Read 1", SCONE_ILLU_R1, TABLE_S2),
    sp.custom("Index 1 (i7)", "row labelled ‘ONE-Illu Read 2’", SCONE_ILLU_R2, TABLE_S2,
              "Computed landing: extends from the handle′/ME′ junction into i7; see discrepancy notice."),
    sp.custom("Read 2", "row labelled ‘ONE-Illu I7 Index Primer’", SCONE_ILLU_I7, TABLE_S2,
              "Computed landing: extends into the branch tag, UMI and insert; see discrepancy notice."),
    sp.custom("Index 2 (i5)", "ONE-Illu I5 Index Primer", SCONE_ILLU_I5, TABLE_S2,
              "Printed in Table S2; its bases equal the Nextera Index 2 primer of the "
              "reverse-complement (NextSeq) workflow."),
)
SEQUENCING_ENDING = ("NextSeq 500 with the custom primers of Table S2 (Methods line 229); Table S3 "
                     "costs a High Output 150-cycle kit, but the read configuration is not stated. "
                     "Table S2 prints all four ONE-Illu primers; their working "
                     "concentration is left to the instrument manufacturer's instructions (asterisk). "
                     "An MGI conversion route with ONE-MGI primers is also listed and not drawn. "
                     "The model places the printed ONE-Illu primer labelled I7 before the branch "
                     "tag and the primer labelled Read 2 before i7. The Methods do not state which printed "
                     "primer was loaded for which NextSeq read.")


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY)
    cell = g.input("cell", "FACS-sorted single cell or nucleus in 2.3 µl lysis buffer",
                   MaterialKind.BIOLOGICAL, primary=True,
                   state=molecule("single cell or nucleus", (role("genomic DNA"), role("total RNA"))))
    pk = g.input("proteinase_k", "proteinase K (55 °C 15 min; 75 °C 15 min inactivation)",
                 MaterialKind.CATALYST)
    lysate = g.product("lysate", "lysate with genomic DNA and total RNA in one tube",
                       MaterialKind.MOLECULAR, state=cell.state)
    g.react("lyse", "Lyse with proteinase K, then heat-inactivate it",
            StepKind.DEPROTEINIZATION, ((cell, InputRole.TEMPLATE), (pk, InputRole.CATALYST)),
            (lysate,), source=METHODS + " line 215")

    transposome = g.input("one_tn5", "One-Tn5 adaptor/Mosaic loaded on Tn5 (Novoprotein), 24 °C 45 min",
                          MaterialKind.ADAPTER, state=one_tn5_adaptor(),
                          source=TABLE_S2 + "; Methods line 211")
    tn5 = g.input("tn5", "Tn5 transposase (Novoprotein)", MaterialKind.CATALYST)
    kapa = g.input("kapa_tagmentation", "KAPA polymerase in the tagmentation mix (PEG-8000, TAPS)",
                   MaterialKind.CATALYST)
    dna_template, rna_template = coamplification_templates()
    tagged_scene = Scene()
    tagged_scene.strand("Tagged DNA", dna_template.segments, mod5="biotin",
                        label="INFERRED — tagged genomic strand after the tagmentation and KAPA step")
    tagged_scene.strand("Co-present total RNA", [role("untagged RNA")])
    tagged = g.product("tagged_lysate", "tagmented genomic fragments plus RNA",
                       MaterialKind.MOLECULAR, state=tagged_scene)
    g.react("tagment", "Tagment genomic DNA in the lysate; 55 °C 10 min then 72 °C 10 min",
            StepKind.TAGMENTATION,
            ((lysate, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
             (tn5, InputRole.CATALYST), (kapa, InputRole.CATALYST)), (tagged,), source=METHODS + " line 215",
            reason="The 72 °C KAPA step is read as gap filling across the transposition junction; the source lists the reagents and temperatures but not the mechanism.")
    pk2 = g.input("proteinase_k_2", "proteinase K (55 °C 15 min; 75 °C 15 min)", MaterialKind.CATALYST)
    released = g.product("released", "deproteinized tagged DNA and RNA", MaterialKind.MOLECULAR,
                         state=tagged.state)
    g.react("release_tn5", "Proteinase K removes Tn5 and inactivates enzymes",
            StepKind.DEPROTEINIZATION, ((tagged, InputRole.TEMPLATE), (pk2, InputRole.CATALYST)),
            (released,), changes_molecule=False, source=METHODS + " line 215")

    rt_primers = g.input("rt_primers", "RT-polyT : RT-GGG : RT-TTT (1.5:5:5) internal RT primer mix",
                         MaterialKind.OLIGO, state=rt_primer_mix(), source=TABLE_S2)
    ssiii = g.input("superscript_iii", "SuperScript III; 12→42 °C gradient, 50 °C 50 min, 55 °C 50 min",
                    MaterialKind.CATALYST)
    cdna_parts = [
        Segment("Common RT handle", SCONE_HANDLE, "r2", inferred=True),
        Segment("RNA branch tag", SCONE_RNA_TAG, "cbc", inferred=True, feature=RNA_TAG),
        Segment("RNA UMI", "NNNNNNNN", "umi", placeholder=True, feature=RNA_UMI),
        role("RT primer 3′ tract"),
        role("Transcript-derived sequence"),
    ]
    rt_scene = Scene()
    rt_scene.strand("First-strand cDNA", cdna_parts, mod5="biotin",
                    label="INFERRED — shared 5′ prefix of the three source RT primers")
    rt_scene.strand("Co-carried tagged genomic DNA", dna_template.segments, mod5="biotin",
                    label="Independent tagged DNA strand retained through reverse transcription")
    rt_mix = g.product("rt_products", "first-strand cDNA on RNA, plus tagged DNA",
                       MaterialKind.MOLECULAR, state=rt_scene)
    g.react("reverse_transcribe", "Internally prime total RNA (polyA and non-polyA)",
            StepKind.REVERSE_TRANSCRIPTION,
            ((released, InputRole.TEMPLATE), (rt_primers, InputRole.STRUCTURAL),
             (ssiii, InputRole.CATALYST)), (rt_mix,), source=METHODS + " line 215; Results line 111")

    nucleases = g.input("exo_rnase", "thermolabile Exo I, RNase If and RNase H", MaterialKind.CATALYST)
    single_cdna = g.product("cleared_cdna", "Single-stranded cDNA and tagged DNA with primer and RNA digestion products",
                            MaterialKind.MOLECULAR, state=rt_mix.state)
    g.react("clear_primers_rna", "Digest residual RT primers (Exo I) and RNA (RNase If, RNase H)",
            StepKind.DIGESTION, ((rt_mix, InputRole.TEMPLATE), (nucleases, InputRole.CATALYST)),
            (single_cdna,), source=METHODS + " line 215")
    tdt = g.input("tdt_dctp", "terminal transferase + dCTP, 37 °C 5 min; proteinase K stop",
                  MaterialKind.CATALYST)
    tailed_scene = Scene()
    tailed_scene.strand("Poly(C)-tailed cDNA", [*cdna_parts, role("3′ poly(C) tract")],
                        mod5="biotin", label="Tailed first strand; the C-tract length is unassigned")
    tailed_scene.strand("Co-carried tagged genomic DNA", dna_template.segments, mod5="biotin",
                        label="Independent tagged DNA strand retained through cDNA tailing")
    tailed = g.product("c_tailed", "Poly(C)-tailed cDNA, tagged genomic DNA and co-carried digestion products",
                       MaterialKind.MOLECULAR, state=tailed_scene)
    g.react("c_tail", "Poly(C)-tail cDNA 3′ ends", StepKind.TAILING,
            ((single_cdna, InputRole.TEMPLATE), (tdt, InputRole.CATALYST)), (tailed,),
            source=METHODS + " line 215")

    adaptor3 = g.input("adaptor_3p", "3′ adaptor (handle/RNA tag/N8/GGGHN)", MaterialKind.OLIGO,
                       state=three_prime_adaptor(), source=TABLE_S2)
    kapa2 = g.input("kapa_second_strand", "KAPA polymerase; 72 °C 5 min, 10 × (48 °C 1 min, 72 °C 1 min)",
                    MaterialKind.CATALYST)
    templates = (dna_template, rna_template)
    ds_cdna = g.product("ds_cdna", "Double-stranded cDNA, tagged genomic DNA and other co-present material",
                        MaterialKind.MOLECULAR,
                        state=mixed_duplex_state("Co-present tagged DNA and cDNA", templates))
    g.react("second_strand", "Prime the poly(C) tail with the 3′ adaptor (non-denaturing cycles)",
            StepKind.EXTENSION,
            ((tailed, InputRole.TEMPLATE), (adaptor3, InputRole.STRUCTURAL),
             (kapa2, InputRole.CATALYST)), (ds_cdna,), source=METHODS + " line 215")

    exo2 = g.input("exo_i_2", "Exo I (37 °C 30 min; 55 °C 15 min; 65 °C 15 min)", MaterialKind.CATALYST)
    cleared = g.product("co_templates", "Tagged genomic DNA, ds cDNA and co-carried adaptor digestion products",
                        MaterialKind.MOLECULAR, state=ds_cdna.state)
    g.react("clear_adaptor", "Digest residual 3′ adaptor with Exo I", StepKind.DIGESTION,
            ((ds_cdna, InputRole.TEMPLATE), (exo2, InputRole.CATALYST)), (cleared,),
            source=METHODS + " lines 215, 221")
    amp = g.input("amp_primer", "Amp-primer (single primer for both branches)", MaterialKind.OLIGO,
                  state=amp_primer(), source=TABLE_S2)
    hotstart = g.input("kapa_hotstart", "KAPA HotStart ReadyMix, DMSO; 18–22 cycles", MaterialKind.CATALYST)
    primer = PCRPrimer("Table S2 Amp-primer", SCONE_AMP_PRIMER, anneal_nt=len(SCONE_HANDLE))
    geometries = tuple(PCRGeometry.symmetric(
        template, primer,
        statement="The source Amp-primer binds both common handles. The cDNA duplex "
                  "represents the binding geometry in this mixed DNA and cDNA reaction.")
        for template in templates)
    tail = primer.sequence[:-primer.anneal_nt]
    products = tuple(Construct([
        Segment("Forward Amp-primer tail", tail), *template,
        Segment("Reverse Amp-primer tail", revcomp(tail)),
    ], name=template.name + " with Amp-primer tails") for template in templates)
    preamp = g.product("preamplified", "Co-amplified DNA and cDNA with Amp-primer ends in the same reaction mixture",
                       MaterialKind.MOLECULAR,
                       state=mixed_duplex_state("Preamplified DNA and cDNA", products))
    g.react("preamplify", "Amplify DNA and cDNA together with the Amp-primer", StepKind.PCR,
            ((cleared, InputRole.TEMPLATE), (amp, InputRole.STRUCTURAL),
             (hotstart, InputRole.CATALYST)), (preamp,), source=METHODS + " line 215",
            geometry=geometries[1])
    g.annotate(DetailView("preamplify", "INFERRED — common primer contacts on the selected cDNA",
                          "The active cDNA geometry is one projection of the retained mixed "
                          "preparation. The original DNA and residual digest products remain "
                          "separate physical companions.", state=geometries[1].rows()))

    ampure = g.input("ampure_1", "AMPure XP beads", MaterialKind.SELECTION)
    purified = g.product("purified_preamp", "purified preamplified product (diluted to 0.1 ng/µl)",
                         MaterialKind.MOLECULAR, state=preamp.state)
    sup1 = g.product("ampure_1_supernatant", "bead supernatant and washes", MaterialKind.WASTE)
    g.react("purify_preamp", "Purify the preamplified product on AMPure XP", StepKind.CLEANUP,
            ((preamp, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (purified, sup1),
            source=METHODS + " line 229")
    g.discard(sup1, "removed with the bead supernatant")

    p5tn5 = g.input("p5_tn5", "P5-Tn5 adaptor/Mosaic transposome, 55 °C 15 min",
                    MaterialKind.ADAPTER, state=p5_tn5_adaptor(), source=TABLE_S2 + "; Methods line 229")
    tn5_2 = g.input("tn5_library", "Tn5 transposase loaded with P5-Tn5 (TAPS, PEG-8000)", MaterialKind.CATALYST)
    retagged_view = Scene()
    retagged_view.strand("tagged-end candidate", (
        role("P5-Tn5 end"), role("insert and copied UMI/tag"),
        Segment("Copied common handle", revcomp(SCONE_HANDLE), inferred=True),
        role("Unresolved outer sequence"),
    ), label="Retagmented candidate retaining the original tagged end")
    retagged_view.strand("internal candidate", (
        role("Internal fragments with P5-Tn5 ends and no original tag/handle"),
    ), label="Independent possible internal fragments in the same reaction")
    end_frag = g.product("tagged_end_fragments", "Retagmented mixture submitted to index PCR",
                         MaterialKind.MOLECULAR, state=retagged_view, inferred=True)
    g.react("retagment", "Second tagmentation adds the Read 1 (P5-Tn5) end", StepKind.TAGMENTATION,
            ((purified, InputRole.TEMPLATE), (p5tn5, InputRole.STRUCTURAL),
             (tn5_2, InputRole.CATALYST)), (end_frag,),
            source=METHODS + " line 229; Supplementary Text; Fig. S1C legend")

    p5_reference = Construct([
        Segment("P5 outer arm", SCONE_P5_OUTER),
        role("i5", tag="i5", molecular_feature=I5),
        Segment("P5-Tn5 handle", SCONE_P5_HANDLE),
    ], name="Published P5 index-primer family")
    p5_idx = g.input("p5_index_primers", p5_reference.name, MaterialKind.OLIGO,
                     state=p5_reference, source=TABLE_S2)
    p7_reference = Construct([
        Segment("P7 outer arm", SCONE_P7_OUTER),
        role("i7", tag="i7", molecular_feature=I7),
        Segment("P7 inner arm", SCONE_P7_INNER),
    ], name="Published P7 index-primer family")
    p7_idx = g.input("p7_index_primers", p7_reference.name, MaterialKind.OLIGO,
                     state=p7_reference, source=TABLE_S2)
    hifi = g.input("kapa_hifi", "KAPA HiFi HotStart; 10–11 cycles", MaterialKind.CATALYST)
    indexed = g.product("indexed_library", "indexed scONE-seq library", MaterialKind.LIBRARY,
                        state=FINAL_LIBRARY, inferred=True,
                        source=TABLE_S2 + " (assembly derived)")
    g.react("index_pcr", "Index PCR with P5 and modified P7 index primers", StepKind.PCR,
            ((end_frag, InputRole.TEMPLATE), (p5_idx, InputRole.STRUCTURAL),
             (p7_idx, InputRole.STRUCTURAL), (hifi, InputRole.CATALYST)), (indexed,),
            source=METHODS + " line 229",
            geometry=StrandPCRGeometry(
                end_frag.state,
                (PCRStrandContact("tagged-end candidate", p7_idx.id, p7_reference, len(SCONE_HANDLE)),),
                "Table S2 identifies the P7 primer's terminal common handle. It can extend on the "
                "selected retagmented strand retaining the complementary handle. Internal fragment "
                "classes are not characterised by the source, the strand presenting the P5-side "
                "site depends on undescribed gap filling after the second tagmentation, and Table S2 "
                "does not print the i7 members."))

    index_peers = g.input("peer_indexed_libraries", "Other independently indexed samples",
                          MaterialKind.LIBRARY)
    unpurified_pool = g.product("unpurified_library_pool", "Pool of indexed samples before bead purification",
                                MaterialKind.LIBRARY, state=indexed.state, inferred=True)
    g.react("pool_indexed_samples", "Pool the indexed samples", StepKind.POOL,
            ((indexed, InputRole.TEMPLATE), (index_peers, InputRole.TEMPLATE)), (unpurified_pool,),
            changes_molecule=False, source=METHODS + " line 229")
    ampure2 = g.input("ampure_2", "AMPure XP beads", MaterialKind.SELECTION)
    pooled = g.product("pooled_library", "pooled purified library", MaterialKind.LIBRARY,
                       state=FINAL_LIBRARY, inferred=True)
    sup2 = g.product("ampure_2_supernatant", "bead supernatant and washes", MaterialKind.WASTE)
    g.react("pool_purify", "Purify the indexed pool on AMPure XP", StepKind.CLEANUP,
            ((unpurified_pool, InputRole.TEMPLATE), (ampure2, InputRole.SELECTION)), (pooled, sup2),
            source=METHODS + " line 229")
    g.discard(sup2, "removed with the bead supernatant")

    scdash = g.input("scdash", "Library-depletion catalyst from the cited scDASH method",
                     MaterialKind.CATALYST, source=METHODS + " line 229")
    treated_pool = Scene.duplex(
        FINAL_LIBRARY.segments, label="Representative intact indexed library",
        unpaired=tuple(segment.name + "'" for segment in FINAL_LIBRARY if segment.is_role_token()),
    )
    treated_pool.strand("fragment classes", [
        role("Possible cut-library fragments and reaction remnants; recovery unassigned"),
    ])
    digest = g.product("scdash_digest", "Treated pooled library with cut and intact classes",
                       MaterialKind.MOLECULAR, state=treated_pool, inferred=True)
    g.react("scdash_deplete", "scDASH depletion treatment of the indexed library pool",
            StepKind.DIGESTION, ((pooled, InputRole.TEMPLATE), (scdash, InputRole.CATALYST)), (digest,),
            source=METHODS + " line 229",
            reason="The original scDASH workflow describes cut and intact library classes. "
                   "The scONE-seq guide panel, cuts and selected post-treatment amplification remain unassigned.")
    recovery_source = "Loi et al. PeerJ 2021 e10717, Methods, In vitro Cas9 digestion"
    recovery = g.input("scdash_recovery_beads", "Reference scDASH post-treatment AMPure XP",
                       MaterialKind.SELECTION, source=recovery_source, inferred=True)
    depleted = g.product("depleted_library", "Recovered library after depletion treatment",
                         MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True)
    nonretained = g.product("scdash_workup_fraction", "Non-retained scDASH workup fraction",
                            MaterialKind.WASTE, inferred=True)
    g.react("scdash_recover", "INFERRED inherited scDASH recovery after depletion",
            StepKind.CLEANUP, ((digest, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
            (depleted, nonretained), changes_molecule=False, source=recovery_source)
    g.discard(nonretained, "Non-retained cleanup fraction; molecular composition remains unassigned.")
    g.declare_reviewed_scope((recovery.id, "scdash_recover"), recovery_source)
    g.annotate(Highlight("scdash_recover", "Optional post-depletion size selection",
                         "The defining Methods state that double size selection can follow depletion. "
                         "The optional size-selection variant and its retained fractions are unassigned."))
    g.sequence(depleted, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), limitation=SEQUENCING_ENDING))

    g.annotate(SourceDiscrepancy(
        "depleted_library", "Custom Read 2 and i7 primer labels appear swapped",
        (SourceClaim("Table S2, P7 index-primer row",
                     "5′-…[i7]" + SCONE_P7_INNER + "-3′: the 3′ handle primes the tagged end, so this sequence lies between i7 and the branch tag"),
         SourceClaim("Supplementary Text, ‘The molecular design of scONE-seq’",
                     "the Read 2 sequence includes the DNA and RNA barcodes"),
         SourceClaim("Table S2, ONE-Illu rows",
                     "‘ONE-Illu Read 2’ = " + SCONE_ILLU_R2 + "; ‘ONE-Illu I7 Index Primer’ = " + SCONE_ILLU_I7 + " (exact reverse complements)")),
        "The sequencing panel places both printed sequences by computation: the row labelled I7 extends into the branch tag, UMI and insert (Read 2); the row labelled Read 2 extends into i7 (Index 1). Labels are kept as printed.",
        "All three statements are in the published supplement; the derived library is assembled from Table S2 oligos.",
        "The source does not say how the custom primers were loaded on the NextSeq 500; whether the labels are a typographical swap is not established."))
    g.annotate(SourceDiscrepancy(
        "cell", "Branch-barcode length differs between main text and Table S2",
        (SourceClaim("Results, first section (PMC9812385 JATS line 111)",
                     "a 6-nucleotide ‘DNA barcode’ and a 6-nucleotide ‘RNA barcode’"),
         SourceClaim("Table S2 and Methods line 215",
                     "the tag group is printed as " + SCONE_DNA_TAG + " (One-Tn5) and " + SCONE_RNA_TAG + " (RT primers, 3′ adaptor), five bases each")),
        "The model uses the printed bases (five) and does not add a sixth.",
        "Both values are in the published article and its supplement.",
        "Whether the authors count an adjacent handle base or a base is missing from the printed oligos is not stated."))
    g.declare_reviewed_scope((
        "cell", "proteinase_k", "lyse", "one_tn5", "tn5", "kapa_tagmentation", "tagment",
        "proteinase_k_2", "release_tn5", "rt_primers", "superscript_iii", "reverse_transcribe",
        "exo_rnase", "clear_primers_rna", "tdt_dctp", "c_tail", "adaptor_3p",
        "kapa_second_strand", "second_strand", "exo_i_2", "clear_adaptor", "amp_primer",
        "kapa_hotstart", "preamplify", "ampure_1", "purify_preamp", "p5_tn5", "tn5_library", "retagment",
        "p5_index_primers", "p7_index_primers", "kapa_hifi", "index_pcr", "ampure_2",
        "peer_indexed_libraries", "pool_indexed_samples", "pool_purify", "scdash", "scdash_deplete", "depleted_library"), AUTHORITY)
    return g.require_publishable()


def workflow():
    """Role-level summary chain (the page renders the graph)."""
    return chain(molecule("lysed single cell or nucleus", (role("genomic DNA"), role("total RNA"))), (
        ("Tagment DNA with the One-Tn5 adaptor", molecule("tagged DNA", (
            role("handle"), role("DNA tag"), role("DNA UMI"), role("genomic fragment"))), ""),
        ("Internally prime RNA, C-tail, 3′-adaptor second strand", molecule("ds cDNA", (
            role("handle"), role("RNA tag"), role("RNA UMI"), role("cDNA"))), ""),
        ("Co-amplify, retagment with P5-Tn5, index PCR",
         molecule("scONE-seq library", tuple(FINAL_LIBRARY)), ""),
    ))


FINAL_CAPTION = ("Derived DNA-branch library (P5 → P7). The RNA branch is identical except that "
                 "the tag is " + SCONE_RNA_TAG + " and the UMI is followed by the RT-primer or "
                 "3′-adaptor priming end instead of the mosaic end.")
SEQUENCING_INTRO = SEQUENCING_ENDING
READ_LENGTHS = None
CAVEAT = ("The final library is assembled from Table S2 oligos following the Fig. S1C legend; the "
          "assembly is derived. Table S2 prints the index primers with "
          "[i5] and [i7] windows but no index bases or lengths, and the Methods do not state "
          "the acquired read lengths.")
SEQUENCING_UNAVAILABLE = ""
