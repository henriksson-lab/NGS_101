"""Source-owned protocol definition and reaction graph.

Authority: Nguyen et al., Nat. Commun. 7, 12023 (2016), doi:10.1038/ncomms12023,
PMC4931010 JATS Methods (lines 116–261: cross-linking, lysis/RNase I, IPB biotinylation and
T1 immobilization, linker ligation, proximity ligation, T7-exonuclease terminal-linker
removal, RNase III shearing, RT-adapter ligation, RT, C1 pull-down/RNase H elution,
circularization, BamHI relinearization, DP5/DP3 pre-amplification, final PE PCR and the
oligo list) and Supplementary Fig. 1 (circularization strategy).  The ES-1 sample is drawn;
the ES-2/MEF and ES-indirect RT primers are retained as source inventory. Their
GeneRead and dual-cross-link branches are separate; the drawn ES-1 route includes DSN.
"""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Disposition, Terminal, MolecularRelation)
from protocol_model import molecule, role

import mario_chem as mc

TITLE = "MARIO — mapping RNA interactome in vivo"
NOTES = "01_mario.html"
SOURCE = '<a href="https://doi.org/10.1038/ncomms12023">Nguyen et al., Nature Communications (2016)</a>, Methods and Supplementary Figure1.'
SUMMARY = "Protein-bound RNAs receive an internally biotinylated RNA linker before dilute proximity ligation. Linker-bearing RNA/cDNA hybrids are captured after RT; cDNA circularization, BamHI reopening and PCR yield the library."
SEQUENCING_INTRO = "Published paired-end HiSeq sequencing; biological read lengths remain unassigned. The explicitly printed ES-1 RT primer supplies five random bases plus a four-base sample index, conflicting with the generic six-random-base description. The inline identifier is reverse-complemented in Read1."
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = "Read 2 placement is inferred from the published PE 2.0 PCR primer and its matching Illumina sequencing primer. Actual run primer loading and cycle counts remain open."
PE_READ2_SOURCE = ('Illumina Adapter Sequences #1000000002694 v22, '
                   'Oligonucleotide Sequences for Paired End (PE) DNA')
READ_LENGTHS = {}
ACQUIRED_ROLES = ("Read 1", "Read 2")
READ_USES = {"Read 1": "extract_then_include", "Read 2": "include"}
SHOW_READ_CONTENT = False
READ_SPECS = (
    sp.read_spec("Read 1", "unassigned", "ES-1 copied inline identifier (3 random + ACCT + 2 random), then chimera-derived sequence", "extract_then_include"),
    sp.read_spec("Read 2", "unassigned", "RNA2-derived end toward the linker (primer placement inferred)", "include"),
)
READ_SPECS_NOTE = "The paper declares paired biological reads; no external index acquisition recipe is inferred from the inline sample barcode."
FINAL_CAPTION = "Source-primer-derived ES-1 target amplicon; variable RNA-fragment lengths and actual DSN/PCR yield remain unassigned."

CAVEAT = (
    "<b>Drawn sample:</b> ES-1 (RT primer <code>/5Phos/NNAGGTNNN…</code>). Exact sequences come "
    "from the paper's oligo list; RNA fragments are role tokens. The "
    "linker-to-read transfer of the internal biotin-dT as T is derived. rRNA depletion "
    "(DSN selected here for ES-1; GeneRead applies to ES-2/MEF), the dual-cross-linked ES-indirect "
    "branch are separate source variants. The selected ES-1 pathway includes DSN rRNA-cDNA depletion. "
    "The first PCR view follows the two copies from reopened single-stranded cDNA. Native post-DSN strand pairing remains unassigned.")

LINKER_DNA = (mc.RNA_LINKER_LEFT + "T" + mc.RNA_LINKER_RIGHT).replace("U", "T")
ES1_INDEX = "AGGT"
BAMHI_CUT = mc.RT_BODY.index("GGATCC") + 1  # G^GATCC; source RT-primer site
RT_ARM5 = mc.RT_BODY[:BAMHI_CUT]
RT_ARM3 = mc.RT_BODY[BAMHI_CUT:]
if RT_ARM3[4:] != revcomp(mc.RT_ADAPTER):
    raise AssertionError("RT primer 3′ end must anneal to the printed RT adapter")
if mc.PE1 != il.P5[:-4] + il.TRUSEQ_READ1 or not mc.PE1.endswith(mc.DP5):
    raise AssertionError("PE PCR Primer 1.0 must contain P5, TruSeq Read 1 and DP5")
if mc.PE2 != il.PE_PCR_PRIMER_2 or not mc.PE2.endswith(mc.DP3):
    raise AssertionError("PE PCR Primer 2.0 must contain P7, legacy Read 2 and DP3")

_UMI = feature("es1_random_barcode", "umi", "random", group="es1_random_barcode",
               note="Methods call the NN…NNNN random part a 6-nt duplicate-removal barcode")
_INDEX = feature("es1_sample_barcode", "sample_index", "whitelist",
                 whitelist="MARIO RT-primer sample barcodes AGGT/CGCC/CATT")


def _umi(part, n):
    return Segment(f"random barcode {part}", "N" * n, "umi",
                   feature=feature(_UMI.id + "." + part.split()[-1], "umi", "random",
                                   group=_UMI.group, part=part,
                                   note=_UMI.note))


def _linear_cdna() -> Construct:
    """BamHI-relinearized ES-1 cDNA strand, written 5′→3′."""
    return Construct([
        Segment("RT-primer 3′ part after BamHI", RT_ARM3),
        *chimera_cdna_parts(),
        _umi("part 1", 2),
        Segment("sample barcode", ES1_INDEX, "cbc", feature=_INDEX),
        _umi("part 2", 3),
        Segment("RT-primer 5′ arm", RT_ARM5),
    ], name="relinearized ES-1 cDNA")


def _final() -> tuple[Construct, tuple]:
    right = revcomp(mc.PE2)
    lib = Construct([
        Segment("P5 (shares ACAC with Read 1)", il.P5[:-4], "p5"),
        Segment("TruSeq Read 1 arm (PE 1.0)", il.TRUSEQ_READ1, "s5"),
        _umi("part 2", 3),
        Segment("sample barcode", revcomp(ES1_INDEX), "cbc", feature=_INDEX),
        _umi("part 1", 2),
        role("RNA1 fragment"),
        Segment("MARIO linker copy", LINKER_DNA, "linker"),
        role("RNA2 fragment"),
        Segment("RT adapter copy", right[:len(mc.RT_ADAPTER)]),
        Segment("PE 2.0 read-2 arm", right[len(mc.RT_ADAPTER):-len(il.P7)], "s7"),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name=TITLE + " final library (ES-1)")
    primers = (
        sp.TRUSEQ["R1"],
        sp.custom("Read 2", "Illumina PE Read 2 (inferred)", il.PE_READ2_PRIMER,
                  PE_READ2_SOURCE, min_anneal=len(il.PE_READ2_PRIMER)),
    )
    problems = sp.verify(lib, primers, required_roles=ACQUIRED_ROLES)
    if problems:
        raise ValueError("; ".join(problems))
    return lib, primers


def sequencing_duplex(library: Construct, *, annotate=False) -> Scene:
    # Each role token represents a paired DNA interval with unassigned sequence and length.
    # The X blocks are diagram widths and do not enter the sequencing construct.
    parts = [replace(part, top='X' * 8) if part.is_role_token() else part for part in library]
    scene = Scene.duplex(parts, label='ES-1 library')
    if annotate:
        read1, read2 = SEQ_PRIMERS
        scene.anneal("read 1", [Segment("R1 site", read1.seq, "r1")], to="bottom",
                     pair=("R1 site", "TruSeq Read 1 arm (PE 1.0)'"), label="Read 1")
        scene.anneal("read 2", [Segment("R2 site", read2.seq, "r2", inferred=True)],
                     to="top", pair=("R2 site", "RT adapter copy"), label="Read 2")
        scene.arrow("read 1", "toward RNA1")
        scene.arrow("read 2", "toward RNA2 · inferred")
        scene.mark('top', 'random barcode part 2', 'Inline ES-1 identifier',
                   through='random barcode part 1')
        scene.mark('top', 'MARIO linker copy', 'Copied MARIO linker')
        scene.stack("read 1", "top", "bottom", "read 2")
    return scene


def rt_primer_parts():
    return (_umi("part 1", 2), Segment("sample barcode", ES1_INDEX, "cbc", feature=_INDEX), _umi("part 2", 3), Segment("RT-primer body including BamHI", mc.RT_BODY))


def rnp_state(*, mod5="OH", mod3="P", linked=False):
    sc = Scene()
    for name in ("RNA1", "RNA2"):
        parts = list(linker_parts()) + [role(name + " fragment")] if linked else [role(name + " fragment")]
        sc.strand(name, parts, label="independent RNA in one retained protein complex", mod5=mod5, mod3=mod3)
        if linked:
            sc.junction(name, "RNA linker right arm", name + " fragment", "linker-to-RNA bond")
        sc.note(name, "protein contact retains the RNAs; it is not a covalent RNA–protein–RNA strand")
    return sc


def linker_parts():
    return (Segment("RNA linker left arm", mc.RNA_LINKER_LEFT), Segment("internal biotin-dT", "T", note="source /iBiodT/"), Segment("RNA linker right arm", mc.RNA_LINKER_RIGHT))


def chimera_parts():
    return (role("RNA1 fragment; upstream terminal occupancy unassigned"), *linker_parts(), role("RNA2 fragment"))


def chimera_cdna_parts():
    """Track a representative first strand that copies both sides of the linker."""
    names = ("RNA2-derived cDNA", "copy of linker right arm", "copy of internal biotin-dT",
             "copy of linker left arm", "RNA1-derived cDNA")
    return tuple(
        replace(part, name=name, inferred=True)
        for part, name in zip(complement_segments(chimera_parts()), names, strict=True)
    )


LINEAR_CDNA = _linear_cdna()
FINAL_LIBRARY, SEQ_PRIMERS = _final()


def rt_adapter_parts():
    return (Segment("RT adapter core", mc.RT_ADAPTER, note="source /5rApp/ precursor"),
            Segment("terminal ddC", "C", note="source /3ddC/; blocked3′end"))


def rna_ligation_geometry(*, is_linker, substrate):
    scene = Scene()
    recipient = role("variable RNA fragment")
    if is_linker:
        scene.strand("adapter", linker_parts(), label="RNA linker", mod5="OH", mod3="OH")
        scene.strand("recipient", [recipient], mod5="phosphate", mod3="phosphate")
        tip, adapter_end, rna_end = "RNA linker right arm", "3-prime", "5-prime"
        statement = "The RNA linker 3′ hydroxyl joins the recipient RNA 5′ phosphate."
    else:
        scene.strand("adapter", rt_adapter_parts(), label="RT adapter", mod5="rApp", mod3="ddC")
        scene.strand("recipient", [recipient], mod3="OH")
        tip, adapter_end, rna_end = "RT adapter core", "5-prime", "3-prime"
        statement = "An accessible RNA 3′ hydroxyl joins the RT adapter's preadenylated 5′ end."
    scene.ligation_end("adapter", tip, kind="single-strand", polarity=adapter_end)
    scene.ligation_end("recipient", recipient.name, kind="single-strand",
                       polarity=rna_end, owner="substrate")
    return AdapterLigationGeometry.known("single-strand", substrate, scene, statement=statement)



def hybrid_state(adapted):
    scene = Scene()
    template = adapted.strands["molecule"].segs
    scene.strand("RNA", template, label="Adapter-bearing RNA template", mod3="ddC")
    *barcode, primer_body = rt_primer_parts()
    site_name = "RT-primer 3′ adapter-binding segment"
    footprint = len(mc.RT_ADAPTER)
    upstream = Segment("RT-primer unpaired 5′ body", primer_body.top[:-footprint])
    binding = Segment(site_name, primer_body.top[-footprint:])
    extension = chimera_cdna_parts()
    scene.anneal("cDNA", (*barcode, upstream, binding, *extension), to="RNA",
                 pair=(site_name, "RT adapter core"), mod5="P",
                 unpaired=tuple(part.name for part in (*barcode, upstream)) +
                 tuple(part.name for part in extension if part.is_role_token()),
                 label="INFERRED — linker-spanning first-strand cDNA")
    scene.note("cDNA", "The adapter contact uses the printed 19-base tract. The selected "
                       "copy pairs across the printed linker. RNA fragment lengths, native RT "
                       "endpoints and occupancy remain unassigned.")
    return scene


def cdna_construct():
    return Construct((*rt_primer_parts(), *chimera_cdna_parts()),
                     name="representative linker-spanning ES-1 first-strand cDNA")


def protocol_graph():
    source = SOURCE
    final, primers = FINAL_LIBRARY, SEQ_PRIMERS
    g = ProtocolGraph(TITLE, authority=source)
    rnps = g.input("rnps", "E14 mES ES-1 cells with protein-bound RNAs",
                   MaterialKind.BIOLOGICAL, state=rnp_state(mod5="unassigned", mod3="unassigned"),
                   primary=True)
    uv = g.input("uv", "UV-C 254 nm, 400 mJ cm⁻² on ice", MaterialKind.CONDITION)
    fixed = g.product("fixed", "UV-cross-linked RNPs", MaterialKind.MOLECULAR, state=rnps.state)
    g.react("crosslink", "UV-cross-link RNA to bound proteins", StepKind.CROSS_LINKING,
            ((rnps, InputRole.TEMPLATE), (uv, InputRole.CONDITION)), (fixed,))
    rnase_i = g.input("rnase_i", "TURBO DNase, then RNase I 1:100, 37 °C 3 min",
                      MaterialKind.CATALYST)
    frag = g.product("fragmented", "lysate RNA fragments (5′-OH, 3′-P) on cross-linked proteins",
                     MaterialKind.MOLECULAR,
                     state=rnp_state())
    g.react("fragment", "Lyse, DNase-treat and RNase I-fragment RNA", StepKind.FRAGMENTATION,
            ((fixed, InputRole.TEMPLATE), (rnase_i, InputRole.CATALYST)), (frag,))
    ipb = g.input("ipb", "EZ-link iodoacetyl-PEG2-biotin (cysteine biotinylation), after 500 mM "
                  "NaCl/0.3% SDS 65 °C; DTT quench; dialysis", MaterialKind.SELECTION)
    t1 = g.input("t1_beads", "MyOne Streptavidin T1 beads; denaturing/high-salt washes",
                 MaterialKind.SELECTION)
    bound = g.product("immobilized", "bead-immobilized cross-linked RNPs",
                      MaterialKind.MOLECULAR, state=frag.state)
    unbound = g.product("unbound", "supernatant and washes with non-cross-linked RNA",
                        MaterialKind.WASTE)
    g.react("immobilize", "Biotinylate proteins and immobilize RNPs on streptavidin",
            StepKind.AFFINITY_CAPTURE,
            ((frag, InputRole.TEMPLATE), (ipb, InputRole.SELECTION),
             (t1, InputRole.SELECTION)), (bound, unbound))
    g.discard(unbound, "aspirated supernatant and stringent washes")
    pnk = g.input("pnk_minus", "T4 PNK (3′-phosphatase minus) + ATP, 37 °C 1 h",
                  MaterialKind.CATALYST)
    p5rna = g.product("p5_rna", "RNA fragments with 5′-P, 3′-P retained", MaterialKind.MOLECULAR,
                      state=rnp_state(mod5="P"))
    g.react("phosphorylate_rna", "Phosphorylate RNA 5′ ends without removing 3′ phosphates",
            StepKind.PHOSPHORYLATION,
            ((bound, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (p5rna,))
    linker = g.input("linker", "whole internally biotinylated RNA linker (5′-OH), 30 µL 20 µM",
                     MaterialKind.ADAPTER, state=molecule("source RNA linker", linker_parts()))
    rnl1 = g.input("rnl1", "T4 RNA ligase 1, PEG8000, 16 °C overnight", MaterialKind.CATALYST)
    linked = g.product("linker_rna", "5′-HO-linker–RNA-3′-P", MaterialKind.MOLECULAR,
                       state=rnp_state(linked=True))
    g.react("ligate_linker", "Ligate the linker 3′ end to RNA 5′ ends", StepKind.LIGATION,
            ((p5rna, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL),
             (rnl1, InputRole.CATALYST)), (linked,),
            geometry=rna_ligation_geometry(is_linker=True, substrate=p5rna.state))
    pnk_buf = g.input("pnk_ph65", "'T4 PNK (3′-phosphatase minus)' in pH 6.5 PNK buffer without "
                      "ATP, 37 °C 20 min (as printed)", MaterialKind.CATALYST)
    oh3 = g.product("oh3", "linker–RNA with 3′-OH (intended)", MaterialKind.MOLECULAR,
                    state=rnp_state(linked=True, mod3="OH"), inferred=True)
    g.react("dephosphorylate", "INFERRED intended outcome — remove RNA 3′ phosphates", StepKind.DEPHOSPHORYLATION,
            ((linked, InputRole.TEMPLATE), (pnk_buf, InputRole.CATALYST)), (oh3,))
    pnk2 = g.input("pnk_linker", "T4 PNK (3′-phosphatase minus) + ATP, 37 °C 1 h",
                   MaterialKind.CATALYST)
    ready = g.product("ready", "5′-P-linker–RNA-3′-OH", MaterialKind.MOLECULAR, state=rnp_state(linked=True, mod5="P", mod3="OH"), inferred=True)
    g.react("phosphorylate_linker", "Phosphorylate the linker 5′ end",
            StepKind.PHOSPHORYLATION, ((oh3, InputRole.TEMPLATE), (pnk2, InputRole.CATALYST)),
            (ready,))
    rnl1_dilute = g.input("rnl1_dilute", "T4 RNA ligase 1 in 15 mL with DMSO, 16 °C overnight",
                          MaterialKind.CATALYST)
    chimera = g.product("chimera", "5′-RNA1–linker–RNA2-3′ chimera", MaterialKind.MOLECULAR,
                        state=molecule("internal target chimera region; terminal classes vary", chimera_parts()))
    g.react("proximity_ligate", "Proximity-ligate a co-bound RNA 3′-OH to the linker 5′-P",
            StepKind.PROXIMITY_LIGATION,
            ((ready, InputRole.TEMPLATE), (rnl1_dilute, InputRole.CATALYST)), (chimera,))
    elute = g.input("elution", "biotin/SDS elution at 95 °C, acid phenol–chloroform, "
                    "precipitation", MaterialKind.SELECTION)
    protk = g.input("proteinase", "Proteinase K, 55 °C 2 h", MaterialKind.CATALYST)
    rna_mix = g.product("rna_mix", "purified RNA: chimeras plus unligated linker–RNA2 and "
                        "linker-free RNA", MaterialKind.MOLECULAR, state=chimera.state)
    protein_waste = g.product("protein_waste", "physically separated beads and non-retained extraction fractions",
                              MaterialKind.WASTE)
    protein_digest = g.product("protein_digest", "protein-derived digestion products; exact extraction partition unassigned", MaterialKind.MOLECULAR)
    g.react("extract", "Elute, deproteinize and purify RNA", StepKind.DEPROTEINIZATION,
            ((chimera, InputRole.TEMPLATE), (elute, InputRole.SELECTION),
             (protk, InputRole.CATALYST)), (rna_mix, protein_waste, protein_digest))
    g.discard(protein_waste, "physically separated beads and extraction fractions; this is not a quantitative assignment of every peptide")
    g.mark_terminal(Terminal(protein_digest.id, Disposition.UNRESOLVED,
        "Proteolysis does not establish physical disposal; exact peptide partition through RNA extraction/precipitation remains unassigned."))
    guard = g.input("linker_cdna_oligo", "T*C*G*C*-protected linker-complement DNA oligo",
                    MaterialKind.OLIGO, state=mc.LINKER_CDNA)
    t7 = g.input("t7_exo", "T7 exonuclease, 37 °C 1 h",
                 MaterialKind.CATALYST)
    trimmed = g.product("trimmed", "RNA with terminal (5′) linkers degraded; internal "
                        "linkers of chimeras retained", MaterialKind.MOLECULAR,
                        state=chimera.state)
    degraded_linkers=g.product("terminal_digest_products", "terminal-linker digestion products and residual DNA in the reaction", MaterialKind.MOLECULAR)
    g.react("remove_terminal_linker", "Degrade biotin-bearing terminal linkers on "
            "linker–RNA2 with the hybridized guard oligo and T7 exonuclease",
            StepKind.DIGESTION,
            ((rna_mix, InputRole.TEMPLATE), (guard, InputRole.STRUCTURAL),
             (t7, InputRole.CATALYST)), (trimmed, degraded_linkers))
    dnase = g.input("guard_dnase", "TURBO DNase, 37 °C for 1 h", MaterialKind.CATALYST)
    dnase_rna = g.product("guard_dnase_rna", "Chimera-containing RNA after DNA digestion",
                          MaterialKind.MOLECULAR, state=trimmed.state)
    digest_products = g.product("guard_dnase_products", "Digestion products in the RNA preparation",
                                MaterialKind.MOLECULAR)
    g.react("digest_guard_dna", "Digest residual guard oligo and contaminating DNA",
            StepKind.DIGESTION,
            ((trimmed, InputRole.TEMPLATE), (degraded_linkers, InputRole.TEMPLATE),
             (dnase, InputRole.CATALYST)), (dnase_rna, digest_products))
    extract = g.input("guard_extraction", "Phenol–chloroform and ethanol precipitation",
                      MaterialKind.SELECTION)
    recovered = g.product("guard_recovered", "Recovered chimera-containing RNA",
                          MaterialKind.MOLECULAR, state=dnase_rna.state)
    remainder = g.product("guard_remainder", "Remaining material from extraction and precipitation",
                          MaterialKind.MOLECULAR)
    g.react("recover_guard_rna", "Recover RNA after guard DNA digestion", StepKind.EXTRACTION,
            ((dnase_rna, InputRole.TEMPLATE), (digest_products, InputRole.TEMPLATE),
             (extract, InputRole.SELECTION)), (recovered, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
        "Partition of individual digestion products is unassigned."))

    rnase_iii = g.input("rnase_iii", "RNase III fragmentation kit (150–400 nt)",
                        MaterialKind.CATALYST)
    sheared = g.product("sheared", "Sheared chimera fragments", MaterialKind.MOLECULAR,
                        state=molecule("target junction-bearing sheared RNA", chimera_parts()))
    g.react("shear", "Shear RNA with RNase III", StepKind.FRAGMENTATION,
            ((recovered, InputRole.TEMPLATE), (rnase_iii, InputRole.CATALYST)), (sheared,))
    beads = g.input("shear_beads", "2.2× SPRISelect and ethanol precipitation",
                    MaterialKind.SELECTION)
    ligation_rna = g.product("ligation_rna", "Recovered sheared RNA for adapter ligation",
                             MaterialKind.MOLECULAR, state=sheared.state)
    excluded_rna = g.product("excluded_sheared", "Material excluded during fragmented RNA recovery",
                             MaterialKind.WASTE)
    g.react("recover_sheared", "Purify fragmented RNA and recover the pellet", StepKind.SELECTION,
            ((sheared, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (ligation_rna, excluded_rna),
            changes_molecule=False)
    g.discard(excluded_rna, "Removed in the SPRISelect and precipitation workup.")
    adapter = g.input("rt_adapter", "/5rApp/AGATCGGAAGAGCGGTTCAG/3ddC/ RT adapter",
                      MaterialKind.ADAPTER, state=Construct(rt_adapter_parts()))
    rnl2 = g.input("rnl2", "T4 RNA ligase 2 truncated KQ, PEG8000, 16 °C overnight",
                   MaterialKind.CATALYST)
    adapted = g.product("adapted", "RNA with 3′ RT adapter", MaterialKind.MOLECULAR,
                        state=molecule("adapter-ligated chimera RNA",
                                       (*chimera_parts(), *rt_adapter_parts()),
                                       junctions=(("RNA2 fragment", "RT adapter core",
                                                   "pre-adenylated 3′ ligation"),)))
    g.react("ligate_rt_adapter", "Ligate the pre-adenylated RT adapter to RNA 3′ ends",
            StepKind.LIGATION,
            ((ligation_rna, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (rnl2, InputRole.CATALYST)), (adapted,),
            geometry=rna_ligation_geometry(is_linker=False, substrate=ligation_rna.state))
    rt_primer = g.input("rt_primer", "5′-phosphorylated ES-1 RT primer", MaterialKind.OLIGO,
                        state=molecule("5′phosphorylated ES-1 RT primer", rt_primer_parts()))
    ssiii = g.input("ssiii", "SuperScript III with T4 gp32, 50 °C 45 min, 55 °C 20 min; "
                    "no heat inactivation", MaterialKind.CATALYST)
    hybrid = g.product("hybrid", "RNA–cDNA hybrid", MaterialKind.MOLECULAR,
                       state=hybrid_state(adapted.state))
    g.react("reverse_transcribe", "Reverse-transcribe from the adapter-annealed RT primer",
            StepKind.REVERSE_TRANSCRIPTION,
            ((adapted, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (ssiii, InputRole.CATALYST)), (hybrid,))
    c1 = g.input("c1_beads", "MyOne C1 streptavidin; B&W washes", MaterialKind.SELECTION)
    captured = g.product("captured", "bead-bound biotin-linker RNA–cDNA hybrids",
                         MaterialKind.MOLECULAR, state=hybrid.state)
    no_linker = g.product("no_linker", "hybrids without a biotinylated linker",
                          MaterialKind.WASTE)
    g.react("capture", "Capture linker-containing hybrids on streptavidin",
            StepKind.AFFINITY_CAPTURE,
            ((hybrid, InputRole.TEMPLATE), (c1, InputRole.SELECTION)), (captured, no_linker))
    g.discard(no_linker, "unbound fraction and B&W washes discarded")
    rnase_h = g.input("rnase_h", "RNase H, 37 °C 1 h; collect supernatant,70 °C 20 min;2.2×SPRISelect",
                      MaterialKind.CATALYST)
    cdna_chemical = cdna_construct()
    cdna = g.product("cdna", "released single-stranded cDNA", MaterialKind.MOLECULAR,
                     state=molecule("5′phosphorylated first-strand cDNA", tuple(cdna_chemical)), chemical_state=cdna_chemical)
    rna_digest = g.product("rnase_h_products", "RNA hydrolysates after RNase H; biotin-bearing fraction remains with beads", MaterialKind.MOLECULAR)
    g.react("release", "Release cDNA by digesting the RNA strand", StepKind.DIGESTION,
            ((captured, InputRole.TEMPLATE), (rnase_h, InputRole.CATALYST)), (cdna, rna_digest))
    g.mark_terminal(Terminal(rna_digest.id, Disposition.UNRESOLVED, "Source collects cDNA-containing supernatant; exact hydrolysate partition between beads, supernatant and SPRI cleanup is unassigned."))
    circligase = g.input("circligase", "CircLigase II, betaine/MnCl₂, 60 °C 2 h",
                         MaterialKind.CATALYST)
    circle_chemical = circularize_ssdna(cdna_chemical, five_prime_phosphate=True)
    circle = g.product("circle", "circular ss cDNA", MaterialKind.MOLECULAR,
                       state=circle_chemical, chemical_state=circle_chemical)
    g.react("circularize", "Circularize cDNA (truncated cDNAs included)",
            StepKind.CIRCULARIZATION,
            ((cdna, InputRole.TEMPLATE), (circligase, InputRole.CATALYST)), (circle,),
            relations=(MolecularRelation.CIRCLE_CLOSURE,),
            geometry=CircularizationGeometry.known(
                "single-strand intramolecular ligation",
                statement="Methods 'Circularization': CircLigase II joins the cDNA 3′ end to the "
                          "5′-phosphorylated RT-primer end (Supplementary Fig. 1)."))
    cut_oligo = g.input("cut_oligo", "Cut_oligo (3′ inverted dT)", MaterialKind.OLIGO,
                        state=mc.CUT_OLIGO)
    bamhi = g.input("bamhi", "FastDigest BamHI, 37 °C 30 min; 2× SPRISelect",
                    MaterialKind.CATALYST)
    linear = g.product("linear", "relinearized cDNA", MaterialKind.MOLECULAR,
                       state=molecule("relinearized ES-1 cDNA", tuple(LINEAR_CDNA)),
                       chemical_state=LINEAR_CDNA)
    g.react("relinearize", "Anneal Cut_oligo and cut the RT-primer BamHI site",
            StepKind.DIGESTION,
            ((circle, InputRole.TEMPLATE), (cut_oligo, InputRole.STRUCTURAL),
             (bamhi, InputRole.CATALYST)), (linear,))
    dp5 = g.input("dp5", "DP5 truncated forward primer", MaterialKind.OLIGO, state=Construct([Segment("DP5", mc.DP5)]))
    dp3 = g.input("dp3", "DP3 truncated reverse primer", MaterialKind.OLIGO, state=Construct([Segment("DP3", mc.DP3)]))
    hifi = g.input("nebnext_hifi", "NEBNext High-Fidelity 2× PCR Master Mix",
                   MaterialKind.CATALYST)
    first = PrimerExtension(LINEAR_CDNA, dp5.state,
                            len(mc.DP5), "DP5 binds the 3′ arm of the reopened cDNA.")
    first_reference = first.product("Representative DP5 copy")
    copied = g.product("dp5_copy", first_reference.name, MaterialKind.MOLECULAR,
                       state=molecule(first_reference.name, tuple(first_reference)),
                       chemical_state=first_reference)
    g.react("copy_dp5", "Extend DP5 on the reopened cDNA",
            StepKind.EXTENSION, ((linear, InputRole.TEMPLATE), (dp5, InputRole.STRUCTURAL),
                                 (hifi, InputRole.CATALYST)), (copied,), geometry=first)
    second = PrimerExtension(first_reference, dp3.state,
                             len(mc.DP3), "DP3 binds the copied RT-adapter-derived arm.")
    pre_amp_state = second.product("Representative duplex with DP5 and DP3 sites")
    duplex = g.product("dp_duplex", pre_amp_state.name, MaterialKind.MOLECULAR,
                       state=pre_amp_state)
    g.react("copy_dp3", "Extend DP3 from the first copy in the same PCR mix",
            StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (dp3, InputRole.STRUCTURAL),
                                 (hifi, InputRole.CATALYST)), (duplex,), geometry=second)
    geometry = PCRGeometry.exact(pre_amp_state, PCRPrimer("DP3", mc.DP3), PCRPrimer("DP5", mc.DP5),
                                 statement="DP3 and DP5 face inward on the derived duplex.")
    g.annotate(DetailView(duplex.id, "DP5 and DP3 sites on the derived duplex",
                          geometry.statement, state=geometry.rows()))
    preamp_cycles = g.input("es1_preamp_cycles", "ES-1 cycles titrated to 80–100 ng of cDNA",
                            MaterialKind.CONDITION)
    pre = g.product("preamp", "ES-1 DP5/DP3 preamplified cDNA",
                    MaterialKind.MOLECULAR, state=pre_amp_state)
    g.react("preamplify", "ES-1: continue DP5/DP3 amplification for DSN depletion",
            StepKind.PCR,
            ((duplex, InputRole.TEMPLATE), (dp5, InputRole.STRUCTURAL),
             (dp3, InputRole.STRUCTURAL), (hifi, InputRole.CATALYST),
             (preamp_cycles, InputRole.CONDITION)), (pre,),
            geometry=geometry, relations=(MolecularRelation.PCR_PRODUCT,))
    dsn_source = "Nguyen et al. 2016, DSN approach (ES-1), PMC4931010 lines 203–205"
    pre_cleanup = g.input("dsn_pre_cleanup", "1.8× SPRISelect before DSN", MaterialKind.SELECTION)
    pre_dsn = g.product("dsn_preamp_eluate", "Recovered preamplified DNA for DSN",
                        MaterialKind.MOLECULAR, state=pre.state)
    initial_rejects = g.product("dsn_pre_cleanup_rejects", "Pre-DSN bead cleanup fractions",
                                MaterialKind.WASTE)
    g.react("recover_pre_dsn", "Recover the preamplified DNA by SPRISelect",
            StepKind.CLEANUP, ((pre, InputRole.TEMPLATE), (pre_cleanup, InputRole.SELECTION)),
            (pre_dsn, initial_rejects), source=dsn_source)
    g.discard(initial_rejects, "Outside the selected preamplified DNA eluate.")
    dsn_prep = g.input("dsn_preparation", "ES-1: reanneal the eluate for DSN without pre-DSN gel selection",
                       MaterialKind.CONDITION)
    dsn = g.input("dsn", "Duplex-specific nuclease", MaterialKind.CATALYST)
    digest_state = Scene()
    digest_state.strand("remaining DNA", [role("Remaining cDNA species with unresolved ends")])
    digest_state.strand("hydrolysis products", [role("Co-present DNA hydrolysis products")])
    digested = g.product(
        "dsn_digest_mixture", "Digest mixture with remaining DNA and hydrolysis products",
        MaterialKind.MOLECULAR, state=digest_state,
    )
    g.react("dsn_deplete", "ES-1: reanneal and digest rapidly forming duplexes",
            StepKind.DIGESTION, ((pre_dsn, InputRole.TEMPLATE), (dsn_prep, InputRole.CONDITION),
                                 (dsn, InputRole.CATALYST)), (digested,), source=dsn_source)
    stop = g.input("dsn_stop_solution", "Source DSN stop solution and transfer to ice",
                   MaterialKind.CONDITION)
    stopped = g.product("dsn_stopped", "Stopped DSN reaction mixture", MaterialKind.MOLECULAR,
                        state=digested.state)
    g.react("stop_dsn", "Stop the DSN reaction before bead purification", StepKind.QUENCHING,
            ((digested, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped,),
            changes_molecule=False, source=dsn_source)
    beads = g.input("post_dsn_beads", "1.8× SPRISelect after DSN", MaterialKind.SELECTION)
    surviving_state = Scene()
    retained_arm = next(
        segment for segment in pre_amp_state if segment.top == mc.DP3
    )
    surviving_state.strand(
        "surviving candidate", [replace(retained_arm, inferred=True), role("remaining fragment and opposite end unassigned")],
        label="INFERRED — preamplification-derived interval in a candidate intact survivor",
    )
    surviving_state.strand(
        "other retained fragments", [role("Other recovered DNA fragments; pairing and ends open")],
        label="Independent post-DSN population",
    )
    surviving = g.product(
        "dsn_survivors", "Recovered post-DSN DNA submitted to PE-primer PCR",
        MaterialKind.MOLECULAR, state=surviving_state,
    )
    rejects = g.product("dsn_cleanup_rejects", "Material outside the retained post-DSN eluate",
                        MaterialKind.WASTE)
    g.react("recover_post_dsn", "Purify stopped DSN reaction with SPRISelect",
            StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (surviving, rejects), source=dsn_source)
    g.discard(rejects, "Physical cleanup fractions. Their class composition remains unassigned.")
    g.declare_reviewed_scope(("dsn_pre_cleanup", "recover_pre_dsn", "dsn_stop_solution",
                              "stop_dsn", "post_dsn_beads", "recover_post_dsn"), dsn_source)
    amplification_source = "Nguyen et al. 2016, Final PCR amplification, PMC4931010 JATS line 209"
    pilot_template = g.product("pilot_pcr_template", "Small analytical aliquots for cycle titration",
                               MaterialKind.MOLECULAR, state=surviving.state)
    production_template = g.product("production_pcr_template", "Retained post-DSN DNA for production PCR",
                                    MaterialKind.MOLECULAR, state=surviving.state)
    g.react("allocate_pcr_pilots", "Separate cycle-titration aliquots from production DNA",
            StepKind.SPLIT, ((surviving, InputRole.TEMPLATE),),
            (pilot_template, production_template), changes_molecule=False, source=amplification_source)
    pilot_primers = g.input("pilot_pcr_primers",
                            "PE 1.0/2.0 primer supply for the pilot PCRs (inferred: the Methods name only these primers for this PCR)",
                            MaterialKind.MOLECULAR, source=amplification_source, inferred=True)
    pilot_forward = g.product("pilot_pcr_forward", "Pilot PE PCR Forward Primer 1.0", MaterialKind.OLIGO,
                              state=mc.PE1, inferred=True)
    pilot_reverse = g.product("pilot_pcr_reverse", "Pilot PE PCR Reverse Primer 2.0", MaterialKind.OLIGO,
                              state=mc.PE2, inferred=True)
    g.react("pilot_primer_roles", "Identify primer roles for the pilot PCRs", StepKind.GENERIC,
            ((pilot_primers, InputRole.TEMPLATE),), (pilot_forward, pilot_reverse),
            changes_molecule=False, source=amplification_source)
    pilot_polymerase = g.input("pilot_pcr_polymerase", "Pilot PCR polymerase (not named in the Methods)",
                               MaterialKind.CATALYST, source=amplification_source)
    pilot_products = g.product("pilot_pcr_products", "Amplified titration aliquots",
                               MaterialKind.QC)
    g.react("pilot_pcr", "Amplify small analytical aliquots to titrate the cycle count",
            StepKind.PCR, ((pilot_template, InputRole.TEMPLATE),
                           (pilot_forward, InputRole.STRUCTURAL),
                           (pilot_reverse, InputRole.STRUCTURAL),
                           (pilot_polymerase, InputRole.CATALYST)), (pilot_products,),
            geometry=PCRGeometry.unavailable(
                pilot_template.state, reason="Same template class as the production PCR: DSN leaves a "
                                             "single-stranded survivor population whose individual ends "
                                             "the Methods do not characterise."),
            source=amplification_source)
    cycles = g.product("production_pcr_cycles", "Cycle count selected by the pilot PCRs",
                       MaterialKind.CONDITION)
    pilot_assay = g.product("pilot_pcr_assay", "Cycle-titration assay material", MaterialKind.QC,
                            state=pilot_products.state)
    g.react("choose_pcr_cycles", "Use the titration products to choose a cycle count",
            StepKind.GENERIC, ((pilot_products, InputRole.TEMPLATE),), (pilot_assay, cycles),
            changes_molecule=False, source=amplification_source)
    g.mark_terminal(Terminal(pilot_assay.id, Disposition.QC, "Separate analytical PCR products."))
    g.declare_reviewed_scope(("allocate_pcr_pilots", "pilot_primer_roles", pilot_primers.id,
                              pilot_polymerase.id, "pilot_pcr", "choose_pcr_cycles"),
                             amplification_source)
    pe1 = g.input("pe1", "Illumina PE PCR Forward Primer 1.0", MaterialKind.OLIGO,
                  state=mc.PE1)
    pe2 = g.input("pe2", "Illumina PE PCR Reverse Primer 2.0", MaterialKind.OLIGO,
                  state=mc.PE2)
    production_polymerase = g.input("production_pcr_polymerase", "Final PCR polymerase (not named in the Methods)",
                                    MaterialKind.CATALYST, source=amplification_source)
    g.declare_reviewed_scope((production_polymerase.id,), amplification_source)
    final_duplex = sequencing_duplex(final)
    library = g.product("library", "MARIO PE-primer PCR products before size selection",
                        MaterialKind.MOLECULAR, state=final_duplex)
    g.react("final_pcr", "Amplify with full PE 1.0/2.0 primers (titrated cycles)",
            StepKind.PCR,
            ((production_template, InputRole.TEMPLATE), (pe1, InputRole.STRUCTURAL),
             (pe2, InputRole.STRUCTURAL), (production_polymerase, InputRole.CATALYST),
             (cycles, InputRole.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(production_template.state,
                reason="PE 1.0 and PE 2.0 end in the DP5 and DP3 sequences, so they prime any survivor "
                       "that kept both preamplification sites. DSN leaves a single-stranded survivor "
                       "population; the Methods do not characterise which strand or ends each survivor "
                       "keeps, so the template is not redrawn as the pre-DSN duplex."))
    cleanup=g.input("final_selection", "1.8×SPRI and gel selection250–550bp", MaterialKind.SELECTION)
    selected=g.product("selected_library", "size-selected ES-1 MARIO library", MaterialKind.LIBRARY,state=library.state)
    excluded=g.product("final_excluded", "SPRI supernatants/washes and non-excised gel material", MaterialKind.WASTE)
    g.react("final_select", "Clean up and select250–550bp final products", StepKind.SELECTION,
        ((library,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),(selected,excluded),changes_molecule=False)
    g.discard(excluded, "Source physical supernatant/wash removals and gel excision; no molecular hydrolysate is equated with this entire discarded fraction.")
    acquisition_source = "Nguyen et al. 2016, Final PCR amplification, PMC4931010 JATS line 209"
    aliquots = []
    measurements = (
        ("qubit", "Qubit fluorometer", "fluorometric library quantification"),
        ("qpcr", "Quantitative PCR", "library quantification by qPCR"),
        ("bioanalyzer", "Agilent Bioanalyzer", "library size assessment"),
    )
    for key, instrument_name, description in measurements:
        aliquot = g.product(key+"_final_aliquot", "Analytical material for "+description,
                            MaterialKind.QC,state=selected.state)
        aliquots.append(aliquot)
    retained = g.product("retained_library", "Production ES-1 MARIO library retained after QC allocation",
                         MaterialKind.LIBRARY,state=selected.state)
    g.react("allocate_final_qc", "Reserve analytical material from the gel-selected library",
            StepKind.SPLIT,((selected,InputRole.TEMPLATE),),(retained,*aliquots),
            changes_molecule=False,source=acquisition_source)
    for (key,instrument_name,description),aliquot in zip(measurements,aliquots):
        instrument = g.input(key+"_assay",instrument_name,MaterialKind.CONDITION,
                             source=acquisition_source)
        result = g.product(key+"_final_qc",description,MaterialKind.QC)
        if key == "qpcr":
            # The Methods do not name the qPCR kit. Library qPCR for Illumina libraries
            # targets the P5/P7 ends; the KAPA pair is shown as standard vendor chemistry.
            qpcr_p5, qpcr_p7 = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
            if not (mc.PE1.startswith(qpcr_p5) and mc.PE2.startswith(qpcr_p7)):
                raise AssertionError("P5/P7 qPCR primers must match the PE primer 5' ends")
            forward = g.input("qpcr_forward", "P5 library-qPCR primer (inferred; kit not named, KAPA sequence shown)",
                              MaterialKind.OLIGO, state=Construct([Segment("P5 qPCR primer", qpcr_p5, inferred=True)]),
                              source=acquisition_source + "; KAPA KR0405 primer sequences", inferred=True)
            reverse = g.input("qpcr_reverse", "P7 library-qPCR primer (inferred; kit not named, KAPA sequence shown)",
                              MaterialKind.OLIGO, state=Construct([Segment("P7 qPCR primer", qpcr_p7, inferred=True)]),
                              source=acquisition_source + "; KAPA KR0405 primer sequences", inferred=True)
            catalyst = g.input("qpcr_polymerase", "qPCR polymerase (not named in the Methods)",
                               MaterialKind.CATALYST, source=acquisition_source)
            g.react("qpcr_measure", "Amplify the separate library aliquot for quantification",
                    StepKind.PCR, ((aliquot, InputRole.TEMPLATE), (instrument, InputRole.CONDITION),
                                   (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                                   (catalyst, InputRole.CATALYST)), (result,),
                    geometry=PCRGeometry.unavailable(
                        aliquot.state, reason="The source reports qPCR quantification without naming the kit; "
                        "the P5/P7 primer pair is inferred standard library-qPCR chemistry."),
                    source=acquisition_source)
            g.declare_reviewed_scope((forward.id, reverse.id, catalyst.id), acquisition_source)
        else:
            g.react(key+"_measure", "Perform "+description, StepKind.GENERIC,
                    ((aliquot,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)),(result,),
                    changes_molecule=False,source=acquisition_source)
        g.mark_terminal(Terminal(result.id,Disposition.QC,"Separate analytical material."))
        g.declare_reviewed_scope((instrument.id,key+"_measure"),acquisition_source)
    platform = g.input("hiseq","Illumina HiSeq",MaterialKind.CONDITION,source=acquisition_source)
    loaded = g.product("loaded_library","Retained ES-1 library presented for paired-end acquisition",
                       MaterialKind.LIBRARY,state=retained.state)
    g.react("load_library","Present the retained MARIO library for paired-end sequencing",
            StepKind.GENERIC,((retained,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),(loaded,),
            changes_molecule=False,source=acquisition_source)
    g.declare_reviewed_scope(("allocate_final_qc",platform.id,"load_library",loaded.id),acquisition_source)
    g.sequence(loaded, SequencingPlan(
        library=final, primers=tuple(primers), acquired_roles=ACQUIRED_ROLES,
        read_uses=READ_USES,
        limitation=SEQUENCING_UNAVAILABLE))
    g.annotate(SourceDiscrepancy(
        "rt_primer", "RT-primer random-base count differs",
        (SourceClaim("Methods 'Reverse transcription' (PMC4931010 JATS line 175)",
                     "generic /5Phos/NNXXXXNNNN… with a 6-nt random barcode"),
         SourceClaim("Supplementary Fig. 1 legend", "10-nt barcode"),
         SourceClaim("Methods 'Oligonucleotide sequences used in MARIO' (line 229)",
                     "ES-1 primer /5Phos/NNAGGTNNN… (5 random + 4 sample bases)")),
        "The model draws the explicitly printed ES-1 oligo (NN + AGGT + NNN).",
        "ES-2/MEF and ES-indirect primers in the same list have six random bases, matching "
        "the generic form.",
        "Whether the ES-1 primer was ordered with five or six random bases is not resolved."))
    g.annotate(SourceDiscrepancy(
        "dephosphorylate", "3′-dephosphorylation enzyme is a phosphatase-minus kinase",
        (SourceClaim("Methods 'Proximity ligation' (JATS line 149)",
                     "RNA 3′ ends dephosphorylated using the 3′-phosphatase activity of T4 PNK, "
                     "but the mix lists T4 PNK (3′-phosphatase minus)"),
         SourceClaim("Methods 'Ligation of a biotin-tagged RNA linker' (line 143)",
                     "the 3′-phosphatase-minus PNK was chosen because it does not convert "
                     "3′-P to 3′-OH")),
        "The graph keeps the stated 3′-OH outcome needed for proximity ligation and labels "
        "the enzyme as printed.",
        "Both statements are in the published Methods; the printed mix is a pH 6.5 PNK "
        "buffer without ATP (line 149).",
        "The enzyme actually used for 3′ dephosphorylation is unresolved."))
    g.declare_reviewed_scope(("rnps", "uv", "crosslink", "rnase_i", "fragment", "ipb", "t1_beads", "immobilize", "pnk_minus", "phosphorylate_rna", "linker", "rnl1", "ligate_linker", "pnk_ph65", "dephosphorylate", "pnk_linker", "phosphorylate_linker", "rnl1_dilute", "proximity_ligate", "elution", "proteinase", "extract", "linker_cdna_oligo", "t7_exo", "remove_terminal_linker", "guard_dnase", "digest_guard_dna", "guard_extraction", "recover_guard_rna", "rnase_iii", "shear", "shear_beads", "recover_sheared", "rt_adapter", "rnl2", "ligate_rt_adapter", "rt_primer", "ssiii", "reverse_transcribe", "c1_beads", "capture", "rnase_h", "release", "circligase", "circularize", "cut_oligo", "bamhi", "relinearize", "dp5", "dp3", "nebnext_hifi", "copy_dp5", "copy_dp3", "es1_preamp_cycles", "preamplify", "dsn_preparation", "dsn", "dsn_deplete", "pe1", "pe2", "final_pcr", "final_selection", "final_select", "selected_library"), source)
    return g.require_publishable()


SPEC = SimpleNamespace(TITLE=TITLE, NOTES=NOTES, SOURCE=SOURCE, SUMMARY=SUMMARY, CAVEAT=CAVEAT,
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=SEQ_PRIMERS, READ_LENGTHS=READ_LENGTHS,
    ACQUIRED_ROLES=ACQUIRED_ROLES, READ_USES=READ_USES, SHOW_READ_CONTENT=SHOW_READ_CONTENT,
    READ_SPECS=READ_SPECS, READ_SPECS_NOTE=READ_SPECS_NOTE, FINAL_CAPTION=FINAL_CAPTION,
    SEQUENCING_INTRO=SEQUENCING_INTRO, SEQUENCING_ENDING=SEQUENCING_ENDING,
    SEQUENCING_UNAVAILABLE=SEQUENCING_UNAVAILABLE, oligos=mc.oligos, protocol_graph=protocol_graph)
