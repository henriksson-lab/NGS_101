"""Silent encoding of chemical post-translational modifications in phage-displayed libraries.

Tjhung et al., J. Am. Chem. Soc. 138, 32-35 (2016), doi 10.1021/jacs.5b10390. Everything drawn
here comes from the published article and its procedures Supporting Information (si_004), plus
the MATLAB analysis scripts in si_002 (read structure and the sample-barcode word list).
One representative barcoded library (B4) is drawn from oligo to sequencing library.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import illumina as il
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from cohesive_assembly import CircularCohesiveAssembly, CohesiveFragment
from pcr import PCRGeometry, PCRPrimer
from protocol_model import closed_circle
from protocol_graph import (Disposition, InputRole as R, MaterialKind as K, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy,
                            SourceItem, StepKind as S, Terminal, MolecularRelation as M)

PAGE_FILE = "silent-cptm-phage-encoding.html"
TITLE = "Silent cPTM encoding in phage-displayed libraries"
ARTICLE = "https://doi.org/10.1021/jacs.5b10390"
SI_REF = ("Tjhung et al. 2016, published article and procedures Supporting Information "
          "ja5b10390_si_004, 'Construction of Silent Barcode Phage Display Libraries', 'Barcode "
          "Assignment', 'Chemical Modification', 'Panning', 'Preparation for deep-sequencing'; "
          "analysis scripts ja5b10390_si_002 (AnalyzeThis.m, rawseq.m)")

# --- printed oligo orders (SI, 3'->5' as printed; N = any base, M = A or C) -------------------
PRINTED = {   # barcode label: (head, tail), the (NNM)4 window sits between them
    "B2": ("GGGCCCATGGAAAGATAAGAGTGAGAAGA", "CCACCTCCAAGCCGGCCCGCG"),
    "B3": ("GGGCCCATGGAAAGATAAGAGTGAGAAGA", "CCTCCACCTAGCCGGCCCGCG"),
    "B1": ("GGGCCCATGGAAAGATAAGAGTGAGAAGA", "CCGCCACCGAGCCGGCCCGCG"),
    "B4": ("GGGCCCATGGAAAGATAAGAGTGAGATCA", "CCTCCTCCTAGCCGGCCCGCG"),
    "B6": ("GGGCCCATGGAAAGATAAGAGTGAGATCA", "CCACCACCAAGCCGGCCCGCG"),
    "B5": ("GGGCCCATGGAAAGATAAGAGTGAGATCA", "CCGCCGCCGAGCCGGCCCGCG"),
}
BARCODE_TABLE = {   # SI 'Barcode Assignment': Ser codon, then three Gly codons
    "B1": ("TCT", "GGCGGTGGC"), "B2": ("TCT", "GGTGGAGGT"), "B3": ("TCT", "GGAGGTGGA"),
    "B4": ("AGT", "GGAGGAGGA"), "B5": ("AGT", "GGCGGCGGC"), "B6": ("AGT", "GGTGGTGGT"),
}
LIBRARY = "B4"
KLENOW_PRIMER = "CATGCCCGGGTACCTTTCTATTCTC"
FORWARD_PRIMER_3P = "CCTTTCTATTCTCACTCT"      # anneals on the oligo-derived sense strand
REVERSE_PRIMER_3P = "ACAGTTTCGGCCGA"          # anneals across the EagI junction into the vector
SAMPLE_WORDS = ("AAGC ACTG AGAA TAAT TTCA TGGG CACG CTGT CCAC GTAG GCGA GGTT AATA ATTT ATGG "
                "ACCA ACGT AGTC AGCT TACC").split()
SAMPLE_FEATURE = dict(whitelist="rawseq.m (SI si_002), bar2numer: 20 four-base words; per-sample assignment not printed")


def _complement(text):
    return text.translate(str.maketrans("ACGTM", "TGCAK"))


def sense_text(label):
    head, tail = PRINTED[label]
    return _complement(head), _complement(tail)


# Sense strand 5'->3', split at the KpnI and EagI cut positions and primer contacts.
_head, _tail = sense_text(LIBRARY)
assert _head == "CCCGGGTACCTTTCTATTCTCACTCT" + BARCODE_TABLE[LIBRARY][0]
assert _tail == BARCODE_TABLE[LIBRARY][1] + "TCGGCCGGGCGC"
SER_FEATURE = feature("cptm_silent_ser", "inline_barcode", "whitelist", group="cptm_silent", part="ser",
                      whitelist="SI Barcode Assignment B1-B6 (Ser codon TCT or AGT)",
                      note="With the Gly3 codons, silently identifies which modification this library received")
GLY_FEATURE = feature("cptm_silent_gly3", "inline_barcode", "whitelist", group="cptm_silent", part="gly3",
                      whitelist="SI Barcode Assignment B1-B6 (three Gly codons)",
                      note="Chemically identical Gly3 peptide; the codons carry the identity")
A = Segment("pre-KpnI bases", "CCCG")
B1A = Segment("KpnI site, vector-side G", "G")
B1B = Segment("KpnI 3' overhang", "GTAC")
B2 = Segment("KpnI site C", "C")
C1 = Segment("F primer site (part)", "TTTCTATTCTC")
C2 = Segment("F primer site (end)", "ACTCT")
D = Segment("Ser codon barcode", BARCODE_TABLE[LIBRARY][0], "cbc", feature=SER_FEATURE)
E = Segment("NNK x4 peptide window", "NNKNNKNNKNNK", "ins", placeholder=True)
F = Segment("Gly3 codon barcode", BARCODE_TABLE[LIBRARY][1], "cbc", feature=GLY_FEATURE)
G = Segment("R primer site (insert part)", "T")
H1 = Segment("EagI site C", "C")
H2A = Segment("EagI 5' overhang", "GGCC")
H2B = Segment("EagI site G", "G")
I = Segment("post-EagI bases", "GGCGC")
VEC_R = Segment("M13KE bases after EagI (R primer site)", "AAACTGT")
VEC_BODY = Segment("M13KE vector sequence", "N", placeholder=True,
                   note="Vector bases outside the cut sites are not printed in the source")
SENSE = (A, B1A, B1B, B2, C1, C2, D, E, F, G, H1, H2A, H2B, I)
assert "".join(s.top for s in SENSE if not s.placeholder) .replace("NNKNNKNNKNNK", "") == (
    _head + _tail).replace("NNK", "")
TAIL = Segment("Klenow primer 5' tail", "CATG")
PRIMER_SEGS = (TAIL, A, B1A, B1B, B2, C1)
assert "".join(s.top for s in PRIMER_SEGS) == KLENOW_PRIMER


def antisense_oligo_scene():
    sc = Scene()
    sc.strand("oligo", complement_segments(SENSE), label="Antisense library oligo (IDT), 5′→3′")
    return sc


def annealed_scene():
    sc = Scene()
    sc.strand("primer", PRIMER_SEGS, label="Klenow primer")
    anti = complement_segments(SENSE)
    sc.anneal("oligo", anti, to="primer", pair=(C1.name + "'", C1.name),
              unpaired=tuple(s.name for s in anti[:-6]), label="Antisense library oligo")
    return sc


def filled_scene():
    top = (TAIL,) + SENSE
    return Scene.duplex(top, on=C1.name, bottom=complement_segments(SENSE), label="Klenow-filled library duplex")


def cut_insert_scene():
    top = (B2, C1, C2, D, E, F, G, H1)
    bottom = complement_segments((B1B, *top, H2A))
    return Scene.duplex(top, on=C1.name, bottom=bottom, unpaired=(B1B.name + "'", H2A.name + "'"),
                        label="KpnI/EagI-cut library insert")


def cut_vector_scene():
    top = (H2A, H2B, VEC_R, VEC_BODY, B1A, B1B)
    bottom = complement_segments((H2B, VEC_R, VEC_BODY, B1A))
    return Scene.duplex(top, on=VEC_R.name, bottom=bottom, label="KpnI/EagI-cut M13KE vector")


VEC_L = Segment("M13KE vector sequence (KpnI side)", "N", placeholder=True,
                note="Vector bases outside the cut sites are not printed in the source")
VEC_RB = Segment("M13KE vector sequence (EagI side)", "N", placeholder=True,
                 note="Vector bases outside the cut sites are not printed in the source")
CLONE = (VEC_L, B1A, B1B, B2, C1, C2, D, E, F, G, H1, H2A, H2B, VEC_R, VEC_RB)


def ligated_scene():
    return Scene.duplex(CLONE, on=C1.name, label="Ligated phage DNA, local view of both junctions")


def phage_scene(note=""):
    sc = Scene()
    sc.strand("plus", CLONE, label="Packaged phage ssDNA (coding strand), local view")
    if note:
        sc.note("plus", note)
    return sc


def sample_segment(name):
    return Segment(name, "XXXX", "cbc", placeholder=True,
                   feature=feature("cptm_sample_" + name.split()[0].lower(), "sample_index", "whitelist",
                                   **SAMPLE_FEATURE))


F_BARCODE = sample_segment("F sample barcode")
R_BARCODE = sample_segment("R sample barcode")
FORWARD_PRIMER = il.PE_PCR_PRIMER_2 + "NNNN" + FORWARD_PRIMER_3P
REVERSE_PRIMER = il.NEBNEXT_UNIVERSAL_PRIMER + "NNNN" + REVERSE_PRIMER_3P


def forward_primer_state():
    return Construct((Segment("P7", il.P7, "p7"),
                      Segment("PE Read 2 site", il.PE_READ2_PRIMER, "r2"),
                      F_BARCODE, Segment("F anneal", FORWARD_PRIMER_3P)), name="Forward PCR primer")


def reverse_primer_state():
    return Construct((Segment("P5 + Read 1 site", il.NEBNEXT_UNIVERSAL_PRIMER, "p5"),
                      R_BARCODE, Segment("R anneal", REVERSE_PRIMER_3P)), name="Reverse PCR primer")


def pcr_template():
    return Construct(CLONE, name="Phage ssDNA")


def library():
    rb, = complement_segments([R_BARCODE])
    return Construct((
        Segment("P7", il.P7, "p7"),
        Segment("PE Read 2 site", il.PE_READ2_PRIMER, "r2"),
        F_BARCODE,
        Segment("F primer site", FORWARD_PRIMER_3P),
        D, E, F,
        Segment("R primer site", "TCGGCCGAAACTGT"),
        rb,
        Segment("P5 + Read 1 arm (reverse complement)", revcomp(il.NEBNEXT_UNIVERSAL_PRIMER), "r1"),
    ), name="Barcoded amplicon library")


INSERT_FRAGMENT = CohesiveFragment("KpnI/EagI library insert", "GTAC", (B2, C1, C2, D, E, F, G, H1), "GGCC",
                                   "3-prime", "5-prime")
VECTOR_FRAGMENT = CohesiveFragment("KpnI/EagI-cut M13KE", "GGCC", (H2B, VEC_R, VEC_BODY, B1A), "GTAC",
                                   "5-prime", "3-prime")
ASSEMBLY = CircularCohesiveAssembly((("insert", INSERT_FRAGMENT), ("vector", VECTOR_FRAGMENT)),
                                    "The KpnI 3' GTAC and EagI 5' GGCC ends of the insert pair with those of the vector.")


PRIMERS = (sp.TRUSEQ["R1"],)
_TRANSCRIPTION_CHECKED = ("The oligos are printed 3′→5′ with an (NNM)4 window; the selftest compares the printed strings "
                          "with the SI text instead of the automatic whole-strand matcher.")
SOURCE_OLIGO_EXCEPTIONS = {
    "oligo": _TRANSCRIPTION_CHECKED,
    "pcr_reverse": ("The SI breaks the barcode window across a line (XXX / X); the selftest compares the whitespace-free "
                    "printed primer with the model."),
}


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SI_REF, representation="published_instance")
    # --- library construction ---------------------------------------------------------------
    oligo = g.input("oligo", f"Antisense library oligo for barcode {LIBRARY} (IDT, printed 3′→5′ with an (NNM)4 window)",
                    K.OLIGO, state=antisense_oligo_scene(), primary=True)
    primer = g.input("klenow_primer", "Short Klenow primer", K.OLIGO,
                     state=Construct([Segment("Klenow primer", KLENOW_PRIMER)]))
    klenow = g.input("klenow", "Klenow fragment", K.CATALYST)
    dntps = g.input("klenow_dntps", "dNTPs", K.MOLECULAR)
    fill_cond = g.input("klenow_conditions", "Klenow conditions: 3 molar equivalents of primer, 15 U enzyme, 50 µM dNTPs, ethanol precipitation afterwards", K.CONDITION)
    annealed = g.product("annealed", "Oligo with the primer at its 3′ end", K.MOLECULAR, state=annealed_scene())
    g.react("anneal_primer", "Anneal the short primer to the oligo's 3′ end", S.HYBRIDIZATION,
            ((oligo, R.TEMPLATE), (primer, R.STRUCTURAL)), (annealed,))
    filled = g.product("filled", "Double-stranded library duplex", K.MOLECULAR, state=filled_scene())
    g.react("klenow_fill", "Extend the primer through the (NNM)4 window to the oligo's 5′ end", S.EXTENSION,
            ((annealed, R.TEMPLATE), (klenow, R.CATALYST), (dntps, R.NUCLEOTIDES), (fill_cond, R.CONDITION)), (filled,))
    kpni = g.input("kpni", "KpnI FastDigest", K.CATALYST)
    eagi = g.input("eagi", "EagI FastDigest", K.CATALYST)
    cut = g.product("cut_insert", "Library insert with KpnI and EagI ends", K.MOLECULAR, state=cut_insert_scene())
    ends = g.product("cut_ends", "Small terminal pieces cut from the duplex", K.WASTE)
    g.react("digest_insert", "Cut the duplex at the KpnI and EagI sites", S.DIGESTION,
            ((filled, R.TEMPLATE), (kpni, R.CATALYST), (eagi, R.CATALYST)), (cut, ends))
    g.discard(ends, "Removed with the size-selection gel; the cut ends are not part of the cloned insert.")
    gel = g.input("egel", "E-Gel SizeSelect gel", K.SELECTION)
    insert = g.product("insert", "Gel-selected insert", K.MOLECULAR, state=INSERT_FRAGMENT, chemical_state=INSERT_FRAGMENT)
    gone = g.product("gel_removed", "Enzymes, buffer and other gel fractions", K.WASTE)
    g.react("select_insert", "Size-select the cut insert", S.CLEANUP,
            ((cut, R.TEMPLATE), (gel, R.SELECTION)), (insert, gone))
    g.discard(gone, "Removed in the gel; the insert is recovered.")
    vector = g.input("vector", "M13KE vector DNA from a Ph.D.-12 clone, cut with KpnI and EagI and gel-purified",
                     K.MOLECULAR, state=VECTOR_FRAGMENT, chemical_state=VECTOR_FRAGMENT)
    ligase = g.input("ligase", "T4 DNA ligase", K.CATALYST)
    circle = ASSEMBLY.product("phage dsDNA")
    lig_cond = g.input("ligation_conditions", "Ligation conditions: 1:30 vector:insert molar ratio, 400 U ligase, 16 °C overnight", K.CONDITION)
    ligated = g.product("ligated", "Phage dsDNA carrying the library insert", K.MOLECULAR,
                        state=closed_circle("phage dsDNA with the library insert", tuple(circle)), chemical_state=circle)
    g.react("ligate_insert", "Ligate the insert between the KpnI and EagI ends of the vector", S.LIGATION,
            ((insert, R.TEMPLATE), (vector, R.STRUCTURAL), (ligase, R.CATALYST), (lig_cond, R.CONDITION)), (ligated,),
            geometry=ASSEMBLY, relations=(M.COHESIVE_ASSEMBLY,))
    host = g.input("tg1", "F+ TG1 electrocompetent E. coli", K.BIOLOGICAL)
    grow_cond = g.input("grow_conditions", "Electroporation 2500 V, 400 Ω, 46 µF; recovery 15 min at 37 °C; amplification 4.5 h in 25 mL LB", K.CONDITION)
    phage = g.product("phage", f"Phage particles of library {LIBRARY} displaying Ser-X4-Gly3 on pIII", K.MOLECULAR,
                      state=phage_scene("Displayed peptide: H2N-Ser-X4-Gly-Gly-Gly. The packaged strand is inferred to be the coding strand."),
                      inferred=True)
    g.react("propagate", "Electroporate, propagate and recover phage by PEG/NaCl precipitation", S.MAGIC,
            ((ligated, R.TEMPLATE), (host, R.TEMPLATE), (grow_cond, R.CONDITION)), (phage,),
            reason="Intracellular nick repair, replication and packaging into virions are not expanded.")
    # --- chemical modification of the displayed peptide and pooling -----------------------------
    periodate = g.input("periodate", "Sodium periodate and glutathione quench", K.MOLECULAR)
    ox_cond = g.input("ox_conditions", "Oxidation conditions: 0.06 mM periodate, 5 min at room temperature in the dark; quench 0.5 mM glutathione, 10 min", K.CONDITION)
    oxidised = g.product("oxidised", "Library with the N-terminal Ser oxidised to glyoxyl", K.MOLECULAR,
                         state=phage_scene("Displayed peptide: OHC-CO-X4-Gly-Gly-Gly (N-terminal glyoxyl)."))
    g.react("oxidise", "Oxidise the N-terminal serine of the displayed peptide", S.CHEMICAL_CONVERSION,
            ((phage, R.TEMPLATE), (periodate, R.STRUCTURAL), (ox_cond, R.CONDITION)), (oxidised,))
    hydroxylamine = g.input("hydroxylamine", "Hydroxylamine modifier (sulfonamide, biotin or mannose)",
                            K.MOLECULAR)
    oxime_cond = g.input("oxime_conditions", "Oxime ligation conditions: 2 mM modifier in 200 mM anilinium acetate pH 4.7, 1 h at room temperature, then dialysis", K.CONDITION)
    modified = g.product("modified", "Library carrying its cPTM on the N-terminus", K.MOLECULAR,
                         state=phage_scene("Displayed peptide: modifier-oxime-X4-Gly-Gly-Gly; the modifier is set by the barcode."))
    g.react("oxime", "Ligate the hydroxylamine modifier to the glyoxyl as an oxime", S.CHEMICAL_CONVERSION,
            ((oxidised, R.TEMPLATE), (hydroxylamine, R.STRUCTURAL), (oxime_cond, R.CONDITION)), (modified,))
    others = g.input("other_libraries", "Libraries with the other barcodes and modifications, prepared in parallel", K.MOLECULAR)
    pooled = g.product("pooled", "Mixed-modified phage library", K.MOLECULAR, state=modified.state)
    g.react("pool", "Pool the modified libraries in equal ratio", S.POOL, ((modified, R.TEMPLATE), (others, R.TEMPLATE)), (pooled,))
    # --- panning ----------------------------------------------------------------------------------
    target = g.input("target", "Immobilised target protein (streptavidin, carbonic anhydrase II, ConA or BSA control well)",
                     K.SELECTION)
    bound = g.product("bound", "Phage retained on the target", K.MOLECULAR, state=modified.state)
    unbound = g.product("unbound", "Unbound phage and washes", K.WASTE)
    g.react("pan", "Bind the pooled library to the target and wash", S.AFFINITY_CAPTURE,
            ((pooled, R.TEMPLATE), (target, R.SELECTION)), (bound, unbound))
    g.discard(unbound, "Removed by the plate washes.")
    eluted = g.product("eluted", "Acid-eluted phage", K.MOLECULAR, state=modified.state)
    g.react("elute", "Elute bound phage with glycine-HCl", S.GENERIC, ((bound, R.TEMPLATE),), (eluted,),
            changes_molecule=False)
    er = g.input("er2738", "E. coli ER2738 host culture", K.BIOLOGICAL)
    amplified = g.product("amplified", "Amplified eluted phage", K.MOLECULAR, state=modified.state)
    amp_cond = g.input("amp_conditions", "Amplification 4.5 h in 3 mL LB with a 1:100 log-phase culture", K.CONDITION)
    g.react("amplify_phage", "Amplify the eluted phage in E. coli", S.GENERIC, ((eluted, R.TEMPLATE), (er, R.TEMPLATE), (amp_cond, R.CONDITION)),
            (amplified,), changes_molecule=False)
    qiaprep = g.input("qiaprep", "QIAprep Spin M13 kit", K.SELECTION)
    lysis = g.input("m13_lysis", "QIAprep Spin M13 lysis and binding buffers (kit protocol)", K.CONDITION)
    ssdna = g.product("ssdna", "Phage single-stranded DNA", K.MOLECULAR, state=phage_scene(), inferred=True)
    residue = g.product("coat_waste", "Coat proteins and kit waste", K.WASTE)
    g.react("isolate_ssdna", "Isolate ssDNA from the amplified phage", S.DEPROTEINIZATION,
            ((amplified, R.TEMPLATE), (qiaprep, R.SELECTION), (lysis, R.CONDITION)), (ssdna, residue))
    g.discard(residue, "Removed during ssDNA isolation.")
    # --- library PCR ---------------------------------------------------------------------------------
    fwd = g.input("pcr_forward", "Forward PCR primer: P7 and paired-end Read 2 arms, 4-base barcode, anneal 5′ of the Ser codon",
                  K.OLIGO, state=forward_primer_state())
    rev = g.input("pcr_reverse", "Reverse PCR primer: P5 and Read 1 arms, 4-base barcode, anneal across the EagI junction",
                  K.OLIGO, state=reverse_primer_state())
    phusion = g.input("phusion", "Phusion High-Fidelity DNA polymerase", K.CATALYST)
    cycling = g.input("cycling", "PCR program: 95 °C 30 s; 25 cycles of 95 °C 10 s, 60.5 °C 15 s, 72 °C 30 s; 72 °C 5 min; 0.5 µM each primer, 1 mM dNTPs", K.CONDITION)
    amplicon = g.product("amplicon", "Barcoded Illumina amplicon library", K.LIBRARY, state=library())
    g.react("pcr", "Amplify the barcode and peptide window with Illumina adapter primers", S.PCR,
            ((ssdna, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (phusion, R.CATALYST), (cycling, R.CONDITION)),
            (amplicon,),
            geometry=PCRGeometry.exact(
                pcr_template(), PCRPrimer("Forward PCR primer", FORWARD_PRIMER),
                PCRPrimer("Reverse PCR primer", REVERSE_PRIMER, anneal_nt=len(REVERSE_PRIMER_3P)),
                statement="The forward primer's 3′ arm is the oligo-derived sense strand just 5′ of the Ser codon; the "
                          "reverse primer's 3′ arm crosses the EagI junction into the vector. The Illumina arms are "
                          "printed in full in the SI; they match the Illumina PE PCR primer 2.0 and the universal P5/Read 1 primer."))
    platform = g.input("hiseq", "Illumina sequencing platform (SI text: HiSeq, Donnelly Centre, University of Toronto)", K.CONDITION)
    submitted = g.product("submitted", "Amplicon library submitted for sequencing", K.LIBRARY, state=library())
    g.react("submit", "Submit the amplicon library to the Illumina run", S.GENERIC,
            ((amplicon, R.TEMPLATE), (platform, R.CONDITION)), (submitted,), changes_molecule=False)
    g.sequence(submitted, SequencingPlan(
        library=library(), primers=PRIMERS, acquired_roles=("Read 1",), read_lengths={"Read 1": 83},
        read_uses={"Read 1": "extract_then_include"},
        limitation="The SI text gives no cycle count; 83 nt is the length of every read in the 456,482-read FASTQ excerpt shipped as chunk.txt in SI si_002. Only the P5-side strand is read: the analysis script parses reads as sample barcode, EagI-junction site, "
                   "peptide window with the Ser and Gly3 codons, vector site and the second barcode. The exact sample barcode "
                   "assigned to each experiment is not printed."))
    g.add_source_item(SourceItem("si_procedures", "Procedures SI, Tables S1-S2, Figures S1-S10 and analysis scripts",
                                 "User-supplied published article and SI 004 (procedures) read 2026-12-22; si_002 MATLAB "
                                 "scripts read for read layout and the sample-barcode word list. Analysis-data zips "
                                 "si_001 and si_003 hold plot data only."))
    g.cover_source_item(SourceCoverage("si_procedures", "modelled", "pcr"))
    g.annotate(SourceDiscrepancy(
        "oligo", "Serine and Gly3 barcode codons of the barcoded libraries",
        (SourceClaim("Published abstract", "Libraries are written TCA-[X]4-GGAGGAGGA and AGT-[X]4-GGTGGTGGT."),
         SourceClaim("SI, Barcode Assignment and printed oligos",
                     "Barcode B4 is AGT-GGAGGAGGA; the TCT Ser codon is used for B1-B3. No library starts with TCA; "
                     "the printed antisense oligos encode TCT or AGT.")),
        "The model follows the printed oligo orders and Barcode Assignment table.",
        "The SI oligo orders and its Barcode Assignment agree with each other and with the SI file names (B2 TCT, B4 AGT).",
        "Whether the abstract's TCA is a typographical variant of TCT is not stated."))
    g.annotate(SourceDiscrepancy(
        "submit", "Sequencing instrument",
        (SourceClaim("SI, Preparation for deep-sequencing", "The libraries were sequenced on an Illumina HiSeq platform."),
         SourceClaim("SI si_002 chunk.txt FASTQ headers", "Read names begin @NS500322, the instrument name of a NextSeq 500.")),
        "The page names the instrument as stated in the SI text and records the header as a conflict.",
        "The excerpt's read length (83 nt) is used only as the read layout of the shipped data.",
        "Which instrument produced the published run is not established."))
    g.declare_reviewed_scope(tuple((*g.steps, *g.materials)), SI_REF)
    return g


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page
    from protocol_graph import AnnotationSlot

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ""
    return assemble_page(g, [
        head(TITLE), f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p>Each library displays the same peptide, Ser-X4-Gly-Gly-Gly, but its serine and glycine codons differ. '
        'The codon choice is a silent barcode: after the libraries are chemically modified in parallel and pooled, '
        'sequencing the DNA of the selected phage reads both the peptide and the barcode that names its modification. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        f'<p><a href="{ARTICLE}">Tjhung et al., J. Am. Chem. Soc. (2016)</a> · <a href="01_chem.html">Research notes</a></p>',
        info('One representative library (barcode B4) is drawn. The printed oligos, primers and the 20 sample-barcode '
             'words are from the published Supporting Information and its analysis scripts. INFERRED: that the packaged '
             'phage strand is the coding strand, and the Read 1 sequencing primer, which the SI does not name.'),
        AnnotationSlot.INTRO,
        '<h2>From the barcoded oligo to the amplicon library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, "submitted")),
        SequencingReadout("submitted", caption="Barcoded amplicon library; the Read 1 primer is the standard Illumina primer (inferred)",
                          reads=(SourceRead("Read 1", "83 (shipped FASTQ excerpt)",
                                            "Reverse-strand read: R sample barcode, peptide window with Ser and Gly3 codons, "
                                            "then the F sample barcode; the codons identify the cPTM", "extract_then_include"),)),
        "</main>",
    ])


def selftest():
    from checks import Check
    c = Check()
    for label, (head, tail) in PRINTED.items():
        sense = _complement(head) + "NNK" * 4 + _complement(tail)
        ser, gly = BARCODE_TABLE[label]
        c(f"{label} printed oligo encodes its table barcode", ser in sense and gly in sense, True)
        c(f"{label} oligo carries the KpnI and EagI sites", "GGTACC" in sense and "CGGCCG" in sense, True)
    from storage import sources_root
    from checks import Source, have
    text_source = Source(sources_root() / HERE.parent.name / "user_ja5b10390_si_004.pdf.txt",
                         "published procedures SI, Construction of Silent Barcode Phage Display Libraries")
    if have(c, text_source, label="printed oligo and primer orders in the SI"):
        import re
        text = re.sub(r"[\s\u2032\u2019']", "", text_source.path.read_text(encoding="utf-8"))
        for label, (head, tail) in PRINTED.items():
            c(f"{label} oligo printed in the SI", f"3-{head}(NNM)4{tail}-5" in text.replace("\u2212", "-"), True)
        c("Klenow primer printed in the SI", KLENOW_PRIMER in text, True)
        c("Forward PCR primer printed in the SI", il.PE_PCR_PRIMER_2 + "XXXX" + FORWARD_PRIMER_3P in text, True)
        c("Reverse PCR primer printed in the SI", il.NEBNEXT_UNIVERSAL_PRIMER + "XXXX" + REVERSE_PRIMER_3P in text, True)
    c("Klenow primer is the 5' end of the sense strand", KLENOW_PRIMER[4:], "".join(s.top for s in SENSE)[:21])
    c("Forward primer 3' arm is oligo-derived", FORWARD_PRIMER_3P, B1B.top[-1] + B2.top + C1.top + C2.top)
    c("Reverse primer 3' arm reads across the EagI junction", revcomp(REVERSE_PRIMER_3P),
      G.top + H1.top + H2A.top + H2B.top + VEC_R.top)
    c("Sample-barcode word list has 20 members", len(SAMPLE_WORDS), 20)
    c("Read 1 primer lands on the library", sp.verify(library(), PRIMERS, required_roles=("Read 1",)), [])
    g = protocol_graph()
    c("Graph is publishable", g.publication_problems(), [])
    c("Page carries the completion marker", 'data-protocol-complete="true"' in render_page(), True)
    c.report()
