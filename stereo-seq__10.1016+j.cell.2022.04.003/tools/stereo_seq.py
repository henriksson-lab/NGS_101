"""Stereo-seq DNA-nanoball patterned-array spatial transcriptomics."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from nextera import ME, ME_RC
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)

TITLE="Stereo-seq"
NOTES="01_stereo-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1016/j.cell.2022.04.003">Chen et al., <i>Cell</i> (2022)</a>.'
SUMMARY = ("The first sequencing run maps coordinate identifiers (CIDs) on the capture array. "
           "In the expression run, Read 1 bases 1–25 give the CID and bases 26–35 give "
           "the molecular identifier (MID). Read 2 gives the captured transcript. "
           "Table S1 reports paired 35- and 100-base reads.")
CAVEAT=("The published Cell STAR Methods print the chip, capture, template-switch, "
        "cDNA-PCR, library-PCR and read-primer oligos listed below. Its Key Resources "
        "Table DNB oligo1 (local text lines 1365–1369) has TTGAACT, while bioRxiv v3 "
        "Methods precursor section and the linked MOSTA detailed protocol primer table line 229 "
        "have TTGNAACT (an extra N). The published workflow uses the Cell order. Cell Methods "
        "(local text line 1684) call the capture tail 22-nt poly(T), but the Key Resources "
        "Table capture oligo (lines 1412–1414) prints 21 T followed by V; the model uses "
        "the printed short oligo. The MOSTA full capture-probe table instead prints 23 T followed by V (local HTML text 1276–1279), while its body prints the same short 21T–V oligo as Cell. Full probe and short ligation input are distinct molecular states; their tail-length difference is unresolved. The in-house Tn5 loading "
        "adapter and exact final junction remain unresolved. BGI’s patent lists a compatible "
        "transfer duplex with the same library R arm. The inferred sequencing-library circle uses "
        "the phosphorylated F strand. The printed MDA primer pairs to the R-derived arm of a "
        "complementary DNB repeat. This candidate concerns subsequent second-strand copying. "
        "Native DNB initiation remains open. "
        "Chip generation follows Cell Methods 'Generation of Stereo-seq chips': splint ligation, AMPure, 12-cycle "
        "DNB F/R PCR, then RCA/loading and SE25 CID decoding delegated to the MGI DNBSEQ-Tx manual (unidentified revision); "
        "the historical closure reagents, RCA primer and PCR polymerase remain unassigned.")
SPATIAL=feature("coordinate_identifier","spatial_barcode","unknown")
UMI_FEATURE=feature("molecular_identifier","umi","random")
SEQ_PRIMERS=()
FINAL_LIBRARY=None
SEQUENCING_ENDING = (
    "Published Table S1 reports 35 bases in Read 1 and 100 in Read 2. "
    "The inferred Read 1 traverse covers 25 CID cycles, 15 dark cycles across the capture handle, "
    "and 10 MID cycles. The native DNB initiation and Read 2 landing remain unresolved."
)
REPORTED_READ_BASES = {"Read 1": 35, "Read 2": 100}
EXPRESSION_RUN = "CNR0505689"
EXPRESSION_TRIM_NAMED_RUN = "CNR0505692"
EXPRESSION_SECTION = "E10.5 E2S1"
EXPRESSION_INSTRUMENT = "DNBSEQ-T10"
EXPERIMENT_METADATA_URL = ("https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0001543/"
                           "metadata_CNP0001543_experiment.tsv")
SAW_ARTICLE_PERIOD_URL = (
    "https://github.com/BGIResearch/SAW/blob/860fe73cbdb05fd160c2e4d3e83a1a9e82e02b57/"
    "bin/stereoRun_multiLane_v4.0.0.sh#L145-L157"
)
# Published Cell STAR Methods, Stereo-seq raw data processing, lines 1748–1755.
READ_SPECS = (
    sp.read_spec("Read 1", "Unassigned", f'{REPORTED_READ_BASES["Read 1"]} reported bases. '
                 "Bases 1–25: CID. Bases 26–35: MID.", "extract"),
    sp.read_spec("Read 2", "Unassigned", f'{REPORTED_READ_BASES["Read 2"]} reported bases '
                 "of transcript-derived cDNA.", "include"),
)
READ_SPECS_NOTE = ("The reported expression reads follow a separate SE25 array-decoding run. "
                   "Table S1 gives read lengths. Instrument cycle counts remain open.")



CID_PRECURSOR=("TGTGAGCCAAGGAGTTGAACTGCTGACGTACTGAGAGGCATGGCGACCTTATCAG"+
               "N"*25+"TTGTCTTCCTAAGACCG")
MOSTA_CID_PRECURSOR = CID_PRECURSOR.replace("TTGAACTG", "TTGNAACTG", 1)
FIXED_LIGATION_OLIGO="CTTGGCCTCCGACTTAAGTCGGATCGTAGCCATGTCGTTC"
CID_SPLINT="TCGGAGGCCAAGCGGTCTTAGGAA"
CAPTURE_OLIGO="TTGTCTTCCTAAGAC"+"N"*10+"T"*21+"V"
TSO="CTGCTGACGTACTGAGAGGC/rG//rG//iXNA_G/"
CDNA_PCR_PRIMER="CTGCTGACGTACTGAGAGGC"
LIBRARY_F="CTGCTGACGTACTGAGAGGCA"
LIBRARY_R="GAGACGTTCTCGACTCAGCAGA"
LIBRARY_SPLINT="GTACGTCAGCAGGAGACGTTCTCG"
READ1="CTGCTGACGTACTGAGAGGCATGGCGACCTTATCAG"
READ2="GCCATGTCGTTCTGTGAGCCAAGGAGTT"
MDA_PRIMER="TCTGCTGAGTCGAGAACGTC"
DNB_F="TGTGAGCCAAGGAGT"
DNB_R="GAACGACATGGCTA"
CID_SEQ_PRIMER="CTGCTGACGTACTGAGAGGCATGGCGACCTTATCAG"
PATENT_URL = "https://data.epo.org/publication-server/rest/v1.2/publication-dates/2024-10-30/patents/EP4455306NWA1/document.pdf"
MDA_PLATFORM_SOURCE = "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/20210189483"
FF_MANUAL_URL = (
    "https://enfile.stomics.tech/STUM-LP002%20Stereo-seq%20Fresh%20Frozen%20Library%20Preparation"
    "%20Ver%20A%20Oct.2024.pdf"
)

def oligos():
    return [
        f"Published CID precursor (25-nt random CID): 5′-{CID_PRECURSOR}-3′",
        f"MOSTA CID precursor (with an additional N): 5′-{MOSTA_CID_PRECURSOR}-3′",
        f"fixed oligo (5′ phosphate): 5′-{FIXED_LIGATION_OLIGO}-3′",
        f"CID/fixed-oligo splint: 5′-{CID_SPLINT}-3′",
        f"UMI/poly(dT) capture oligo (5′ phosphate): 5′-{CAPTURE_OLIGO}-3′",
        f"Stereo-seq TSO: 5′-{TSO}-3′",
        f"cDNA PCR primer: 5′-{CDNA_PCR_PRIMER}-3′",
        f"library F (5′ phosphate; final C and A phosphorothioated): 5′-/5phos/CTGCTGACGTACTGAGAGG*C*A-3′",
        f"library R: 5′-{LIBRARY_R}-3′",
        f"library splint: 5′-{LIBRARY_SPLINT}-3′",
        f"published read 1 primer: 5′-{READ1}-3′",
        f"published read 2 primer: 5′-{READ2}-3′",
        f"published MDA primer: 5′-{MDA_PRIMER}-3′",
        f"DNB library F (5′ phosphate): 5′-/5phos/{DNB_F}-3′",
        f"DNB library R: 5′-{DNB_R}-3′",
        f"CID sequencing primer: 5′-{CID_SEQ_PRIMER}-3′",
    ]


def _oligo1_segments():
    """DNB library oligo1 split at source-printed primer and splint sites."""
    i=CID_PRECURSOR.index(CID_SEQ_PRIMER)
    j=i+len(CID_SEQ_PRIMER)
    return [Segment("DNB library F site", CID_PRECURSOR[:len(DNB_F)]),
            Segment("spacer (Cell TTGAA; preprint/MOSTA TTGNAA)", CID_PRECURSOR[len(DNB_F):i]),
            Segment("CID sequencing-primer site", CID_PRECURSOR[i:j]),
            Segment("25-nt CID", "N"*25, "cbc", placeholder=True, feature=SPATIAL),
            Segment("oligo1 3′ handle", CID_PRECURSOR[j+25:-12]),
            Segment("oligo1 splint-paired terminus", CID_PRECURSOR[-12:])]


def _oligo2_segments():
    return [Segment("oligo2 splint-paired head", FIXED_LIGATION_OLIGO[:12]),
            Segment("oligo2 fixed sequence", FIXED_LIGATION_OLIGO[12:-len(DNB_R)]),
            Segment("DNB library R site", FIXED_LIGATION_OLIGO[-len(DNB_R):])]


def chip_ligation_geometry():
    sc=Scene()
    sc.strand("DNB library oligo1",_oligo1_segments(),label="random-CID oligo1")
    sc.anneal("splint oligo1",[Segment("splint oligo2-pairing half", CID_SPLINT[:12]),
                               Segment("splint oligo1-pairing half", CID_SPLINT[12:])],
              to="DNB library oligo1",pair=("splint oligo1-pairing half","oligo1 splint-paired terminus"),
              unpaired=("splint oligo2-pairing half",),label="splint oligo1")
    sc.anneal("DNB library oligo2",_oligo2_segments(),to="splint oligo1",
              pair=("oligo2 splint-paired head","splint oligo2-pairing half"),label="5′-phosphorylated oligo2",mod5="/5Phos/")
    sc.ligation_end("DNB library oligo1","oligo1 splint-paired terminus",kind="splinted",polarity="3-prime",
                    owner="substrate",text="oligo1 3′ end on splint")
    sc.ligation_end("DNB library oligo2","oligo2 splint-paired head",kind="splinted",polarity="5-prime",
                    owner="adapter",text="5′-phosphorylated oligo2 end on splint")
    return AdapterLigationGeometry.known("splinted",sc,statement=(
        "Cell STAR Methods 'Generation of Stereo-seq chips' and Key Resources Table print oligo1, "
        "5′-phosphorylated oligo2 and splint oligo1; the splint halves pair the oligo1 3′ end and oligo2 5′ end."))


def chip_linear_template():
    return Construct(_oligo1_segments()+_oligo2_segments(),name="linear ligated CID template (oligo1–oligo2)")


def chip_circle_reference():
    """Derive a conditional chip circle from the source phosphorylated PCR strand."""
    strand = Construct([replace(part, inferred=True) for part in chip_linear_template()],
                       name="Selected phosphorylated CID PCR strand")
    return circularize_ssdna(strand, five_prime_phosphate=True)


def cid_repeat_view(circle, *, show_primer=False):
    """Show the repeat order without assigning the native RCA start or copy count."""
    unit = complement_segments(circle.linear.segments)
    repeat = tuple(replace(part, name="previous repeat " + part.name) for part in unit)
    scene = Scene()
    scene.strand("CID DNB repeat", (*repeat, *unit),
                 label="INFERRED adjacent complementary traversals, shown from an arbitrary start",
                 repeat_template=True)
    scene.junction("CID DNB repeat", repeat[-1].name, unit[0].name, "Copied circle closure")
    if show_primer:
        primer = Segment("Published CID sequencing primer", CID_SEQ_PRIMER)
        site = "CID sequencing-primer site'"
        scene.anneal("CID read primer", [primer], to="CID DNB repeat",
                     pair=(primer.name, site), label="Conditional CID read primer contact")
        bound = scene.strands["CID read primer"]
        cid_end = scene.strands["CID DNB repeat"].span("25-nt CID'")[1]
        if not bound.rev or cid_end != bound.span(primer.name)[0]:
            raise ValueError("The CID read primer must extend into the adjoining CID")
        scene.mark_repeat_read("CID DNB repeat", "CID read primer", 25, "SE25 CID interval")
    return scene


def sequencing_circle_reference(capture_parts, *, splint=LIBRARY_SPLINT,
                                forward=LIBRARY_F, reverse=LIBRARY_R):
    """Check the printed splint against the phosphorylated library-F strand."""
    primer_site, cid, handle, mid = capture_parts
    if primer_site.top != READ1 or not primer_site.top.startswith(forward):
        raise ValueError("Library F must reconstruct the beginning of the captured Read 1 site")
    f_tip = Segment("library F 5′ end", forward[:12], inferred=True)
    r_tip = Segment("copied library R 3′ end", revcomp(reverse[:11]), inferred=True)
    reference = Construct([
        f_tip,
        Segment("rest of library F", forward[12:], inferred=True),
        Segment("retained Read 1 site suffix", primer_site.top[len(forward):], inferred=True),
        cid, handle, mid,
        Segment("variable spatial-library insert", "[variable spatial-library insert]",
                placeholder=True, inferred=True),
        Segment("copied Tn5 mosaic end", ME_RC, "me", inferred=True,
                note="from the inferred Library R + mosaic-end loading duplex"),
        Segment("rest of copied library R", revcomp(reverse[11:]), inferred=True),
        r_tip,
    ], name="Inferred phosphorylated F-strand library reference")
    ready = Scene()
    ready.strand("splint", [Segment("F pairing arm", splint[:12]),
                             Segment("R pairing arm", splint[12:])],
                 label="Published library splint")
    ready.anneal("F-strand start", [f_tip], to="splint",
                 pair=(f_tip.name, "F pairing arm"), mod5="phosphate")
    ready.anneal("F-strand end", [r_tip], to="splint",
                 pair=(r_tip.name, "R pairing arm"), mod3="OH")
    ready.note("splint", "Both windows come from the same representative library strand. "
                         "The variable insert lies outside this local view.")
    return ready, circularize_ssdna(reference, five_prime_phosphate=True)



def capture_oligo():
    return Construct([Segment("capture handle", CAPTURE_OLIGO[:15]),
                      Segment("molecular identifier", "N" * 10, "umi", placeholder=True,
                              feature=UMI_FEATURE),
                      Segment("poly(dT)V; short-oligo source", "T" * 21 + "V", placeholder=True)],
                     name="Short phosphorylated capture oligo; not the full CID construct")


def capture_surface_product(hybrid, seated_capture):
    """Retain the source CID and actual capture oligo in one product reference."""
    repeat = hybrid.strands["CID DNB repeat"].segs
    cid_copy, = (part for part in repeat if part.name == "25-nt CID'")
    cid, = complement_segments((cid_copy,))
    cid = replace(cid, name="25-nt CID")
    prefix = Segment("CID sequencing-primer interval", CID_SEQ_PRIMER, inferred=True)
    capture_parts = seated_capture.strands["short capture oligo"].segs
    view = Scene()
    view.strand("selected capture probe", (prefix, cid, *capture_parts),
                label="INFERRED — CID-to-capture ligation product")
    view.junction("selected capture probe", cid.name, capture_parts[0].name,
                  "INFERRED — selected CID–capture junction")
    return view


def expression_repeat(circle, *, show_read1=False):
    """Trace the retained library arms through complementary circle copying."""
    parts = complement_segments(circle.linear.segments)
    adjacent = replace(parts[0], name="Start of the adjacent complementary unit")
    view = Scene()
    view.strand("expression DNB", [role("preceding repeat context"), *parts, adjacent,
                                     role("continuing repeat context")],
                label="Conditional complementary copy of the F-initiated circle",
                repeat_template=True)
    view.junction("expression DNB", parts[-1].name, adjacent.name, "Copied circle closure")
    if show_read1:
        suffix = Segment("Read 1 primer 3′ suffix", READ1[len(LIBRARY_F):])
        view.anneal("Read 1 primer", [Segment("Read 1 primer 5′ region", LIBRARY_F), suffix],
                    to="expression DNB", pair=(suffix.name, "retained Read 1 site suffix'"),
                    label="Published Read 1 primer at its candidate expression contact")
        view.arrow("Read 1 primer", "Candidate Read 1 entry")
        view.mark_repeat_read("expression DNB", "Read 1 primer", 50, "Read 1: CID 1–25, dark 26–40, MID 41–50",
                              uncalled=tuple(range(26, 41)))
    return view


def expression_mda_reference(circle):
    """Check the printed MDA order on the complementary product from RCA."""
    repeat = complement_segments(circle.linear.segments)
    r_arm = "".join(part.top for part in repeat[:2])
    site = revcomp(MDA_PRIMER)
    if r_arm[2:] != site or site in circle.linear.top():
        raise ValueError("The expression MDA primer must match the complementary R-derived arm")
    site_part = Segment("MDA contact on the copied R arm", site)
    view = Scene()
    view.strand("Repeat window", [Segment("R arm upstream of the contact", r_arm[:2]), site_part],
                label="Local window on the inferred expression DNB copy", mod5="…", mod3="…")
    primer = Segment("Printed MDA primer", MDA_PRIMER)
    view.anneal("MDA primer", [primer], to="Repeat window", pair=(primer.name, site_part.name),
                label="Candidate second-strand primer")
    view.arrow("MDA primer", "Candidate second-strand extension")
    return view


def expression_read2_match(circle):
    """Check the known compact circle and its copy without assigning insert bases."""
    strand = circle.linear.top()
    site = revcomp(READ2)
    return any(site in sequence + sequence[:len(site) - 1]
               for sequence in (strand, revcomp(strand)))


def chip_seam_read2_reference():
    """Locate the original printed oligo on the distinct chip circle."""
    chip = chip_linear_template().top()
    start = (chip * 2).find(READ2)
    if not 0 <= start < len(chip) < start + len(READ2):
        raise ValueError("The published Read 2 order must span the chip seam in this reference")
    after_seal = start + len(READ2) - len(chip)
    site = Segment("Copied chip circle seal", revcomp(chip[start:] + chip[:after_seal]))
    primer = Segment("Published Read 2 order", READ2)
    view = Scene()
    view.strand("Chip seam", [site], label="Inferred complementary chip repeat at its closure")
    view.anneal("Printed oligo", [primer], to="Chip seam", pair=(primer.name, site.name))
    return view


def tagmentation_duplex_reference():
    """The BGI patent's named related stock, not an assignment to the Cell study."""
    arm = Segment("Library R interval", LIBRARY_R)
    mosaic = Segment("Mosaic end", ME)
    partner = Segment("Complementary mosaic end", ME_RC)
    view = Scene()
    view.strand("Transfer strand", [arm, mosaic], label="Patent SEQ ID 19")
    view.anneal("Short strand", [partner], to="Transfer strand",
                pair=(partner.name, mosaic.name), mod5="phosphate", label="Patent SEQ ID 20")
    return view


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    oligo1 = g.input("dnb_oligo1", "DNB library oligo1 (25-nt random CID)", MaterialKind.OLIGO,
                     state=Construct(_oligo1_segments(), name="DNB library oligo1"), primary=True)
    oligo2 = g.input("dnb_oligo2", "DNB library oligo2 (5′ phosphate)", MaterialKind.ADAPTER,
                     state=Construct(_oligo2_segments(), name="DNB library oligo2"))
    splint = g.input("dnb_splint", "Splint oligo1", MaterialKind.OLIGO,
                     state=Construct([Segment("splint oligo1", CID_SPLINT)], name="splint oligo1"))
    chip_ligase = g.input("chip_ligase", "T4 DNA ligase (NEB), 37 °C 2 h", MaterialKind.CATALYST)
    chip_ligation_buffer = g.input("chip_ligation_buffer", "T4 DNA ligation buffer",
                                   MaterialKind.CONDITION, source=SOURCE)
    linear_cid = g.product("linear_cid", "Splint-ligated linear CID template", MaterialKind.MOLECULAR,
                           state=chip_linear_template())
    g.react("ligate_cid_oligos", "Splint-ligate oligo1 to oligo2", StepKind.LIGATION,
            ((oligo1, InputRole.TEMPLATE), (oligo2, InputRole.STRUCTURAL), (splint, InputRole.STRUCTURAL),
             (chip_ligase, InputRole.CATALYST), (chip_ligation_buffer, InputRole.CONDITION)),
            (linear_cid,), geometry=chip_ligation_geometry())
    chip_beads = g.input("chip_ampure", "AMPure XP beads (Vazyme N411-03)", MaterialKind.SELECTION)
    clean_cid = g.product("clean_cid", "Bead-purified ligation product", MaterialKind.MOLECULAR,
                          state=linear_cid.state)
    chip_waste = g.product("chip_ligation_waste", "Material excluded by bead cleanup", MaterialKind.WASTE)
    g.react("purify_cid", "Purify the ligation with AMPure XP beads", StepKind.CLEANUP,
            ((linear_cid, InputRole.TEMPLATE), (chip_beads, InputRole.SELECTION)), (clean_cid, chip_waste))
    g.discard(chip_waste, "Source-reported AMPure purification; excluded species are not assigned.")
    dnb_f = g.input("dnb_f", "DNB library F (5′ phosphate)", MaterialKind.OLIGO,
                    state=Construct([Segment("DNB library F", DNB_F)], name="DNB library F"))
    dnb_r = g.input("dnb_r", "DNB library R", MaterialKind.OLIGO,
                    state=Construct([Segment("DNB library R", DNB_R)], name="DNB library R"))
    chip_pol = g.input("chip_pcr_polymerase", "PCR polymerase for the 12-cycle CID PCR; not named in Methods", MaterialKind.CATALYST)
    amplified_cid = g.product("amplified_cid", "Amplified CID template (12 cycles) before bead cleanup", MaterialKind.MOLECULAR,
                              state=chip_linear_template())
    g.react("amplify_cid", "PCR-amplify the CID template (12 cycles)", StepKind.PCR,
            ((clean_cid, InputRole.TEMPLATE), (dnb_f, InputRole.STRUCTURAL), (dnb_r, InputRole.STRUCTURAL),
             (chip_pol, InputRole.CATALYST)), (amplified_cid,),
            geometry=PCRGeometry.exact(clean_cid.state, PCRPrimer("DNB library F", DNB_F, anneal_nt=len(DNB_F)),
                                       PCRPrimer("DNB library R", DNB_R, anneal_nt=len(DNB_R)),
                                       statement="Key Resources Table DNB library F/R match the oligo1 5′ end and the oligo2 3′ end; Methods give 12 cycles and AMPure cleanup. The primer pairing to these printed oligos is computed."))
    cid_pcr_beads = g.input("cid_pcr_beads", "AMPure XP for the separate post-PCR cleanup",
                            MaterialKind.SELECTION)
    chip_input = g.product("chip_rca_preparation", "Recovered CID PCR product",
                           MaterialKind.MOLECULAR, state=amplified_cid.state)
    chip_pcr_waste = g.product("chip_pcr_waste", "Removed post-PCR material", MaterialKind.WASTE)
    g.react("purify_cid_pcr", "Purify the amplified CID template before DNB production",
            StepKind.CLEANUP, ((amplified_cid, InputRole.TEMPLATE),
                               (cid_pcr_beads, InputRole.SELECTION)),
            (chip_input, chip_pcr_waste))
    g.discard(chip_pcr_waste, "Outside the recovered amplification product.")
    chip_reference = chip_circle_reference()
    chip_circle = g.product("chip_circles", "Inferred circular CID template class",
                            MaterialKind.MOLECULAR, inferred=True,
                            state=chip_reference.rows("INFERRED — circle from the phosphorylated PCR strand"),
                            chemical_state=chip_reference)
    closure = g.input("chip_circle_reagents", "CID circle-closing ligase (inferred role; the MGI DNBSEQ-Tx manual revision used is not identified)",
                      MaterialKind.CATALYST, inferred=True)
    g.react("close_chip_template", "INFERRED — prepare circular CID templates for RCA",
            StepKind.CIRCULARIZATION, ((chip_input, InputRole.TEMPLATE), (closure, InputRole.CATALYST)),
            (chip_circle,), geometry=CircularizationGeometry.unavailable(
                "The phosphorylated DNB library F primer supplies one eligible PCR strand. "
                "The source does not establish the selected strand, closure splint or historical reagents."))
    polymerase = g.input("chip_rca_polymerase", "Polymerase role for chip DNB production",
                         MaterialKind.CATALYST)
    chip_dnbs = g.product("chip_dnbs", "CID-bearing DNA nanoballs before array loading",
                          MaterialKind.MOLECULAR, inferred=True, state=cid_repeat_view(chip_reference))
    g.react("make_chip_dnbs", "Generate CID DNA nanoballs by rolling-circle amplification",
            StepKind.EXTENSION, ((chip_circle, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)),
            (chip_dnbs,))
    patterned = g.product("patterned_dnb", "CID DNBs loaded on the patterned chip", MaterialKind.MOLECULAR,
                          state=chip_dnbs.state, inferred=True)
    g.react("load_chip_dnbs", "Load the CID DNA nanoballs onto the patterned chip",
            StepKind.GENERIC, ((chip_dnbs, InputRole.TEMPLATE),), (patterned,), changes_molecule=False)
    cid_primer = g.input("cid_seq_primer", "CID sequencing primer", MaterialKind.OLIGO,
                         state=Construct([Segment("CID sequencing primer", CID_SEQ_PRIMER)], name="CID sequencing primer"))
    dnb_view = patterned.state
    dnb = g.product("decoded_dnb", "CID-decoded DNB array (SE25), split into chips", MaterialKind.MOLECULAR,
                    state=dnb_view)
    g.react("decode_cid", "Decode CIDs by SE25 sequencing from the CID primer", StepKind.HYBRIDIZATION,
            ((patterned, InputRole.TEMPLATE), (cid_primer, InputRole.STRUCTURAL)), (dnb,),
            reason="Methods: single-end SE25 on DNBSEQ-Tx with the CID sequencing primer, whose 3′ end abuts the 25-nt CID in oligo1; duplicated CIDs at non-adjacent spots are filtered computationally.")
    g.annotate(DetailView(patterned.id, "INFERRED — local CID read primer on a copied repeat",
                          "The published primer pairs to the complementary repeat and its 3′ end faces the CID. "
                          "The historical RCA primer, native strand selection and surface register remain open.",
                          state=cid_repeat_view(chip_reference, show_primer=True)))
    capture_view = Scene()
    capture_view.strand("short capture oligo", list(capture_oligo()), mod5="p")
    capture_view.mark("short capture oligo", "capture handle", "Capture oligo 5′ phosphate")
    capture = g.input("capture_extension", "Short phosphorylated capture oligo", MaterialKind.ADAPTER,
                      state=capture_view)
    hybridized_view = Scene()
    hybridized_view.strand("CID DNB repeat", dnb.state.strands["CID DNB repeat"].segs,
                           label="Retained decoded DNB; exposed nick register unresolved",
                           repeat_template=True)
    capture_parts = capture.state.strands["short capture oligo"].segs
    hybridized_view.strand("associated capture oligo", capture_parts, mod5="p",
                           label="Associated capture oligo; pairing position unresolved")
    hybridized_view.mark("associated capture oligo", "capture handle", "Carried 5′ phosphate")
    hybridized = g.product(
        "hybridized_capture", "Decoded DNB with a local capture-oligo association",
        MaterialKind.MOLECULAR, state=hybridized_view,
    )
    local_handle = capture_parts[0]
    published_cid_and_tail = _oligo1_segments()[-3:]
    after_cid = "".join(part.top for part in published_cid_and_tail[1:])
    paired_window = Segment("copied capture handle region",
                            revcomp(after_cid[:len(local_handle)]), inferred=True)
    cid_copy, = complement_segments(published_cid_and_tail[:1])
    capture_reference = Scene()
    capture_reference.strand("local complementary DNB repeat", (paired_window, cid_copy),
                             label="INFERRED — local copied DNB interval")
    capture_reference.anneal("associated capture primer", capture_parts,
                             to="local complementary DNB repeat",
                             pair=(local_handle.name, paired_window.name), mod5="p",
                             label="Source-printed capture oligo over the conditional copy")
    cid_start = capture_reference.strands["local complementary DNB repeat"].span(cid_copy.name)[0]
    donor_end = capture_reference.strands["associated capture primer"].span(local_handle.name)[1]
    if donor_end != cid_start:
        raise ValueError("The reference capture oligo must seat its phosphate beside the CID")
    capture_reference.mark("associated capture primer", local_handle.name, "Known 5′ phosphate on the donor")
    seated_capture = g.product(
        "seated_capture_oligo", "The 5′-phosphorylated capture oligo already in the hybrid",
        MaterialKind.ADAPTER, state=capture_view, source=SOURCE,
    )
    g.react("hybridize_capture", "Hybridize the capture oligo to decoded DNBs",
            StepKind.HYBRIDIZATION,
            ((dnb, InputRole.TEMPLATE), (capture, InputRole.STRUCTURAL)),
            (hybridized, seated_capture),
            reason="Cell STAR Methods place hybridization before adding ligase. The structural "
                   "component labels the oligo already in this mixture.")
    g.declare_reviewed_scope((seated_capture.id,), SOURCE)
    ligase = g.input("surface_ligase", "T4 DNA ligase", MaterialKind.CATALYST)
    surface_conditions = g.input("surface_ligation_conditions", "T4 DNA ligation buffer and PEG2000",
                                 MaterialKind.CONDITION, source=SOURCE)
    surface = g.product("capture_surface", "CID–MID–poly(dT) capture array", MaterialKind.MOLECULAR,
                        state=capture_surface_product(hybridized.state, seated_capture.state),
                        inferred=True, source=SOURCE)
    g.react("extend_surface", "Ligate capture oligo to decoded DNB", StepKind.LIGATION,
            ((hybridized, InputRole.TEMPLATE), (seated_capture, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST), (surface_conditions, InputRole.CONDITION)),
            (surface,), geometry=AdapterLigationGeometry.unavailable(
                "The template is the surface-associated hybrid before sealing. The capture oligo "
                "supplies its 5′ phosphate from the prior hybridization, with no second oligo addition. "
                "The exposed surface strand and occupied nick "
                "register remain open.", hybridized.state, seated_capture.state))
    g.annotate(DetailView("extend_surface", "INFERRED — local capture-oligo contact",
                          "The capture 5′ handle matches the oligo1 interval immediately after the CID. "
                          "The complementary repeat can seat the incoming oligo adjacent to the CID. "
                          "The actual DNB accepting strand, 3′ hydroxyl and seal remain unresolved.",
                          state=capture_reference))
    rna = g.input("tissue_rna", "Polyadenylated RNA of a methanol-fixed 10-µm cryosection", MaterialKind.MOLECULAR)
    pepsin = g.input("pepsin", "0.1% pepsin in 0.01 M HCl, 37 °C 12 min", MaterialKind.CONDITION)
    probe_parts = surface.state.strands["selected capture probe"].segs
    capture_view = Scene()
    capture_view.strand("selected capture probe", probe_parts, label="Surface-bound capture probe")
    capture_view.strand("tissue RNA", [Segment("poly(A) RNA with unassigned pairing register",
                                                  "[captured RNA]", placeholder=True)],
                        label="Associated transcript; capture register unresolved")
    captured = g.product("captured", "Surface-hybridized tissue RNA", MaterialKind.MOLECULAR,
                         state=capture_view)
    primer = g.product("capture_primer_role", "Capture primer already present on the decoded surface",
                       MaterialKind.OLIGO, state=Construct(probe_parts))
    g.react("capture_rna", "Permeabilize with pepsin; released RNA hybridizes to surface poly(dT)", StepKind.HYBRIDIZATION,
            ((surface, InputRole.TEMPLATE), (rna, InputRole.STRUCTURAL), (pepsin, InputRole.CONDITION)),
            (captured, primer))
    rt = g.input("reverse_transcriptase", "SuperScript II", MaterialKind.CATALYST)
    tso_view = Scene()
    tso_view.strand("template switch oligo", [
        Segment("TSO DNA handle", CDNA_PCR_PRIMER),
        Segment("source modified terminal G residues", "/rG//rG//iXNA_G/",
                placeholder=True, length_bp=3, note="Literal source modification tokens; not an unmodified DNA GGG tail"),
    ])
    tso = g.input("tso", "TSO; source terminal rG/rG/iXNA_G", MaterialKind.OLIGO, state=tso_view)
    first_view = Scene()
    first_view.strand("chip first strand", [*probe_parts,
        Segment("copied transcript interval", "[cDNA]", placeholder=True)],
        label="INFERRED — selected capture-primer extension")
    cdna = g.product("cdna", "Surface-primed cDNA in the same RT mixture", MaterialKind.MOLECULAR,
                     state=first_view, inferred=True)
    carried_tso = g.product("carried_tso", "Previously added template switch oligo in the RT mixture",
                            MaterialKind.OLIGO, state=tso.state)
    carried_rt = g.product("carried_rt", "SuperScript II activity from the same RT mixture",
                           MaterialKind.CATALYST)
    g.react("reverse_transcribe", "Reverse-transcribe captured RNA in the TSO-containing mixture",
            StepKind.REVERSE_TRANSCRIPTION,
            ((captured, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (tso, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
            (cdna, carried_tso, carried_rt))
    switch_parts = [
        *cdna.state.strands["chip first strand"].segs,
        Segment("Variable template-switch boundary", "[switch boundary]", placeholder=True),
        Segment("copied TSO DNA handle", revcomp(CDNA_PCR_PRIMER), inferred=True),
    ]
    switched_view = Scene()
    switched_view.strand("chip cDNA", switch_parts,
                         label="INFERRED — selected CID–MID cDNA with copied TSO handle")
    switched = g.product("switched", "Template-switched cDNA", MaterialKind.MOLECULAR,
                         state=switched_view, inferred=True)
    g.react("template_switch", "Template switch with the published TSO", StepKind.TEMPLATE_SWITCHING,
            ((cdna, InputRole.TEMPLATE), (carried_tso, InputRole.STRUCTURAL), (carried_rt, InputRole.CATALYST)), (switched,))
    removal = g.input("tissue_removal", "Source tissue-removal buffer", MaterialKind.CONDITION)
    cleaned = g.product("cleaned", "Washed cDNA-containing chip", MaterialKind.MOLECULAR,
                        state=switched.state, inferred=True)
    tissue_waste = g.product("tissue_waste", "Removed tissue and wash material", MaterialKind.WASTE)
    g.react("remove_tissue", "Remove tissue and wash the cDNA-containing chip", StepKind.CLEANUP,
            ((switched, InputRole.TEMPLATE), (removal, InputRole.CONDITION)), (cleaned, tissue_waste))
    g.discard(tissue_waste, "Reported tissue-removal and wash steps.")
    exo = g.input("exo1", "Exonuclease I", MaterialKind.CATALYST)
    exo_treated = g.product("exo_treated_chip", "Exonuclease-I-treated chip and digestion products",
                            MaterialKind.MOLECULAR, state=cleaned.state)
    g.react("exo_treatment", "Treat the chip with Exonuclease I", StepKind.DIGESTION,
            ((cleaned, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (exo_treated,))
    ssc = g.input("post_exo_ssc", "0.1× SSC chip wash", MaterialKind.CONDITION)
    processed = g.product("processed", "Washed chip after Exonuclease I treatment",
                          MaterialKind.MOLECULAR, state=exo_treated.state)
    digest = g.product("digest", "Removed post-Exonuclease I wash material", MaterialKind.WASTE)
    g.react("post_exo_wash", "Wash the treated chip once with SSC", StepKind.CLEANUP,
            ((exo_treated, InputRole.TEMPLATE), (ssc, InputRole.CONDITION)), (processed, digest))
    g.discard(digest, "Removed by the wash; exact molecular composition remains open.")
    primer = g.input("cdna_primer", "Published cDNA PCR primer", MaterialKind.OLIGO,
                     state=Construct([Segment("cDNA PCR primer", CDNA_PCR_PRIMER)]))
    kapa = g.input("kapa", "KAPA HiFi HotStart ReadyMix polymerase", MaterialKind.CATALYST)
    template = Construct(processed.state.strands["chip cDNA"].segs, name="Washed chip cDNA")
    first_copy = PrimerExtension(template, primer.state, len(CDNA_PCR_PRIMER),
                                 "The published primer copies the selected cDNA from its TSO handle.")
    daughter = first_copy.product()
    amplified_view = Scene()
    amplified_view.strand("template", template.segments, label="Selected template-switched cDNA")
    amplified_view.anneal("daughter", daughter.segments, to="template",
                          pair=(primer.state.segments[0].name, "copied TSO DNA handle"),
                          unpaired=tuple(part.name for part in daughter if part.placeholder),
                          label="INFERRED — product of the supported first PCR contact")
    amplified = g.product("amplified", "Amplified spatial cDNA", MaterialKind.MOLECULAR,
                          state=amplified_view, inferred=True)
    g.react("amplify", "Amplify with the cDNA PCR primer", StepKind.PCR,
            ((processed, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (kapa, InputRole.CATALYST)),
            (amplified,), geometry=StrandPCRGeometry(
                processed.state,
                (PCRStrandContact("chip cDNA", primer.id, primer.state,
                                  len(CDNA_PCR_PRIMER)),),
                "The published primer pairs to the copied TSO DNA handle of the selected "
                "washed chip cDNA. Native occupancy and contacts on subsequent copies "
                "remain unresolved.", symmetric_species=True))
    qc = g.product("cdna_qc_aliquot", "Amplified cDNA aliquot for Qubit", MaterialKind.QC,
                   state=amplified.state, inferred=True)
    stock = g.product("measured_cdna_stock", "Amplified cDNA stock after Qubit allocation",
                      MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
    g.react("allocate_cdna_qc", "Allocate a cDNA aliquot for concentration measurement",
            StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (qc, stock), changes_molecule=False)
    reagent = g.input("qubit_assay", "Qubit dsDNA assay", MaterialKind.CONDITION)
    qc_used = g.product("cdna_qc_spent", "Spent amplified-cDNA assay aliquot", MaterialKind.QC)
    concentration = g.product("cdna_concentration", "Measured amplified cDNA concentration",
                              MaterialKind.CONDITION)
    g.react("measure_cdna", "Measure the amplified cDNA concentration with Qubit", StepKind.GENERIC,
            ((qc, InputRole.TEMPLATE), (reagent, InputRole.CONDITION)), (qc_used, concentration),
            changes_molecule=False)
    g.mark_terminal(Terminal(qc_used.id, Disposition.QC, "Analytical material outside the library."))
    tagment_input = g.product("tagment_input", "Amplified cDNA selected for tagmentation", MaterialKind.MOLECULAR,
                             state=stock.state, inferred=True)
    reserve = g.product("untagmented_stock", "Amplified cDNA outside the selected input",
                        MaterialKind.MOLECULAR, state=stock.state, inferred=True)
    tagment_amount = g.input("tagmentation_amount", "20 ng amplified cDNA input", MaterialKind.CONDITION,
                             source="Chen et al. 2022 STAR Methods, Library construction and sequencing, p. e4")
    g.declare_reviewed_scope((tagment_amount.id,), "Chen et al. 2022 STAR Methods, Library construction and sequencing, p. e4")
    g.react("allocate_tagmentation", "Select the measured cDNA input for tagmentation",
            StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                             (tagment_amount, InputRole.CONDITION)),
            (tagment_input, reserve), changes_molecule=False)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Amount and fate of any reserve are unassigned."))
    tn5 = g.input("tn5", "In-house Tn5 transposase", MaterialKind.CATALYST)
    loaded = g.input("loaded_adapter",
                     "Tn5 loading duplex: Library R + mosaic end (inferred from BGI patent SEQ ID 19/20; "
                     "the Cell Methods name only in-house Tn5)", MaterialKind.ADAPTER,
                     state=tagmentation_duplex_reference(), inferred=True)
    retained_capture = tuple(tagment_input.state.strands["template"].segs[:4])
    fragmented_view = Construct([*retained_capture,
                                 Segment("retained transcript fragment to the Tn5 cut",
                                         "[transcript fragment]", placeholder=True)],
                                name="Candidate identifier-bearing class of fragmented cDNA")
    fragmented = g.product("fragmented", "Tn5-fragmented spatial cDNA", MaterialKind.MOLECULAR,
                           state=fragmented_view, inferred=True)
    g.react("fragment", "Fragment amplified cDNA with in-house Tn5", StepKind.TAGMENTATION,
            ((tagment_input, InputRole.TEMPLATE), (loaded, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)), (fragmented,))
    g.annotate(DetailView("fragment", "Compatible Tn5 loading duplex",
                          "BGI patent Example 2 pairs a phosphorylated 19-base mosaic complement "
                          "with a transfer strand containing the published library R arm. "
                          "The Cell Methods name only in-house Tn5; the model uses this duplex as the "
                          "inferred loaded adapter because published Library R must prime from it.",
                          state=tagmentation_duplex_reference()))
    sds = g.input("sds", "SDS stop with gentle mixing at 37 °C for 5 min", MaterialKind.CONDITION)
    stopped = g.product("stopped", "Stopped fragmentation reaction", MaterialKind.MOLECULAR,
                        state=fragmented.state)
    g.react("stop", "Stop fragmentation with SDS", StepKind.QUENCHING,
            ((fragmented, InputRole.TEMPLATE), (sds, InputRole.CONDITION)), (stopped,))
    library_source = "Chen et al. 2022 STAR Methods, Library construction and sequencing, p. e5"
    fragment_aliquot = g.product("library_pcr_aliquot", "Stopped fragments for library PCR",
                                 MaterialKind.MOLECULAR, state=stopped.state)
    reserve = g.product("fragment_reserve", "Stopped fragments outside the PCR aliquot",
                        MaterialKind.MOLECULAR, state=stopped.state)
    aliquot_volume = g.input("library_pcr_aliquot_volume", "25 µL stopped fragmentation product",
                             MaterialKind.CONDITION, source=library_source)
    g.declare_reviewed_scope((aliquot_volume.id,), library_source)
    g.react("allocate_library_pcr", "Transfer the specified stopped-fragment aliquot",
            StepKind.SPLIT, ((stopped, InputRole.TEMPLATE), (aliquot_volume, InputRole.CONDITION)),
            (fragment_aliquot, reserve),
            changes_molecule=False, source=library_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             "Quantity and fate of any remaining stopped reaction are unassigned."))
    g.declare_reviewed_scope(("allocate_library_pcr",), library_source)
    forward_scene = Scene()
    forward_scene.strand("Library F", [Segment("Library F", LIBRARY_F)],
                         mod5="p", label="Library F; source order ends G*C*A")
    forward_scene.note("Library F", "The two terminal asterisks mark phosphorothioate linkages.")
    forward = g.input("library_f", "Library F; 5′ phosphate and two terminal phosphorothioates",
                      MaterialKind.OLIGO, state=forward_scene)
    reverse = g.input("library_r", "Library R", MaterialKind.OLIGO,
                      state=Construct([Segment("library R", LIBRARY_R)]))
    splint_stock = g.input("library_splint", "Published sequencing-library splint",
                           MaterialKind.OLIGO,
                           state=Construct([Segment("library splint", LIBRARY_SPLINT)]))
    closure_scene, circle_reference = sequencing_circle_reference(
        retained_capture, splint=splint_stock.state.top(),
        forward=forward.state.strands["Library F"].segs[0].top,
        reverse=reverse.state.top())
    linear_reference = Scene()
    linear_reference.strand("F-strand PCR reference", circle_reference.linear.segments,
                            mod5="p", label="INFERRED — F-initiated PCR strand before closure")
    library_mix = g.input("library_kapa", "KAPA HiFi HotStart ReadyMix for library PCR",
                          MaterialKind.MOLECULAR, source=library_source)
    library_enzyme = g.product("library_kapa_enzyme", "Polymerase supplied by the library PCR ReadyMix",
                               MaterialKind.CATALYST)
    library_reagents = g.product("library_kapa_reagents", "Other components of that same ReadyMix",
                                 MaterialKind.MOLECULAR)
    g.react("library_mix_inventory", "Track the co-present ReadyMix contributions",
            StepKind.GENERIC, ((library_mix, InputRole.TEMPLATE),),
            (library_enzyme, library_reagents), changes_molecule=False, source=library_source)
    water = g.input("library_water", "Nuclease-free water added to the library PCR",
                    MaterialKind.CONDITION, source=library_source)
    program = g.input("library_program", "95 °C for 5 min, then 13 cycles of 98 °C for 20 s, 58 °C for 20 s and "
                      "72 °C for 30 s, then 72 °C for 5 min",
                      MaterialKind.CONDITION, source=library_source)
    g.declare_reviewed_scope((library_mix.id, "library_mix_inventory", water.id, program.id),
                             library_source)
    linear = g.product("linear", "Amplified linear platform-library product", MaterialKind.MOLECULAR,
                       state=linear_reference, inferred=True, source=library_source)
    companions = g.product("library_pcr_companions", "Input fragments and other PCR companions",
                           MaterialKind.MOLECULAR,state=fragment_aliquot.state)
    g.react("library_pcr", "Amplify with the published library primers", StepKind.PCR,
            ((fragment_aliquot, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (library_enzyme, InputRole.CATALYST),
             (library_reagents, InputRole.STRUCTURAL), (water, InputRole.CONDITION),
             (program, InputRole.CONDITION)), (linear, companions),
            geometry=PCRGeometry.single_contact(
                fragment_aliquot.state, PCRPrimer("Stereo-seq Library F", LIBRARY_F, len(LIBRARY_F)),
                strand="bottom",
                statement="Library F matches the start of the captured Read 1 site and pairs with the "
                          "complementary strand of the capture-bearing fragment. That complementary "
                          "strand carries the transferred Tn5 adapter (inferred Library R + mosaic end) "
                          "at its 5′ end, so the Library R contact forms only on the Library F copy, "
                          "drawn after PCR."))
    beads = g.input("cleanup_beads", "AMPure XP beads (0.6× and 0.15×)", MaterialKind.SELECTION)
    purified = g.product("purified", "Recovered amplified linear library for DNB preparation",
                         MaterialKind.MOLECULAR, state=linear.state)
    cleanup_waste = g.product("cleanup_waste", "Material excluded by bead cleanup", MaterialKind.WASTE)
    g.react("cleanup_library", "Purify the amplified library with beads", StepKind.CLEANUP,
            ((linear, InputRole.TEMPLATE), (companions, InputRole.TEMPLATE),
             (beads, InputRole.SELECTION)), (purified, cleanup_waste))
    g.discard(cleanup_waste, "Source-reported AMPure cleanup; no exact excluded molecular species assigned.")
    closure_ligase = g.input("library_closure_ligase",
                             "DNA ligase for splinted closure (not named by the Cell Methods or the MOSTA protocol)",
                             MaterialKind.CATALYST, inferred=True)
    circle = g.product("library_circle", "Inferred closed F-strand library class",
                       MaterialKind.MOLECULAR, inferred=True,
                       state=circle_reference.rows("INFERRED — library 3′ end joined to F 5′ end"),
                       chemical_state=circle_reference)
    other_library = g.product("other_library_classes", "Co-carried library material with unassigned topology",
                              MaterialKind.MOLECULAR)
    g.react("close_library", "INFERRED — close the F-strand library reference on its splint",
            StepKind.CIRCULARIZATION, ((purified, InputRole.TEMPLATE),
                                       (splint_stock, InputRole.STRUCTURAL),
                                       (closure_ligase, InputRole.CATALYST)), (circle, other_library),
            geometry=CircularizationGeometry.known("splinted single-strand ligation",
                statement="Both terminal windows of the phosphorylated F-strand reference "
                          "pair to the printed sequencing-library splint."))
    g.annotate(DetailView(purified.id, "INFERRED — sequencing-library terminal pairing",
                          "The oligo table supports the two sides of one candidate nick. "
                          "Native strand selection remains open.", state=closure_scene))
    dnbs = g.product("sequencing_dnbs", "Reported expression-library DNBs",
                     MaterialKind.MOLECULAR, state=expression_repeat(circle_reference),
                     inferred=True, source=library_source)
    dnb_source = "Chen et al. 2022 STAR Methods lines 1719–1725, expression-library DNB generation"
    dnb_polymerase = g.input("dnb_polymerase", "Polymerase activity for transcript-library DNB generation",
                             MaterialKind.CATALYST, source=dnb_source)
    rca_primer = g.input("expression_rca_primer", "Native RCA initiation reagent; order and site open",
                         MaterialKind.OLIGO, inferred=True, source=dnb_source)
    g.react("form_dnbs", "Copy the circular library into expression-library DNBs", StepKind.EXTENSION,
            ((circle, InputRole.TEMPLATE), (other_library, InputRole.TEMPLATE),
             (rca_primer, InputRole.STRUCTURAL), (dnb_polymerase, InputRole.CATALYST)), (dnbs,),
            source=dnb_source,
            reason="The source establishes the purified-library-to-DNB handoff. The repeat shows "
                   "one complementary product of the F-initiated candidate circle. Native RCA "
                   "initiation, enzyme and strand selection remain unresolved.")
    g.declare_reviewed_scope((dnb_polymerase.id, rca_primer.id), dnb_source)
    sequencer = g.input("sequencing_platform", f"Expression acquisition on {EXPRESSION_INSTRUMENT} "
                        f"for the matched {EXPRESSION_SECTION} example", MaterialKind.CONDITION)
    library = g.product("library", "Transcript-library DNB preparation for sequencing",
                        MaterialKind.LIBRARY, state=dnbs.state)
    g.react("handoff_sequencing_dnbs", "Transfer the transcript-library DNB preparation to DNBSEQ-Tx",
            StepKind.GENERIC, ((dnbs, InputRole.TEMPLATE), (sequencer, InputRole.CONDITION)),
            (library,), changes_molecule=False)
    g.declare_reviewed_scope((sequencer.id, "handoff_sequencing_dnbs"),
                             SOURCE + " STAR Methods and Table S1; exact CNSA CNP0001543 "
                             "experiment table, paired run " + EXPRESSION_RUN + ".")
    g.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "extract", "Read 2": "include"},
        limitation=SEQUENCING_ENDING,
    ))
    g.declare_reviewed_scope((
        "dnb_oligo1", "dnb_oligo2", "dnb_splint", "chip_ligase", "chip_ligation_buffer", "ligate_cid_oligos", "chip_ampure", "purify_cid",
        "dnb_f", "dnb_r", "chip_pcr_polymerase", "amplify_cid", "cid_pcr_beads", "purify_cid_pcr",
        "chip_circle_reagents", "close_chip_template", "chip_rca_polymerase", "make_chip_dnbs",
        "load_chip_dnbs", "cid_seq_primer", "decode_cid",
        "pepsin", "decoded_dnb", "capture_extension", "hybridize_capture",
        "surface_ligase", "surface_ligation_conditions", "extend_surface",
        "tissue_rna", "capture_rna", "capture_primer_role", "reverse_transcriptase", "reverse_transcribe",
        "carried_tso", "carried_rt",
        "tso", "template_switch", "tissue_removal", "remove_tissue", "exo1", "exo_treatment", "post_exo_ssc", "post_exo_wash",
        "cdna_primer", "kapa", "amplify", "allocate_cdna_qc", "qubit_assay", "measure_cdna", "allocate_tagmentation", "tn5", "loaded_adapter", "fragment", "sds", "stop",
        "library_f", "library_r", "library_pcr", "cleanup_beads", "cleanup_library", "library_splint", "library_closure_ligase", "close_library", "form_dnbs", "library"), SOURCE)
    return g.require_publishable()
