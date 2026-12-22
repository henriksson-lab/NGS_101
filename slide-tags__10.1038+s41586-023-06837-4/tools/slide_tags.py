"""Slide-tags molecular model."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, complement, complement_segments, feature,revcomp
seg=Segment
import illumina as il
import nextera as nx
import seqprimers as sp
from tagmentation import loaded_tn5_adapter
from protocol_graph import (
    DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind,
    ProtocolGraph, SequencingPlan, StepKind, Terminal,
)
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene

TITLE="Slide-tags — spatial barcodes transferred to intact nuclei"
NOTES="01_slide-tags.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41586-023-06837-4">Russell et al., <i>Nature</i> (2024)</a>.'
SUMMARY="Photocleaved oligos from a sequenced bead array diffuse into overlying tissue nuclei; 10x single-nucleus RNA or Multiome processing then links spatial tags to each nucleus barcode."
CAVEAT="The published TAGS/SLAC transfer logic and separate 3′ v3.1 and Multiome branches are shown. Tn5 tagmentation belongs only to Multiome. The cited 10x CG000317 Rev C and CG000338 Rev F guides print fixed gel-bead scaffolds and library structures; variable cell barcodes, UMIs and puck barcodes remain placeholders here. The <a href=\"https://github.com/broadchenf/Slide-tags/blob/main/cell_barcode_matcher.R\">author parser</a> reads a 16-base cell barcode and 12-base feature UMI from its cell-barcode FASTQ input, and reconstructs a 14-base puck barcode from positions 1–8 and 27–32 of its spatial FASTQ input. The generic script uses inconsistent mate names across import and processing. The SLAC archive fields are shown separately with candidate contents. Derived from the printed TAGS oligo, the published CG000317 3′ feature-library shell and the Supplementary Methods statement that TAGS spatial libraries were prepared as Cell Surface Protein libraries: Read 2 reads the puck J8 block (cycles 1–8), the printed 18-nt linker (9–26) and the J7 block (27–33). The parser uses cycles 1–8 and 27–32, so of the 15 printed <code>J</code> positions it omits the seventh J7 base. The 3′ TAGS array library and mouse hippocampus SLAC spatial library are separate. The SLAC outer arms follow the P5-TruSeq Hybrid and eight-index-base STAG_P70X_NEX family in the inventor continuation. The STAG_P701_NEX indexed member and the occupied sequencing contacts remain open. The printed custom Multiome PCR primers establish the physical outer ends in the recovered spatial-tag preparation. The cell-to-puck capture junction and read-entry positions remain open. <b>Published discrepancy:</b> the main article Methods (PDF p. 10; PMC10764288 Methods) print <code>TTT_PC_zCCGG...</code> for the SLAC bead oligo, while the published Supplementary Methods section 1.3 print <code>TTT_PC_GCCGG...</code>. The sequence below uses the published supplement's base-only form because <code>z</code> is not a defined nucleotide; its intended meaning in the main article remains uncertain. The <a href=\"https://doi.org/10.1038/s41587-020-0739-1\">cited Slide-seqV2 Methods</a> define <code>J</code> as a split-pool bead barcode base and also print a no-<code>z</code> SLAC precursor."
CELL=feature("slidetags_cell","cell_barcode","whitelist",whitelist="10x Chromium bead barcode")
SPATIAL=feature("slidetags_spatial","spatial_barcode","whitelist",whitelist="sequenced Slide-tags puck")
UMI=feature("slidetags_umi","umi","random")
I5=feature("slidetags_i5","sample_index","unknown")
I7=feature("slidetags_i7","sample_index","unknown")
RNA_HANDLE = "CTACACGACGCTCTTCCGATCT"


def gex_insert():
    return Construct([
        Segment("Bead Read 1 handle", RNA_HANDLE, "r1"),
        Segment("Cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL),
        Segment("RNA UMI", "N" * 12, "umi", placeholder=True, feature=UMI),
        Segment("poly(dT)30", "T" * 30),
        Segment("VN anchor", "VN", placeholder=True),
        Segment("Transcript cDNA insert", "X" * 24, placeholder=True),
    ], name="Bead-derived GEX fragment")


def indexed_gex_model(name):
    """Fixed GEX arrangement from the two study-cited 10x guide revisions."""
    return Construct([
        Segment("P5", il.P5, "p5"),
        Segment("i5 index", "N" * 10, "cbc", placeholder=True, feature=I5),
        Segment("TruSeq Read 1 arm", il.TRUSEQ_READ1, "r1"),
        *gex_insert().segments[1:],
        Segment("A-tailing junction", "A", inferred=True),
        Segment("Read 2 and index-priming arm", il.INDEX1_PRIMER, "r2"),
        Segment("i7 index complement", "N" * 10, "cbc", placeholder=True, feature=I7),
        Segment("P7 complement", il.P7_RC, "p7"),
    ], name=name)


RNA = indexed_gex_model("Slide-tags 3′ v3.1 GEX library")
SLAC_RNA = indexed_gex_model("Slide-tags SLAC-brain GEX library")
MULTI_RNA = indexed_gex_model("Slide-tags Multiome GEX library")
RNA_P = MULTI_RNA_P = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
# CG000338 Rev F (the Multiome revision the Supplementary Methods 1.5 name),
# Appendix p. 81: ATAC gel-bead oligo and final ATAC library. The 16-base GEM
# barcode and 8-base spacer sit between P5 and the Read 1N (S5 + ME) arm and are
# read by the 24-cycle i5 read (Rev F Sequencing); the only sample index is i7 (N8).
MULTIOME_SPACER="CGCGTCTG"
ATAC_I7=feature("slidetags_atac_i7","sample_index","unknown",
                note="CG000338 Rev F Sample Index N (i7:8); the index set is not printed")
def multiome_atac_library():
    lib=Construct([
        seg("P5",il.P5,"p5"),
        seg("10x cell barcode","C"*16,"cbc",placeholder=True,feature=CELL),
        seg("10x spacer",MULTIOME_SPACER),
        seg("Read 1N S5 arm",nx.S5,"s5"),
        seg("left mosaic end",nx.ME,"me"),
        seg("accessible chromatin","X"*40,placeholder=True),
        seg("right mosaic end reverse complement",nx.ME_RC,"me"),
        seg("Read 2N S7 arm reverse complement",nx.S7_RC,"s7"),
        seg("i7 sample index","I"*8,"cbc",placeholder=True,feature=ATAC_I7),
        seg("P7 reverse complement",il.P7_RC,"p7"),
    ],name="Slide-tags Multiome ATAC library")
    primers=tuple(sp.NEXTERA[k] for k in ("R1","I1","I2","R2"))
    if problems:=sp.verify(lib,primers,required_roles=tuple(p.role for p in primers)):
        raise ValueError("Slide-tags Multiome ATAC library: "+"; ".join(problems))
    return lib,primers
ATAC,ATAC_P=multiome_atac_library()
def bead_primer(name,handle,three_prime):
    """10x gel-bead primer printed as <handle>-N16-N12-<3' end> in the cited guides."""
    return Construct([seg("bead handle",handle,"r1"),
                      seg("cell barcode","N"*16,"cbc",placeholder=True,feature=CELL),
                      seg("UMI","N"*12,"umi",placeholder=True,feature=UMI),
                      *three_prime],name=name)
def phosphorothioate_primer(name,bases,ps_bonds):
    """Custom PCR primer; the last ps_bonds linkages are printed phosphorothioates."""
    return Construct([seg(name,bases,note=f"{ps_bonds} 3'-terminal phosphorothioate linkages (printed *)")],name=name)
STAG_IP7_A1="CAAGCAGAAGACGGCATACGAGATATTTACCGCAGTGACTGGAGTTCAGACGTGT"   # MOESM1 line 89
P5_STAG_IP5_A1="AATGATACGGCGACCACCGAGATCTACACGACAATAAAGACACTCTTTCCCTACACGACGCTC"  # MOESM1 line 89
# Published TAGS bead oligo (Supplementary Methods 1.3, MOESM1 line 73):
# 5'-TTT-PC-<TruSeq Read 2 arm>-J8-<linker>-J7-N7-VV-<capture complement>-3'.
TAGS_R2_ARM="GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
TAGS_LINKER="TCTTCAGCGTTCCCGAGA"
TAGS_CAPTURE_COMPLEMENT="GCTTTAAGGCCGGTCCTAGCAA"
TAGS_OLIGO=TAGS_R2_ARM+"J"*8+TAGS_LINKER+"J"*7+"N"*7+"VV"+TAGS_CAPTURE_COMPLEMENT
SLAC_SPLINT_PRINTED_3_TO_5="CTGTGTACCCGCCTCGAAACGATTGC"  # MOESM1 line 70
SLAC_UPSTREAM = "GCCGGTAATACGACTCACTATAGGG"
SLAC_TRUSEQ_HANDLE = "CTACACGACGCTCTTCCGATCT"
SLAC_PUCK_3_END = "GCTCGGACACATGGGCG"
SLAC_FB1 = "GAGCTTTGCTAACGGTCGAGGCTTTAAGGCCGGTCCTAGCAA"
SLAC_SOURCE = "Russell et al., published Supplementary Methods §§1.3 and 1.5; CG000317 Rev C Appendix p. 71."
SLAC_US_PATENT = 'https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/20250340864'
SLAC_PCR_REFERENCE = ('Russell et al., Supplementary Methods §1.5 and US20250340864A1 Fig. 2C. '
                      'The figure prints the P5-TruSeq Hybrid and the STAG_P70X_NEX family with N8.')
SLAC_P5_HYBRID = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
# Fig. 2C prints the STAG family 3′→5′ with narrow I-shaped glyphs, read as T
# in these two fixed intervals because the full arms match Nextera Read 1 and P7.
SLAC_STAG_3_TO_5_CONTACT = 'GACAGAGAAIAIGIGIAGACIGCGACGGCIGCI'.replace('I', 'T')
SLAC_STAG_3_TO_5_P7 = 'IAGAGCAIACGGCAGAAGACGAAC'.replace('I', 'T')
SLAC_STAG_FAMILY = Construct((
    seg('STAG P7', SLAC_STAG_3_TO_5_P7[::-1], 'p7', inferred=True),
    seg('STAG i7', 'N' * 8, 'cbc', feature=I7, placeholder=True),
    seg('STAG Nextera arm', SLAC_STAG_3_TO_5_CONTACT[::-1], 'r1', inferred=True),
), name='Figure 2C STAG_P70X_NEX primer family')
CAPTURE_SEQUENCE_1="TTGCTAGGACCGGCCTTAAAGC"  # CG000317 Rev C Appendix p. 71
# CG000317 Rev C p. 71 and CG000338 Rev F p. 81 print the same RNA scaffold.
GEM_RNA_PRIMER=bead_primer("10x 3′ v3.1 / Multiome RNA gel-bead primer",RNA_HANDLE,
                           (seg("oligo(dT)30","T"*30),seg("anchor","VN",placeholder=True)))
GEM_FEATURE_PRIMER=bead_primer("10x 3′ v3.1 feature-barcode gel-bead primer","GTCAGATGTGTATAAGAGACAG",
                               (seg("Capture Sequence 1",CAPTURE_SEQUENCE_1,"tso"),))
if revcomp(TAGS_CAPTURE_COMPLEMENT)!=CAPTURE_SEQUENCE_1:
    raise ValueError("TAGS 3' end must be complementary to 10x Capture Sequence 1")
if "A"+il.INDEX1_PRIMER!=revcomp(TAGS_R2_ARM):
    raise ValueError("TAGS 5' arm must yield the TruSeq Read 2/Index 1 arm")
def feature_tag_library():
    # CG000317 Rev C Appendix pp. 71-72 establishes the 3' v3.1 feature-library
    # shell; Supplementary Methods 1.5 says TAGS-array spatial libraries were
    # prepared as Cell Surface Protein libraries. The payload between Capture
    # Sequence 1 and the Read 2 arm is the reverse complement of the published
    # TAGS oligo (derived), so Read 2 reads J8, the 18-nt linker, then J7.
    lib=Construct([
        seg("P5",il.P5,"p5"),
        seg("sample index i5","J"*10,"cbc",placeholder=True,feature=I5),
        seg("Nextera Read 1N",nx.READ1_PRIMER,"r1"),
        seg("cell barcode","C"*16,"cbc",placeholder=True,feature=CELL),
        seg("feature UMI","U"*12,"umi",placeholder=True,feature=UMI),
        seg("Capture Sequence 1",CAPTURE_SEQUENCE_1,"tso"),
        seg("puck VV complement","BB",placeholder=True),
        seg("puck mixed-base N7 complement","N"*7,placeholder=True),
        seg("puck J7 base 7 (Read 2 cycle 33; unused by author parser)","S",
            "cbc",placeholder=True,feature=SPATIAL),
        seg("puck J7 bases 1-6 (Read 2 cycles 27-32)","S"*6,"cbc",placeholder=True,feature=SPATIAL),
        seg("puck linker complement",revcomp(TAGS_LINKER)),
        seg("puck J8 (Read 2 cycles 1-8)","S"*8,"cbc",placeholder=True,feature=SPATIAL),
        seg("Read 2 leading A","A","r2"),
        seg("Index 1 / Read 2 arm",il.INDEX1_PRIMER,"r2"),
        seg("sample index i7 reverse complement","I"*10,"cbc",placeholder=True,feature=I7),
        seg("P7 reverse complement",il.P7_RC,"p7"),
    ],name="Slide-tags 3′ TAGS spatial-tag library")
    primers=(sp.NEXTERA["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
    return lib,primers
TAG,TAG_P=feature_tag_library()
FINAL_LIBRARIES=(
 ("RNA library (3′ branch)",RNA,RNA_P,"10x 3′ v3.1 gene-expression library from tagged nuclei.","The droplet cell barcode and UMI identify each transcript."),
 ("RNA library (Multiome branch)",MULTI_RNA,MULTI_RNA_P,"10x Multiome gene-expression library from tagged nuclei.","The droplet cell barcode and UMI identify each transcript."),
 ("ATAC library (Multiome branch)",ATAC,ATAC_P,"CG000338 Rev F Appendix p. 81 ATAC library from the same spatially tagged nuclei: P5, 16-base GEM barcode and 8-base spacer precede the Read 1N arm; the guide reference identifies a physical8-base sample index, without assigning study index acquisition.","Read 1N and Read 2N read the accessible fragment; the guide reference assigns24cycles to spacer+GEMbarcode, but this does not establish study index acquisition."),
 ("Spatial-tag library (3′ branch, TAGS arrays)",TAG,TAG_P,"CG000317 Cell Surface Protein library shell with the reverse complement of the published TAGS puck oligo between Capture Sequence 1 and the Read 2 arm (derived).","The 10x guide specifies a 12-base feature UMI. Author code reconstructs a 14-base puck barcode from Read 2 cycles 1–8 (J8) and 27–32 (first six J7 bases)."),
)
READ_LENGTHS={"RNA library (3′ branch)":{},"RNA library (Multiome branch)":{},"ATAC library (Multiome branch)":{},"Spatial-tag library":{}}

def oligos():
 return [
  "<b>SLAC ligated-design bead oligo (Supplementary Methods 1.3)</b> — 5′-TTT_PC_GCCGGTAATACGACTCACTATAGGGCTACACGACGCTCTTCCGATCTJJJJJJJJTCTTCAGCGTTCCCGAGAJJJJJJJNNNNNNNVVGCTCGGACACATGGGCG-3′ (main article instead prints <code>TTT_PC_zCCGG...</code>; see discrepancy above)",
  "<b>Direct-synthesis TAGS puck oligo</b> — 5′-TTT-PC-"+TAGS_OLIGO+"-3′ (PC: photocleavable linker; J: split-pool bead barcode base, defined in cited Slide-seqV2 Methods)",
  "<b>SLAC 10x FB1 extension</b> — 5′-GAGCTTTGCTAACGGTCGAGGCTTTAAGGCCGGTCCTAGCAA-3′",
  "<b>SLAC splint</b> — 5′-"+SLAC_SPLINT_PRINTED_3_TO_5[::-1]+"-3′ (source prints it 3′→5′ as "+SLAC_SPLINT_PRINTED_3_TO_5+")",
  "<b>SLAC P5-TruSeq Hybrid, Fig. 2C</b> — 5′-"+SLAC_P5_HYBRID+"-3′",
  "<b>SLAC STAG_P70X_NEX family, inferred from Fig. 2C</b> — 5′-"+SLAC_STAG_3_TO_5_P7[::-1]+
  "-[8-base i7]-"+SLAC_STAG_3_TO_5_CONTACT[::-1]+"-3′ (P701 index bases unassigned)",
  "<b>Poly(A) puck oligo</b> — 5′-TTT-PC-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTJJJJJJJJTCTTCAGCGTTCCCGAGAJJJJJJJNNNNNNNVVA30-3′",
  "<b>10x 3′ v3.1 RNA gel-bead primer (CG000317 Rev C, p. 71)</b> — 5′-CTACACGACGCTCTTCCGATCT-N16-N12-T30VN-3′",
  "<b>10x 3′ v3.1 feature-barcode gel-bead primer (CG000317 Rev C, p. 71)</b> — 5′-GTCAGATGTGTATAAGAGACAG-N16-N12-TTGCTAGGACCGGCCTTAAAGC-3′",
  "<b>10x Multiome ATAC gel-bead primer (CG000338 Rev F, p. 81)</b> — 5′-AATGATACGGCGACCACCGAGATCTACAC-N16-CGCGTCTG-3′",
  "<b>Multiome spatial-tag spike-in</b> — 5′-GTGACTGGAGTTCAGACGT-3′",
  "<b>Multiome spatial-tag P7 primer</b> — 5′-CAAGCAGAAGACGGCATACGAGATATTTACCGCAGTGACTGGAGTTCAGACGT*G*T-3′ (*: phosphorothioate linkage)",
  "<b>Multiome spatial-tag P5 primer</b> — 5′-AATGATACGGCGACCACCGAGATCTACACGACAATAAAGACACTCTTTCCCTACACGACGC*T*C-3′ (*: phosphorothioate linkage)",
 ]

MULTI_TAG_PCR_SOURCE = "Russell et al., Nature version of record, Multiomic library preparation; Supplementary Methods §1.5"
MULTI_TAG = Construct([
    seg("P5", P5_STAG_IP5_A1[:len(il.P5)], "p5"),
    seg("i5", P5_STAG_IP5_A1[len(il.P5):len(il.P5) + 10], "cbc", feature=feature("slidetags_multi_spatial_i5", "sample_index", "fixed")),
    seg("P5-primer inner interval", P5_STAG_IP5_A1[len(il.P5) + 10:], "r1"),
    role("Cell and spatial barcode region; order and capture junction unassigned"),
    seg("P7-primer inner interval (complement)", revcomp(STAG_IP7_A1[len(il.P7) + 10:]), "r2"),
    seg("i7 (complement)", revcomp(STAG_IP7_A1[len(il.P7):len(il.P7) + 10]), "cbc", feature=feature("slidetags_multi_spatial_i7", "sample_index", "fixed")),
    seg("P7 (complement)", revcomp(STAG_IP7_A1[:len(il.P7)]), "p7"),
], name="Multiome spatial-tag PCR product with source-defined ends")
SLAC_PUCK_INTERVAL = (
    Segment("SLAC puck J8", "N" * 8, "cbc", placeholder=True, feature=SPATIAL),
    Segment("SLAC puck linker", TAGS_LINKER),
    Segment("SLAC puck J7", "N" * 7, "cbc", placeholder=True, feature=SPATIAL),
    Segment("SLAC puck mixed N7", "N" * 7, placeholder=True),
    Segment("SLAC puck VV", "VV", placeholder=True, bottom="BB"),
)
def slac_puck_and_fb1():
    """Split the printed oligos at the unique register of the printed splint."""
    paired = complement(SLAC_SPLINT_PRINTED_3_TO_5)
    overlaps = [n for n in range(1, len(SLAC_PUCK_3_END) + 1)
                if 0 < len(paired) - n <= len(SLAC_FB1)
                and SLAC_PUCK_3_END[-n:] + SLAC_FB1[:len(paired) - n] == paired]
    if len(overlaps) != 1:
        raise ValueError("The printed SLAC splint must identify one puck–FB1 contact")
    puck_overlap, = overlaps
    fb1_overlap = len(paired) - puck_overlap
    capture = revcomp(CAPTURE_SEQUENCE_1)
    if not SLAC_FB1.endswith(capture):
        raise ValueError("The printed FB1 extension must expose the 10x feature capture complement")
    puck = (seg("SLAC upstream interval", SLAC_UPSTREAM),
            seg("SLAC TruSeq handle", SLAC_TRUSEQ_HANDLE, "r1"), *SLAC_PUCK_INTERVAL,
            seg("SLAC puck 3′ flank", SLAC_PUCK_3_END[:-puck_overlap]),
            seg("Puck splint contact", SLAC_PUCK_3_END[-puck_overlap:]))
    extension = (seg("FB1 splint contact", SLAC_FB1[:fb1_overlap]),
                 seg("FB1 internal sequence", SLAC_FB1[fb1_overlap:-len(capture)]),
                 seg("Capture Sequence 1 complement", capture, "tso"))
    return puck, extension


def slac_splinted():
    puck, extension = slac_puck_and_fb1()
    splint = (seg("FB1-side splint", revcomp(extension[0].top)),
              seg("Puck-side splint", revcomp(puck[-1].top)))
    scene = Scene()
    scene.strand("puck", puck, label="Printed SLAC puck oligo before extension")
    scene.anneal("splint", splint, to="puck", pair=(splint[1].name, puck[-1].name),
                 label="Printed splint spanning the join")
    scene.anneal("extension", extension, to="splint", pair=(extension[0].name, splint[0].name),
                 above=True, label="Printed FB1 extension")
    scene.ligation_end("extension", extension[0].name, kind="splinted", polarity="5-prime")
    return scene


def slac_first_copy():
    puck, extension = slac_puck_and_fb1()
    # Capture Sequence 1 is already on the gel-bead primer and is not copied twice.
    return (*GEM_FEATURE_PRIMER.segments, *complement_segments((*puck[1:], *extension[:-1])),
            role("Distal copy extent upstream of the puck handle remains open"))


def slac_capture_contact():
    puck, extension = slac_puck_and_fb1()
    scene = Scene()
    scene.strand("tag", (*puck, *extension), label="Inferred joined SLAC oligo")
    scene.anneal("gel_bead", GEM_FEATURE_PRIMER.segments, to="tag",
                 pair=("Capture Sequence 1", extension[-1].name), label="10x feature gel-bead primer")
    return scene


def slac_spatial_product():
    puck, extension = slac_puck_and_fb1()
    if not SLAC_P5_HYBRID.endswith(SLAC_TRUSEQ_HANDLE):
        raise ValueError('The P5 hybrid must retain its puck-side footprint')
    if (SLAC_STAG_FAMILY.segments[0].top != il.P7
            or SLAC_STAG_FAMILY.segments[-1].top != nx.READ1_PRIMER):
        raise ValueError('The inferred STAG arm transcription must match both fixed reference arms')
    copied_puck = tuple(replace(part, inferred=True) for part in (*puck[2:], *extension))
    gel_bead = tuple(replace(part, inferred=True) for part in GEM_FEATURE_PRIMER.segments[1:-1])
    return Construct((
        seg('P5', SLAC_P5_HYBRID[:len(il.P5)], 'p5'),
        seg('P5 downstream arm', SLAC_P5_HYBRID[len(il.P5):], 'r1'),
        *copied_puck, *complement_segments(gel_bead),
        *complement_segments(SLAC_STAG_FAMILY.segments),
    ), name='Figure-supported SLAC spatial library')


SLAC_TAG = slac_spatial_product()
SLAC_P5_PRIMER = Construct([seg('P5-TruSeq Hybrid', SLAC_P5_HYBRID, 'r1')])
SLAC_PRIMERS = (
    sp.custom('Read 1', 'Puck-side TruSeq contact', il.TRUSEQ_READ1, SLAC_PCR_REFERENCE),
    sp.custom('Read 2', 'Gel-bead-side Nextera contact', nx.READ1_PRIMER, SLAC_PCR_REFERENCE),
)
SLAC_ARCHIVE = DepositedReadLayout(
    "SRR26236607", (("SRA spot field 1 (I1 file present)", 8),
                    ("SRA spot field 2 (candidate spatial barcode)", 42),
                    ("SRA spot field 3 (candidate cell barcode and UMI)", 28)),
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=29847559&retmode=xml",
)
SLAC_CAPTION = "Figure-supported 252-base SLAC spatial library"
FINAL_LIBRARIES=(*FINAL_LIBRARIES,("RNA library (SLAC brain)",SLAC_RNA,RNA_P,"CG000317 Rev C 3′ GEX library for the separate SLAC brain experiment.","Executed read lengths and index members remain open."),("Spatial-tag library (Multiome branch)",MULTI_TAG,(),"Multiome spatial tags bounded by the published custom PCR primer orders.","The physical ends derive from the two printed primers. The puck design, capture junction and sequencing-primer entry remain open."))
SHOW_READ_CONTENT=False
RNA_TAG_RUN_SCOPE = (
    "The study reports NextSeq 1000 with a P2 100-cycle kit for RNA and spatial barcode libraries. "
    "Some libraries were resequenced on NovaSeq S Prime. The executed cycle masks and "
    "resequenced library members are unassigned."
)
ATAC_RUN_SCOPE = (
    "The Methods' NextSeq 1000 statement applies to RNA and spatial barcode libraries. "
    "The ATAC-specific instrument, index acquisition and cycle program are unassigned."
)
READ_SPECS = {
    heading: tuple(
        sp.read_spec(role, "unassigned", "Executed cycle allocation unassigned", "undetermined")
        for role in ("Read 1", "Read 2", "Index 1 (i7)", "Index 2 (i5)")
    )
    for heading, *_ in FINAL_LIBRARIES
}

PCR_PRIMER_EXCEPTIONS = {
    "tags_cdna_pcr": "CG000317 Rev C §2.2 specifies the premixed cDNA Primers 3′ v3.1 and "
                     "Feature cDNA Primers 3.1. Appendix p. 71 prints the amplified regions "
                     "but does not identify the individual ordered primers within these mixes.",
    "slac_cdna_pcr": "The SLAC samples follow the same CG000317 Rev C §2.2 cDNA preamplification. "
                     "The premix contents remain unassigned.",
    "multi_preamp": "CG000338 Rev F §4.1 specifies Pre-Amp Primers. The study also prints its "
                    "19-base spatial spike, modeled separately, and does not print the premix orders.",
    "multi_cdna_pcr": "CG000338 Rev F §6.1 supplies the cDNA Amplification Primers. Their individual "
                      "orders remain open despite the known gel-bead and finished-library sequences.",
}



def _tag_parts(design):
 if design=="tags":return [Segment("TAGS5′arm",TAGS_R2_ARM),Segment("puckJ8","N"*8,"cbc",placeholder=True,feature=SPATIAL),Segment("pucklinker",TAGS_LINKER),Segment("puckJ7","N"*7,"cbc",placeholder=True,feature=SPATIAL),Segment("mixedN7VV","N"*7+"VV",placeholder=True),Segment("capturecomplement",TAGS_CAPTURE_COMPLEMENT)]
 if design=="slac":return [part for strand in slac_puck_and_fb1() for part in strand]
 return [role("Multiome spatialpuck identity; design/width unassigned",molecular_feature=SPATIAL),role("native capture context unassigned")]


def mixed(design,stage):
 sc=Scene()
 sc.strand("RNA",[role("native nuclear RNA; fate through recovery unassigned")],label="independent RNA population")
 dna="transposed chromatin; donor/gap geometry unassigned" if design=="multi" else "genomic DNA; not a separateTapestri assay"
 sc.strand("DNA",[role(dna)],label="independent DNA population")
 if stage!="tissue":sc.strand("tag",_tag_parts(design),label="independent spatialtag molecules; ambient/residual fraction unassigned")
 if stage in ("rt","preamp","cdna_amp","native"):
  sc.strand("cDNA",[*GEM_RNA_PRIMER.segments,role("first-strand nuclear cDNA; native extent unassigned")],label="ssRT cDNA" if stage=="rt" else "native amplified cDNA population; full ends unassigned")
  if stage!="rt":sc.strand("cDNAopposite",[role("native complementary cDNA copies; terminal extent unassigned")],label="separate PCR-copy population")
  if design=="tags":
   upstream=_tag_parts(design)[:-1]
   feature_parts = [*GEM_FEATURE_PRIMER.segments,*complement_segments(upstream)]
   sc.strand("featurecopy",feature_parts,label="TAGS copy carrying the cell and puck codes")
   if stage != "rt":
    other = complement_segments(feature_parts)
    handle = feature_parts[0].name
    sc.anneal("feature opposite copy", other, to="featurecopy",
              pair=(handle + "'", handle),
              label="Guide-supported complementary TAGS preamplification product")

  elif design == "slac":
   copy = slac_first_copy()
   sc.strand("tagcopy", copy,
             label="Inferred feature-primer copy across the SLAC puck–FB1 join")
   if stage != "rt":
    other = complement_segments(copy)
    sc.anneal("SLAC opposite copy", other, to="tagcopy", pair=(other[-1].name, copy[0].name),
              unpaired=tuple(part.name for part in other if part.is_role_token()),
              label="Opposite strand of the short spatial cDNA in WO2024138050A1 Fig. 2B")
  else:sc.strand("tagcopy",[role("nucleus identity; native tagcopy arrangement unassigned",molecular_feature=CELL),role("spatialidentity; native product/junction unassigned",molecular_feature=SPATIAL)],label="native spatialcopy class; not a completed endpoint")
 return sc


def _clean(g,key,template,label,*,action=None):
 reagent=g.input(key+"_reagent",label,MaterialKind.SELECTION)
 keep=g.product(key+"_retained","source-recovered "+template.label,MaterialKind.MOLECULAR,state=template.state, chemical_state=template.chemical_state)
 waste=g.product(key+"_waste","physical non-retained fraction; composition unassigned",MaterialKind.WASTE)
 g.react(key,action or label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(keep,waste),changes_molecule=False)
 g.discard(waste,"Physical supernatant/washes or removedfraction; no species-specific complete depletion claimed.")
 return keep


def _pcr(g,key,template,state,label,forward=None,reverse=None,enzyme_label="10x kit PCR Amp Mix polymerase (enzyme identity not disclosed by 10x)", *, geometry=None, source=None):
 f=forward or g.input(key+"_forward","10x kit cDNA primer, first component (sequence not printed by 10x)",MaterialKind.OLIGO)
 r=reverse or g.input(key+"_reverse","10x kit cDNA primer, second component (sequence not printed by 10x)",MaterialKind.OLIGO)
 enzyme=g.input(key+"_polymerase",enzyme_label,MaterialKind.CATALYST)
 product=g.product(key+"_product",label+" products",MaterialKind.MOLECULAR,state=state)
 other=g.product(key+"_residual","co-carried RNA/other polymers; class-specific recovery unassigned",MaterialKind.MOLECULAR,state=template.state)
 g.react(key,label,StepKind.PCR,((template,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST)),(product,other),geometry=geometry or PCRGeometry.unavailable(template.state,reason="The template is the preceding mixed GEM material. 10x does not print the cDNA amplification primer sequences, so their contacts are not drawn; the amplified endpoint is shown separately."), source=source)
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"PCR eligibility is not physical modality purification; co-carriedclass fate remains unassigned."))
 return product


def _library(g,key,template,endpoint,primers=()):
 lib=g.product(key,"source-qualified sequencing endpoint",MaterialKind.LIBRARY,state=endpoint)
 g.react(key+"_retain","Retain source library for sequencing",StepKind.GENERIC,((template,InputRole.TEMPLATE),),(lib,),changes_molecule=False)
 run_scope = ATAC_RUN_SCOPE if endpoint is ATAC else RNA_TAG_RUN_SCOPE
 deposited = ()
 if endpoint is SLAC_TAG:
  deposited = (SLAC_ARCHIVE,)
  run_scope = ("The matching hippocampus sample lists a candidate spatial-tag run with "
               "fixed archived spot fields. The Figure 2C product has both fixed outer arms. "
               "Its STAG index member, occupied sequencing primers and submitted trimming remain open.")
 if endpoint is MULTI_TAG:
  run_scope = ("The printed primer orders establish both physical ends. The puck-copy "
               "junction and Read 1 and Read 2 entry points remain open. " + run_scope)
 g.sequence(lib, SequencingPlan(library=endpoint, primers=tuple(primers), acquisition="unspecified",
                               limitation=run_scope, deposited_reads=deposited))
 return lib


def _gex_ligate(g, prefix, selected, adapter_source):
 prepared = selected.chemical_state
 long_arm = Segment("PN-2000094 long Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True)
 stem = Segment("PN-2000094 short stem", il.STEM_COMPLEMENT, "r2", inferred=True)
 dt = Segment("adapter dT", "T", inferred=True)
 recipient = next(end for end in selected.state.overhangs if end.strand == "top")
 da = selected.state.strands[recipient.strand].segs[-1]
 donor = Scene()
 donor.strand("long", [long_arm], label="INFERRED PN-2000094 long strand")
 donor.anneal("short", [stem, dt], to="long", pair=(stem.name, long_arm.name),
              label="INFERRED PN-2000094 short strand")
 donor.ligation_end("short", dt.name, kind="cohesive", polarity="3-prime")
 adapter = g.input(prefix+"_adapter", "PN-2000094 GEX adapter", MaterialKind.ADAPTER,
                   state=donor, inferred=True, source=adapter_source)
 ready = deepcopy(adapter.state)
 ready.anneal("recipient", [da], to="short", pair=(da.name, dt.name), above=True,
              label="prepared GEX terminus")
 donor_end, = ready.overhangs
 ligase=g.input(prefix+"_ligase","native GEX ligation mix",MaterialKind.CATALYST)
 adapted_state = Scene()
 adapted_state.strand("adapted_fragment", [*prepared.insert.segments, da, long_arm],
                       label="INFERRED ligated GEX end; distal end outside the view")
 opposite = complement_segments(prepared.insert.segments)
 adapted_state.anneal("opposite", [stem, dt, *opposite], to="adapted_fragment",
                      pair=(stem.name, long_arm.name),
                      label="Guide-supported short arm joined to the opposing GEX strand")
 adapted_state.junction("adapted_fragment", da.name, long_arm.name)
 adapted_state.junction("opposite", dt.name, opposite[0].name)
 adapted_state.strand("other", [role("co-carried RNA/gDNA/short tags and other fragment classes")],
                       label="other molecular populations; recovery unassigned")
 adapted = g.product(prefix+"_adapted", "GEX fragments with representative ligated end",
                     MaterialKind.MOLECULAR, state=adapted_state, inferred=True, source=adapter_source)
 g.react(prefix+"_ligate", "Ligate PN-2000094 to the selected GEX fragment end",
         StepKind.LIGATION, ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                             (ligase, InputRole.CATALYST)), (adapted,),
         geometry=AdapterLigationGeometry.known(
             "cohesive", selected.state, ready, statement=adapter_source,
             contact_pairs=((donor_end, recipient),)))
 return adapted


def _index_pcr(g, key, template, output, label, source, *,
               strand, forward_arm, forward_nt, kit):
    """Amplify an indexed copy on the guide-matched opposite strand."""
    reverse_arm = il.TRUSEQ_READ2[:20]
    forward_order = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("i5 index", "N" * 10, "cbc", placeholder=True, feature=I5),
        Segment("Forward 3′ primer arm", forward_arm, "r1"),
    ], name=kit + " forward-primer family")
    reverse_order = Construct([
        Segment("P7", il.P7, "p7"),
        Segment("i7 index", "N" * 10, "cbc", placeholder=True, feature=I7),
        Segment("Reverse 3′ primer arm", reverse_arm, "r2"),
    ], name=kit + " reverse-primer family")
    forward = g.input(key + "_forward", forward_order.name, MaterialKind.OLIGO,
                      state=forward_order, inferred=True, source=source)
    reverse = g.input(key + "_reverse", reverse_order.name, MaterialKind.OLIGO,
                      state=reverse_order, inferred=True, source=source)
    geometry = StrandPCRGeometry(
        template.state, (PCRStrandContact(strand, reverse.id, reverse_order, len(reverse_arm)),),
        "The reverse stock binds the source-supported Read 2 arm of the retained copy.",
        template_id=template.id)
    first, = geometry.bindings()
    second = PrimerExtension(first.product(), forward_order, forward_nt,
                            "The forward stock binds the copied bead-side arm.")
    copied = second.product()
    # The guide reference uses different symbols for the same variable base windows.
    candidate_signature = tuple("-" * len(part) if part.placeholder else part.top for part in copied)
    guide_signature = tuple("-" * len(part) if part.placeholder else part.top for part in output)
    if "".join(candidate_signature) != "".join(guide_signature):
        raise ValueError(f"{key}: reciprocal primer copies disagree with the guide library")
    product = _pcr(g, key, template, output, label, forward, reverse,
                   geometry=geometry, source=source)
    g.annotate(DetailView(key, "Forward primer on the copied bead-side end",
                          second.statement, state=second))
    return product


def _gex_index_pcr(g, key, template, output, label, source):
    forward_arm = "ACACTCTTTCCCTACACGACGCTC"  # CG000317 Rev C Appendix p. 72
    overlap = max(
        length for length in range(1, len(RNA_HANDLE) + 1)
        if RNA_HANDLE.startswith(forward_arm[-length:])
    )
    return _index_pcr(g, key, template, output, label, source,
                      strand="adapted_fragment", forward_arm=forward_arm,
                      forward_nt=overlap, kit="Dual Index TT Set A")


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 routes={}
 sections=g.input("experiment_sections","collection of separate tissue sections allocated toTAGS3′,SLACbrain3′ andMultiomeexperiments; notsame nuclei processedthreeways",MaterialKind.BIOLOGICAL,primary=True)
 tissues={key:g.product(key+"_tissue","separate tissue section for "+key+" experiment",MaterialKind.BIOLOGICAL,state=mixed(key,"tissue")) for key in ("tags","slac","multi")}
 g.react("allocate_experiments","Represent separately allocated tissue sections forsource experimentvariants",StepKind.SPLIT,((sections,InputRole.TEMPLATE),),tuple(tissues.values()),changes_molecule=False)
 for design,exposure,diffusion in (("tags","365nm30s","7.5min"),("slac","365nm3min","5min"),("multi","design-specific365nmexposure unassigned","design-specificdiffusion unassigned")):
  tether = (seg("Bead-tethered 5′ TTT", "TTT"), role("Photocleavable tether"))
  array_sc=Scene();array_sc.strand("array",[*tether,*_tag_parts(design)],label=design+" array; Multiomepuckdesign unassigned" if design=="multi" else design+" published design")
  if design == "slac":
   puck, extension = slac_puck_and_fb1()
   assembled = slac_splinted()
   precursor = g.input("slac_puck_precursor", "Bead-bound SLAC oligo", MaterialKind.MOLECULAR,
                       state=Construct((*tether, *puck)), primary=True)
   fb1 = g.input("slac_fb1", "10x FB1 extension", MaterialKind.OLIGO, state=Construct(extension))
   splint = g.input("slac_splint", "SLAC ligation splint", MaterialKind.OLIGO, state=SLAC_SPLINT_PRINTED_3_TO_5[::-1])
   array = g.product("slac_array", "Mapped SLAC puck with inferred FB1 junction", MaterialKind.MOLECULAR,
                     state=array_sc)
   geometry = AdapterLigationGeometry.known(
       "splinted", assembled,
       statement="The printed splint pairs across 12 puck bases and 14 FB1 bases at the inferred join. "
                 "The selected source does not assign the native ligation-end modifications.")
   g.react("slac_join_fb1", "Join the 10x capture extension to the bead oligo",
           StepKind.LIGATION, ((precursor, InputRole.TEMPLATE), (fb1, InputRole.STRUCTURAL),
                               (splint, InputRole.STRUCTURAL)), (array,), geometry=geometry, source=SLAC_SOURCE)
   g.declare_reviewed_scope((precursor.id, fb1.id, splint.id, "slac_join_fb1"), SLAC_SOURCE)
  else:
   array=g.input(design+"_array","separate experiment: mapped "+design+" spatial array",MaterialKind.MOLECULAR,state=array_sc,primary=True)
  uv=g.input(design+"_uv",exposure+"; spatialdiffusion "+diffusion,MaterialKind.CONDITION)
  freed_sc=Scene();freed_sc.strand("tag",_tag_parts(design),label="released tags; cleavage-terminalchemistry unassigned")
  freed=g.product(design+"_freed","photoreleased spatialoligos",MaterialKind.MOLECULAR,state=freed_sc)
  remnant=g.product(design+"_array_remnant","post-cleavage bead/tether remnant",MaterialKind.MOLECULAR)
  g.react(design+"_photocleave", "Light releases spatial barcodes from the array",
          StepKind.CHEMICAL_CONVERSION, ((array, InputRole.TEMPLATE), (uv, InputRole.CONDITION)),
          (freed, remnant))
  g.mark_terminal(Terminal(remnant.id,Disposition.UNRESOLVED,"Arrayremnant not recovered as nuclear library substrate; disposal notassigned."))
  tissue=tissues[design]
  tagged=g.product(design+"_tagged","tagged tissue/nuclear mixture including possible free spatialtags",MaterialKind.MOLECULAR,state=mixed(design,"initial"))
  g.react(design+"_transfer", "Local spatial tags enter tissue nuclei", StepKind.BINDING,
          ((tissue, InputRole.TEMPLATE), (freed, InputRole.STRUCTURAL)), (tagged,))
  tube_a=g.product(design+"_tube_a","Tagged nuclear suspension in first recovery tube",
                   MaterialKind.MOLECULAR,state=tagged.state)
  tube_b=g.product(design+"_tube_b","Tagged nuclear suspension in second recovery tube",
                   MaterialKind.MOLECULAR,state=tagged.state)
  g.react(design+"_allocate_recovery_tubes","Divide the nuclear suspension between recovery tubes",
          StepKind.SPLIT,((tagged,InputRole.TEMPLATE),),(tube_a,tube_b),changes_molecule=False)
  pellet_a=_clean(g,design+"_pellet600",tube_a,"Recover first nuclear pellet and remove supernatant")
  pellet_b=_clean(g,design+"_pellet600_b",tube_b,"Recover second nuclear pellet and remove supernatant")
  pool=g.product(design+"_recovered_nuclear_pool","Pool of the resuspended nuclear pellets",
                 MaterialKind.MOLECULAR,state=tagged.state)
  g.react(design+"_pool_pellets","Combine the resuspended nuclei before filtration",
          StepKind.POOL,((pellet_a,InputRole.TEMPLATE),(pellet_b,InputRole.TEMPLATE)),(pool,),
          changes_molecule=False)
  recovered=_clean(g,design+"_filter40",pool,"40 µm filtration; retain filtrate and remove filter residue")
  g.declare_reviewed_scope(tuple(design+suffix for suffix in (
      "_allocate_recovery_tubes","_pellet600_b_reagent","_pellet600_b","_pool_pellets")),
      SOURCE + " Nuclei extraction Methods")
  dapi=g.input(design+"_dapi","DAPI staining",MaterialKind.CONDITION)
  stained=g.product(design+"_stained","DAPI-stained nuclear mixture",MaterialKind.MOLECULAR,state=recovered.state)
  g.react(design+"_stain","Stain isolated nuclei withDAPI",StepKind.GENERIC,((recovered,InputRole.TEMPLATE),(dapi,InputRole.CONDITION)),(stained,),changes_molecule=False)
  routes[design]=_clean(g,design+"_pellet200",stained,"200gpellet; physicalsupernatant removed")
 # Separate3′TAGS andSLAC experiments. NoRNA/tag separation precedesGEM/RT orcDNA amplification.
 for design in ("tags","slac"):
  partition=g.input(design+"_gem_condition","PN1000268 / CG000317RevC3′v3.1 GEMpartition",MaterialKind.CONDITION)
  gem=g.product(design+"_gem","mixed3′GEM contents",MaterialKind.MOLECULAR,state=mixed(design,"initial"))
  others=g.product(design+"_other_gems","other partition contents/recovery unassigned",MaterialKind.MOLECULAR)
  g.react(design+"_partition","Partition tagged nuclei into droplets with gel beads",StepKind.PARTITION,((routes[design],InputRole.TEMPLATE),(partition,InputRole.CONDITION)),(gem,others),changes_molecule=False)
  g.mark_terminal(Terminal(others.id,Disposition.UNRESOLVED,"Empty/noncalledGEMs are not a physically discarded molecularclass."))
  bead=g.input(design+"_rna_bead","historicalCG317RevC RNAbead scaffold reference",MaterialKind.OLIGO,state=GEM_RNA_PRIMER)
  feature=g.input(design+"_feature_bead","historicalCG317RevC featurebead scaffold reference",MaterialKind.OLIGO,state=GEM_FEATURE_PRIMER)
  rt=g.input(design+"_rt","native3′GEM RT/extension mix; identities unassigned",MaterialKind.CATALYST)
  copied=g.product(design+"_rt_mixture","mixedss nuclearcDNA/spatialcopy reaction",MaterialKind.MOLECULAR,state=mixed(design,"rt"))
  g.react(design+"_rt_capture", "RNA and spatial-tag copies acquire the droplet barcode",
          StepKind.REVERSE_TRANSCRIPTION,
          ((gem, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
           (feature, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (copied,))
  if design == "slac":
   g.annotate(DetailView("slac_rt_capture", "SLAC capture on the 10x feature primer",
                         "The joined FB1 extension supplies the exact 22-base Capture Sequence 1 complement.",
                         state=slac_capture_contact()))
  broken = _clean(g, design+"_gem_break", copied,
                  "CG000317 Rev C §2.1: break GEMs with Recovery Agent and remove the oil phase")
  recovered = _clean(g, design+"_gem_recovery", broken,
                     "CG000317 Rev C §2.1: recover aqueous GEM-RT products with Dynabeads MyOne SILANE")
  amplified=_pcr(g,design+"_cdna_pcr",recovered,mixed(design,"preamp"),
                 "Amplify the recovered cDNA and spatial copies", source="CG000317 Rev C §2.2")
  spri=g.input(design+"_spri","source3′SPRI separation at§2.3; native ratio unassigned",MaterialKind.SELECTION)
  cdna=g.product(design+"_cdna_fraction","retained cDNA-size fraction; class-specific purity unassigned",MaterialKind.MOLECULAR,state=amplified.state)
  short=g.product(design+"_tag_supernatant","retained short spatialcopy-containing SPRIsupernatant§2.3",MaterialKind.MOLECULAR,state=amplified.state)
  g.react(design+"_spri_split", "Long cDNA and short spatial tags enter distinct retained fractions",
          StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
          (cdna, short), changes_molecule=False)
  prefix = design+"_gex"
  end_prep = g.input(prefix+"_end_prep_mix", "CG000317 Rev C §3.1 Fragmentation Mix",
                     MaterialKind.CATALYST)
  insert = gex_insert()
  prep = EndPreparedDuplex(insert, five_prime_phosphate=False, three_prime_overhang="A",
                           overhang_inferred=False)
  tailed = g.product(prefix+"_end_prepared", "selected GEX fragment class after end prep",
                     MaterialKind.MOLECULAR, state=dA_tailed_scene(prep, label="prepared GEX fragment"), chemical_state=prep)
  g.react(prefix+"_end_prep", "Fragment cDNA, repair its ends and add dA",
          StepKind.END_REPAIR, ((cdna, InputRole.TEMPLATE), (end_prep, InputRole.CATALYST)),
          (tailed,), source="CG000317 Rev C §3.1")
  selected = _clean(g, prefix+"_fragment_spri", tailed, "CG000317 Rev C §3.2: double-sided SPRIselect",
                    action="Select the prepared cDNA fragment fraction")
  adapted = _gex_ligate(g, prefix, selected, "CG000317 Rev C §3.3 and Appendix p. 72")
  washed = _clean(g, prefix+"_post_ligation", adapted, "CG000317 Rev C §3.4: SPRIselect after ligation")
  rna_endpoint = RNA if design == "tags" else SLAC_RNA
  rna = _gex_index_pcr(g, prefix+"_index_pcr", washed, rna_endpoint,
                       "Add sample indexes to the RNA library by PCR",
                       "CG000317 Rev C §3.5 and Appendix p. 72, TT Set A and PN-2000094")
  rna = _clean(g, prefix+"_post_pcr", rna, "CG000317 Rev C §3.6: double-sided SPRIselect")
  _library(g, design+"_rna_library", rna, rna_endpoint, RNA_P)
  short=_clean(g,design+"_supernatant_cleanup",short,"Source cleaned spatialtag supernatant; nativecleanupimplementation unassigned")
  if design=="slac":
   amount=g.input("slac_input_amount","10µl cleaned§2.3supernatant",MaterialKind.CONDITION)
   chosen=g.product("slac_tag_input","10µl mixed spatialtag supernatant",MaterialKind.MOLECULAR,state=short.state)
   rest=g.product("slac_tag_rest","other supernatant outsidePCR aliquot",MaterialKind.MOLECULAR,state=short.state)
   g.react("slac_take", "Select the cleaned SLAC supernatant aliquot for PCR",
           StepKind.SAMPLING, ((short, InputRole.TEMPLATE), (amount, InputRole.CONDITION)),
           (chosen, rest), changes_molecule=False)
   g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,"Unfollowed supernatant; no physicaldiscard claimed."))
   f=g.input("slac_forward","P5-TruSeq Hybrid at the puck-side contact",MaterialKind.OLIGO,
             state=SLAC_P5_PRIMER, source=SLAC_PCR_REFERENCE)
   r=g.input("slac_reverse","STAG_P70X_NEX family with an eight-base index",
             MaterialKind.OLIGO,state=SLAC_STAG_FAMILY,inferred=True,source=SLAC_PCR_REFERENCE)
   geometry = StrandPCRGeometry(
       chosen.state,
       (PCRStrandContact("tagcopy", f.id, SLAC_P5_PRIMER, len(SLAC_TRUSEQ_HANDLE)),
        PCRStrandContact("SLAC opposite copy", r.id, SLAC_STAG_FAMILY, len(GEM_FEATURE_PRIMER.segments[0]))),
       "Figure 2C puts the two primers on opposite cDNA strands. The 22-base cDNA handle at "
       "each contact supports the inferred first-cycle geometry. The sample index member is open.",
       template_id=chosen.id)
   product=_pcr(g, "slac_tag_pcr", chosen, SLAC_TAG,
                "Amplify the short SLAC spatial copies with the named PCR primers",
                f, r, "NEBNext High-Fidelity 2× PCR Master Mix",
                geometry=geometry, source=SLAC_PCR_REFERENCE)
   _library(g,"slac_tag_library",product,SLAC_TAG,SLAC_PRIMERS)
  else:
   tag_source = "Published Slide-tags Supplementary Methods §1.5 and CG000317 Rev C Appendix p. 72, NT Set A"
   product=_index_pcr(g, "tags_tag_pcr", short, TAG,
                       "Amplify the short TAGS copies with the NT indexing primers",
                       tag_source, strand="featurecopy", forward_arm=nx.READ1_PRIMER,
                       forward_nt=len(GEM_FEATURE_PRIMER.segments[0]), kit="Dual Index NT Set A")
   _library(g,"tags_tag_library",product,TAG,TAG_P)
 # Multiome nativeCG338RevF order is positively read, includingmixedpreamp fractionation.
 transposition_source = "CG000338 Rev F, §1.1 Prepare Transposition Mix"
 enzyme = g.input("multi_atac_enzyme", "Multiome ATAC Enzyme B", MaterialKind.MOLECULAR,
                  source=transposition_source)
 # 10x does not print the Enzyme B transposon strands; CG000338 Rev F Appendix prints the
 # final ATAC layout with Read 1N (s5+ME) and Read 2N (s7+ME) arms, so standard Nextera
 # mosaic-end adapters are drawn, inferred.
 trans = g.product("multi_transposome",
                   "Transposon adapters of ATAC Enzyme B (inferred s5/s7 mosaic-end adapters; 10x does not print the strands)",
                   MaterialKind.ADAPTER, inferred=True, source=transposition_source + "; Rev F Appendix ATAC library layout",
                   state=tuple(loaded_tn5_adapter(
                       [Segment(name, sequence, name, inferred=True), Segment("ME", nx.ME, "me", inferred=True)],
                       mosaic_end="ME", label=f"INFERRED {name} transfer strand (Read {num}N arm)")
                       for name, sequence, num in (("s5", nx.S5, 1), ("s7", nx.S7, 2))))
 tn5 = g.product("multi_tn5", "Catalytic contribution of the same ATAC Enzyme B stock", MaterialKind.CATALYST)
 g.react("multi_transposome_roles", "Identify adapter and catalyst roles of ATAC Enzyme B",
         StepKind.GENERIC, ((enzyme, InputRole.TEMPLATE),), (trans, tn5),
         changes_molecule=False, source=transposition_source)
 buffer = g.input("multi_atac_buffer", "Multiome ATAC Buffer B", MaterialKind.CONDITION,
                  source=transposition_source)
 g.declare_reviewed_scope((enzyme.id, "multi_transposome_roles", buffer.id), transposition_source)
 tagged=g.product("multi_transposed","transposed nuclei withRNA andspatialtags retained",MaterialKind.MOLECULAR,state=mixed("multi","initial"))
 off=g.product("multi_other_ends","otherATACend classes",MaterialKind.MOLECULAR)
 g.react("multi_transpose","Tagment accessibleDNA inMultiome nuclei",StepKind.TAGMENTATION,((routes["multi"],InputRole.TEMPLATE),(trans,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST),(buffer,InputRole.CONDITION)),(tagged,off))
 g.mark_terminal(Terminal(off.id,Disposition.UNRESOLVED,"Endeligibility doesnot establish physicalremoval orzeroamplification."))
 gem_condition=g.input("multi_gem_condition","CG338RevF§2.2 GEMmastermix/transposednuclei partition",MaterialKind.CONDITION)
 gem=g.product("multi_gem","mixedMultiomeGEM contents",MaterialKind.MOLECULAR,state=tagged.state)
 other_gems=g.product("multi_other_gems","otherGEM contents; recoveryunassigned",MaterialKind.MOLECULAR)
 g.react("multi_partition","Partition transposed nuclei inMultiomeGEMs",StepKind.PARTITION,((tagged,InputRole.TEMPLATE),(gem_condition,InputRole.CONDITION)),(gem,other_gems),changes_molecule=False)
 g.mark_terminal(Terminal(other_gems.id,Disposition.UNRESOLVED,"Empty/noncalledGEMs are computationalclasses, not asserted physicalwaste."))
 bead=g.input("multi_rna_bead","CG338 RNAbead scaffold historicalcomponentreference",MaterialKind.OLIGO,state=GEM_RNA_PRIMER)
 rt=g.input("multi_rt","nativeMultiomeGEM RT/extension enzymes; componentidentityunassigned",MaterialKind.CATALYST)
 copied=g.product("multi_rt_mixture","mixednativeGEM cDNA/ATAC/spatialcopy material",MaterialKind.MOLECULAR,state=mixed("multi","rt"))
 g.react("multi_rt_capture","NativeGEM RNA/barcode extension withspatialtags present",StepKind.REVERSE_TRANSCRIPTION,((gem,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(copied,))
 recovery=g.input("multi_recovery_agent","CG338§3.1 RecoveryAgent; removeoil/recoveryphase",MaterialKind.SELECTION)
 aqueous=g.product("multi_aqueous","recovered aqueousmixedGEM products",MaterialKind.MOLECULAR,state=copied.state)
 oil=g.product("multi_oil","physicallyremoved oil/RecoveryAgent phase",MaterialKind.WASTE)
 g.react("multi_break","BreakGEMs andretain aqueousphase",StepKind.EXTRACTION,((copied,InputRole.TEMPLATE),(recovery,InputRole.SELECTION)),(aqueous,oil),changes_molecule=False)
 g.discard(oil,"Source physicaloil/RecoveryAgent fraction; no modality-specific moleculardiscard inferred.")
 recovered=_clean(g,"multi_dynabeads",aqueous,"CG338§3.1 Dynabeadsrecovery ofmixedGEM products")
 spike=g.input("multi_spike","spatialtagspikeGTGACTGGAGTTCAGACGT:1µl0.329µM atstep4.1",MaterialKind.OLIGO,state=Construct([Segment("STAGspike","GTGACTGGAGTTCAGACGT")],name="MultiomeSTAGspike"))
 # CG000338 Rev F §4.1 lists two native stocks. The published snATAC/snRNA
 # Methods add the separately supplied spike during that preparation step.
 pre=g.input("multi_preamp_primers","Pre-Amp Primers PN 2000271 (CG000338 Rev F §4.1)",MaterialKind.MOLECULAR)
 premix=g.input("multi_preamp_mix","Pre-Amp Mix PN 2000270 or 2000274 (CG000338 Rev F §4.1)",MaterialKind.MOLECULAR)
 preamp_source = "Russell et al., Multiome library preparation; CG000338 Rev F §§4.1–4.2"
 prepared=g.product("multi_preamp_prepared","Prepared pre-amplification reaction mix",
                    MaterialKind.MOLECULAR)
 g.react("multi_preamp_prepare","Combine the guide pre-amplification stocks with the study spike",
         StepKind.GENERIC,((premix,InputRole.TEMPLATE),(pre,InputRole.STRUCTURAL),
                           (spike,InputRole.STRUCTURAL)),(prepared,),
         changes_molecule=False,source=preamp_source)
 kit_primers=g.product("multi_preamp_kit_primer_roles","Kit primer contributions in the prepared mix",
                       MaterialKind.OLIGO)
 tag_spike=g.product("multi_preamp_spike_in_mix","Study spike primer in the prepared mix",
                     MaterialKind.OLIGO,state=spike.state)
 enzyme=g.product("multi_preamp_polymerase","Polymerase in the prepared mix",MaterialKind.CATALYST)
 components=g.product("multi_preamp_other_components","Other components in the prepared mix",
                      MaterialKind.MOLECULAR)
 g.react("multi_preamp_inventory","Identify co-present pre-amplification mix contributions",
         StepKind.GENERIC,((prepared,InputRole.TEMPLATE),),(kit_primers,tag_spike,enzyme,components),
         changes_molecule=False,source=preamp_source)
 g.declare_reviewed_scope(("multi_preamp_prepare","multi_preamp_inventory"),preamp_source)
 amplified=g.product("multi_preamplified","mixedcDNA+ATAC+spatialcopy preampmaterial",MaterialKind.MOLECULAR,state=mixed("multi","preamp"))
 g.react("multi_preamp","Pre-amplify the recovered GEM material for seven cycles",
         StepKind.PCR,((recovered,InputRole.TEMPLATE),(kit_primers,InputRole.STRUCTURAL),
                       (tag_spike,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST),
                       (components,InputRole.STRUCTURAL)),(amplified,),
         geometry=PCRGeometry.unavailable(recovered.state,reason="10x does not print the Pre-Amp Primers "
             "PN-2000271; only the study spike GTGACTGGAGTTCAGACGT is printed. Neither source shows "
             "the spatial tag copy in the mixed GEM material, so primer contacts are not drawn."),source=preamp_source)
 spri=g.input("multi_spri160","CG338§4.3 160µlSPRI; recover160µleluate",MaterialKind.SELECTION)
 recovery_source = "Russell et al. published multiomic library preparation and CG000338 Rev F §4.3"
 pellet = g.product("multi_preamp_pellet", "Retained preamplified cDNA and ATAC material on beads",
                    MaterialKind.MOLECULAR, state=amplified.state)
 short=g.product("multi_tag_supernatant","retained spatialcopy-containing SPRIsupernatant§4.3",MaterialKind.MOLECULAR,state=amplified.state)
 g.react("multi_preamp_spri","Separate the retained bead pellet and spatial-tag supernatant",StepKind.SELECTION,
         ((amplified,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(pellet,short),
         changes_molecule=False,source=recovery_source)
 bead_workup = g.input("multi_preamp_wash", "Ethanol washes and Buffer EB for the retained pellet",
                       MaterialKind.SELECTION, source=recovery_source)
 eluate=g.product("multi_eluate160","160µlrecovered mixedcDNA/ATAC eluate",MaterialKind.MOLECULAR,state=pellet.state)
 excluded = g.product("multi_preamp_excluded", "Excluded beads and retained-pellet wash fractions",
                      MaterialKind.WASTE)
 g.react("multi_preamp_elution", "Wash and elute the retained bead pellet", StepKind.CLEANUP,
         ((pellet, InputRole.TEMPLATE), (bead_workup, InputRole.SELECTION)), (eluate, excluded),
         changes_molecule=False, source=recovery_source)
 g.discard(excluded, "Excluded from the 160 µL eluate; the spatial-tag supernatant follows its own route.")
 g.declare_reviewed_scope((bead_workup.id,"multi_preamp_elution"),recovery_source)
 atac=g.product("multi_atac40","Mixed eluate aliquot for the ATAC index PCR",MaterialKind.MOLECULAR,state=eluate.state)
 cdna=g.product("multi_cdna35","Mixed eluate aliquot for cDNA amplification",MaterialKind.MOLECULAR,state=eluate.state)
 stored=g.product("multi_stored85","Remaining eluate kept in storage",MaterialKind.MOLECULAR,state=eluate.state)
 split_volumes=g.input("multi_split_volumes","160 µl eluate: 40 µl ATAC, 35 µl cDNA, 85 µl stored",MaterialKind.CONDITION)
 g.react("multi_split_eluate","Divide the pre-amplified eluate between ATAC and cDNA libraries",StepKind.SPLIT,((eluate,InputRole.TEMPLATE),(split_volumes,InputRole.CONDITION)),(atac,cdna,stored),changes_molecule=False)
 g.mark_terminal(Terminal(stored.id,Disposition.STORED,"Source remainingeluate stored; mixed aliquots do notpurify modalities."))
 atac_source = "10x Multiome User Guide CG000338 Rev F, §5.1, Sample Index PCR"
 # PN-2000128 is printed as AATGATACGGCGACCACCGAGA in 10x CG000209 Rev D Step 4.1 (the same
 # part number); the Set A i7 primers are inferred from the Rev F Appendix ATAC layout
 # (s7-complement, N8, P7), the same Nextera i7 family structure.
 atac_primer = g.input("multi_atac_index_pcr_forward", "SI-PCR Primer B, PN-2000128",
                       MaterialKind.OLIGO, source=atac_source + "; sequence printed for PN-2000128 in CG000209 Rev D Step 4.1",
                       state=Construct([Segment("Partial P5", il.P5[:22], "p5", inferred=True)], name="SI-PCR Primer B"),
                       inferred=True)
 atac_index = g.input("multi_atac_index_pcr_reverse", "Sample Index N, Set A i7 primer family (one well per library)",
                      MaterialKind.OLIGO, source=atac_source + "; Rev F Appendix ATAC library layout",
                      state=Construct([Segment("P7", il.P7, "p7", inferred=True),
                                       Segment("i7 sample index", "N"*8, "cbc", placeholder=True, feature=I7, inferred=True),
                                       Segment("s7 arm", nx.S7, "s7", inferred=True)], name="Sample Index N, Set A i7 family"),
                      inferred=True)
 atac_amp=_pcr(g,"multi_atac_index_pcr",atac,ATAC,"CG338§5.1 nativeATACindexPCR",
               atac_primer, atac_index, enzyme_label="Amp Mix, PN-2000047 or PN-2000103",
               geometry=PCRGeometry.unavailable(
                   atac.state, reason="The Guide adds SI-PCR Primer B and one Sample Index N, Set A well "
                   "to the 40 µL mixed eluate. The preamplified ATAC fraction is a mixed population not drawn "
                   "as one molecule, so the primer contacts are shown on the final library only."))
 atac_clean=_clean(g,"multi_atac_double_spri",atac_amp,"CG338§5.2 doublesidedSPRI; exactretentionratiosunassigned")
 _library(g,"multi_atac_library",atac_clean,ATAC,ATAC_P)
 cdna_amp=_pcr(g,"multi_cdna_pcr",cdna,mixed("multi","cdna_amp"),"CG338§6.1 cDNAamplification")
 cdna_clean=_clean(g,"multi_cdna_spri",cdna_amp,"CG338§6.2 SPRIrecovery ofcDNAamplicons")
 frag_condition=g.input("multi_fragment_reagent","CG338§7.1 fragmentationreagents; identitiesunassigned",MaterialKind.CATALYST)
 fragment_state = Scene()
 fragment_state.strand("target", gex_insert().segments, label="Guide-supported GEX fragment class")
 fragments=g.product("multi_gex_fragments","nativefragmentedGEX DNA",MaterialKind.MOLECULAR,state=fragment_state)
 g.react("multi_fragment","CG338§7.1 fragmentcDNA",StepKind.FRAGMENTATION,((cdna_clean,InputRole.TEMPLATE),(frag_condition,InputRole.CATALYST)),(fragments,))
 er=g.input("multi_endrepair_reagent","CG338§7.1 endrepairreagents; identitiesunassigned",MaterialKind.CATALYST)
 repaired=g.product("multi_gex_repaired","nativeend-repairedGEX DNA",MaterialKind.MOLECULAR,state=fragment_state)
 g.react("multi_endrepair","CG338§7.1 endrepair",StepKind.END_REPAIR,((fragments,InputRole.TEMPLATE),(er,InputRole.CATALYST)),(repaired,))
 at=g.input("multi_at_reagent","CG338§7.1 Ataillingreagents; identitiesunassigned",MaterialKind.CATALYST)
 prepared=EndPreparedDuplex(Construct(fragment_state.strands["target"].segs,name="nativeGEX fragmentreference"),five_prime_phosphate=False,three_prime_overhang="A",overhang_inferred=False)
 tailed=g.product("multi_gex_tailed","3′A-tailedGEX fragments;5′chemistryunassigned",MaterialKind.MOLECULAR,state=dA_tailed_scene(prepared,label="source3′A;5′statusunassigned"), chemical_state=prepared)
 g.react("multi_atail","CG338§7.1 Atailling",StepKind.TAILING,((repaired,InputRole.TEMPLATE),(at,InputRole.CATALYST)),(tailed,))
 selected=_clean(g,"multi_gex_double_spri",tailed,"CG338§7.2 doublesidedSPRI; nativecutoffsunassigned")
 adapted = _gex_ligate(g, "multi_gex", selected,
                        "CG000338 Rev F §7.3 names PN-2000094. CG000317 Rev C Appendix p. 72 prints both strands of that part.")
 adapted=_clean(g,"multi_gex_ligation_spri",adapted,"CG338§7.4 SPRIafterligation")
 indexed = _gex_index_pcr(g, "multi_gex_index_pcr", adapted, MULTI_RNA,
                          "CG000338 Rev F §7.5: Multiome GEX indexing PCR",
                          "CG000338 Rev F §7.5 names TT Set A; CG000317 Rev C p. 72 prints its reverse arm")
 indexed=_clean(g,"multi_gex_final_spri",indexed,"CG338§7.6 doublesidedSPRIafterindexPCR")
 _library(g,"multi_rna_library",indexed,MULTI_RNA,MULTI_RNA_P)
 short=_clean(g,"multi_tag_supernatant_cleanup",short,"Sourcecleaned4.3spatialtag supernatant; nativecleanupimplementationunassigned")
 amount=g.input("multi_tag_amount","5µl cleaned4.3supernatant",MaterialKind.CONDITION)
 chosen=g.product("multi_tag_input","Spatial-tag supernatant aliquot for the custom PCR",MaterialKind.MOLECULAR,state=short.state)
 rest=g.product("multi_tag_rest","otherSPRI supernatant",MaterialKind.MOLECULAR,state=short.state)
 g.react("multi_tag_take","Take a cleaned supernatant aliquot for the custom PCR",StepKind.SAMPLING,((short,InputRole.TEMPLATE),(amount,InputRole.CONDITION)),(chosen,rest),changes_molecule=False)
 g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,"SupernatantoutsidecustomPCRaliquot; fateunassigned."))
 mf=g.input("multi_tag_forward","P5-STAG_ip5_a1;2terminalPSbonds",MaterialKind.OLIGO,state=phosphorothioate_primer("P5-STAG_ip5_a1",P5_STAG_IP5_A1,2))
 mr=g.input("multi_tag_reverse","STAG_iP7_a1;2terminalPSbonds",MaterialKind.OLIGO,state=phosphorothioate_primer("STAG_iP7_a1",STAG_IP7_A1,2))
 product=_pcr(g,"multi_tag_pcr",chosen,MULTI_TAG,
              "Amplify the short Multiome spatial copies with the two custom indexing primers",
              mf,mr,"NEBNext High-Fidelity 2X PCR Master Mix, M0541S",
              source=MULTI_TAG_PCR_SOURCE,
              geometry=PCRGeometry.unavailable(
                  chosen.state, reason="The published productive PCR establishes both primer-derived "
                  "ends. The occupied sites and intervening cell-to-puck capture junction remain open."
              ))
 _library(g,"multi_tag_library",product,MULTI_TAG,(sp.TRUSEQ["I1"],))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()

REVIEWED=("multi_split_volumes","tags_gem_break_reagent","tags_gem_break","tags_gem_recovery_reagent","tags_gem_recovery","slac_gem_break_reagent","slac_gem_break","slac_gem_recovery_reagent","slac_gem_recovery","experiment_sections","allocate_experiments","tags_array","tags_uv","tags_photocleave","tags_tissue","tags_transfer","tags_pellet600_reagent","tags_pellet600","tags_filter40_reagent","tags_filter40","tags_dapi","tags_stain","tags_pellet200_reagent","tags_pellet200","slac_array","slac_uv","slac_photocleave","slac_tissue","slac_transfer","slac_pellet600_reagent","slac_pellet600","slac_filter40_reagent","slac_filter40","slac_dapi","slac_stain","slac_pellet200_reagent","slac_pellet200","multi_array","multi_uv","multi_photocleave","multi_tissue","multi_transfer","multi_pellet600_reagent","multi_pellet600","multi_filter40_reagent","multi_filter40","multi_dapi","multi_stain","multi_pellet200_reagent","multi_pellet200","tags_gem_condition","tags_partition","tags_rna_bead","tags_feature_bead","tags_rt","tags_rt_capture","tags_cdna_pcr_forward","tags_cdna_pcr_reverse","tags_cdna_pcr_polymerase","tags_cdna_pcr","tags_spri","tags_spri_split","tags_rna_library","tags_tag_pcr_forward","tags_tag_pcr_reverse","tags_tag_pcr_polymerase","tags_tag_pcr","tags_tag_library","slac_gem_condition","slac_partition","slac_rna_bead","slac_feature_bead","slac_rt","slac_rt_capture","slac_cdna_pcr_forward","slac_cdna_pcr_reverse","slac_cdna_pcr_polymerase","slac_cdna_pcr","slac_spri","slac_spri_split","slac_rna_library","slac_input_amount","slac_take","slac_forward","slac_reverse","slac_tag_pcr_polymerase","slac_tag_pcr","slac_tag_library","multi_transposome","multi_tn5","multi_transpose","multi_gem_condition","multi_partition","multi_rna_bead","multi_rt","multi_rt_capture","multi_recovery_agent","multi_break","multi_dynabeads_reagent","multi_dynabeads","multi_spike","multi_preamp_primers","multi_preamp_mix","multi_preamp","multi_spri160","multi_preamp_spri","multi_split_eluate","multi_atac_index_pcr_forward","multi_atac_index_pcr_reverse","multi_atac_index_pcr_polymerase","multi_atac_index_pcr","multi_atac_double_spri_reagent","multi_atac_double_spri","multi_atac_library","multi_cdna_pcr_forward","multi_cdna_pcr_reverse","multi_cdna_pcr_polymerase","multi_cdna_pcr","multi_cdna_spri_reagent","multi_cdna_spri","multi_fragment_reagent","multi_fragment","multi_endrepair_reagent","multi_endrepair","multi_at_reagent","multi_atail","multi_gex_double_spri_reagent","multi_gex_double_spri","multi_gex_adapter","multi_gex_ligase","multi_gex_ligate","multi_gex_ligation_spri_reagent","multi_gex_ligation_spri","multi_gex_index_pcr_forward","multi_gex_index_pcr_reverse","multi_gex_index_pcr_polymerase","multi_gex_index_pcr","multi_gex_final_spri_reagent","multi_gex_final_spri","multi_rna_library","multi_tag_amount","multi_tag_take","multi_tag_forward","multi_tag_reverse","multi_tag_pcr_polymerase","multi_tag_pcr","multi_tag_library","multi_atac_library_retain","multi_rna_library_retain","multi_tag_library_retain","multi_tag_supernatant_cleanup","multi_tag_supernatant_cleanup_reagent","slac_rna_library_retain","slac_supernatant_cleanup","slac_supernatant_cleanup_reagent","slac_tag_library_retain","tags_rna_library_retain","tags_supernatant_cleanup","tags_supernatant_cleanup_reagent","tags_tag_library_retain")
REVIEWED += tuple(
    design+"_gex_"+operation for design in ("tags", "slac")
    for operation in ("end_prep_mix", "end_prep", "fragment_spri_reagent", "fragment_spri",
                      "adapter", "ligase", "ligate", "post_ligation_reagent", "post_ligation",
                      "index_pcr_forward", "index_pcr_reverse", "index_pcr_polymerase",
                      "index_pcr", "post_pcr_reagent", "post_pcr")
)
