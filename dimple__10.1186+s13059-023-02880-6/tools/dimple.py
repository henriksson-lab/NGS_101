"""Published Kir2.1 DIMPLE sublibraries and source-qualified sequencing scope."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, protocol_graph_panels, revcomp
from cohesive_assembly import FivePrimeFragment
from page import head, info
from illumina import P5, P7
import nextera as nx
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (InputRole as R, MaterialKind as K, MolecularRelation,
                            DepositedReadLayout, Disposition, ProtocolGraph, SequencingPlan,
                            StepKind as S, Terminal)
from protocol_model import closed_circle, role
from protocol_views import OligoEntry, OligoSection, SequencingReadout, SourceRead, assemble_page
import seqprimers as sp

TITLE = "DIMPLE — Kir2.1 sublibrary assembly and sequencing"
PAGE_FILE = "dimple.html"
SOURCE = "Macdonald et al. 2023, doi:10.1186/s13059-023-02880-6; Methods library generation/cloning, sequencing, landing-pad construction; published Additional file3 FigureS2 and Additional file6 TableS3"
KIR21_DEPOSIT = DepositedReadLayout(
    "SRR23304765", (("Read 1", 151), ("Read 2", 151)),
    "https://www.ncbi.nlm.nih.gov/sra/?term=SRR23304765",
)
BSAI = "GGTCTC"
TARGET_F = "CCCTATCAGTGATAGAGAACGTATGACC"
TARGET_R = "TGGTCCTGGATTTTCCTCCACATC"

# Published Table S3: nine Kir2.1 sublibrary primer sets, source case retained.
# (sublibrary number, oligo F, oligo R, gene F, gene R)
SPECS = (
    (1, 'AAGACTCAACCAATGACCCTTC', 'CAATACTGAGCCGTGGGTT', 'ATAGGTCTCAAGATGGCCACTGTAATGTGCA', 'ATAGGTCTCGTGAGACGGCcggatctg'),
    (2, 'ACAATAACTATGGGTGCGGGG', 'CCCGATGGATCTTTATACTCGG', 'ATAGGTCTCGCTGCGTTTTTTGGTTGATCGC', 'ATAGGTCTCAAGCGTGACCGGCACTG'),
    (3, 'TGGTTGTATAGCTGAGCGATG', 'GAGAGTTGCGCCGAGTTTG', 'ATAGGTCTCCCACTATCGGATACGGGTTC', 'ATAGGTCTCAGCCAAGACAGTACGAAGGC'),
    (4, 'AGCTAAGACAATACCCTCGGAGG', 'CCGTAAGCTCTAGAGGTTGTC', 'ATAGGTCTCATGAGACATTGGTTTTCAGTCACAACG', 'ATAGGTCTCTCGATAGAGAAAAGGAAAGCTGCG'),
    (5, 'TGGTGATAGGTAAGGATGGCA', 'CATAATATCTGACGTTAGGCGTTGG', 'ATAGGTCTCCAGAAGGAGAGTACATACCACTCG', 'ATAGGTCTCTTGGGCTTAGCCATTTTTGCC'),
    (6, 'GTCGATGGCTCCCCTTATTAC', 'GACAGTCTCTCGTTTGTTCCTTAGG', 'ATAGGTCTCACATCGACAACGCTGATTTCGAA', 'ATAGGTCTCCGTGATTTCAGCAGTTGTGCTCG'),
    (7, 'AGTTAGTGGTTGCCTCAGAATC', 'ATCGCATCCCATTATCTAGCG', 'ATAGGTCTCAGCACTATTATAAGGTCGACTACTCTAG', 'ATAGGTCTCGAGAGGTCATAAAGAGGAGAATCCTC'),
    (8, 'GCCTTTATGTTCCATGGTCCT', 'CGTCTAGCCCAGAGAGAGTC', 'ATAGGTCTCTCACATCAAAGGAAGAAGAAGAAGATT', 'ATAGGTCTCAACAAGACAGGTTCGTAGCGATG'),
    (9, 'GAGCGGATCTGGATACGTAATTGG', 'TTAGACTTGCAGTCTCATAATGGG', 'ATAGGTCTCCGAGACGtGCAACTAATTTTAGTCTAC', 'ATAGGTCTCTCGTTCTCGTAACAGAAAGAGTTTGC'),
)


# Representative Kir2.1 oligo per sublibrary (first member in Additional file 1, the published OLS pool
# csv) and primer landing windows on the Kir2.1 reference CDS (Additional file 4). The oligo ends,
# BsaI spacers, overlaps and buffers are read from the member; the variant region is member-specific.
# (sublibrary: member, left buffer, left spacer, left overlap, right overlap, right spacer, right buffer,
#  (inverse-PCR forward anneal length, gene window) or None, (reverse anneal length, window) or None)
REPRESENTATIVE = {
    1: ('Kir21_DMS-1_Gly2Cys', 'CCGGCA', 'C', 'CTCA', 'AGAT', 'G', 'TGATTTCAGC', (21, 'AGATGGCCACTGTAATGTGCAGTTCATAAACGTGGGG'), None),
    2: ('Kir21_DMS-2_Lys49Cys', 'ATA', 'C', 'CGCT', 'CTGC', 'G', 'GT', (21, 'CTGCGTTTTTTGGTTGATCGCTTTGTTGCATGGAGAT'), (16, 'GGTGCATACCCGCCAACAGTGCCGGTCACGCT')),
    3: ('Kir21_DMS-3_Phe99Cys', 'CACT', 'C', 'TGGC', 'CACT', 'G', 'CTACTGA', (19, 'CACTATCGGATACGGGTTCCGATGCGTCACAGACG'), (19, 'GGTTATTTTTTGTCTCGCCTTCGTACTGTCTTGGC')),
    4: ('Kir21_DMS-4_Gln148Cys', 'CA', 'C', 'ATCG', 'TGAG', 'G', 'AAGGG', (26, 'TGAGACATTGGTTTTCAGTCACAACGCTGTGATTGCCATGAG'), (23, 'AAGTAAATTCCTTTACCGCAGCTTTCCTTTTCTCTATCG')),
    5: ('Kir21_DMS-5_Arg197Cys', 'GGTACT', 'C', 'CCCA', 'AGAA', 'G', 'CT', (23, 'AGAAGGAGAGTACATACCACTCGATCAGATTGATATCAA'), (20, 'TCATTGGGGCCGTGATGGCAAAAATGGCTAAGCCCA')),
    6: ('Kir21_DMS-6_Thr245Cys', 'TGATTG', 'C', 'TCAC', 'CATC', 'G', 'GA', (22, 'CATCGACAACGCTGATTTCGAAATTGTCGTTATACTGG'), (22, 'CGTAGAGGCCCATGTACGAGCACAACTGCTGAAATCAC')),
    7: ('Kir21_DMS-7_Gln293Cys', 'GACAC', 'C', 'CTCT', 'GCAC', 'G', 'CCCGAA', (27, 'GCACTATTATAAGGTCGACTACTCTAGGTTCCACAAAACATAC'), (25, 'CGTCCACGAGATTGATGAGGATTCTCCTCTTTATGACCTCT')),
    8: ('Kir21_DMS-8_Glu341Cys', 'GCTTCT', 'C', 'TTGT', 'CACA', 'G', 'TTGGTAA', (26, 'CACATCAAAGGAAGAAGAAGAAGATTCAGAGAACGGAGTTCC'), (22, 'TGAAATCCTTTGGGGCCATCGCTACGAACCTGTCTTGT')),
    9: ('Kir21_DMS-9_Ala389Cys', 'GAT', 'C', 'AACG', 'GAGA', 'G', 'CAC', None, (25, 'GTACATTCTGTCTAACGCAAACTCTTTCTGTTACGAGAACG')),
}


def bp(name, sequence, **kw):
    return Segment(name, sequence, **kw)


def handle(number, side, sequence):
    return Segment(f"subpool{number} {side} amplification handle", sequence,
        feature=feature(f"dimple.subpool{number}.{side}", "feature_barcode", "fixed",
            group=f"subpool{number}", part=side,
            note="Sublibrary amplification handle outside the transferred variant-bearing region; not a sequencing sample index or UMI."))


def oligo_architecture(number, forward, reverse):
    member, lbuf, lsp, lov, rov, rsp, rbuf = REPRESENTATIVE[number][:7]
    return Construct((handle(number, "forward", forward), bp("left variable length buffer", lbuf),
        bp("left BsaI recognition", BSAI), bp("left BsaI cut spacer", lsp),
        bp("left overlap", lov), role(f"{member} variant-bearing gene region; member-specific"),
        bp("right overlap", rov), bp("right BsaI cut spacer", rsp),
        bp("right BsaI recognition", revcomp(BSAI)), bp("right variable length buffer", rbuf),
        handle(number, "reverse", revcomp(reverse))), f"subpool{number} oligo ({member})")


def reference_template(number):
    """Reference-gene windows where the two inverse-PCR primers land (Additional file 4 CDS)."""
    fwd, rev = REPRESENTATIVE[number][7:9]
    middle = role("remaining Kir2.1 gene and source vector")
    parts = [bp("reference gene window at the forward primer", fwd[1], inferred=True) if fwd else
             role("source vector beside the gene; sequence not printed"), middle,
             bp("reference gene window at the reverse primer", rev[1], inferred=True) if rev else
             role("source vector beside the gene; sequence not printed")]
    return Construct(tuple(parts), f"subpool{number} reference template")


def backbone_geometry(number, gf, gr):
    fwd, rev = REPRESENTATIVE[number][7:9]
    template = reference_template(number)
    scope = ("Primer landings are read on the Kir2.1 reference CDS of Additional file 4, taken as the "
             "template vector's gene (INFERRED from the exact matches); the 5′ BsaI tails are not annealed. ")
    forward = PCRPrimer(f"s{number} inverse-PCR forward", gf, anneal_nt=fwd[0]) if fwd else None
    reverse = PCRPrimer(f"s{number} inverse-PCR reverse", gr, anneal_nt=rev[0]) if rev else None
    if forward and reverse:
        return PCRGeometry.exact(template, forward, reverse, statement=scope +
            "The vector between the two gene windows is not printed.")
    if forward:
        return PCRGeometry.single_contact(template, forward, strand="bottom", statement=scope +
            "The reverse primer's annealing 3′ portion lies in the source vector, whose sequence is not printed.")
    return PCRGeometry.single_contact(template, reverse, strand="top", statement=scope +
        "The forward primer's annealing 3′ portion lies in the source vector, whose sequence is not printed.")


def backbone_fragment(number, forward, reverse):
    """Selected BsaI ends written into the inverse-PCR primers, not a full map."""
    ends, tails = [], []
    for primer in (forward.upper(), reverse.upper()):
        start = primer.index(BSAI) + len(BSAI) + 1
        ends.append(primer[start:start + 4]); tails.append(primer[start + 4:])
    return FivePrimeFragment(f"subpool{number} backbone fragment", ends[0],
        (bp("forward primer-written gene flank", tails[0]), role("remaining Kir2.1 and source backbone"),
         bp("reverse primer-written gene flank", revcomp(tails[1]))), revcomp(ends[1]))


@dataclass(frozen=True)
class SourceAssemblyGeometry:
    label: str
    statement: str
    backbone: FivePrimeFragment | None = None
    availability = "unavailable"
    ready_label = "source-scoped assembly inputs"
    action_label = "Show only the source-defined ends"

    def rows(self):
        rows = self.backbone.rows() if self.backbone is not None else []
        return rows + [Row(chunks=[(self.label, None, False)])]


def expected_product(number, fragment):
    product = Construct((bp("INFERRED variant-side left junction", fragment.right, inferred=True),
        role("left retained unmutated overlap", length_bp=4), role(f"subpool{number} retained variant region"),
        role("right retained unmutated overlap", length_bp=4),
        bp("INFERRED variant-side right junction", fragment.left, inferred=True), *fragment.core),
        f"subpool{number} intended Kir2.1 construct")
    if any(seg.feature and seg.feature.id.startswith("dimple.subpool") for seg in product):
        raise ValueError("sublibrary handles and length buffers must not become retained identifier regions")
    return product


def pool_view(products):
    # Each independently drawn circle remains one molecular class in the pool.
    # No concatemer or combined gene sequence is constructed by pooling.
    from protocol_model import Drawing
    rows = []
    for product in products:
        rows.extend(closed_circle(product.name, tuple(product)).rows())
        rows.append(Row())
    return Drawing(tuple(rows))


INDEX_SOURCE = (
    "Macdonald et al., 2023, Methods, sequencing-library preparation. "
    "Illumina Adapter Sequences #1000000002694 v11, pp. 3–4, "
    "Nextera transposase adapters and IDT Nextera DNA UD index primers."
)


def index_family(side, cap, anneal):
    return Construct((
        bp("P" + side, cap, tag="p" + side, inferred=True),
        bp("sample i" + side, "N" * 10, tag="idx", placeholder=True, inferred=True,
           feature=feature("dimple.i" + side, "sample_index", "unknown")),
        bp("Nextera S" + side, anneal, tag="r1" if side == "5" else "r2", inferred=True),
    ), name="P" + side + " IDT Nextera UD primer family")


I5 = index_family("5", P5, nx.S5)
I7 = index_family("7", P7, nx.S7)
INSERT = bp("Kir2.1 variant-bearing interval", "X" * 24, placeholder=True, inferred=True,
            note="Display width only. Fragment coordinates and size vary.")


def indexed_family():
    return Construct((
        *I5.segments,
        bp("left mosaic end", nx.ME, tag="me", inferred=True),
        INSERT,
        bp("right mosaic end reverse complement", revcomp(nx.ME), tag="me", inferred=True),
        *complement_segments(I7.segments),
    ), "Inferred IDT Nextera UD-indexed Kir2.1 fragment")


def tagmented_view():
    tagged = Scene()
    tagged.strand("S5 transfer", [I5.segments[-1],
                  bp("left mosaic end", nx.ME, tag="me", inferred=True),
                  role("S5-bearing Kir2.1 strand")])
    tagged.strand("S7 transfer", [I7.segments[-1],
                  bp("right mosaic end", nx.ME, tag="me", inferred=True),
                  role("opposite S7-bearing Kir2.1 strand")])
    return tagged


def protocol_graph():
    if [row[0] for row in SPECS] != list(range(1, 10)):
        raise ValueError("published Kir2.1 inventory must contain its nine distinct sublibraries")
    g = ProtocolGraph(TITLE, authority=SOURCE)
    ols = g.input("ols", "Kir2.1 oligo-library-synthesis pool (members listed in Additional file 1)", K.OLIGO, primary=True)
    reference = g.input("reference", "source Kir2.1 template vector (vector sequence not printed; gene as in Additional file 4)", K.MOLECULAR,
                        state=Construct((role("Kir2.1 source vector"),)))
    polymerase = g.input("primestar", "PrimeStar GXL", K.CATALYST)
    bsai = g.input("bsai", "BsaI-HF v2 Golden Gate mixture", K.CATALYST)
    ligase = g.input("ligation", "T4 DNA ligase of the NEB Golden Gate Assembly Mix (E1601S, BsaI)", K.CATALYST)
    cleanup = g.input("cleanup", "source Zymo DNA cleanup", K.SELECTION)
    gel = g.input("gel", "source gel isolation", K.SELECTION)
    kan = g.input("kanamycin", "source kanamycin clone selection", K.SELECTION)
    selected, products = [], []
    for number, of, orev, gf, gr in SPECS:
        prefix = f"s{number}"
        oligo = oligo_architecture(number, of, orev)
        of_node = g.input(prefix + "_of", prefix + " oligo forward", K.OLIGO, state=Construct((handle(number, "forward", of),)))
        or_node = g.input(prefix + "_or", prefix + " oligo reverse", K.OLIGO, state=Construct((handle(number, "reverse", orev),)))
        gf_node = g.input(prefix + "_gf", prefix + " inverse-PCR forward", K.OLIGO, state=Construct((bp("gene forward", gf),)))
        gr_node = g.input(prefix + "_gr", prefix + " inverse-PCR reverse", K.OLIGO, state=Construct((bp("gene reverse", gr),)))
        amplified = g.product(prefix + "_oligo_amp", oligo.name, K.MOLECULAR, state=oligo)
        g.react(prefix + "_oligo_pcr", "Amplify " + prefix + " with its sublibrary handles", S.PCR,
                [(ols, R.TEMPLATE), (of_node, R.STRUCTURAL), (or_node, R.STRUCTURAL), (polymerase, R.CATALYST)],
                [amplified], geometry=PCRGeometry.exact(oligo,
                    PCRPrimer(prefix + " oligo forward", of, anneal_nt=len(of)),
                    PCRPrimer(prefix + " oligo reverse", orev, anneal_nt=len(orev)),
                    statement="Table S3 handles anneal at the two ends of the representative oligo member "
                              "(Additional file 1); all members of a sublibrary share them."))
        clean = g.product(prefix + "_oligo_clean", prefix + " purified oligo amplicon", K.MOLECULAR, state=oligo)
        waste = g.product(prefix + "_oligo_waste", prefix + " unretained oligo-PCR material", K.WASTE)
        g.react(prefix + "_oligo_cleanup", "Purify " + prefix + " oligo PCR", S.CLEANUP,
                [(amplified, R.TEMPLATE), (cleanup, R.SELECTION)], [clean, waste], changes_molecule=False,
                relations=(MolecularRelation.STRAND_ORDER,))
        g.discard(waste, "Source cleanup rejects material; no recovery fraction is inferred.")
        backbone_amp = Construct((bp("inverse-PCR forward", gf), role("retained reference gene/vector interval"),
                                  bp("inverse-PCR reverse complement", revcomp(gr))), prefix + " inverse-PCR product")
        backbone = g.product(prefix + "_gene_amp", backbone_amp.name, K.MOLECULAR, state=backbone_amp)
        g.react(prefix + "_gene_pcr", "Make the matching " + prefix + " backbone by inverse PCR", S.PCR,
                [(reference, R.TEMPLATE), (gf_node, R.STRUCTURAL), (gr_node, R.STRUCTURAL), (polymerase, R.CATALYST)],
                [backbone], geometry=backbone_geometry(number, gf, gr))
        gene_clean = g.product(prefix + "_gene_clean", prefix + " gel-purified backbone PCR", K.MOLECULAR, state=backbone_amp)
        gene_waste = g.product(prefix + "_gene_waste", prefix + " unselected backbone-PCR material", K.WASTE)
        g.react(prefix + "_gene_cleanup", "Gel-isolate " + prefix + " backbone PCR", S.SELECTION,
                [(backbone, R.TEMPLATE), (gel, R.SELECTION)], [gene_clean, gene_waste], changes_molecule=False,
                relations=(MolecularRelation.STRAND_ORDER,))
        g.discard(gene_waste, "Material outside the selected backbone band; no efficiency is inferred.")
        fragment = backbone_fragment(number, gf, gr)
        released_backbone = g.product(prefix + "_backbone", fragment.name, K.MOLECULAR, state=fragment, chemical_state=fragment)
        insert = g.product(prefix + "_insert", prefix + " selected variant-bearing insert, ends carry member-specific overlaps", K.MOLECULAR,
                           state=Construct((role("selected variant-bearing region; sublibrary overlaps and member-specific bases"),)))
        terminals = g.product(prefix + "_terminal_waste", prefix + " discarded handles/buffers/terminal fragments", K.WASTE)
        g.react(prefix + "_cut", "Release the paired " + prefix + " BsaI assembly substrates", S.DIGESTION,
                [(clean, R.TEMPLATE), (gene_clean, R.TEMPLATE), (bsai, R.CATALYST)], [released_backbone, insert, terminals])
        g.discard(terminals, "Amplification handles, variable external buffers and recognition-site terminal material stay outside the intended transferred variant region; the discarded fragments are member-specific buffers and handles.")
        product = expected_product(number, fragment)
        joined = g.product(prefix + "_joined", "INFERRED insert junctions — " + product.name, K.MOLECULAR,
                           state=closed_circle(product.name, tuple(product)), chemical_state=product)
        g.react(prefix + "_join", "INFERRED insert junctions — assemble " + prefix, S.LIGATION,
                [(released_backbone, R.TEMPLATE), (insert, R.STRUCTURAL), (ligase, R.CATALYST)], [joined],
                geometry=SourceAssemblyGeometry("Variant-bearing oligo insert: ends are the member-specific overlaps",
                    "Table S3 defines backbone primer-written ends. Compatible insert junctions are intended/inferred; the oligo members are member-specific and the vector map is not printed, so no complete assembly-product relation is claimed.", fragment))
        retained = g.product(prefix + "_selected", "INFERRED insert junctions — selected " + prefix + " plasmid class", K.MOLECULAR,
                             state=joined.state, chemical_state=product)
        rejected = g.product(prefix + "_clone_waste", prefix + " unselected clone material", K.WASTE)
        g.react(prefix + "_recover", "INFERRED insert junctions — recover " + prefix + " selected plasmids", S.SELECTION,
                [(joined, R.TEMPLATE), (kan, R.SELECTION)], [retained, rejected], changes_molecule=False)
        g.discard(rejected, "Represents source bacterial selection/recovery without proving genotype, population growth, coverage or abundance balance.")
        selected.append(retained); products.append(product)
    pooled = g.product("sublibrary_pool", "pool of nine distinct Kir2.1 sublibrary classes", K.MOLECULAR, state=pool_view(products))
    g.react("pool_sublibraries", "INFERRED insert junctions — pool separately constructed sublibraries", S.POOL,
            [(p, R.TEMPLATE) for p in selected], [pooled], changes_molecule=False)
    bsm = g.input("bsmbi", "source BsmBI transfer", K.CATALYST)
    recipient = g.input("landing_recipient", "source landing-pad-compatible recipient (Methods name the BsmBI transfer; recipient map not printed)", K.MOLECULAR,
                         state=Construct((role("source landing-pad recipient"),)))
    transfer = g.product("transfer_donor", "BsmBI-released donor classes (ends not printed for Kir2.1)", K.MOLECULAR,
                         state=Construct((role("source variant-bearing transfer donor"),)))
    opened_recipient = g.product("transfer_recipient", "BsmBI-opened recipient (ends not printed for Kir2.1)", K.MOLECULAR,
                         state=Construct((role("source opened transfer recipient"),)))
    transfer_waste = g.product("transfer_waste", "unretained transfer-backbone/cassette material", K.WASTE)
    g.react("transfer_cut", "Prepare the separate BsmBI landing-pad transfer", S.DIGESTION,
            [(pooled, R.TEMPLATE), (recipient, R.TEMPLATE), (bsm, R.CATALYST)], [transfer, opened_recipient, transfer_waste])
    g.discard(transfer_waste, "Unretained transfer material; target-specific Kir2.1 end sequences are not borrowed from OPRM1/TRPV1.")
    transferred = g.product("transfer_construct", "intended landing-pad-compatible variant pool", K.MOLECULAR,
                            state=Construct((role("intended Kir2.1 variant-bearing constructs in source transfer backbone"),)))
    g.react("transfer_join", "Assemble the source landing-pad-compatible pool", S.LIGATION,
            [(transfer, R.TEMPLATE), (opened_recipient, R.STRUCTURAL), (ligase, R.CATALYST)], [transferred],
            geometry=SourceAssemblyGeometry("Kir2.1 transfer ends and complete donor/recipient maps are not printed",
                "The published source names a separate BsmBI transfer. CATG/GGGT values explicitly assigned to OPRM1/TRPV1 are not assigned to Kir2.1 by similarity."))
    samples = g.input("samples", "source post-assay sample context (cell assay not modelled)", K.BIOLOGICAL, primary=True)
    recovery_source = ('Macdonald et al., published Methods, Sequencing library preparation and '
                       'genomic DNA extraction; Additional file 6, Table S3, primers for amplifying samples')
    sorted_cells = g.product('sorted_cells', 'Source sorted cell preparation', K.BIOLOGICAL)
    g.react('assay_boundary', 'Unexpanded cell assay and sorting boundary', S.MAGIC,
            ((transferred, R.TEMPLATE), (samples, R.TEMPLATE)), (sorted_cells,),
            reason='The assay and sorting supply cells for DNA extraction. Passage through this '
                   'boundary does not assign individual cell genotypes.')
    micro_kit = g.input('genomic_extraction_kit', 'Zymo genomic DNA Micro kit',
                        K.CONDITION, source=recovery_source)
    genomic = g.product('genomic', 'Recovered genomic DNA (genotype not determined here)', K.MOLECULAR,
                        state=Construct((role('source genomic DNA'),)))
    g.react('extract_genomic', 'Recover genomic DNA from the sorted cells',
            S.EXTRACTION, ((sorted_cells, R.TEMPLATE), (micro_kit, R.CONDITION)),
            (genomic,), source=recovery_source)
    nanodrop = g.product('genomic_nanodrop', 'NanoDrop quantification aliquot', K.QC)
    quantified = g.product('quantified_genomic', 'Remaining quantified genomic DNA stock',
                           K.MOLECULAR, state=genomic.state)
    g.react('allocate_genomic_qc', 'Take a NanoDrop sample from the genomic DNA',
            S.SPLIT, ((genomic, R.TEMPLATE),), (nanodrop, quantified),
            changes_molecule=False, source=recovery_source)
    g.mark_terminal(Terminal(nanodrop.id, Disposition.QC, 'Used for genomic DNA quantification.'))
    target_aliquot = g.product('genomic_target_aliquot', '1.5 µg genomic PCR template',
                               K.MOLECULAR, state=genomic.state)
    genomic_stock = g.product('remaining_genomic', 'Remaining quantified genomic DNA',
                              K.MOLECULAR, state=genomic.state)
    g.react('allocate_target_dna', 'Take 1.5 µg of quantified genomic DNA for PCR',
            S.SPLIT, ((quantified, R.TEMPLATE),), (target_aliquot, genomic_stock),
            changes_molecule=False, source=recovery_source)
    g.mark_terminal(Terminal(genomic_stock.id, Disposition.UNRESOLVED,
                             'Genomic stock outside the source PCR aliquot.'))
    target_source = "Published DIMPLE Methods, genomic DNA for sequencing, PMC9951526 line 159; Table S3"
    tf = g.input("target_f", "cell_line_for_3 at 0.25 µM", K.OLIGO,
                 state=Construct((bp("target forward", TARGET_F),)), source=target_source)
    tr = g.input("target_r", "P2A_cell_line_rev at 0.25 µM", K.OLIGO,
                 state=Construct((bp("target reverse", TARGET_R),)), source=target_source)
    target_enzyme = g.input("target_enzyme", "PrimeSTAR GXL for the selected sequencing-enrichment PCR",
                           K.CATALYST, source=target_source)
    target_program = g.input("target_program", "18 enrichment cycles with reported 56 °C primer Tm",
                            K.CONDITION, source=target_source)
    target = Construct((bp("forward primer-written end", TARGET_F), role("enriched Kir2.1 variant-bearing region"),
                        bp("reverse primer-written end", revcomp(TARGET_R))), "target-enriched amplicon family")
    enriched = g.product("target_amplicon", target.name, K.MOLECULAR, state=target)
    g.react("enrich_target", "Amplify the source Kir2.1 genomic target for sequencing", S.PCR,
            [(target_aliquot, R.TEMPLATE), (tf, R.STRUCTURAL), (tr, R.STRUCTURAL),
             (target_enzyme, R.CATALYST), (target_program, R.CONDITION)], [enriched], source=target_source,
            geometry=PCRGeometry.unavailable(target_aliquot.state,
                reason="The exact sequencing-enrichment orders supply the expected daughter boundaries. "
                       "The selected genomic input and copied interval sequence is sample-specific."))
    g.declare_reviewed_scope((target_enzyme.id, target_program.id), target_source)
    clean = g.product("target_clean", "gel-isolated target amplicons", K.MOLECULAR, state=target)
    target_waste = g.product("target_waste", "unselected target-PCR material", K.WASTE)
    g.react("target_select", "Gel-isolate the enriched target", S.SELECTION,
            [(enriched, R.TEMPLATE), (gel, R.SELECTION)], [clean, target_waste], changes_molecule=False,
            relations=(MolecularRelation.STRAND_ORDER,))
    g.discard(target_waste, "Physical gel rejection is distinct from later computational rejection of unexpected sequence variants.")
    qubit = g.product('target_qubit', 'Qubit HS aliquot of the gel eluate', K.QC)
    measured = g.product('measured_target', 'Quantified gel-amplified DNA stock',
                         K.MOLECULAR, state=clean.state)
    g.react('allocate_target_qubit', 'Take a Qubit sample from the gel eluate',
            S.SPLIT, ((clean, R.TEMPLATE),), (qubit, measured), changes_molecule=False,
            source=recovery_source)
    g.mark_terminal(Terminal(qubit.id, Disposition.QC, 'Used for amplicon quantification.'))
    tagment_input = g.product('tagment_input', '1 ng gel-purified target amplicons',
                             K.MOLECULAR, state=clean.state)
    remaining_target = g.product('remaining_target', 'Untaken target amplicon stock',
                                 K.MOLECULAR, state=clean.state)
    g.react('allocate_tagment_input', 'Take 1 ng of quantified amplicons for Nextera XT',
            S.SPLIT, ((measured, R.TEMPLATE),), (tagment_input, remaining_target),
            changes_molecule=False, source=recovery_source)
    g.mark_terminal(Terminal(remaining_target.id, Disposition.UNRESOLVED,
                             'Target amplicons outside the source tagmentation aliquot.'))
    g.declare_reviewed_scope(('genomic_extraction_kit', 'extract_genomic',
                              'allocate_genomic_qc', 'allocate_target_dna',
                              'allocate_target_qubit', 'allocate_tagment_input'), recovery_source)
    tn5 = g.input("nextera_xt", "source Nextera XT library-preparation component", K.CATALYST)
    adapters = g.input("kit_adapters", "Inferred Nextera XT S5 and S7 transfer arms", K.ADAPTER,
                       inferred=True, source=INDEX_SOURCE)
    tagged = g.product("tagged", "Representative fragment with opposite transfer arms",
                       K.MOLECULAR, state=tagmented_view(), inferred=True)
    other_fragments = g.product("other_tagged", "Other tagmented fragment classes", K.MOLECULAR)
    g.react("tagment", "Tagment the selected amplicon with Nextera XT", S.TAGMENTATION,
            [(tagment_input, R.TEMPLATE), (adapters, R.STRUCTURAL), (tn5, R.CATALYST)],
            [tagged, other_fragments], source=INDEX_SOURCE)
    g.mark_terminal(Terminal(other_fragments.id, Disposition.UNRESOLVED,
                             "The selected fragment has opposite arms. Other fragment fates and coverage remain open."))
    i5 = g.input("index_i5", I5.name, K.OLIGO, state=I5, inferred=True, source=INDEX_SOURCE)
    i7 = g.input("index_i7", I7.name, K.OLIGO, state=I7, inferred=True, source=INDEX_SOURCE)
    kit_pcr = g.input("kit_pcr", "Source sequencing-library PCR component", K.CATALYST)
    indexed = g.product("indexed", "IDT UD-indexed fragment with both flow-cell ends", K.LIBRARY,
                        state=indexed_family(), inferred=True)
    g.react("index_library", "Copy the transferred arms and add the dual-indexed PCR tails", S.PCR,
            [(tagged, R.TEMPLATE), (i5, R.STRUCTURAL), (i7, R.STRUCTURAL), (kit_pcr, R.CATALYST)], [indexed],
            geometry=PCRGeometry.unavailable(tagged.state,
                reason="The representative complementary primer sites are supplied by copying the transferred arms. "
                       "The founder fragment, gap geometry, product fractions and the DIMPLE PCR schedule are not printed."),
            source=INDEX_SOURCE)
    spri = g.input("spriselect", "source SPRISelect library selection at a 0.9× beads-to-sample ratio", K.SELECTION)
    cleaned = g.product("cleaned_indexed", "selected indexed Kir2.1 fragment family", K.MOLECULAR, state=indexed.state)
    removed = g.product("library_waste", "unretained sequencing-library material", K.WASTE)
    g.react("select_library", "Select the indexed sequencing-library products", S.CLEANUP,
            [(indexed, R.TEMPLATE), (spri, R.SELECTION)], [cleaned, removed], changes_molecule=False,
            relations=(MolecularRelation.STRAND_ORDER,))
    g.discard(removed, "Unretained cleanup classes; fragment-size distributions, end-combination fates and coverage are not assigned from kit family names.")
    qubit = g.product("final_qc", "Qubit HS analytical material", K.QC)
    tapestation = g.product("final_tapestation", "Agilent 2200 TapeStation analytical material", K.QC)
    retained = g.product("checked_library", "Indexed library retained for pooling", K.MOLECULAR,
                         state=cleaned.state)
    g.react("allocate_final_qc", "Reserve material for Qubit and TapeStation checks", S.SPLIT,
            [(cleaned, R.TEMPLATE)], [qubit, tapestation, retained], changes_molecule=False)
    for assay in (qubit, tapestation):
        g.mark_terminal(Terminal(assay.id, Disposition.QC, "Source analytical material. Volume and assay order remain open."))
    peers = g.input("other_indexed_samples", "Other independently indexed and checked samples", K.MOLECULAR)
    ready = g.product("sequencing_library", "Sequencing pool with selected Kir2.1 fragment family shown",
                      K.LIBRARY, state=retained.state)
    g.react("pool_libraries", "Pool indexed and checked samples for sequencing", S.POOL,
            [(retained, R.TEMPLATE), (peers, R.TEMPLATE)], [ready], changes_molecule=False)
    g.declare_reviewed_scope(("allocate_final_qc", "other_indexed_samples", "pool_libraries"), SOURCE)
    g.sequence(ready, SequencingPlan(library=ready.state,
        primers=(sp.NEXTERA["R1"], sp.NEXTERA["R2"]), acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "include", "Read 2": "include"},
        deposited_reads=(KIR21_DEPOSIT,),
        limitation="The kit names support the inferred fixed ends and compatible mate sites. "
                   "The exact index product member, acquired index cycles and genomic fragment coordinates remain open."))
    # Independent, curator-written source inventory, populated as literal IDs below.
    g.declare_reviewed_scope(SOURCE_INVENTORY, SOURCE)
    return g.require_publishable()


SOURCE_INVENTORY = (
    's1_of',
    's1_or',
    's1_gf',
    's1_gr',
    's1_oligo_pcr',
    's1_oligo_cleanup',
    's1_gene_pcr',
    's1_gene_cleanup',
    's1_cut',
    's1_join',
    's1_recover',
    's2_of',
    's2_or',
    's2_gf',
    's2_gr',
    's2_oligo_pcr',
    's2_oligo_cleanup',
    's2_gene_pcr',
    's2_gene_cleanup',
    's2_cut',
    's2_join',
    's2_recover',
    's3_of',
    's3_or',
    's3_gf',
    's3_gr',
    's3_oligo_pcr',
    's3_oligo_cleanup',
    's3_gene_pcr',
    's3_gene_cleanup',
    's3_cut',
    's3_join',
    's3_recover',
    's4_of',
    's4_or',
    's4_gf',
    's4_gr',
    's4_oligo_pcr',
    's4_oligo_cleanup',
    's4_gene_pcr',
    's4_gene_cleanup',
    's4_cut',
    's4_join',
    's4_recover',
    's5_of',
    's5_or',
    's5_gf',
    's5_gr',
    's5_oligo_pcr',
    's5_oligo_cleanup',
    's5_gene_pcr',
    's5_gene_cleanup',
    's5_cut',
    's5_join',
    's5_recover',
    's6_of',
    's6_or',
    's6_gf',
    's6_gr',
    's6_oligo_pcr',
    's6_oligo_cleanup',
    's6_gene_pcr',
    's6_gene_cleanup',
    's6_cut',
    's6_join',
    's6_recover',
    's7_of',
    's7_or',
    's7_gf',
    's7_gr',
    's7_oligo_pcr',
    's7_oligo_cleanup',
    's7_gene_pcr',
    's7_gene_cleanup',
    's7_cut',
    's7_join',
    's7_recover',
    's8_of',
    's8_or',
    's8_gf',
    's8_gr',
    's8_oligo_pcr',
    's8_oligo_cleanup',
    's8_gene_pcr',
    's8_gene_cleanup',
    's8_cut',
    's8_join',
    's8_recover',
    's9_of',
    's9_or',
    's9_gf',
    's9_gr',
    's9_oligo_pcr',
    's9_oligo_cleanup',
    's9_gene_pcr',
    's9_gene_cleanup',
    's9_cut',
    's9_join',
    's9_recover',
    'ols',
    'reference',
    'primestar',
    'bsai',
    'ligation',
    'cleanup',
    'gel',
    'kanamycin',
    'pool_sublibraries',
    'bsmbi',
    'landing_recipient',
    'transfer_cut',
    'transfer_join',
    'samples',
    'assay_boundary',
    'target_f',
    'target_r',
    'enrich_target',
    'target_select',
    'nextera_xt',
    'kit_adapters',
    'tagment',
    'index_i5',
    'index_i7',
    'kit_pcr',
    'index_library',
    'spriselect',
    'select_library',
    'sequencing_library',
)


def render_page():
    graph = protocol_graph()
    readout = SequencingReadout(
        "sequencing_library",
        caption="Inferred Kir2.1 library with Nextera DNA UD ends",
        reads=(SourceRead("Read 1", "151 cycles (SRR23304765)", "Sequence from one end of the variant-bearing fragment", "include"),
               SourceRead("Read 2", "151 cycles (SRR23304765)", "Sequence from the opposite end of the fragment", "include")),
        after_html="<p>The paired reads are aligned to identify variants. The sample-index regions identify pooled libraries.</p>",
    )
    paths = []
    for number in range(1, 10):
        paths.extend(((f"s{number}_gene_clean", ()), (f"s{number}_selected", (f"s{number}_gene_cleanup",))))
    paths.append(("sequencing_library", tuple(f"s{i}_recover" for i in range(1, 10))))
    return assemble_page(graph, (
        head(TITLE), '<div class="wrap" data-protocol-complete="true">', f"<h1>{TITLE}</h1>",
        '<p class="research-notes"><a href="01_dimple.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('<a href="https://doi.org/10.1186/s13059-023-02880-6">Macdonald et al., Genome Biology (2023)</a>'),
        '<h2>From the recovered Kir2.1 amplicon to the sequencing pool</h2>',
        '<p>The gel-purified amplicon acquires Nextera transfer arms. Index PCR adds '
        'the inferred IDT UD primer tails. The retained library passes through '
        'size selection and QC before pooling for the NovaSeq run.</p>',
        protocol_graph_panels(graph, paths=tuple(paths), collapse_precursors=True,
                              first_view=(("sequencing_library", "tagment_input"),)),
        readout.render(graph),
        '<details><summary>Kir2.1 source scope and primer orders</summary>',
        info("Kir2.1 source branch, with all nine Table S3 primer sets. The vector map and the BsmBI transfer ends for Kir2.1 are not printed; oligo members shown are representative. INFERRED: intended variant-side junctions are marked; actual insert ends are not inferred as source facts from a matching backbone. The cell-assay boundary is explicitly unmodelled. No sequence check establishes genotype, library balance, editing, protein function, coverage or fitness."),
        info("Amplification handles and variable length buffers stay outside the transferred variant region. BsaI sublibrary assembly, pooling and BsmBI landing-pad transfer are separate operations. Target-specific CATG/GGGT values reported for other genes are not assigned to Kir2.1. The representative IDT Nextera family has two ten-base variable index intervals. The installed index pair and sequencing cycles remain open."),
        OligoSection("Published Kir2.1 primers", tuple(OligoEntry(f"subpool{n} {label}", (bp(label, seq),))
            for n, of, orev, gf, gr in SPECS for label, seq in
            (("oligo forward", of), ("oligo reverse", orev), ("gene forward", gf), ("gene reverse", gr))) + (
                OligoEntry("cell_line_for_3", (bp("target forward", TARGET_F),)),
                OligoEntry("P2A_cell_line_rev", (bp("target reverse", TARGET_R),)))),
        info("Sublibrary amplification handles are removed before the variant region becomes part of the assayed material. Computational filtering of undesigned variants happens after sequencing."),
        '</details>',
        "</div>",
    ))


def selftest():
    import csv
    from checks import Check, Source, have
    from chemistry_validation import Status, check_graph
    from plasmid import BsaI, Plasmid, digest
    from storage import sources_root
    check = Check(); graph = protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    check("The sequenced pool carries the indexed product through cleanup and QC",
          plan.library is graph.materials["indexed"].state, True)
    check("The IDT Nextera family contributes both fixed arms and ten-base index slots",
          tuple((primer.segments[0].top, len(primer.segments[1].top)) for primer in (I5, I7)),
          ((P5, 10), (P7, 10)))
    check("Both compatible deposited mates start on the Kir2.1 insert",
          tuple(sp.locate(plan.library, primer).reads_from for primer in plan.primers),
          (INSERT.name, INSERT.name))
    check("source-scoped Kir2.1 graph has no contradictory molecular claims",
          [c for c in check_graph(graph) if c.status is Status.CONTRADICTORY], [])
    for n, of, orev, gf, gr in SPECS:
        known = gf.upper() + "N" * 30 + revcomp(gr.upper())
        cuts = digest(Plasmid("synthetic primer-end fixture", known, circular=False), BsaI)
        fragment = backbone_fragment(n, gf, gr)
        check(f"subpool{n} known primer-written BsaI ends agree with independent cuts",
              (fragment.left, fragment.right), tuple(c.overhang for c in cuts))
    source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
        "s13059-023-02880-6_supp_13059_2023_2880_MOESM6_ESM.xlsx.txt",
        "Published Additional file6 TableS3, doi:10.1186/s13059-023-02880-6; tools/get_sources.py and tools/doctext.py")
    if have(check, source, label="Kir2.1 source primer assignment"):
        rows = list(csv.reader(source.path.read_text().split("\n")[1:], delimiter="\t"))
        for n, of, orev, gf, gr in SPECS:
            for prefix, sequence in ((f"Kir21_oligoP_DMS-{n}_F",of),(f"Kir21_oligoP_DMS-{n}_R",orev),
                                     (f"Kir21_geneP_Mut-{n}_F",gf),(f"Kir21_geneP_Mut-{n}_R",gr)):
                original = [r[1] for r in rows if len(r)>1 and r[0].split(" ")[0] == prefix]
                check(prefix + " source assignment/case preserved", original, [sequence])
    check.report()
