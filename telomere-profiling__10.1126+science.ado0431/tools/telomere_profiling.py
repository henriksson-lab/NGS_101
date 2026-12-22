"""Telomere Profiling enrichment workflow (Karimian et al. 2024).

Provenance (round 2026-10-17-deferred-followup-03): reaction details and oligos come
from the published Science Supplementary Materials (science.ado0431_sm.pdf, printed
doi:10.1126/science.ado0431): Materials and Methods pp. 3-4 (.pdf.txt lines 77-147),
fig. S1A (lines 262-281; NB50 TeloTag with its six splints) and Table S3 (p. 20, lines
2296-2357; fourteen TeloTags).  The bioRxiv v2 preprint used in earlier rounds is
superseded and no longer supplies any modelled value.
"""
from __future__ import annotations
from copy import deepcopy
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import (Construct, Scene, Segment, complement_segments, feature,
                      feature_rows, oligo, revcomp, strand_row)
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            Disposition, StepKind, Terminal)
from protocol_model import molecule, role
from nanopore_library import LA_BOTTOM as ONT_ADAPTER_BOTTOM, LA_TOP as ONT_ADAPTER_TOP
from telomere import AffinityCapture, HUMAN_C_REPEAT, TelomereEnd

TITLE = "Telomere Profiling"
SOURCE = 'Karimian et al. 2024, <a href="https://doi.org/10.1126/science.ado0431">doi:10.1126/science.ado0431</a>.'
PUBLISHED = ('Karimian et al. 2024 Science Supplementary Materials, Materials and Methods '
             '(science.ado0431_sm.pdf pp. 3–4)')
PUBLISHED_TABLE = ('Karimian et al. 2024 Science Supplementary Materials, Table S3 (p. 20) and fig. S1A')
SOURCE_OLIGO_EXCEPTIONS = {
    "telotag_splints": ("Fig. S1A of the published Supplementary Materials (.pdf.txt lines 275–281) prints the six "
                        "NB50 splints written 3′→5′ beneath the TeloTag, so they are not 5′→3′ text matches; "
                        "each reversed row equals one derived NB50 splint (checked by script this round)."),
}
SITE_NAMES = {"GAATTC": "EcoRI", "CGATCG": "PvuI-HF"}

TELOTAG_TOPS = {
    "NB50": "CCCTCCGATAATGGACTTTGGTAACTTCCTGCGTTGCGTACAGCAATCAGGCGCGCCGAATTCCGATCGTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB65": "CCCTCCGATATTCTCAGTCTTCCTCCAGACAAGGTGCGTACAGCAATCAGGCGCGCCGAATTCCGATCGTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB68": "CCCTCCGATAGAATCTAAGCAAACACGAAGGTGGTGCGTACAGCAATCAGGCGCGCCGAATTCCGATCGTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB88": "CCCTCCGATATCTTCTACTACCGATCCGAAGCAGTGCGTACAGCAATCAGGCGCGCCGAATTCCGATCGTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB01": "CCCTCCGATACACAAAGACACCGACAACTTTCTTTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB02": "CCCTCCGATAACAGACGACTACAAACGGAATCGATGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB15": "CCCTCCGATAAGGTCTACCTCGCTAACACCACTGTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB19": "CCCTCCGATAGTTCCTCGTGCAGTGTCAAGAGATTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB20": "CCCTCCGATATTGCGTCCTGTTACGAGAACTCATTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB66": "CCCTCCGATACCGATCCTTGTGGCTTCTAACTTCTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB67": "CCCTCCGATAGTTTGTCATACTCGTGTGCTCACCTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB69": "CCCTCCGATATACAGTCCGAGCCTCATGTGATCTTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB70": "CCCTCCGATAACCGAGATCCTACGAATGGAGTGTTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
    "NB72": "CCCTCCGATATAGCTGACTGTCTTCCATACCGACTGCGTACAGCAATCAGGCGCGCCCGATCGGAATTCTTAATTAATGGTGGACTCTATGACCGTTCA",
}
# Table S3 prints the 14 TeloTags in this order: NB50, NB65, NB68, NB88, NB01, NB02, NB15,
# NB19, NB20, NB66, NB67, NB69, NB70, NB72 (top strands only; no splint table).
TELOMERE_ARMS = tuple(
    (HUMAN_C_REPEAT * 4)[offset:offset + 18]
    for offset in (5, 4, 3, 2, 1, 0)
)


def top_parts(name="NB50"):
    sequence = TELOTAG_TOPS[name]
    return (
        Segment("5-prime TeloTag ligating flank", sequence[:10], "r3"),
        Segment("24-nt TeloTag sample barcode", sequence[10:34], "cbc",
                feature=feature("telotag_sample_index", "sample_index", "whitelist",
                                whitelist="Karimian et al. Extended Data Table 2")),
        Segment("barcode flank", sequence[34:49]),
        Segment("AscI", sequence[49:57], "r3"),
        # NB50/65/68/88 carry EcoRI before PvuI; the other ten Table S3 tags carry
        # PvuI before EcoRI. Label each site by its bases.
        Segment(SITE_NAMES[sequence[57:63]], sequence[57:63], "r3"),
        Segment(SITE_NAMES[sequence[63:69]], sequence[63:69], "r3"),
        Segment("PacI", sequence[69:77], "r3"),
        Segment("paired post-PacI flank", sequence[77:87]),
        Segment("3-prime biotin tail", sequence[87:]),
    )


def splint_family(name="NB50"):
    """The six exact phase splints, derived from their paired TeloTag strand."""
    paired_top = TELOTAG_TOPS[name][:-12]
    return tuple(revcomp(paired_top) + arm for arm in TELOMERE_ARMS)


# Published discrepancies shown on the page (both locations are in the published
# Supplementary Materials or article; the model's choice follows each entry).
PUBLISHED_DISCREPANCIES = (
    "Order: the published Results summary (author manuscript JATS line 122) lists TeloTag ligation, then DNA digestion; "
    "the Supplementary Materials and Methods (p. 3) digest 40 µg gDNA with ClaI and heat-inactivate before the tagging "
    "ligation. The model follows the Methods, which give the step conditions",
    "Units: TeloTag annealing is printed as '5mM' of each splint and '30 mM' of biotinylated adapter, diluted 1:100 and then "
    "used as '0.3μM duplex TeloTag adapter' (Methods p. 3). The printed units are inconsistent and are shown unresolved",
    "Table label: the Methods say the TeloTag and splint sequences are 'listed in table S2', but Table S2 is telomere lengths; "
    "Table S3 lists the TeloTag top strands, and only the NB50 splints are printed (fig. S1A). The model uses Table S3 and "
    "fig. S1A",
)

TELOTAG_CONSTRUCT=Construct(top_parts(), name="NB50 barcoded TeloTag")
CAPTURE=AffinityCapture("biotin","adapter-encoded restriction site")


def oligos():
    top_rows = [
        oligo(name + " TeloTag", top_parts(name), mods="/5Phos/",
              three="/3BioTEG/-3′")
        for name in TELOTAG_TOPS
    ]
    splint_rows = [  # fig. S1A prints these NB50 splints 3′→5′
        oligo(f"NB50.C{i}", (Segment(f"NB50.C{i}", sequence),))
        for i, sequence in enumerate(splint_family(), 1)
    ]
    return (*top_rows, *splint_rows)


def _telotag_stock_scene():
    paired = complement_segments(top_parts()[:-1])
    sc = Scene()
    sc.strand("splint", [*paired, Segment("telomere-complement arm", TELOMERE_ARMS[0], "r2")],
              label="NB50.C1 splint")
    sc.anneal("TeloTag", top_parts(), to="splint",
              pair=("5-prime TeloTag ligating flank", "5-prime TeloTag ligating flank'"),
              unpaired=("3-prime biotin tail",), label="NB50 TeloTag",
              above=True, mod5="p", mod3="BioTEG")
    sc.mark("TeloTag", "24-nt TeloTag sample barcode", "published 24-nt barcode")
    sc.ligation_end("TeloTag", "5-prime TeloTag ligating flank", kind="splinted",
                    polarity="5-prime", owner="adapter",
                    text="splinted terminal TeloTag ligation")
    return sc


def _chromosome_end_scene():
    end = TelomereEnd(overhang_copies=3)
    chromosome = [Segment("subtelomere", "X" * end.subtelomere_bases, placeholder=True),
                  Segment("duplex telomere", end.duplex, "r1"),
                  Segment("G-rich overhang", revcomp(TELOMERE_ARMS[0]), "r2")]
    sc = Scene()
    sc.strand("G-rich strand", chromosome, label="Representative native telomere end")
    bottom = complement_segments(chromosome[:2])
    sc.anneal("C-rich strand", bottom, to="G-rich strand",
              pair=("duplex telomere'", "duplex telomere"), label="Chromosome")
    return sc


def _telotag_contact(adapter, template):
    sc = deepcopy(adapter)
    chromosome = template.strands["G-rich strand"].segs
    sc.anneal("G-rich strand", chromosome, to="splint",
              pair=("G-rich overhang", "telomere-complement arm"),
              unpaired=("subtelomere", "duplex telomere"), label="Chromosome")
    sc.anneal("C-rich strand", template.strands["C-rich strand"].segs, to="G-rich strand",
              pair=("duplex telomere'", "duplex telomere"), label="Chromosome")
    sc.footer("** HiFi Taq DNA ligase seals the TeloTag 5′ phosphate at the chromosome end",
              "TeloTag", "5-prime TeloTag ligating flank")
    return sc

def _tagged_chromosome_scene(precursor):
    """One sealed phase example using the same paired strands as the ligation input."""
    chromosome = precursor.strands["G-rich strand"].segs
    tag = precursor.strands["TeloTag"].segs
    splint = precursor.strands["splint"].segs
    bottom = precursor.strands["C-rich strand"].segs
    scene = Scene()
    scene.strand("tagged", [*chromosome, *tag], label="Tagged chromosome", mod3="BioTEG")
    scene.anneal("splint", splint, to="tagged",
                 pair=("telomere-complement arm", "G-rich overhang"),
                 label="NB50.C1 splint")
    scene.anneal("C-rich", bottom, to="tagged", pair=("duplex telomere'", "duplex telomere"),
                 label="Chromosome")
    scene.junction("tagged", "G-rich overhang", "5-prime TeloTag ligating flank",
                   "Sealed terminal junction")
    return scene



PVUI_SOURCE = "NEB PvuI-HF R3150, source cut CG↑AT↓CG with a two-base 3′ AT overhang"
ONT_SOURCE = "ONT SQK-LSK110 genomic DNA guide GDE_9108_v110_revY_11Mar2026, DNA repair/end-prep and adapter ligation"
ONT_CHTD = ("ONT Chemistry Technical Document CHTD_500 v1 rev AV (24 July 2026), section 15 "
            "Adapter sequences; current-kit strands, drawn inferred for SQK-LSK110 AMX-F")


def _released_telotag_end(retained, *, end_prepared=False):
    """Derive the chromosome-side NB50 boundary from the retained product."""
    if end_prepared:
        *body, _ = retained.strands["telomere"].segs
        splint = retained.strands["retained splint"].segs
        bottom = retained.strands["C-rich"].segs
        terminus = Segment("Added 3′ dA", "A", inferred=True)
    else:
        chromatin = retained.strands["tagged"].segs
        site_index = next(i for i, part in enumerate(chromatin) if part.name == "PvuI-HF")
        site = chromatin[site_index].top
        if site != "CGATCG":
            raise ValueError("the NB50 release site must match PvuI-HF")
        paired_tag = [*chromatin[3:site_index], Segment("Retained PvuI paired bases", site[:2])]
        body = [*chromatin[:3], *paired_tag]
        splint = [*complement_segments(paired_tag), retained.strands["splint"].segs[-1]]
        bottom = retained.strands["C-rich"].segs
        terminus = Segment("PvuI 3′ overhang", site[2:4], inferred=True)
    view = Scene()
    view.strand("telomere", [*body, terminus],
                label="Representative chromosome-side NB50 product", mod3="OH")
    view.anneal("retained splint", splint, to="telomere",
                pair=("telomere-complement arm", "G-rich overhang"),
                label="Retained NB50.C1 splint",
                mod5="" if end_prepared else "phosphate from PvuI cleavage")
    view.anneal("C-rich", bottom, to="telomere",
                pair=("duplex telomere'", "duplex telomere"), label="Native C-rich strand")
    view.junction("telomere", "G-rich overhang", "5-prime TeloTag ligating flank",
                  text="Sealed terminal TeloTag junction")
    if end_prepared:
        view.ligation_end("telomere", terminus.name, kind="cohesive", polarity="3-prime",
                          owner="substrate", text="Kit-reference 3′ dA")
    else:
        view.mark("telomere", terminus.name, "Derived PvuI cleavage end")
    return view


def _ont_ligation_reference(substrate):
    """Local compatible end projection for the delegated A-tailed workflow."""
    from copy import deepcopy
    ready = deepcopy(substrate)
    tagged = ready.strands["telomere"].segs
    splint = ready.strands["retained splint"].segs
    tail = tagged[-1]
    # ONT CHTD_500 section 15 prints the adapter DNA of current kits; the same top
    # strand is shared by the Ligation, Native and Rapid adapters.  It is drawn,
    # inferred, as the DNA part of the SQK-LSK110 AMX-F (2026-12-20 standard-vendor rule).
    # ONT's Dorado LSK110 template carries the same CCTG start (class b,
    # ref/concepts/ont_adapter_disclosure.md).
    dt = Segment("adapter 3′ dT", ONT_ADAPTER_TOP[-1], "r2", inferred=True)
    if dt.top != revcomp(tail.top):
        raise ValueError("the ONT adapter 3' dT must pair with the end-prep 3' dA")
    stem = Segment("ONT adapter top strand", ONT_ADAPTER_TOP[:-1], "r2", inferred=True)
    partner = Segment("ONT adapter bottom strand", ONT_ADAPTER_BOTTOM, "r2", inferred=True)
    ready.anneal("reference AMX-F arm", (stem, dt), to="telomere",
                 pair=(dt.name, tail.name), mod3="OH",
                 label="INFERRED ONT adapter top strand (CHTD section 15)")
    ready.anneal("opposite AMX-F arm", (partner,), to="reference AMX-F arm",
                 pair=(partner.name, stem.name), above=True,
                 label="INFERRED ONT adapter bottom strand; motor protein not published")
    ready.ligation_end("reference AMX-F arm", dt.name, kind="cohesive", polarity="3-prime")

    joined = Scene()
    joined.strand("adapted tagged telomere", (*tagged, partner))
    joined.anneal("joined splint strand", (stem, dt, *splint), to="adapted tagged telomere",
                  pair=("telomere-complement arm", "G-rich overhang"))
    joined.anneal("C-rich", ready.strands["C-rich"].segs, to="adapted tagged telomere",
                  pair=("duplex telomere'", "duplex telomere"))
    joined.junction("adapted tagged telomere", tail.name, partner.name, "INFERRED sealed tag–adapter junction")
    joined.junction("joined splint strand", dt.name, splint[0].name, "INFERRED sealed adapter–splint junction")
    joined.note("adapted tagged telomere", "ONT does not publish the motor protein, the leader and "
                "spacers 5′ of CCTG, or how the motor is loaded on this adapter DNA.")
    return ready, joined


def ont_adapter_stock() -> Scene:
    """INFERRED DNA part of the SQK-LSK110 AMX-F, from the CHTD section 15 strands."""
    sc = Scene()
    sc.strand("adapter top", [Segment("ONT adapter top strand", ONT_ADAPTER_TOP[:-1], "r2", inferred=True),
                              Segment("adapter 3′ dT", ONT_ADAPTER_TOP[-1], "r2", inferred=True)],
              label="INFERRED ONT adapter top strand (CHTD section 15)")
    sc.anneal("adapter bottom", [Segment("ONT adapter bottom strand", ONT_ADAPTER_BOTTOM, "r2", inferred=True)],
              to="adapter top", pair=("ONT adapter bottom strand", "ONT adapter top strand"),
              label="INFERRED ONT adapter bottom strand")
    sc.note("adapter top", "CCTG start also in ONT's Dorado LSK110 template. ONT does not publish the "
            "motor protein, leader, spacers or bottom-strand tether contact.")
    return sc


def _cleanup(g, substrate, ident, label, beads_label, kept_label, waste_label, why):
    beads = g.input(ident + "_beads", beads_label, MaterialKind.SELECTION, source=PUBLISHED)
    kept = g.product(ident + "_eluate", kept_label, MaterialKind.MOLECULAR,
                     state=substrate.state, source=PUBLISHED)
    waste = g.product(ident + "_waste", waste_label, MaterialKind.WASTE, source=PUBLISHED)
    g.react(ident, label, StepKind.CLEANUP,
            ((substrate, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, waste),
            source=PUBLISHED, changes_molecule=False)
    g.discard(waste, why)
    return kept


def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph(TITLE, authority=SOURCE)
    top = g.input("telotag_top", "NB50 TeloTag (/5Phos/ … /3BioTEG/), representative of the 14 Table S3 barcodes",
                  MaterialKind.OLIGO, state=TELOTAG_TOPS["NB50"], source=PUBLISHED_TABLE)
    splints = g.input("telotag_splints", "NB50.C1–C6 phase splints", MaterialKind.OLIGO,
                      state=splint_family("NB50"), source=PUBLISHED_TABLE)
    buffer = g.input("hifi_taq_buffer", "HiFi Taq DNA Ligase Reaction Buffer (NEB M0647S); printed 5mM each splint, 30 mM adapter",
                     MaterialKind.CONDITION, source=PUBLISHED)
    duplex = g.product("telotag_duplex", "annealed duplex TeloTag (diluted 1:100 in 1x Taq buffer)",
                       MaterialKind.ADAPTER, state=_telotag_stock_scene(), source=PUBLISHED)
    g.react("anneal_telotag", "Anneal TeloTag to its six splints (99 °C, −1 °C/min)", StepKind.HYBRIDIZATION,
            ((splints, InputRole.TEMPLATE), (top, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION)),
            (duplex,), source=PUBLISHED)
    gdna = g.input("genomic_dna", "40 µg high-molecular-weight genomic DNA", MaterialKind.BIOLOGICAL,
                   state=_chromosome_end_scene(),
                   primary=True, source=PUBLISHED)
    enzyme = g.input("internal_enzyme", "3 µL ClaI (NEB R0197S)", MaterialKind.CATALYST, source=PUBLISHED)
    digested = g.product("digested", "restriction-shortened DNA with native telomere ends",
                         MaterialKind.MOLECULAR, state=gdna.state, source=PUBLISHED)
    g.react("digest_internal", "Digest genomic DNA (37 °C 2 h; 65 °C 20 min)", StepKind.DIGESTION,
            ((gdna, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)), (digested,), source=PUBLISHED)
    ligase = g.input("hifi_taq_ligase", "1 µL HiFi Taq DNA Ligase (NEB M0647S) per 50 µL with 4 µg DNA",
                     MaterialKind.CATALYST, source=PUBLISHED)
    ligation_buffer = g.input("tagging_ligation_buffer", "5 µL of 10× HiFi Taq DNA Ligase Reaction Buffer per 50 µL",
                              MaterialKind.CONDITION, source=PUBLISHED)
    contact = _telotag_contact(duplex.state, digested.state)
    tagged = g.product("telotagged", "biotin-TeloTag ligated to the native chromosome terminus",
                       MaterialKind.MOLECULAR, state=_tagged_chromosome_scene(contact), source=PUBLISHED)
    g.react("ligate_telotag", "Ligate duplex TeloTag (4 µL 0.3 µM; 65 °C 5 min, then 15 × [65 °C 1 min, 45 °C 3 min])",
            StepKind.LIGATION,
            ((digested, InputRole.TEMPLATE), (duplex, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST),
             (ligation_buffer, InputRole.CONDITION)),
            (tagged,), source=PUBLISHED,
            geometry=AdapterLigationGeometry.known(
                "splinted", contact,
                statement="NB50.C1 shows one compatible phase for the ligation of the "
                          "TeloTag 5′ phosphate to the native chromosome 3′ end. "
                          "The source supplies six cyclic phases."))
    peers = g.input("other_tagging_reactions", "TeloTagged DNA from the other tagging reactions",
                    MaterialKind.MOLECULAR,source=PUBLISHED)
    pool = g.product("tagging_pool", "Combined TeloTag ligation reactions",
                     MaterialKind.MOLECULAR,state=tagged.state,source=PUBLISHED)
    g.react("pool_tagging_reactions","Pool the tagging reactions before SPRI cleanup",StepKind.POOL,
            ((tagged,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pool,),
            changes_molecule=False,source=PUBLISHED)
    cleaned = _cleanup(g, pool, "spri", "Purify pooled TeloTagged DNA with SPRIselect",
                       "SPRIselect beads (Beckman Coulter B23318)", "Recovered TeloTagged gDNA",
                       "Excess TeloTag adapters and unretained fractions", "Removed during bead recovery.")
    qc = g.product("tagged_dna_qubit_sample","Qubit dsDNA BR recovery sample",MaterialKind.QC)
    retained = g.product("measured_tagged_dna","Tagged gDNA retained after Qubit measurement",
                         MaterialKind.MOLECULAR,state=cleaned.state,source=PUBLISHED)
    g.react("allocate_tagged_dna_qc","Reserve a Qubit sample before affinity enrichment",
            StepKind.SPLIT,((cleaned,InputRole.TEMPLATE),),(qc,retained),
            changes_molecule=False,source=PUBLISHED)
    g.mark_terminal(Terminal(qc.id,Disposition.QC,"Used to quantify recovered genomic DNA."))
    beads = g.input("streptavidin", "Dynabeads MyOne Streptavidin C1 (65001), 1 µg : 250 ng DNA, kilobaseBINDER binding buffer",
                    MaterialKind.SELECTION, source=PUBLISHED)
    captured = g.product("captured", "bead-bound biotin-TeloTag telomere DNA", MaterialKind.MOLECULAR,
                         state=retained.state, source=PUBLISHED)
    unbound = g.product("unbound", "background genomic DNA without biotin-TeloTag", MaterialKind.WASTE, source=PUBLISHED)
    g.react("capture", "Bind to streptavidin (RT 20 min); wash 2× kilobaseBINDER wash, 1× EB, 1× rCutSmart, 1× EB",
            StepKind.AFFINITY_CAPTURE, ((retained, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (captured, unbound), source=PUBLISHED)
    g.discard(unbound, "removed in the binding supernatant and washes")
    release_enzyme = g.input("release_enzyme", "3 µL PvuI (NEB R3150S) in 72 µL 1X rCutSmart",
                             MaterialKind.CATALYST, source=PUBLISHED)
    released = g.product("released", "telomere molecules released at a TeloTag restriction site",
                         MaterialKind.MOLECULAR,
                         state=_released_telotag_end(captured.state), inferred=True,
                         source=PUBLISHED + "; " + PVUI_SOURCE)
    stub = g.product("bead_stub", "bead-bound biotinylated TeloTag remnant", MaterialKind.WASTE, source=PUBLISHED)
    g.react("release", "Release telomeres by PvuI digestion at the TeloTag (37 °C 30 min; 65 °C 20 min)",
            StepKind.DIGESTION, ((captured, InputRole.TEMPLATE), (release_enzyme, InputRole.CATALYST)),
            (released, stub), source=PUBLISHED)
    g.discard(stub, "remains on the magnetically separated streptavidin beads")
    recovery_source = PUBLISHED + " Supplementary Methods pp. 4–5, PvuI release and tagged DNA quantification."
    assay_sample = g.product("released_telomere_assay", "Separate recovered tagged DNA assay aliquot",
                             MaterialKind.QC, state=released.state)
    sequencing_stock = g.product("released_telomere_stock", "Released tagged DNA retained for ONT end preparation",
                                  MaterialKind.MOLECULAR, state=released.state)
    g.react("allocate_telomere_quantification", "Separate an aliquot to quantify recovered tagged DNA",
            StepKind.SPLIT, ((released, InputRole.TEMPLATE),), (assay_sample, sequencing_stock),
            source=recovery_source, changes_molecule=False)
    qubit = g.input("telomere_qubit", "Qubit dsDNA HS assay kit",
                    MaterialKind.CONDITION, source=recovery_source)
    readout = g.product("released_telomere_quantity", "Qubit measurement of recovered tagged DNA",
                        MaterialKind.QC)
    g.react("quantify_released_telomeres", "Measure recovered tagged DNA with Qubit",
            StepKind.GENERIC, ((assay_sample, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
            (readout,), source=recovery_source, changes_molecule=False)
    g.mark_terminal(Terminal(readout.id, Disposition.QC, "Independent analytical measurement."))
    end_prep = g.input("ont_end_prep", "SQK-LSK110 reference repair and end-prep enzyme mixes",
                       MaterialKind.CATALYST, source=ONT_SOURCE)
    end_prepared = g.product(
        "ont_end_prepared", "End-prepared PvuI eluate, representative TeloTag end",
        MaterialKind.MOLECULAR, state=_released_telotag_end(sequencing_stock.state, end_prepared=True),
        source=ONT_SOURCE, inferred=True)
    g.react("prepare_ont_ends", "INFERRED — repair and dA-tail the released DNA before ONT ligation",
            StepKind.END_REPAIR, ((sequencing_stock, InputRole.TEMPLATE), (end_prep, InputRole.CATALYST)),
            (end_prepared,), source=ONT_SOURCE)
    end_beads = g.input("ont_end_cleanup_beads", "AMPure XP for the reference post-end-prep recovery",
                        MaterialKind.SELECTION, source=ONT_SOURCE, inferred=True)
    ligation_ready = g.product("ont_ligation_ready", "Recovered tagged DNA with prepared ends",
                               MaterialKind.MOLECULAR, state=end_prepared.state,
                               source=ONT_SOURCE, inferred=True)
    end_waste = g.product("ont_end_cleanup_waste", "Reference bead cleanup supernatant and washes",
                          MaterialKind.WASTE)
    g.react("recover_ont_ends", "INFERRED — recover the end-prepared DNA before ligation",
            StepKind.CLEANUP, ((end_prepared, InputRole.TEMPLATE), (end_beads, InputRole.SELECTION)),
            (ligation_ready, end_waste), changes_molecule=False, source=ONT_SOURCE)
    g.discard(end_waste, "The reference removes the wash fractions during bead recovery.")
    motor = g.input("motor_adapter", "SQK-LSK110 sequencing adapter (AMX-F); DNA strands inferred from ONT CHTD",
                    MaterialKind.ADAPTER, state=ont_adapter_stock(), source=PUBLISHED + "; " + ONT_CHTD,
                    inferred=True)
    kit = g.input("motor_ligase", "Quick T4 DNA ligase in the SQK-LSK110 reference", MaterialKind.CATALYST,
                  source=ONT_SOURCE, inferred=True)
    ligation_buffer = g.input("motor_ligation_buffer", "SQK-LSK110 reference Ligation Buffer (LNB)",
                              MaterialKind.CONDITION, source=ONT_SOURCE, inferred=True)
    ready_ref, joined_ref = _ont_ligation_reference(ligation_ready.state)
    library = g.product("library", "Telomere Profiling nanopore library", MaterialKind.LIBRARY,
                        state=joined_ref, inferred=True)
    adapter_end = next(e for e in ready_ref.ligation_ends if e.owner == "adapter")
    substrate_end = next(e for e in ready_ref.ligation_ends if e.owner == "substrate")
    geometry = AdapterLigationGeometry.known(
        "cohesive", ready_ref,
        statement="INFERRED: the SQK-LSK110 guide ligates AMX-F to dA-tailed DNA; ONT CHTD "
                  "section 15 prints the adapter strands with a 3′ dT that pairs the 3′ dA.",
        contact_pairs=((adapter_end, substrate_end),))
    g.react("ligate_motor", "INFERRED — ligate the ONT sequencing adapter to the dA-tailed tag end",
            StepKind.LIGATION,
            ((ligation_ready, InputRole.TEMPLATE), (motor, InputRole.STRUCTURAL),
             (ligation_buffer, InputRole.CONDITION), (kit, InputRole.CATALYST)),
            (library,), source=PUBLISHED, geometry=geometry)
    elution_source = PUBLISHED + " Supplementary Methods p. 5, Nanopore library preparation."
    eluent = g.input("library_eluent", "40 µL Tris-Cl elution buffer",
                     MaterialKind.CONDITION, source=elution_source)
    eluate = g.product("recovered_nanopore_library", "Recovered tagged nanopore library",
                       MaterialKind.LIBRARY,state=library.state)
    residual = g.product("library_elution_residual", "Residual material outside the recovered eluate",
                         MaterialKind.MOLECULAR)
    g.react("recover_nanopore_library", "Recover the adapter-ligated DNA in the final eluate",
            StepKind.EXTRACTION,((library, InputRole.TEMPLATE),(eluent, InputRole.CONDITION)),
            (eluate,residual),changes_molecule=False,source=elution_source)
    g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,
                             "The source does not assign residual recovery or later use."))
    dilution = g.input("library_load_dilution", "Source library dilution; formulation unassigned",
                       MaterialKind.CONDITION, source=elution_source)
    diluted = g.product("diluted_nanopore_library", "Diluted library reserved for three loads",
                         MaterialKind.LIBRARY, state=eluate.state)
    g.react("dilute_library_for_loads", "Dilute the recovered library before load allocation",
            StepKind.GENERIC, ((eluate, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
            (diluted,), changes_molecule=False, source=elution_source)
    initial = g.product("initial_library_load", "First of three diluted library portions",
                        MaterialKind.MOLECULAR, state=diluted.state)
    remaining = g.product("remaining_library_loads", "Two further portions for reload after washing",
                          MaterialKind.MOLECULAR, state=diluted.state)
    g.react("allocate_loads", "Allocate the initial library load and the two reload portions",
            StepKind.SPLIT, ((diluted, InputRole.TEMPLATE),), (initial, remaining),
            changes_molecule=False, source=PUBLISHED)
    g.mark_terminal(Terminal(remaining.id, Disposition.STORED,
                             "Reserved for subsequent loads after the reported flow-cell washes."))
    flowcell = g.input("flowcell", "MinION R9.4.1 FLO-MIN106D flow cell",
                       MaterialKind.CONDITION, source=PUBLISHED)
    loaded = g.product("loaded_library", "TeloTag library applied to the flow cell",
                       MaterialKind.LIBRARY, state=initial.state)
    g.react("load_initial", "Load the first diluted library portion on the flow cell",
            StepKind.GENERIC, ((initial, InputRole.TEMPLATE), (flowcell, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=PUBLISHED)
    g.sequence(loaded, SequencingPlan(acquired_roles=("Sequencing output",),
        limitation="MinION, R9.4.1 FLO-MIN106D flow cells, each library split into three loads of ~16 h with EXP-WSH004 washes; MinKNOW 5.7.5 without live basecalling; Guppy v6 super-high-accuracy basecalling (published Supplementary Materials pp. 4 and 6). Motor entry is platform-driven; no sequencing primer binds the library."))
    g.declare_reviewed_scope(tuple(list(g.materials) + list(g.steps)), SOURCE)
    return g.require_publishable()
