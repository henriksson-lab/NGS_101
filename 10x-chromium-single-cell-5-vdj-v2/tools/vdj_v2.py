"""Version declaration for 10x Next GEM Single Cell 5' V(D)J v2."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "10x-chromium-single-cell-5-vdj" / "tools"),
                str(HERE.parents[1] / "lib"), str(HERE.parents[1])]

from vdj_common import CDNA_FORWARD, CDNA_REVERSE, VDJ_FORWARD, VDJChemistry
import illumina
from chemdraw import Construct, Scene, Segment
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import molecule, role
from adapter_ligation import AdapterLigationGeometry

CHEM = VDJChemistry(
    version="v2", umi_nt=10, guide="CG000331 Rev F",
    cdna_pcr_statement=("CG000331 Rev F Appendix, Protocol Step 2.2 prints both cDNA Primers "
                        "(Forward Partial Read 1 and Reverse Non-poly(dT))."),
    vdj_pcr_statement=("The CG000331 Rev F Appendix (Protocol Steps 3.1 and 3.3) prints every {stage} "
                       "reverse-primer sequence, and its V(D)J Amplification overview states "
                       "that the primers are specific to TCR or BCR constant regions; it does "
                       "not map each oligo to a transcript coordinate."),
    index_pcr_statement=("CG000331 Rev F Appendix, Protocol Step 4.4 prints both Dual Index "
                         "TT Set A primer structures."))
# CG000331 Rev F, Appendix p. 74, Human T Cell Mix 1/2 v2 (PN-2000242/2000246).
HUMAN_T_OUTER = ("TGAAGGCGTTTGCACATGCA", "TCAGGCAGTATCTGGAGTCATTGAG")
HUMAN_T_INNER = ("AGTCTCTCAGCTGGTACACG", "TCTGATGGCTCAAACACAGC")


APPENDIX = "CG000331 Rev F Appendix 'Oligonucleotide Sequences', pp. 72–75"


def _oligo(name: str, segments) -> Construct:
    return Construct(list(segments), name=name)


def ligation_ready_adapter():
    """Adaptor Oligos PN-2000094 as printed (Protocol Step 4.2), with its 3'-T end declared."""
    sc = CHEM.adapter_scene()
    sc.ligation_end("short oligo", "3' T", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def _pcr(g, prefix, template, product, reviewed, *, label, forward, reverse, polymerase,
         geometry, kind=MaterialKind.MOLECULAR):
    """One local PCR with source-named reagents (replaces the legacy shared recipe)."""
    f = g.input(prefix + "_forward", forward[0], MaterialKind.OLIGO, state=forward[1],
                source=APPENDIX)
    r = g.input(prefix + "_reverse", reverse[0], MaterialKind.OLIGO, state=reverse[1],
                source=APPENDIX)
    pol = g.input(prefix + "_polymerase", polymerase, MaterialKind.CATALYST)
    out = g.product(prefix + "_product", label + " product", kind, state=product)
    g.react(prefix, label, StepKind.PCR,
            ((template, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
             (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)), (out,), geometry=geometry)
    reviewed.extend((f.id, r.id, pol.id, prefix))
    return out


def protocol_graph() -> ProtocolGraph:
    authority=(f'Primary source: <a href="https://www.10xgenomics.com/support">'
               f'10x Genomics User Guide {CHEM.guide}</a>.')
    g=ProtocolGraph(f"10x Chromium Single Cell 5-prime V(D)J {CHEM.version}",
                    authority=authority)
    cells=g.input("cells","cells containing receptor and poly(A) transcripts",
                  MaterialKind.BIOLOGICAL,
                  state=molecule("cells",(role("V(D)J transcripts"),role("poly(A) RNA"))),
                  primary=True)
    gems=g.input("gems","Chromium Next GEM partitioning with Single Cell 5' Gel Beads v2",
                 MaterialKind.CONDITION)
    occupied=g.product("occupied","occupied GEMs containing cells",MaterialKind.MOLECULAR,
                       state=cells.state)
    failed=g.product("failed","empty, multiplet or unresolved GEM products",MaterialKind.WASTE)
    g.react("partition","Partition cells with barcoded gel beads",StepKind.PARTITION,
            ((cells,InputRole.TEMPLATE),(gems,InputRole.CONDITION)),(occupied,failed),
            changes_molecule=False)
    g.discard(failed,"does not retain a resolvable single-cell barcode")
    reviewed=["cells","gems","partition"]
    rt_primer=g.input("rt_primer","Poly-dT RT Primer PN-2000007",MaterialKind.OLIGO,
                      state=_oligo("Poly-dT RT Primer",CHEM.polydt_segments()),
                      source=APPENDIX+", Protocol Step 1.5")
    rt_enzyme=g.input("rt","RT Enzyme C (template-switching reverse transcriptase)",
                      MaterialKind.CATALYST)
    first=g.product("first","first-strand full-length cDNA",MaterialKind.MOLECULAR,
                    state=CHEM.cdna_template())
    g.react("reverse_transcribe","Reverse-transcribe poly(A) transcripts",
            StepKind.REVERSE_TRANSCRIPTION,
            ((occupied,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
             (rt_enzyme,InputRole.CATALYST)),(first,))
    tso=g.input("tso","Gel Bead Primer (barcoded template-switch oligo)",MaterialKind.OLIGO,
                state=_oligo("Gel Bead Primer",CHEM.gel_bead_segments()),
                source=APPENDIX+", Protocol Step 1.5")
    switched=g.product("switched","cell-barcoded full-length cDNA (GEM-RT products)",
                       MaterialKind.MOLECULAR,state=CHEM.cdna_template())
    g.react("template_switch","Template-switch onto the barcoded gel-bead oligo",
            StepKind.TEMPLATE_SWITCHING,
            ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
             (rt_enzyme,InputRole.CATALYST)),(switched,))
    recovery=g.input("gem_recovery","Recovery Agent GEM break and Dynabeads MyOne SILANE cleanup (Step 2.1)",
                     MaterialKind.CONDITION)
    recovered=g.product("recovered","recovered first-strand cDNA",MaterialKind.MOLECULAR,
                        state=switched.state)
    g.react("recover","Break GEMs and clean up first-strand cDNA",StepKind.EXTRACTION,
            ((switched,InputRole.TEMPLATE),(recovery,InputRole.CONDITION)),(recovered,),
            changes_molecule=False)
    reviewed.extend(("rt_primer","rt","reverse_transcribe","tso","template_switch",
                     "gem_recovery","recover"))
    seg1=lambda name,seq,tag=None: [Segment(name,seq,tag)]
    amplified=_pcr(g,"cdna_pcr",recovered,CHEM.cdna_template(),reviewed,
                   label="Amplify full-length cDNA (Step 2.2)",
                   forward=("cDNA Primers PN-2000089 forward (Partial Read 1)",_oligo("cDNA forward",seg1("Partial Read 1",CDNA_FORWARD,"r1"))),
                   reverse=("cDNA Primers PN-2000089 reverse (Non-poly(dT))",_oligo("cDNA reverse",seg1("Non-poly(dT)",CDNA_REVERSE,"tso"))),
                   polymerase="Amp Mix",geometry=CHEM.cdna_pcr())
    outer=_pcr(g,"outer_vdj_pcr",amplified,CHEM.vdj_template(inner=True),reviewed,
               label="Outer V(D)J PCR with Mix 1 (Step 3.1)",
               forward=("T/B Cell Mix 1 v2 forward PCR Primer",_oligo("V(D)J forward",seg1("V(D)J forward",VDJ_FORWARD,"r1"))),
               reverse=("T/B Cell Mix 1 v2 reverse outer constant-region pool (human T PN-2000242: 2 oligos)",None),
               polymerase="Amp Mix",geometry=CHEM.vdj_pcr(inner=False))
    inner=_pcr(g,"inner_vdj_pcr",outer,CHEM.vdj_amplicon(),reviewed,
               label="Inner V(D)J PCR with Mix 2 (Step 3.3)",
               forward=("T/B Cell Mix 2 v2 forward PCR Primer",_oligo("V(D)J forward",seg1("V(D)J forward",VDJ_FORWARD,"r1"))),
               reverse=("T/B Cell Mix 2 v2 reverse inner constant-region pool (human T PN-2000246: 2 oligos)",None),
               polymerase="Amp Mix",geometry=CHEM.vdj_pcr(inner=True))
    handoff_source = "10x CG000331 Rev F §§3.4–3.5 and 4.1, pp. 46–47 and 49"
    selection = g.input("vdj_pre_library_beads", "SPRIselect for double-sided size selection",
                        MaterialKind.SELECTION, source=handoff_source)
    cleaned_vdj = g.product("vdj_size_selected", "Size-selected V(D)J amplicon eluate",
                            MaterialKind.MOLECULAR, state=inner.state)
    excluded = g.product("vdj_pre_library_excluded", "Fractions excluded by both bead cuts",
                         MaterialKind.WASTE)
    g.react("select_vdj_amplicons", "Retain the double-sided size-selected V(D)J eluate",
            StepKind.SELECTION, ((inner, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
            (cleaned_vdj, excluded), changes_molecule=False, source=handoff_source)
    g.discard(excluded, "First-cut retained beads and second-cut supernatant are outside the eluate.")
    qc_sample = g.product("vdj_amplicon_qc_aliquot", "Separate amplified V(D)J aliquot for sizing",
                          MaterialKind.MOLECULAR, state=cleaned_vdj.state)
    vdj_stock = g.product("vdj_amplicon_stock", "Size-selected V(D)J stock reserved for construction",
                          MaterialKind.MOLECULAR, state=cleaned_vdj.state)
    g.react("split_vdj_amplicon_qc", "Reserve a separate sample for post-amplification QC",
            StepKind.SPLIT, ((cleaned_vdj, InputRole.TEMPLATE),), (qc_sample, vdj_stock),
            changes_molecule=False, source=handoff_source)
    chip = g.input("vdj_amplicon_bioanalyzer", "Agilent Bioanalyzer High Sensitivity chip",
                   MaterialKind.CONDITION, source=handoff_source)
    trace = g.product("vdj_amplicon_trace", "Assayed V(D)J sample and electropherogram",
                      MaterialKind.QC)
    estimate = g.product("vdj_amplicon_concentration", "V(D)J amplicon concentration estimate",
                         MaterialKind.CONDITION)
    g.react("measure_vdj_amplicon", "Measure the diluted sample and estimate the stock concentration",
            StepKind.GENERIC, ((qc_sample, InputRole.TEMPLATE), (chip, InputRole.CONDITION)),
            (trace, estimate), changes_molecule=False, source=handoff_source)
    g.mark_terminal(Terminal(trace.id, Disposition.QC, "Independent analytical aliquot."))
    vdj_input = g.product("vdj_construction_input", "Measured V(D)J stock contribution for library construction",
                          MaterialKind.MOLECULAR, state=vdj_stock.state)
    vdj_reserve = g.product("vdj_amplicon_remainder", "V(D)J stock outside the selected input",
                            MaterialKind.MOLECULAR, state=vdj_stock.state)
    g.react("allocate_vdj_construction_input", "Allocate up to 50 ng of the measured stock, capped at 20 µL",
            StepKind.SPLIT, ((vdj_stock, InputRole.TEMPLATE), (estimate, InputRole.CONDITION)),
            (vdj_input, vdj_reserve), changes_molecule=False, source=handoff_source)
    g.mark_terminal(Terminal(vdj_reserve.id, Disposition.UNRESOLVED,
                             "The unused amount and its subsequent fate are unspecified."))
    g.declare_reviewed_scope((
        selection.id, "select_vdj_amplicons", "split_vdj_amplicon_qc", chip.id,
        "measure_vdj_amplicon", "allocate_vdj_construction_input",
    ), handoff_source)
    normalization_source = "10x CG000331 Rev F §4.1, sample volume for fragmentation"
    water = g.input("vdj_normalization_water", "Nuclease-free water if stock contribution is below 20 µL",
                    MaterialKind.CONDITION, source=normalization_source)
    adjusted = g.product("vdj_fragmentation_input", "20 µL capped and volume-adjusted V(D)J input",
                         MaterialKind.MOLECULAR, state=vdj_input.state)
    g.react("adjust_vdj_input", "Bring a smaller stock contribution to 20 µL before fragmentation",
            StepKind.GENERIC, ((vdj_input, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
            (adjusted,), changes_molecule=False, source=normalization_source)
    g.declare_reviewed_scope((water.id, "adjust_vdj_input"), normalization_source)
    fragmentase=g.input("fragmentase","Fragmentation Enzyme",MaterialKind.CATALYST)
    fragments=g.product("fragments","fragmented barcode-bearing V(D)J amplicons",
                        MaterialKind.MOLECULAR)
    g.react("fragment","Fragment nested V(D)J amplicons",StepKind.FRAGMENTATION,
            ((adjusted,InputRole.TEMPLATE),(fragmentase,InputRole.CATALYST)),(fragments,))
    end_mix=g.input("end_mix","Fragmentation Enzyme/Buffer end repair and A-tailing",MaterialKind.CATALYST)
    representative = Construct(
        [*list(inner.state)[:5], role("variable V(D)J fragment")],
        name="Representative barcode-bearing V(D)J fragment")
    tailed=g.product("tailed","end-repaired dA-tailed V(D)J fragments",
                     MaterialKind.MOLECULAR, state=dA_tailed_scene(
                         EndPreparedDuplex(representative, five_prime_phosphate=False)))

    g.react("end_prep","End-repair and dA-tail V(D)J fragments",StepKind.END_REPAIR,
            ((fragments,InputRole.TEMPLATE),(end_mix,InputRole.CATALYST)),(tailed,))
    adapter=g.input("read2_adapter","Adaptor Oligos PN-2000094",MaterialKind.ADAPTER,
                    state=ligation_ready_adapter(),source=APPENDIX+", Protocol Step 4.2")
    ligase=g.input("ligase","DNA Ligase",MaterialKind.CATALYST)
    linked = CHEM.pre_index_library()
    sealed = Scene()
    sealed.strand("selected ligated strand", tuple(linked), label="Representative adaptor-ligated strand")
    sealed.junction("selected ligated strand", "dA junction", "Index 1 / Read 2 arm",
                    "Selected fragment–adaptor bond")
    adapted=g.product("adapted","adapter-ligated barcode-bearing V(D)J fragments",
                      MaterialKind.MOLECULAR,state=sealed,chemical_state=linked)
    g.react("ligate","Ligate the Read-2 adaptor",StepKind.LIGATION,
            ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
             (ligase,InputRole.CATALYST)),(adapted,),
            geometry=AdapterLigationGeometry.known("cohesive",tailed.state,adapter.state,
                statement=APPENDIX+", Protocol Step 4.2 prints the 33-nt top strand paired over 12 nt by 3'-TCTAGCCTTCTCG-5', leaving a single 3'-T; 5' phosphorylation is not stated."))
    reviewed.extend(("fragmentase","fragment","end_mix","end_prep",
                     "read2_adapter","ligase","ligate"))
    def spri(ident, material, label, kind):
        beads = g.input(ident + "_beads", "0.8X SPRIselect", MaterialKind.SELECTION)
        retained = g.product(ident + "_retained", label, kind, state=material.state, chemical_state=material.chemical_state)
        waste = g.product(ident + "_waste", "Removed supernatant and ethanol washes",
                          MaterialKind.WASTE)
        g.react(ident, label, StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (retained, waste))
        g.discard(waste, "Excluded by the guide's physical cleanup.")
        reviewed.extend((beads.id, ident))
        return retained

    adapted = spri("ligation_spri", adapted, "Retain the 30 µl adapter-ligated eluate",
                   MaterialKind.MOLECULAR)
    indexed=_pcr(g,"index_pcr",adapted,CHEM.final_library(),reviewed,
                 label="Select the barcode-bearing fragment by dual-index PCR (Step 4.4)",
                 forward=("Dual Index Kit TT Set A forward (P5–i5–Partial Read 1)",_oligo("TT forward",CHEM.index_p5_segments())),
                 reverse=("Dual Index Kit TT Set A reverse (P7–i7–Partial Read 2)",_oligo("TT reverse",CHEM.index_p7_segments())),
                 polymerase="Amp Mix",geometry=CHEM.index_pcr())
    cleaned = spri("index_spri", indexed, "Retain the 35 µl indexed library eluate",
                   MaterialKind.LIBRARY)
    qc_source = "10x CG000331 Rev F §4.6 p. 53, Sequencing pp. 61–64 and Quantification Appendix p. 70"
    sizing_sample = g.product("vdj_sizing_aliquot", "Diluted library aliquot for sizing",
                              MaterialKind.QC, state=cleaned.state)
    qpcr_sample = g.product("vdj_quantitation_aliquot", "Library aliquot for KAPA qPCR",
                            MaterialKind.MOLECULAR, state=cleaned.state)
    stock = g.product("vdj_library_stock", "Indexed library retained for sequencing",
                      MaterialKind.LIBRARY, state=cleaned.state)
    g.react("allocate_vdj_qc", "Separate the sizing and quantitation aliquots",
            StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (stock, sizing_sample, qpcr_sample),
            source=qc_source)
    chip = g.input("vdj_bioanalyzer", "Agilent Bioanalyzer High Sensitivity chip",
                   MaterialKind.CONDITION, source=qc_source)
    sizing_trace = g.product("vdj_sizing_trace", "Library fragment-size trace", MaterialKind.QC)
    fragment_size = g.product("vdj_fragment_size", "Mean fragment size from the 200–2,000 bp region",
                              MaterialKind.CONDITION)
    g.react("size_vdj_library", "Size a 1 µl sample at 1:10 dilution by Bioanalyzer",
            StepKind.GENERIC, ((sizing_sample, InputRole.TEMPLATE), (chip, InputRole.CONDITION)),
            (sizing_trace, fragment_size), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(sizing_trace.id, Disposition.QC, "Separate analytical sample."))
    kapa_source = "KAPA KR0405 v11.20 (November 2020), pp. 1–2, KK4824."
    p5_sequence, p7_sequence = illumina.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    premix = g.input("kapa_primer_premix", "KAPA Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_primer = g.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                          state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7_primer = g.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                          state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    g.react("inventory_kapa_primers", "Identify the two oligos in the supplied primer premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5_primer, p7_primer),
            changes_molecule=False, source=kapa_source)
    quant_kit = g.input("vdj_kapa_quant", "KK4824 Universal SYBR FAST qPCR Master Mix",
                      MaterialKind.CATALYST, source=kapa_source)
    amplified_qc = g.product("amplified_kapa_sample", "Amplified analytical aliquot",
                             MaterialKind.MOLECULAR, state=qpcr_sample.state)
    g.react("kapa_quantification_pcr", "Amplify the separate library aliquot for quantification",
            StepKind.PCR, ((qpcr_sample, InputRole.TEMPLATE), (p5_primer, InputRole.STRUCTURAL),
                           (p7_primer, InputRole.STRUCTURAL), (quant_kit, InputRole.CATALYST)),
            (amplified_qc,), geometry=PCRGeometry.exact(
                qpcr_sample.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                PCRPrimer("KAPA Primer 2", p7_sequence),
                statement="Both primer components match the represented P5 and P7 ends."),
            relations=(MolecularRelation.PCR_PRODUCT,), source=qc_source)
    standards = g.input("kapa_standards", "KAPA DNA standards for independent reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = g.product("kapa_standard_curve", "Calibration curve from independent standards",
                               MaterialKind.CONDITION)
    reference_wells = g.product("kapa_assayed_standards", "Assayed KAPA reference wells", MaterialKind.QC)
    g.react("calibrate_kapa_qpcr", "Obtain the standard curve from the separate reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, reference_wells),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(reference_wells.id, Disposition.QC, "Independent reference wells."))
    g.declare_reviewed_scope((premix.id, p5_primer.id, p7_primer.id, quant_kit.id, standards.id,
                              "inventory_kapa_primers"), kapa_source)
    g.declare_reviewed_scope(("kapa_quantification_pcr", "calibrate_kapa_qpcr"), qc_source)
    quantified = g.product("vdj_quantitated_sample", "qPCR quantitation of the V(D)J library",
                           MaterialKind.QC)
    concentration = g.product("vdj_library_concentration", "Estimated library concentration",
                              MaterialKind.CONDITION)
    g.react("quantify_vdj_library", "Quantify the library by KAPA qPCR using the fragment-size estimate",
            StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION),
                               (fragment_size, InputRole.CONDITION)), (quantified, concentration),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(quantified.id, Disposition.QC, "Separate analytical sample."))
    library = g.product("vdj_sequencing_aliquot", "Selected V(D)J library for sequencing",
                        MaterialKind.LIBRARY, state=stock.state)
    remainder = g.product("vdj_library_remainder", "V(D)J library outside the selected loading",
                          MaterialKind.LIBRARY, state=stock.state)
    g.react("allocate_vdj_loading", "Allocate retained V(D)J library for sequencing",
            StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (concentration, InputRole.CONDITION)),
            (library, remainder), source=qc_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "Untransferred amount and subsequent fate are unspecified."))
    g.declare_reviewed_scope(("allocate_vdj_qc", "vdj_bioanalyzer", "size_vdj_library",
                              "quantify_vdj_library", "allocate_vdj_loading"),
                             qc_source)
    lengths={"Read 1":26 if CHEM.umi_nt==10 else 28,
             "Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":90}
    g.sequence(library,SequencingPlan(library=library.state,
        primers=CHEM.seq_primers,acquired_roles=tuple(p.role for p in CHEM.seq_primers),
        read_lengths=lengths, read_length_basis="recommended"))
    reviewed.extend((cleaned.id, library.id))
    g.declare_reviewed_scope(reviewed,authority)
    return g.require_publishable()
