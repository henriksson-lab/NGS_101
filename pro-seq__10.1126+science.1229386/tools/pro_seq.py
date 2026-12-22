"""Original 2013 PRO-seq TruSeq option; later RPI sequence scope explicit."""
from __future__ import annotations

from copy import deepcopy
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)

TITLE = "PRO-seq — precision nuclear run-on sequencing"
NOTES = "01_pro-seq.html"
SOURCE = 'Defining paper: <a href="https://doi.org/10.1126/science.1229386">Kwak et al. (2013)</a>; detailed protocol: <a href="https://doi.org/10.1038/nprot.2016.086">Mahat et al. (2016)</a>.'
SUMMARY = "Engaged polymerases extend nascent RNA by one or a few biotin-NTPs. Biotin purification and sequential RNA-adapter ligations preserve the nucleotide-resolution 3′ end for sequencing."
CAVEAT = ('The original 2013 SOM describes GX2/GX1 and TruSeq RP1/RPI alternatives. This page represents the explicitly named RP1/TruSeq option, not every original experiment. '
          'The original 2013 supplement covers both PRO-seq and PRO-cap; only the PRO-seq branch is represented. RNA U is written T in computational pairing views. '
          'INFERRED — the endpoint uses the later 2016 Table 1 RPI-n ordering family as a same-name comparator; the 2013 SOM names RPI-index primers but does not print the members ordered. '
          'Exact loaded run primers are not assigned from the PCR sites. PRO-cap omits fragmentation, substitutes standard adapters, and uses AP/TAP without PNK; that branch is not imported here.')

# Original 2013 SOM prints VRA3, TruSeq VRA5 option and RP1. Later2016 Table 1 supplies the explicit RPI-n comparator; RNA U uses T for pairing arithmetic.
VRA3 = "GATCGTCGGACTGTAGAACTCTGAAC"
VRA5 = "CCTTGGCACCCGAGAATTCCA"
RP1 = "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA"
RPI_BIND = "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
RPI = il.P7 + "N" * 6 + RPI_BIND
# Mahat et al. 2016 Table 1 prints the RPI-1 barcode (CGTGAT) and step 94 uses
# RP1 + RPI-1 for the test amplification. The 2013 SOM does not name the trial
# primers; this later same-lab detailed protocol supplies the inferred trial pair.
RPI1_BARCODE = "CGTGAT"
RPI1 = il.P7 + RPI1_BARCODE + RPI_BIND
SOURCE_OLIGO_EXCEPTIONS = {
    "rpi": "Mahat et al. 2016 Table 1 prints the RPI-n family with spaces "
           "around NNNNNN and splits its fixed binding arm across two text lines. "
           "The standalone source transcription check joins those lines.",
}
SMALL_RNA_R1 = revcomp(VRA3)

FINAL_LIBRARY = Construct([
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("TruSeq Small RNA Read 1 site", SMALL_RNA_R1, "r1", inferred=True),
    role('reverse-complement nascent RNA'),
    Segment("VRA5-derived Read 2 side", revcomp(VRA5), "r2", inferred=True),
    Segment("Index 1 continuation", revcomp(RPI_BIND[:-len(VRA5)]), "r2", inferred=True),
    Segment("six-base i7 index reverse complement", "N" * 6, "cbc", placeholder=True,
        feature=feature("sample_i7", "sample_index", "whitelist", whitelist="published RPI-n primer set")),
    Segment("P7 reverse complement", il.P7_RC, "p7", inferred=True),
], name="INFERRED — RP1/RPI comparator PRO-seq endpoint")
# Derived binding sites are not evidence of physically loaded sequencing oligos.
SEQ_PRIMERS = ()
FINAL_CAPTION = 'INFERRED — original 2013 RP1/TruSeq adapter option with the RPI-n sequence printed in Mahat et al. 2016 Table 1. Kwak et al. 2013 print neither the RPI members used nor the loaded Illumina sequencing primers. Read 1 starts at the reverse-complement nascent RNA 3-prime boundary.'
SEQUENCING_ENDING = (
    "The 2013 supplement reports Genome Analyzer 2 or HiSeq 2000. Processing clips adapters, "
    "describes a 26-base trimming step and discards reads shorter than 16 bases. "
    "Reads are reverse-complemented before alignment in nascent-RNA sense orientation. "
    "The mapped 3′ ends report polymerase active-site positions. "
    "The 2013 supplement does not report read cycles or the loaded Illumina sequencing primers."
)
SEQUENCING_UNAVAILABLE = 'No complete source-specific loaded run-primer set is declared; later comparator PCR-site architecture does not establish the actual2013 loaded oligos.'
READ_SPECS = (
    sp.read_spec('Read 1', 'not reported in the 2013 SOM', 'reverse complement of nascent RNA, starting from its informative 3-prime end', 'include'),
    sp.read_spec('Index 1 (i7)', 'not reported in the 2013 SOM', 'Six-base RPI-n in the later comparator; the 2013 SOM does not report an index read', 'undetermined'),
)

def oligos():
    rna = lambda sequence: ''.join('r' + base for base in sequence.replace('T', 'U'))
    return (
        'Original 2013 reverse 3-prime RNA adapter: 5′-p-' + rna(VRA3) + '-/3InvdT/-3′',
        'Original 2013 TruSeq reverse 5-prime RNA option: 5′-' + rna(VRA5) + '-3′',
        'Original 2013 RP1: 5′-' + RP1 + '-3′',
        'Later 2016 RPI-n comparator (not assigned to every 2013 library): 5′-' + RPI + '-3′',
    )

def _runon_scene():
    sc = Scene(); sc.strand("nascent RNA", [
        role('nascent RNA body'),
        Segment("biotin-NTP run-on base", "N", "r1", placeholder=True)],
        label="biotin-labelled nascent RNA")
    sc.mark("nascent RNA", "biotin-NTP run-on base",
            "informative polymerase-active-site 3′ end")
    sc.labels("nascent RNA")
    return sc


def _vra3_geometry(retained_rna=None):
    adapter = Scene(); adapter.strand("VRA3", [Segment("VRA3", VRA3, "r1")],
                                      label="VRA3", mod5="/5Phos/",
                                      mod3="/3InvdT/")
    adapter.ligation_end("VRA3", "VRA3", kind="single-strand",
                         polarity="5-prime", owner="adapter",
                         text="5′-phosphorylated VRA3 ligating end")
    substrate = _runon_scene() if retained_rna is None else deepcopy(retained_rna)
    substrate.ligation_end("nascent RNA", "biotin-NTP run-on base",
                           kind="single-strand", polarity="3-prime",
                           owner="substrate", text="nascent-RNA 3′-OH")
    return AdapterLigationGeometry.known(
        "single-strand", adapter, substrate,
        statement="Original 2013 SOM prints the reverse3-prime RNA adapter as 5′ phosphorylated and 3′ inverted-dT blocked; its 5′ end ligates to the informative nascent-RNA 3′-OH.")


def _three_prime_product_scene():
    sc = Scene(); sc.strand("product", [
        role('biotin-labelled nascent RNA'),
        Segment("VRA3", VRA3, "r1")], label="3′-adapter-ligated nascent RNA",
        mod3="/3InvdT/")
    sc.junction("product", "biotin-labelled nascent RNA", "VRA3",
                "3′ RNA-adapter ligation")
    sc.labels("product")
    return sc


def _repaired_five_prime_scene():
    sc = Scene(); sc.strand("RNA", [
        role('selected nascent RNA'),
        Segment("VRA3", VRA3, "r1")], label="decapped / 5′-repaired RNA",
        mod5="p", mod3="/3InvdT/")
    sc.mark("RNA", "selected nascent RNA", "5′ monophosphate after end repair")
    sc.labels("RNA")
    return sc


def _vra5_geometry(retained_rna=None):
    adapter = Scene(); adapter.strand("VRA5", [Segment("VRA5", VRA5, "r2")],
                                      label="VRA5")
    adapter.ligation_end("VRA5", "VRA5", kind="single-strand",
                         polarity="3-prime", owner="adapter",
                         text="VRA5 3′-OH ligating end")
    substrate = _repaired_five_prime_scene() if retained_rna is None else deepcopy(retained_rna)
    substrate.ligation_end("RNA", "selected nascent RNA", kind="single-strand",
                           polarity="5-prime", owner="substrate",
                           text="repaired RNA 5′ monophosphate")
    return AdapterLigationGeometry.known(
        "single-strand", adapter, substrate,
        statement="Original 2013 SOM prints the TruSeq reverse 5′ RNA adapter option and ligates it after TAP/PNK repair of the selected RNA 5′ end; the SOM does not name the 5′-ligation enzyme.")


def _dual_adapter_scene():
    sc = Scene(); sc.strand("RNA", [Segment("VRA5", VRA5, "r2"),
        role('selected nascent RNA'),
        Segment("VRA3", VRA3, "r1")], label="dual-adapter PRO-seq RNA",
        mod3="/3InvdT/")
    sc.junction("RNA", "VRA5", "selected nascent RNA", "5′ RNA-adapter ligation")
    sc.junction("RNA", "selected nascent RNA", "VRA3", "3′ RNA-adapter ligation")
    sc.labels("RNA")
    return sc


def _rt_scene():
    sc = Scene(); sc.strand("RNA", [Segment("VRA5", VRA5, "r2"),
        role('selected nascent RNA'),
        Segment("VRA3", VRA3, "r1")], label="dual-adapter PRO-seq RNA")
    sc.anneal("RP1", [Segment("RP1 P5 tail", RP1[:-21], "p5"),
                       Segment("RP1 annealing suffix", RP1[-21:], "r1")],
              to="RNA", pair=("RP1 annealing suffix", "VRA3"), label="RP1",
              shift=5, unpaired=("RP1 P5 tail",))
    sc.arrow("RP1", "reverse transcriptase")
    sc.labels("RP1")
    return sc


def _pre_pcr_template():
    return Construct([Segment("RP1", RP1, "p5"),
                      Segment("copied VRA3 prefix", revcomp(VRA3[:5]), "r1"),
                      role('reverse-complement nascent RNA'),
                      Segment("VRA5 reverse complement", revcomp(VRA5), "r2")],
                     name="PRO-seq first-strand cDNA")


def _pre_pcr_scene(strand, template):
    sc = Scene()
    sc.strand("cDNA", tuple(strand), label="Selected first strand copied through VRA5")
    sc.strand("RNA template", template.strands["RNA"].segs,
              label="Co-carried dual-adapter RNA. Pairing after RT is unassigned.")
    return sc


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    nuclei=graph.input("run_on_nuclei","Nuclei containing engaged polymerase and nascent RNA",
                        MaterialKind.BIOLOGICAL,primary=True)
    nascent=graph.product("nascent_rna","Nascent RNA template in the nuclear preparation",
                          MaterialKind.MOLECULAR)
    polymerase=graph.product("engaged_polymerase","Engaged RNA polymerase in the same nuclear preparation",
                             MaterialKind.CATALYST)
    graph.react("engaged_complex_roles", "Identify template and catalyst in the nuclear preparation",
                StepKind.GENERIC, ((nuclei,InputRole.TEMPLATE),), (nascent,polymerase),
                changes_molecule=False)
    biotin_ntp=graph.input("biotin_ntp","Biotin-labelled NTPs for the brief run-on",
                           MaterialKind.MOLECULAR)
    labelled=graph.product("labelled","biotin-labelled nascent RNA",
                           MaterialKind.MOLECULAR,state=_runon_scene())
    graph.react("run_on","Extend nascent RNA with biotin-labelled nucleotides",StepKind.RUN_ON,
                ((nascent,InputRole.TEMPLATE),(biotin_ntp,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(labelled,))
    extraction = graph.input('rna_extraction', 'TRIzol extraction reagent', MaterialKind.CONDITION)
    aqueous = graph.product('aqueous_runon_rna', 'RNA-containing aqueous fraction', MaterialKind.MOLECULAR)
    extraction_waste = graph.product('extraction_waste', 'Excluded extraction fractions', MaterialKind.WASTE)
    graph.react('extract_runon', 'Extract nascent RNA from the run-on reaction', StepKind.EXTRACTION,
                ((labelled, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (aqueous, extraction_waste))
    graph.discard(extraction_waste, 'Outside the retained aqueous RNA fraction.')
    ethanol = graph.input('runon_ethanol', '75% ethanol precipitation', MaterialKind.SELECTION)
    extracted = graph.product('extracted_runon_rna', 'Precipitated run-on RNA for fragmentation',
                              MaterialKind.MOLECULAR)
    supernatant = graph.product('runon_precipitation_waste', 'Excluded precipitation material', MaterialKind.WASTE)
    graph.react('precipitate_runon_rna', 'Precipitate extracted RNA with ethanol', StepKind.CLEANUP,
                ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (extracted, supernatant), changes_molecule=False)
    graph.discard(supernatant, 'Outside the retained RNA precipitation fraction.')
    graph.declare_reviewed_scope(("runon_ethanol", "precipitate_runon_rna"), SOURCE)

    base = graph.input('hydrolysis_reagent', 'Sodium hydroxide for base hydrolysis',
                       MaterialKind.CONDITION)
    fragments = graph.product('fragmented_rna', 'Base-hydrolyzed RNA fragment pool', MaterialKind.MOLECULAR)
    graph.react('fragment_rna', 'Fragment extracted RNA by base hydrolysis', StepKind.FRAGMENTATION,
                ((extracted, InputRole.TEMPLATE), (base, InputRole.CONDITION)), (fragments,))
    neutralizer = graph.input('neutralization_reagent', 'Tris-HCl neutralization solution',
                              MaterialKind.CONDITION)
    neutralized = graph.product('neutralized_rna', 'Neutralized RNA fragment mixture', MaterialKind.MOLECULAR)
    graph.react('neutralize_rna', 'Neutralize the hydrolysis reaction', StepKind.QUENCHING,
                ((fragments, InputRole.TEMPLATE), (neutralizer, InputRole.CONDITION)), (neutralized,))
    column = graph.input('p30_column', 'Bio-Rad P-30 desalting column', MaterialKind.SELECTION)
    desalted = graph.product('desalted_rna', 'Desalted RNA fragments for affinity capture', MaterialKind.MOLECULAR)
    small_molecules = graph.product('desalting_waste', 'Removed salts and residual nucleotides', MaterialKind.WASTE)
    graph.react('desalt_rna', 'Remove excess salts and residual nucleotides by P-30 desalting',
                StepKind.CLEANUP,
                ((neutralized, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (desalted, small_molecules))
    graph.discard(small_molecules, 'Outside the RNA fraction carried into affinity capture.')
    streptavidin=graph.input('streptavidin', 'streptavidin capture reagent', MaterialKind.SELECTION)
    first = graph.product('first_capture', 'first-capture biotin-labelled fragments', MaterialKind.MOLECULAR, state=_runon_scene())
    first_wash=graph.product('first_wash', 'uncaptured RNA fragments', MaterialKind.WASTE)
    graph.react('capture_first', 'Capture and wash biotin-labelled RNA before adapter ligation', StepKind.AFFINITY_CAPTURE,
                ((desalted,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),(first,first_wash))
    graph.discard(first_wash,'Original first biotin purification removes uncaptured fragments.')
    eluates = []
    for number in (1, 2):
        trizol = graph.input(f'first_trizol_{number}', 'TRIzol extraction reagent', MaterialKind.CONDITION)
        eluate = graph.product(f'first_rna_extract_{number}', f'Aqueous RNA from extraction {number}',
                               MaterialKind.MOLECULAR, state=first.state)
        residue = graph.product(f'first_extract_residue_{number}', f'Residue from extraction {number}',
                                MaterialKind.MOLECULAR if number == 1 else MaterialKind.WASTE)
        step_id = f'first_extract_{number}'
        graph.react(step_id, f'Extract captured RNA with TRIzol ({number} of 2)', StepKind.EXTRACTION,
                    ((first, InputRole.TEMPLATE), (trizol, InputRole.CONDITION)), (eluate, residue))
        graph.declare_reviewed_scope((trizol.id, step_id), SOURCE)
        eluates.append(eluate)
        first = residue
    graph.discard(first, 'Residue excluded after the second extraction')
    pooled_rna = graph.product('pooled_first_extracts', 'Combined RNA fractions before precipitation',
                               MaterialKind.MOLECULAR, state=eluates[0].state)
    graph.react('pool_first_extracts', 'Combine the two aqueous RNA fractions', StepKind.POOL,
                tuple((eluate, InputRole.TEMPLATE) for eluate in eluates), (pooled_rna,),
                changes_molecule=False)
    ethanol = graph.input('first_extract_ethanol', 'Ethanol precipitation', MaterialKind.SELECTION)
    recovered_rna = graph.product('first_recovered_rna', 'Recovered RNA for 3′ adapter ligation',
                                  MaterialKind.MOLECULAR, state=pooled_rna.state)
    rejected = graph.product('first_extract_supernatant', 'Precipitation supernatant', MaterialKind.WASTE)
    graph.react('precipitate_first_extracts', 'Recover the pooled RNA by ethanol precipitation',
                StepKind.CLEANUP, ((pooled_rna, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (recovered_rna, rejected), changes_molecule=False)
    graph.discard(rejected, 'Excluded during RNA recovery')
    graph.declare_reviewed_scope(('pool_first_extracts', ethanol.id, 'precipitate_first_extracts'), SOURCE)
    vra3=graph.input("vra3","5-prime-phosphorylated 3-prime-blocked VRA3 adapter",
                     MaterialKind.ADAPTER,state=_vra3_geometry().scenes[0])
    ligase3=graph.input("ligase3","T4 RNA ligase I (NEB), 10 pmol adapter, 6 h 20C (original SOM)",MaterialKind.CATALYST)
    ligated3=graph.product("ligated3","VRA3-ligated biotin RNA",MaterialKind.MOLECULAR,
                           state=tuple(_three_prime_product_scene().rows()))
    graph.react("ligate_vra3","Ligate VRA3 to the informative RNA 3-prime end",
                StepKind.LIGATION,
                ((recovered_rna,InputRole.TEMPLATE),(vra3,InputRole.STRUCTURAL),
                 (ligase3,InputRole.CATALYST)),(ligated3,),geometry=_vra3_geometry(recovered_rna.state))
    captured=graph.product("captured","captured biotin run-on RNA",MaterialKind.MOLECULAR)
    uncaptured=graph.product("uncaptured","unlabelled RNA",MaterialKind.WASTE)
    graph.react("capture","Capture biotin-labelled run-on products",
                StepKind.AFFINITY_CAPTURE,
                ((ligated3,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),
                (captured,uncaptured))
    graph.discard(uncaptured,"unlabelled RNA is removed during streptavidin purification")
    tap = graph.input("tap", "Epicentre tobacco acid pyrophosphatase",
                      MaterialKind.CATALYST)
    tap_product = graph.product("tap_product", "RNA after the TAP reaction; end-class mixture",
                                MaterialKind.MOLECULAR)
    graph.react("decap_five_prime", "Treat the captured RNA with TAP",
                StepKind.CHEMICAL_CONVERSION,
                ((captured, InputRole.TEMPLATE), (tap, InputRole.CATALYST)),
                (tap_product,))
    ethanol = graph.input("repair_ethanol", "Ethanol precipitation workup",
                          MaterialKind.CONDITION)

    def recover_repair(key, incoming, label):
        kept = graph.product(key + "_retained", label, MaterialKind.MOLECULAR,
                             state=incoming.state)
        waste = graph.product(key + "_waste", "Removed ethanol workup material", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((incoming, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
                    (kept, waste))
        graph.discard(waste, "Outside the retained RNA fraction.")
        return kept

    tap_recovered = recover_repair("recover_tap", tap_product, "Ethanol-precipitate RNA after TAP")
    kinase = graph.input("repair_kinase", "NEB polynucleotide kinase", MaterialKind.CATALYST)
    repaired = graph.product("repaired", "Selected 5′-monophosphorylated RNA",
                             MaterialKind.MOLECULAR, state=_repaired_five_prime_scene())
    graph.react("repair_five_prime", "Phosphorylate the compatible RNA 5′ ends",
                StepKind.PHOSPHORYLATION,
                ((tap_recovered, InputRole.TEMPLATE), (kinase, InputRole.CATALYST)),
                (repaired,))
    repaired = recover_repair("recover_kinase", repaired, "Ethanol-precipitate RNA after PNK")
    vra5=graph.input("vra5","VRA5 RNA adapter",MaterialKind.ADAPTER,
                     state=_vra5_geometry().scenes[0])
    ligase5=graph.input("ligase5","5-prime RNA-adapter ligation enzyme; not named in the original SOM",MaterialKind.CATALYST)
    dual=graph.product("dual_adapter","dual-adapter PRO-seq RNA",MaterialKind.MOLECULAR,
                       state=tuple(_dual_adapter_scene().rows()))
    graph.react("ligate_vra5","Ligate VRA5 to the repaired RNA 5-prime end",
                StepKind.LIGATION,
                ((repaired,InputRole.TEMPLATE),(vra5,InputRole.STRUCTURAL),
                 (ligase5,InputRole.CATALYST)),(dual,),geometry=_vra5_geometry(repaired.state))
    third = graph.product('third_capture', 'third-enriched dual-adapter biotin RNA', MaterialKind.MOLECULAR, state=_dual_adapter_scene())
    third_wash = graph.product('third_wash', 'third-capture unbound material', MaterialKind.WASTE)
    graph.react('capture_third', 'Third streptavidin enrichment after 5-prime ligation', StepKind.AFFINITY_CAPTURE,
                ((dual,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),(third,third_wash))
    graph.discard(third_wash,'Original SOM explicitly repeats streptavidin binding/extraction after 5-prime ligation.')
    rp1=graph.input("rp1","RP1 reverse-transcription primer (25 pmol); excess RP1 is one PCR primer",MaterialKind.OLIGO, state=Construct([Segment("RP1", RP1)]))
    rt=graph.input("reverse_transcriptase","reverse transcriptase",MaterialKind.CATALYST)
    rt_copy = _pre_pcr_template()
    cdna=graph.product("cdna","RP1-primed first-strand cDNA",MaterialKind.MOLECULAR,
                       state=_pre_pcr_scene(rt_copy, third.state), chemical_state=rt_copy)
    excess_rp1 = graph.product("excess_rp1", "Unincorporated RP1 in the RT reaction",
                               MaterialKind.OLIGO, state=rp1.state)
    primed = graph.product("rp1_bound_rna", "Dual-adapter RNA with RP1 at VRA3",
                           MaterialKind.MOLECULAR, state=_rt_scene())
    bound_rp1 = graph.product("bound_rp1", "RP1 carried on VRA3 in the same RT preparation",
                              MaterialKind.OLIGO, state=rp1.state)
    graph.react("anneal_rp1", "Anneal the supplied RP1 to VRA3 in the reverse-transcription preparation",
                StepKind.HYBRIDIZATION, ((third, InputRole.TEMPLATE), (rp1, InputRole.STRUCTURAL)),
                (primed, bound_rp1, excess_rp1))
    graph.react("reverse_transcribe", "Reverse-transcribe the primed RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((primed, InputRole.TEMPLATE), (bound_rp1, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna,))
    rpi_reference = Construct((
        Segment("RPI P7 arm", il.P7),
        Segment("RPI sample index", "N" * 6, placeholder=True,
                feature=FINAL_LIBRARY.segments[-2].feature),
        Segment("Common RPI 3′ arm", il.TRUSEQ_SMALL_RNA_PCR_ARM),
    ), name="TruSeq Small RNA RPI family")
    rpi=graph.input("rpi", "TruSeq Small RNA RPI-n index primer",
                    MaterialKind.OLIGO, state=rpi_reference,
                    source="Kwak et al. 2013 Supplementary Methods (12.5 pmol per PCR; RPI "
                           "members not printed); Mahat et al. 2016 Table 1 RPI-n family")
    pcr_polymerase=graph.input("pcr_polymerase","Phusion polymerase (original 2013 SOM)",
                               MaterialKind.CATALYST)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                          state=FINAL_LIBRARY)
    trial = graph.product("trial_cdna", "Withdrawn trial-PCR cDNA", MaterialKind.MOLECULAR,
                          state=cdna.state, chemical_state=cdna.chemical_state)
    production = graph.product("production_cdna", "Remaining library cDNA", MaterialKind.MOLECULAR,
                               state=cdna.state, chemical_state=cdna.chemical_state)
    carried_rp1 = graph.product("production_rp1", "Excess RP1 carried into production PCR",
                                MaterialKind.OLIGO, state=rp1.state)
    trial_forward = graph.product("trial_forward", "Residual RP1 carried in the trial RT aliquot",
                                  MaterialKind.OLIGO, state=rp1.state)
    graph.react("split_trial", "Withdraw a portion of the RT product for trial amplification",
                StepKind.SPLIT, ((cdna, InputRole.TEMPLATE), (excess_rp1, InputRole.TEMPLATE)),
                (trial, trial_forward, production, carried_rp1), changes_molecule=False)
    trial_rpi1 = Construct((Segment("RPI-1 P7 arm", il.P7, inferred=True),
                            Segment("RPI-1 barcode", RPI1_BARCODE, inferred=True),
                            Segment("Common RPI 3′ arm", RPI_BIND, inferred=True)),
                           name="RPI-1")
    trial_reverse = graph.input("trial_reverse", "RPI-1 trial PCR primer (INFERRED from Mahat et al. 2016)",
                                MaterialKind.OLIGO, state=trial_rpi1, inferred=True,
                                source="Mahat et al. 2016 step 94 test PCR mix (RP1 + RPI-1) and "
                                       "Table 1 RPI-1 barcode CGTGAT; the 2013 SOM does not name "
                                       "the trial primers")
    trial_mix = graph.input("trial_mix", "Phusion trial PCR mix (INFERRED from Mahat et al. 2016)",
                            MaterialKind.CATALYST, inferred=True,
                            source="Mahat et al. 2016 step 94: HF buffer, 1 M betaine, 250 µM "
                                   "dNTPs, Phusion; the 2013 SOM gives no trial recipe")
    products = graph.product("trial_products", "Trial amplification products", MaterialKind.MOLECULAR)
    assay = graph.product("trial_product", "Analytical trial amplification assessment", MaterialKind.QC)
    cycles = graph.product("cycle_decision", "The trial amplification selects 12–18 production PCR cycles",
                           MaterialKind.CONDITION)
    graph.react("trial_pcr", "Determine suitable library PCR cycles in the withdrawn aliquot",
                StepKind.PCR,
                ((trial, InputRole.TEMPLATE), (trial_forward, InputRole.STRUCTURAL),
                 (trial_reverse, InputRole.STRUCTURAL), (trial_mix, InputRole.CATALYST)),
                (products,), geometry=StrandPCRGeometry(
                    trial.state, (PCRStrandContact("cDNA", trial_reverse.id, trial_rpi1, len(VRA5)),),
                    "INFERRED — Mahat et al. 2016 pairs RP1 with RPI-1 in the test PCR. The "
                    "RPI-1 common 3′ arm matches the copied VRA5 interval on the retained first "
                    "strand; carried RP1 binds the reciprocal copy."))
    graph.react("assess_trial", "Use the trial amplification to set production cycles",
                StepKind.GENERIC, ((products, InputRole.TEMPLATE),), (assay, cycles),
                changes_molecule=False)
    graph.mark_terminal(Terminal(assay.id, Disposition.QC, "Trial products stay separate."))
    first_copy = PrimerExtension(
        production.chemical_state,rpi_reference,len(VRA5),
        "The RPI common 3′ arm can initiate a copy of the retained VRA5-bearing cDNA.")
    reciprocal = PrimerExtension(
        first_copy.product("Representative RPI-n-derived copy"), carried_rp1.state,
        len(RP1) - len(il.P5),
        "The original carried RP1 can bind the reciprocal copy made by the RPI-n reference. "
        "This contact depends on that first copy and does not assign the historical RPI index.")
    graph.react("library_pcr", "Amplify the production cDNA with carried RP1 and an RPI-index primer",
                StepKind.PCR,
                ((production, InputRole.TEMPLATE), (carried_rp1, InputRole.STRUCTURAL),
                 (rpi, InputRole.STRUCTURAL), (pcr_polymerase, InputRole.CATALYST),
                 (cycles, InputRole.CONDITION)), (library,), geometry=StrandPCRGeometry(
                    production.state, (PCRStrandContact("cDNA", rpi.id, rpi.state, len(VRA5)),),
                    "The original Methods identify the TruSeq RPI family. Its common 3′ end "
                    "matches the copied VRA5 interval on the retained first strand. The carried "
                    "RP1 contact follows a reciprocal copy. The 2013 SOM does not print the RPI "
                    "member used for each library."))
    graph.annotate(DetailView(
        "library_pcr", "Later mammalian PRO-seq PCR reference",
        "Mahat et al. 2016, step 105, uses 95 °C for 2 min, five cycles with 56 °C "
        "annealing, then the remaining trial-selected cycles at 65 °C. Both blocks use "
        "30 s denaturation, annealing and extension steps, followed by 10 min at 72 °C. "
        "The original 2013 SOM gives no temperature schedule (\"standard PCR condition\").",
        state=production.state,
    ))
    graph.annotate(DetailView("library_pcr", "INFERRED — first copy from the common RPI arm",
                              first_copy.statement, state=first_copy))
    graph.annotate(DetailView("library_pcr", "INFERRED — carried RP1 on the reciprocal copy",
                              reciprocal.statement, state=reciprocal))
    page = graph.input('page_selection', 'original PAGE library size purification', MaterialKind.SELECTION)
    selected = graph.product('page_library', FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True)
    excluded = graph.product('page_excluded', 'material outside excised library band', MaterialKind.WASTE)
    graph.react('purify_library', 'PAGE-purify the amplified library', StepKind.CLEANUP,
                ((library,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(selected,excluded))
    graph.discard(excluded,'Original SOM PAGE-purifies amplified library; exact excluded species unassigned.')
    sequencing = graph.input("sequencing_platform",
                             "Genome Analyzer 2 or HiSeq 2000, as reported in the 2013 SOM",
                             MaterialKind.CONDITION)
    loaded = graph.product("sequencing_library", "PAGE-purified PRO-seq library for sequencing",
                           MaterialKind.LIBRARY,state=selected.state,inferred=True)
    graph.react("submit_library","Submit the retained library for sequencing",
                StepKind.GENERIC,((selected,InputRole.TEMPLATE),(sequencing,InputRole.CONDITION)),
                (loaded,),changes_molecule=False)
    graph.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,acquisition="unspecified",
                                        limitation=SEQUENCING_ENDING+" "+SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope((
        "run_on_nuclei","engaged_complex_roles","nascent_rna","biotin_ntp","engaged_polymerase","run_on","vra3",
        "ligase3","ligate_vra3","streptavidin","capture","tap","decap_five_prime","repair_ethanol","recover_tap","repair_kinase",
        "repair_five_prime","recover_kinase","vra5","ligase5","ligate_vra5","rp1",
        "reverse_transcriptase","anneal_rp1","rp1_bound_rna","bound_rp1","reverse_transcribe","rpi","pcr_polymerase",
        "split_trial","trial_forward","trial_reverse","trial_mix","trial_pcr","assess_trial","cycle_decision",
        "library_pcr","library", "rna_extraction","extract_runon","hydrolysis_reagent","fragment_rna",
        "neutralization_reagent","neutralize_rna","p30_column","desalt_rna","capture_first","first_capture", "capture_third","third_capture","page_selection","page_library","purify_library",
        "sequencing_platform","submit_library","sequencing_library"),SOURCE)
    return graph.require_publishable()
