"""Source-owned scSPLAT protocol definition and reaction graph.

Authority: Raine et al., Scientific Reports 12:5772 (2022), doi:10.1038/s41598-022-09798-2
(PMC8986790), Methods "scWGBS library preparation and sequencing" and Supplementary Table S1.
The bioRxiv preprint 10.1101/2021.10.14.464375 names the directory but is superseded.
"""
from __future__ import annotations

from copy import deepcopy

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, oligo
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_handoff import declare_input_origin
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal,
                            Disposition)
from protocol_model import role

PUBLISHED = "Raine et al., Scientific Reports (2022), doi:10.1038/s41598-022-09798-2"
NEBNEXT = (PUBLISHED + " names NEBNext dual index primers; native full outer arms, "
           "selected members and physical widths remain unassigned in this pass")

# Supplementary Table S1 (MOESM1): SSO_H_1..SSO_H_32 share this 5′ tail, then a
# six-base cell barcode and eight H (A/C/T) random bases. SSO_H_1 is drawn as the
# representative family member; every member carries 5AmMC6.
SSO_TAIL = "TTCCCTACACGACGCTCTTCCGATCT"
SSO_H_1_BARCODE = "TAGCTT"
H8 = "HHHHHHHH"
# Published Methods / Table S1 SPLAT-adapter oligos.
SS1A = "GACGTGTGCTCTTCCGATCTNNNNNN"     # 5′AmMC6 … 3′AmMo
SS1B = "AGATCGGAAGAGCACACGTC"           # 5′Phos … 3′AmMo

if il.TRUSEQ_READ1[-len(SSO_TAIL):] != SSO_TAIL:
    raise AssertionError("SSO_H tail is not the 3′ 26 nt of TruSeq Read 1")
_READ2_TOP = "A" + il.INDEX1_PRIMER        # top-strand Read 2 / Index 1 arm
if not _READ2_TOP.startswith(SS1B):
    raise AssertionError("ss1b is not the 5′ start of the TruSeq Read 2 arm")

CELL_BARCODE = feature("scsplat_cell_barcode", "cell_barcode", "whitelist",
                       whitelist="32 six-base SSO_H_X barcodes, Supplementary Table S1",
                       note="Methods: first six bases of Read 1; demultiplexed with je")

TITLE = 'scSPLAT — scalable single-cell WGBS'
NOTES = '01_scsplat.html'
SOURCE = '<a href="https://doi.org/10.1038/s41598-022-09798-2">Raine et al., Scientific Reports2022</a>, Methods and SupplementaryTableS1. Directory retains superseded preprint identity.'
SUMMARY = 'Converted single-cell DNA receives a barcoded random-primer copy before pooling and bulk splinted ligation of the opposite adapter.'
CAVEAT = 'INFERRED — native NEBNext dual-index primer members, physical index widths and complete outer-arm architecture remain unassigned in this capped reconstruction. The compatible E7780 family gives conditional PCR footprints after ss1b ligation. Exact source SSO_H and blocked ss1a/ss1b components are retained without a default completed TruSeq shell. Physical converted U strands are distinct from copied DNA. Nonamplification and ExoI hydrolysis do not establish physical removal.'
INDEX5 = feature('sample_index_i5','sample_index','unknown',note='Native member/width unassigned')
INDEX7 = feature('sample_index_i7','sample_index','unknown',note='Native member/width unassigned')
FINAL_LIBRARY = Construct([
    role('native NEBNext forward end; full arm/member/width unassigned',inferred=True,molecular_feature=INDEX5),
    Segment('SSO_H P5 tail',SSO_TAIL,'r1'),
    Segment('cell barcode','N'*6,'cbc',placeholder=True,feature=CELL_BARCODE),
    Segment('H8 random-primer copy',H8,placeholder=True),
    role('copied genomic DNA reflecting bisulfite conversion'),
    Segment('ss1b SPLAT adapter',SS1B,'r2'),
    role('native NEBNext opposite end; full arm/member/width unassigned',inferred=True,molecular_feature=INDEX7),
],name='source-qualified scSPLAT endpoint')
SEQ_PRIMERS = ()
FINAL_CAPTION = 'INFERRED native outer ends — source SSO_H/barcode/H8/copy/ss1b components; no default index widths or completed canonical shell.'
SEQUENCING_UNAVAILABLE = ('Native sequencing-primer sites and outer adapter/index architecture remain unassigned. '
                          'The K562 batch 1 lane carried independently prepared scSPLAT and snmC-seq2 libraries. '
                          'The study reports PE150 without establishing physical index widths or the lane index cycle mask.')
SEQUENCING_ENDING = 'The graph follows K562 batch 1, sequenced on a NovaSeq 6000 lane shared with independently prepared snmC-seq2 libraries. Liver nuclei batch 1 used HiSeq X. Both used PE150. Read 1 begins with the six-base cell barcode. Native index acquisition and primer-site geometry remain unassigned.'
SHOW_READ_CONTENT = False
READ_SPECS = (sp.read_spec('Read 1',150,'six-base inline cell barcode followed by random-primer/copied-DNA sequence','extract_then_include'),sp.read_spec('Read 2',150,'opposite copied-DNA end','include'),sp.read_spec('Index 1 (i7)','unassigned','Native pool index; acquisition/cycles unassigned','undetermined'),sp.read_spec('Index 2 (i5)','unassigned','Native pool index; acquisition/cycles unassigned','undetermined'))


def sso_h_1() -> Scene:
    sc = Scene()
    sc.strand("SSO_H_1", [Segment("SSO_H P5 tail", SSO_TAIL, "r1"),
                          Segment("SSO_H_1 cell barcode", SSO_H_1_BARCODE, "cbc",
                                  feature=CELL_BARCODE),
                          Segment("H8 random primer", H8, placeholder=True)],
              label="SSO_H_1 (representative of SSO_H_1–32)", mod5="AmMC6")
    return sc


def splat_adapter() -> Scene:
    sc = Scene()
    sc.strand("ss1b", [Segment("ss1b SPLAT adapter", SS1B, "r2")], label="SPLAT adapter",
              mod5="p", mod3="AmMo")
    sc.anneal("ss1a", [Segment("ss1a paired arm", SS1A[:-6]),
                       Segment("ss1a random splint", "N" * 6)],
              to="ss1b", pair=("ss1a paired arm", "ss1b SPLAT adapter"),
              label="SPLAT adapter", mod5="AmMC6", mod3="AmMo",
              unpaired=("ss1a random splint",))
    sc.overhang("ss1a", "ss1a random splint", polarity="3-prime", owner="adapter",
                text="3′ random hexamer splint")
    sc.ligation_end("ss1b", "ss1b SPLAT adapter", kind="splinted", polarity="5-prime",
                    owner="adapter", text="5′ phosphate joins the single-strand 3′-OH")
    return sc


def adapter_geometry(substrate: Scene, stock: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "splinted", stock, substrate,
        statement="Published Methods/Table S1 print ss1a (5′AmMC6/GACGTGTGCTCTTCCGATCTNNNNNN/3′AmMo) "
                  "and ss1b (5′Phos/AGATCGGAAGAGCACACGTC/3′AmMo); the protruding 3′ N6 of the bottom "
                  "strand hybridizes to the single-stranded 3′ end so T4 DNA ligase joins it to the "
                  "ss1b 5′ phosphate. The Scene verifies that the printed sequences pair.")


def oligos():
    return [
        oligo("SSO_H_1 (Table S1; SSO_H_2–32 differ only in the six-base barcode)",
              (Segment("tail", SSO_TAIL, "r1"), Segment("barcode", SSO_H_1_BARCODE, "cbc", feature=CELL_BARCODE),
               Segment("H8", H8, placeholder=True)), mods="/5AmMC6/"),
        oligo("ss1a (SPLAT adapter bottom strand)", (Segment("ss1a", SS1A),),
              mods="/5AmMC6/", three="/3AmMo/-3′"),
        oligo("ss1b (SPLAT adapter top strand; Methods also call the partner ss2b)",
              (Segment("ss1b", SS1B),), mods="/5Phos/", three="/3AmMo/-3′"),
    ]


def _barcoded_segments() -> list[Segment]:
    return [Segment("SSO_H P5 tail", SSO_TAIL, "r1"),
            Segment("cell barcode", "X" * 6, "cbc", placeholder=True, feature=CELL_BARCODE),
            Segment("H8 random-primer copy", H8, placeholder=True),
            Segment("Klenow copy of converted DNA", "X" * 28, placeholder=True)]


def _single(label: str, segs: list[Segment]) -> Scene:
    sc = Scene()
    sc.strand("strand", segs, label=label, mod5="AmMC6" if label in ("barcoded second strand", "SPLAT-ligated single strand") else "", mod3="AmMo" if label=="SPLAT-ligated single strand" else "")
    return sc


def _primed_duplex() -> Scene:
    """Barcoded copy on its converted template; the SSO tail and barcode stay unpaired."""
    sc = _single("barcoded second strand", _barcoded_segments())
    sc.anneal("template", [Segment("converted template", "x" * 28, placeholder=True),
                           Segment("H8 binding site", "D" * 8, placeholder=True)],
              to="strand", pair=("converted template", "Klenow copy of converted DNA"),
              label="original converted strand")
    return sc


def _ligated_strand(substrate: Scene, stock: Scene) -> Scene:
    acceptor = substrate.strands["strand"]
    donor = stock.strands["ss1b"]
    sc = Scene()
    sc.strand("strand", [*acceptor.segs, *donor.segs],
              label="SPLAT-ligated single strand", mod5=acceptor.mod5, mod3=donor.mod3)
    sc.junction("strand", acceptor.segs[-1].name, donor.segs[0].name,
                "splinted ligation")
    return sc


def _family_primers():
    # E7780 manual (rev. 3, 2024; pp. 11–12) supports these compatible
    # arms. The scSPLAT Methods do not identify the kit revision or indices.
    p5 = Construct([
        role("unassigned i5 member and upstream tail", inferred=True, molecular_feature=INDEX5),
        Segment("E7780 i5 arm", il.TRUSEQ_READ1, inferred=True),
    ], name="Compatible i5 primer family")
    anneal_nt = len(SS1B)
    p7 = Construct([
        role("unassigned i7 member and upstream tail", inferred=True, molecular_feature=INDEX7),
        Segment("E7780 i7 unpaired arm", il.TRUSEQ_READ2[:-anneal_nt], inferred=True),
        Segment("E7780 i7 footprint", il.TRUSEQ_READ2[-anneal_nt:], inferred=True),
    ], name="Compatible i7 primer family")
    return p5, p7


def _ss(label: str) -> Scene:
    return _single(label, [Segment(label, "X" * 28, placeholder=True)])


def protocol_graph():
    src = PUBLISHED + ", Methods scWGBS library preparation and sequencing"
    graph = ProtocolGraph(TITLE, authority=src)
    cell = graph.input("cell", "FACS-sorted single cell or nucleus in 2 µl Zymo M-digestion buffer with proteinase K",
                       MaterialKind.BIOLOGICAL, state=Construct([Segment("single-cell genomic DNA", "X" * 28, placeholder=True)], name="genomic DNA"), primary=True)
    bisulfite = graph.input("bisulfite", "15 µl EZ Methylation Direct conversion reagent (manufacturer's program)",
                            MaterialKind.CONDITION)
    converted_raw = graph.product("converted_raw", "bisulfite-treated DNA in conversion reagent",
                                  MaterialKind.MOLECULAR, state=_ss("bisulfite-converted DNA: physical U at converted C, retained methylcytosines"))
    graph.react("convert", "Lyse and bisulfite-convert DNA in each 384-plate well",
                StepKind.CHEMICAL_CONVERSION,
                ((cell, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)), (converted_raw,))
    column = graph.input("spin_plate", "Zymo 384-well spin plate: binding, M-wash, M-desulphonation 15 min RT, two washes",
                         MaterialKind.SELECTION)
    sso = graph.input("sso_h", "SSO_H_X barcoded strand-synthesis oligo, 500 nM in 7 µl elution buffer",
                      MaterialKind.OLIGO, state=sso_h_1(),
                      source=PUBLISHED + ", Supplementary Table S1 (SSO_H_1 drawn)")
    converted = graph.product("converted", "desulphonated single-stranded converted DNA eluted with SSO_H_X",
                              MaterialKind.MOLECULAR, state=_ss("single-stranded converted DNA with physical U and retained methylcytosines"))
    column_waste = graph.product("column_waste", "spin-plate flow-through, desulphonation buffer and washes",
                                 MaterialKind.WASTE)
    graph.react("desulphonate", "Desulphonate and wash on the 384 spin plate; elute with SSO_H_X",
                StepKind.CLEANUP,
                ((converted_raw, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (converted, column_waste))
    graph.discard(column_waste, "removed by centrifugation through the spin plate")
    klenow = graph.input("klenow", "Klenow exo− (2.5 U), 2× Blue buffer, 1 mM dNTP; 95 °C 2 min then ice, "
                         "4 °C 5 min, 25 °C 5 min, 37 °C 60 min", MaterialKind.CATALYST)
    barcoded = graph.product("barcoded", "SSO_H-primed barcoded second strand on the converted template",
                             MaterialKind.MOLECULAR, state=_primed_duplex())
    graph.react("strand_synthesis", "Random-prime second-strand synthesis with SSO_H_X and Klenow exo−",
                StepKind.EXTENSION,
                ((converted, InputRole.TEMPLATE), (sso, InputRole.STRUCTURAL),
                 (klenow, InputRole.CATALYST)), (barcoded,))
    exo = graph.input("exonuclease_i", "Exonuclease I (0.5 µl), 37 °C 30 min", MaterialKind.CATALYST)
    digested = graph.product("exo_treated", "barcoded duplex after excess-oligo digestion",
                             MaterialKind.MOLECULAR, state=barcoded.state)
    spent = graph.product("digested_sso", "Exo I-degraded excess SSO_H_X", MaterialKind.MOLECULAR)
    graph.react("exo_digest", "Digest excess strand-synthesis oligos with Exonuclease I",
                StepKind.DIGESTION,
                ((barcoded, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (digested, spent))
    graph.mark_terminal(Terminal(spent.id, Disposition.UNRESOLVED,"ExoI hydrolysis is not separation; exact class recovery through subsequent beads is unassigned."))
    spri1 = graph.input("spri_pool", "AMPure XP 1.2×; elute 10 µl 10 mM Tris–HCl pH 8.5",
                        MaterialKind.SELECTION)
    pooled = graph.product("pooled", "pooled barcoded reactions from up to 32 wells",
                           MaterialKind.MOLECULAR, state=barcoded.state)
    pool_waste = graph.product("pool_spri_waste", "1.2× SPRI supernatant and washes", MaterialKind.WASTE)
    graph.react("pool_purify", "Pool up to 32 single-cell reactions and SPRI-purify",
                StepKind.CLEANUP,
                ((digested, InputRole.TEMPLATE), (spri1, InputRole.SELECTION)), (pooled, pool_waste))
    graph.discard(pool_waste, "removed with the bead supernatant")
    ssb = graph.input("et_ssb", "95 °C 2 min with 50 ng ET-SSB, then ice", MaterialKind.CONDITION)
    single = graph.product("single_strand", "released barcoded single strand", MaterialKind.MOLECULAR,
                           state=_single("barcoded second strand", _barcoded_segments()))
    original = graph.product("original_strand", "released original converted strand (no SSO_H tail)",
                             MaterialKind.MOLECULAR, state=_ss("original converted strand"))
    graph.react("denature", "Heat-denature to separate the second strand from the original strand",
                StepKind.STRAND_SEPARATION,
                ((pooled, InputRole.TEMPLATE), (ssb, InputRole.CONDITION)), (single, original))
    graph.mark_terminal(Terminal("original_strand", Disposition.UNRESOLVED,
                                 "Carried into the bulk SPLAT reaction without physical separation. Missing SSO_H tail limits the intended primer-defined route, but does not establish zero off-target amplification or removal; native ligation/recovery unresolved."))
    adapter = graph.input("splat_adapter", "SPLAT 3′ adapter ss1a/ss1b, 5 µM final",
                          MaterialKind.ADAPTER, state=splat_adapter(),
                          source=PUBLISHED + ", Methods and Supplementary Table S1")
    ligase = graph.input("t4_ligase", "T4 DNA ligase HC (15 U), T4 PNK (10 U), 1× ligase buffer, PEG4000; 20 °C 1 h",
                         MaterialKind.CATALYST)
    ligated = graph.product("ligated", "SPLAT-ligated barcoded single strand", MaterialKind.MOLECULAR,
                            state=_ligated_strand(single.state, adapter.state))
    graph.react("splat", "SPLAT: splinted ligation of ss1b to the 3′ end in bulk",
                StepKind.LIGATION,
                ((single, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=adapter_geometry(single.state, adapter.state))
    spri2 = graph.input("spri_ligation", "SPRI 1:1; elute 10 µl", MaterialKind.SELECTION)
    ligated_reference = Construct(list(ligated.state.strands["strand"].segs),
                                  name="SPLAT-ligated single strand")
    clean = graph.product("ligated_clean", "purified SPLAT-ligated strands", MaterialKind.MOLECULAR,
                          state=ligated.state, chemical_state=ligated_reference)
    lig_waste = graph.product("ligation_spri_waste", "1:1 SPRI supernatant, free adapter fraction and washes",
                              MaterialKind.WASTE)
    graph.react("ligation_cleanup", "SPRI-purify the ligation (1:1)", StepKind.CLEANUP,
                ((ligated, InputRole.TEMPLATE), (spri2, InputRole.SELECTION)), (clean, lig_waste))
    graph.discard(lig_waste, "removed with the bead supernatant")
    p5, p7 = _family_primers()
    forward = graph.input("pcr_i5", p5.name, MaterialKind.OLIGO,
                          state=p5, inferred=True, source=NEBNEXT)
    reverse = graph.input("pcr_i7", p7.name, MaterialKind.OLIGO,
                          state=p7, inferred=True, source=NEBNEXT)
    kapa = graph.input("kapa", "KAPA HiFi 2× PCR mastermix, 12–16 cycles", MaterialKind.CATALYST)
    first_i7 = graph.product("first_i7", "i7 contribution to the representative first extension",
                             MaterialKind.OLIGO, state=p7)
    later_i7 = graph.product("later_i7", "i7 remaining in the same PCR", MaterialKind.OLIGO, state=p7)
    graph.react("allocate_i7", "Account for i7 contributions within the source PCR",
                StepKind.SPLIT, ((reverse, InputRole.TEMPLATE),), (first_i7, later_i7))
    extension = PrimerExtension(
        ligated_reference, p7, len(SS1B),
        "Conditional E7780-family i7 footprint on the ligated ss1b arm.",
        template_mod3="AmMo")
    copy = extension.product("Representative i7-initiated complement")
    paired = deepcopy(clean.state)
    paired.anneal("i7 copy", list(copy), to="strand", pair=("E7780 i7 footprint", "ss1b SPLAT adapter"),
                  unpaired=("unassigned i7 member and upstream tail", "E7780 i7 unpaired arm"),
                  label="inferred i7-initiated complement")
    copied = graph.product("first_pair", "Local pair across the copied ligated strand",
                           MaterialKind.MOLECULAR, state=paired, chemical_state=copy, inferred=True, source=NEBNEXT)
    graph.react("first_i7_extension", "INFERRED — extend i7 on the ligated ss1b arm within the PCR",
                StepKind.EXTENSION, ((clean, InputRole.TEMPLATE), (first_i7, InputRole.STRUCTURAL),
                                     (kapa, InputRole.CATALYST)), (copied,), geometry=extension)
    amplified = graph.product("amplified", "dual-indexed scSPLAT pool library", MaterialKind.LIBRARY,
                              state=FINAL_LIBRARY, inferred=True, source=NEBNEXT)
    pcr_residual=graph.product('pcr_residual','carried native blocked template strands and off-target PCR species; recovery unassigned',MaterialKind.MOLECULAR,state=clean.state)
    graph.react("index_pcr", "INFERRED — amplify from the paired footprint region within the same PCR",
                StepKind.PCR,
                ((copied, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (later_i7, InputRole.STRUCTURAL), (kapa, InputRole.CATALYST)), (amplified,pcr_residual),
                geometry=PCRGeometry.exact(
                    ligated_reference,
                    PCRPrimer("compatible i5 arm", il.TRUSEQ_READ1, len(SSO_TAIL), inferred=True),
                    PCRPrimer("compatible i7 arm", il.TRUSEQ_READ2, len(SS1B), inferred=True),
                    statement="Local footprints on the paired region after the representative i7 copy. "
                              "The i5 arm reaches the copied SSO_H tail; study primer members remain unassigned."))
    graph.mark_terminal(Terminal(pcr_residual.id,Disposition.UNRESOLVED,'PCR copying does not chemically erase original5AmMC6/3AmMo strands or imply off-target removal. Class-specific recovery through two final bead selections remains unassigned.'))
    spri3 = graph.input("spri_pcr", "0.8× SPRI reagent for two successive source recoveries; final10µlTris pH8.0",
                        MaterialKind.SELECTION)
    first_recovered=graph.product('pcr_cleanup_first_retained','first0.8×SPRI-recovered PCR library',MaterialKind.LIBRARY,state=FINAL_LIBRARY,inferred=True,source=NEBNEXT)
    first_waste=graph.product('pcr_cleanup_first_waste','first0.8×SPRI supernatant/washes',MaterialKind.WASTE)
    graph.react('pcr_cleanup_first','First post-PCR0.8×SPRI recovery',StepKind.CLEANUP,((amplified,InputRole.TEMPLATE),(spri3,InputRole.SELECTION)),(first_recovered,first_waste),changes_molecule=False)
    graph.discard(first_waste,'Physically removed first recovery supernatant/washes; class depletion unassigned.')
    library = graph.product("library", "purified scSPLAT sequencing library", MaterialKind.LIBRARY,
                            state=FINAL_LIBRARY, inferred=True, source=NEBNEXT)
    pcr_waste = graph.product("pcr_spri_waste", "0.8× SPRI supernatants (primers, short products)",
                              MaterialKind.WASTE)
    graph.react("pcr_cleanup", "Second post-PCR0.8×SPRI recovery; final10µl elution", StepKind.CLEANUP,
                ((first_recovered, InputRole.TEMPLATE), (spri3, InputRole.SELECTION)), (library, pcr_waste))
    graph.discard(pcr_waste, "removed with the bead supernatants")
    pool_qc = graph.product("indexed_pool_qc", "Qubit or TapeStation quantification material",
                            MaterialKind.QC, state=library.state)
    retained = graph.product("quantified_indexed_pool", "Indexed pool retained after quantification",
                             MaterialKind.LIBRARY,state=library.state,inferred=True)
    graph.react("quantify_indexed_pool", "Reserve material to quantify the indexed pool",
                StepKind.SPLIT,((library,InputRole.TEMPLATE),),(pool_qc,retained),
                changes_molecule=False)
    graph.mark_terminal(Terminal(pool_qc.id,Disposition.QC,"Measured by Qubit or TapeStation."))
    peers = graph.input("other_indexed_pools",
                        "Independently amplified and quantified dual-indexed scSPLAT pools",
                        MaterialKind.LIBRARY, source=src)
    combined = graph.product("combined_indexed_pools", "Combined dual-indexed scSPLAT pools",
                             MaterialKind.LIBRARY,state=retained.state,inferred=True)
    graph.react("combine_indexed_pools", "Combine the quantified indexed pools",StepKind.POOL,
                ((retained,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(combined,),
                changes_molecule=False)
    qpcr = graph.product("final_qpcr_sample", "qPCR concentration sample",
                         MaterialKind.QC, state=combined.state)
    sequencing_pool = graph.product("sequencing_pool", "Combined scSPLAT pool retained for sequencing",
                                    MaterialKind.LIBRARY,state=combined.state,inferred=True)
    graph.react("quantify_sequencing_pool", "Reserve material for final qPCR quantification",
                StepKind.SPLIT,((combined,InputRole.TEMPLATE),),(qpcr,sequencing_pool),
                changes_molecule=False)
    graph.mark_terminal(Terminal(qpcr.id,Disposition.QC,"Used for final library concentration determination."))
    graph.declare_reviewed_scope(("quantify_indexed_pool",peers.id,"combine_indexed_pools",
                                  "quantify_sequencing_pool",sequencing_pool.id),
                                 src + "; final pool quantification and sequencing")
    lane_source = (src + "; Methods, sequencing of scSPLAT K562 batch 1; "
                   "Luo et al. 2018, snmC-seq2 library preparation")
    companion_state = Scene()
    companion_state.strand("snmc_top", [
        role("indexed snmC-seq2 forward end", inferred=True, molecular_feature=feature(
            "snmc_lane_i5", "sample_index", "unknown")),
        role("RP-H-derived cell barcode", inferred=True, molecular_feature=feature(
            "snmc_lane_cell", "cell_barcode", "unknown")),
        role("copied bisulfite-converted DNA", inferred=True),
        role("Adaptase-side indexed end", inferred=True, molecular_feature=feature(
            "snmc_lane_i7", "sample_index", "unknown")),
    ], label="Independent snmC-seq2 library class, one strand shown")
    companion = graph.input("snmc_seq2_lane_companion",
                            "Independently prepared snmC-seq2 libraries for the K562 batch 1 lane",
                            MaterialKind.LIBRARY, state=companion_state,
                            inferred=True, source=lane_source)
    declare_input_origin(
        graph, companion, protocol="snmc-seq2__10.1038+s41467-018-06355-2",
        page="snmc-seq2.html", version="Luo et al. 2018",
        stage="Finished snmC-seq2 libraries independently prepared and added at lane pooling",
        source=lane_source,
        limitation="Luo et al. 2018 Methods describe post-index PCR SPRI purification and concentration measurement. The scSPLAT Methods establish shared lane allocation of independently prepared libraries. Specific companion library members, indexes and pool contributions are unassigned.")
    lane_state = deepcopy(companion.state)
    lane_state.strand("scsplat_top", sequencing_pool.state.segments,
                      label="Selected scSPLAT library class, one strand shown")
    lane = graph.product("k562_batch1_lane_stock",
                         "NovaSeq lane stock with scSPLAT K562 batch 1 and snmC-seq2 libraries",
                         MaterialKind.LIBRARY, state=lane_state, inferred=True)
    graph.react("pool_k562_batch1_lane", "Allocate the two prepared library sets to the same NovaSeq lane",
                StepKind.POOL, ((sequencing_pool, InputRole.TEMPLATE), (companion, InputRole.TEMPLATE)),
                (lane,), changes_molecule=False, source=lane_source)
    graph.declare_reviewed_scope((companion.id, "pool_k562_batch1_lane", lane.id), lane_source)
    graph.sequence(lane, SequencingPlan(
        library=sequencing_pool.state, primers=SEQ_PRIMERS, limitation=SEQUENCING_UNAVAILABLE, acquired_roles=("Read 1", "Read 2"),
        # The study reports PE150. The primer map includes physical dual-index
        # sites, but the executed lane index acquisition mask remains open.
        read_lengths={"Read 1": 150, "Read 2": 150},
        read_uses={"Read 1": "extract_then_include", "Read 2": "include"}))
    graph.declare_reviewed_scope(REVIEWED_TARGETS, src)
    graph.annotate(SourceDiscrepancy(
        "splat_adapter", "Published SPLAT-adapter partner name differs",
        (SourceClaim("Scientific Reports Methods, adapter preparation (PMC8986790 JATS line 131)",
                     "The SPLAT adapter was prepared from oligo ss1a and ss2b (Supplementary Table S1)."),
         SourceClaim("Same paragraph, printed oligo list; Supplementary Table S1",
                     "The second oligo is printed as ss1b: 5′Phos/AGATCGGAAGAGCACACGTC/3′AmMo; no ss2b entry exists.")),
        "The model draws the printed ss1b sequence as the partner of ss1a; the printed sequences pair over 20 nt.",
        "Both statements are in the published article; only the name differs.",
        "The 2017 precursor reports the same ss1 sequence pair. The 2022 paper leaves its ss2b label unexplained."))
    return graph.require_publishable()


REVIEWED_TARGETS = ('cell','bisulfite','convert','spin_plate','sso_h','desulphonate','klenow','strand_synthesis','exonuclease_i','exo_digest','spri_pool','pool_purify','et_ssb','denature','original_strand','splat_adapter','t4_ligase','splat','spri_ligation','ligation_cleanup','pcr_i5','pcr_i7','kapa','allocate_i7','first_i7','later_i7','first_i7_extension','first_pair','index_pcr','spri_pcr','pcr_cleanup_first','pcr_cleanup_first_retained','pcr_cleanup','library')
