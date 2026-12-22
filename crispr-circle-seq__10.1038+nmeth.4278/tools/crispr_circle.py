"""CIRCLE-seq source-owned chemistry; historical primer/lot limits stay explicit."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment, circle_rows, complement_segments, feature
from circular import CircularizationGeometry
from hairpin import Hairpin
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Disposition, Terminal)
from protocol_model import Drawing, molecule, role
from topology import HairpinTopology

TITLE = "CRISPR CIRCLE-seq — in-vitro off-target cleavage"
NOTES = "01_crispr-circle-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nmeth.4278">Tsai et al., <i>Nature Methods</i> (2017)</a>; published Supplementary Protocol.'
SUMMARY = "Random genomic fragments are converted to covalently closed duplex circles. Cas9–guide cleavage re-creates ends that accept sequencing adapters after residual linear DNA has been digested."
CAVEAT = ('This protocol is distinct from naturally occurring eccDNA Circle-Seq. '
          '<b>Published adapter discrepancy:</b> Supplementary Protocol step 21 prints a 64-nt E7601A sequence with ACACTCTTTCCTACACGACG; the NEB E7600 Set 1 manual prints 65 nt with ACACTCTTTCCCTACACGACG and records a November 2017 sequence correction. '
          'The ligation and USER views draw the defining protocol’s printed 64-nt sequence. The differing C lies in the loop, outside the paired stem and 3′T end, and the i5 primer replaces that interval during PCR. '
          'INFERRED — the i5/i7 primers are the canonical NEBNext Dual Index Primers Set 1 architectures named by the protocol; the selected index pair and index read lengths are not reported, so both indexes stay placeholders.')
# Supplementary Protocol pp.1,6; terminal * is the final internucleotide linkage.
STEM_LOOP = "CGGTGGACCGATGATCUATCGGTCCACCGT"
PUBLISHED_LIBRARY_ADAPTER = "GATCGGAAGAGCACACGTCTGAACTCCAGTCUACACTCTTTCCTACACGACGCTCTTCCGATCT"
STEM_MODEL = Hairpin("oSQT1288", STEM_LOOP, stem_len=12, overhang_3_len=1)
LIBRARY_MODEL = Hairpin("source-printed E7601A reference", PUBLISHED_LIBRARY_ADAPTER, stem_len=12, overhang_3_len=1)
STEM_TOPOLOGY = HairpinTopology("oSQT1288", STEM_LOOP, 0, len(STEM_LOOP)-13, 12)
LIBRARY_TOPOLOGY = HairpinTopology("source-printed E7601A reference", PUBLISHED_LIBRARY_ADAPTER, 0, len(PUBLISHED_LIBRARY_ADAPTER)-13, 12)


def hairpin_reagent(model):
    scene = Scene()
    scene.strand("hairpin", [Segment(model.name, model.sequence, "r1",
                 note="U denotes /ideoxyU/; final C*T has a phosphorothioate linkage")],
                 label=model.name + " (one folded oligo)", mod5="P")
    scene.note("hairpin", "5′-/5Phos/; internal /ideoxyU/; final C*T phosphorothioate linkage")
    scene.labels("hairpin")
    return scene


def oligos():
    def written(sequence):
        modified = sequence.replace("U", "/ideoxyU/")
        return "/5Phos/" + modified[:-1] + "*" + modified[-1]
    return ("oSQT1288 — 5′-" + written(STEM_LOOP) + "-3′",
            "E7601A source-printed reference (physical lot unverified) — 5′-" + written(PUBLISHED_LIBRARY_ADAPTER) + "-3′")


def ds_state(label, *regions):
    scene = molecule(label + " (representative strand of duplex)", tuple(role(name) for name in regions))
    scene.note("molecule", "Source-described duplex DNA; complementary strand and base-level geometry unassigned.")
    return scene


def tailed_state(label, insert):
    # Exact dA placement is intentionally not rebuilt as a falsely paired duplex.
    scene = ds_state(label, insert)
    scene.note("molecule", "Source reports 3′ dA-tailing on duplex fragment ends; terminal base geometry is not reconstructed.")
    return scene


def circle_state():
    # Two independently closed complementary strands, never ssDNA circularization.
    top = Construct([role("genomic insert"), role("USER/PNK intramolecular closure region; exact sequence unassigned")], name="circle strand 1")
    opposite = Construct(list(reversed(complement_segments(list(top)))), name="circle strand 2")
    return Drawing(tuple(circle_rows(top, "closed genomic strand 1") + circle_rows(opposite, "closed genomic strand 2")))


OPENED_LIBRARY_ADAPTER = LIBRARY_MODEL.user_open_at(31)


def circle_library():
    """NEBNext Set 1 dual-index product read outward from one Cas9 cleavage site."""
    lib = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("i5", "I"*8, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_index_i5", "sample_index", "unknown")),
        Segment("Read 1 arm", il.TRUSEQ_READ1, "r1"),
        role("Cas9-cut-to-circularization-junction flank A"),
        role("original circularization junction; exact scar unassigned"),
        role("circularization-junction-to-Cas9-cut flank B"),
        Segment("dA junction", "A"), Segment("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        Segment("i7 reverse complement", "I"*8, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_index_i7", "sample_index", "unknown")),
        Segment("P7 reverse complement", il.P7_RC, "p7")], name="CIRCLE-seq NEBNext Set 1 dual-index library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
    errors = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if errors:
        raise ValueError("CIRCLE-seq library: " + "; ".join(errors))
    return lib, primers


def tailed_cut_product():
    return dA_tailed_scene(EndPreparedDuplex(
        Construct([role("Cas9-cut duplex containing the original circularization junction")], name="Cas9-linearized circle"),
        five_prime_phosphate=None, three_prime_overhang="A", overhang_inferred=False), label="dA-tailed Cas9-cleaved circle")


def opened_adapter_template():
    return Construct([Segment("USER-opened Read 1 arm (printed 64-nt reference)", OPENED_LIBRARY_ADAPTER.right_arm, "r1"),
                      role("Cas9-cut circle-derived insert"), Segment("dA junction", "A"),
                      Segment("USER-opened truncated Read 2 arm", OPENED_LIBRARY_ADAPTER.left_arm, "r2")],
                     name="USER-opened adapter-bearing Cas9 fragment")


FINAL_LIBRARY, SEQ_PRIMERS = circle_library()
FINAL_CAPTION = ("One strand of the Cas9-linearized product is shown. Read 1 and Read 2 enter genomic DNA from the two ends of the same Cas9 cleavage site, "
                 "and the insert path passes through the original intramolecular circularization junction. The i5 and i7 indexes are placeholders.")
SEQUENCING_INTRO = ("The defining Methods report 150-bp paired-end MiSeq reads. Standard TruSeq Read 1 and Read 2 primers fit the NEBNext-derived ends. "
                    "The source reports neither the index pair nor index read lengths, so index acquisition stays unassigned.")
SEQUENCING_ENDING = ""
SEQUENCING_UNAVAILABLE = ""
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("genomic_dna", "purified U2OS or HEK293 genomic DNA", MaterialKind.BIOLOGICAL,
                  state=ds_state("genomic DNA", "genomic DNA"), primary=True)
    shear = g.input("shearing", "Covaris S200, mean fragment length about 300 bp", MaterialKind.CONDITION)
    fragments = g.product("fragments", "random genomic DNA fragments", MaterialKind.MOLECULAR,
                          state=ds_state("sheared genomic fragments", "genomic insert"))
    g.react("shear", "Shear genomic DNA", StepKind.FRAGMENTATION, ((dna,InputRole.TEMPLATE),(shear,InputRole.CONDITION)), (fragments,))
    repair = g.input("repair_mix", "KAPA PCR-free library kit end-repair enzyme and buffer", MaterialKind.CATALYST)
    repaired = g.product("repaired", "end-repaired genomic fragments", MaterialKind.MOLECULAR, state=fragments.state)
    g.react("end_repair", "Repair genomic fragment ends", StepKind.END_REPAIR, ((fragments,InputRole.TEMPLATE),(repair,InputRole.CATALYST)), (repaired,))
    tail = g.input("tailing_polymerase", "KAPA A-tailing enzyme and buffer, 30 °C 30 min", MaterialKind.CATALYST)
    datp = g.input("datp", "dATP supplied for A-tailing", MaterialKind.MOLECULAR)
    tailed = g.product("da_tailed", "3′-dA-tailed genomic fragments", MaterialKind.MOLECULAR, state=tailed_state("dA-tailed genomic fragments", "genomic insert"))
    g.react("da_tail", "Add 3′ dA ends", StepKind.TAILING, ((repaired,InputRole.TEMPLATE),(datp,InputRole.STRUCTURAL),(tail,InputRole.CATALYST)), (tailed,))
    stem = g.input("stem_loop", "oSQT1288: /5Phos/, /ideoxyU/, final C*T", MaterialKind.ADAPTER,
                   state=hairpin_reagent(STEM_MODEL), chemical_state=STEM_TOPOLOGY)
    ligase = g.input("stem_ligase", "KAPA T4 DNA ligase and ligation buffer, 20 °C 1 h", MaterialKind.CATALYST)
    stemmed = g.product("stem_ligated", "genomic fragments capped with un-opened oSQT1288 hairpins", MaterialKind.MOLECULAR,
                       state=molecule("one hairpin-capped DNA molecule (fold geometry unassigned)", (role("oSQT1288 cap"),role("genomic DNA path"),role("opposite oSQT1288 cap"))))
    g.react("ligate_stem", "Ligate the USER stem-loop", StepKind.LIGATION, ((tailed,InputRole.TEMPLATE),(stem,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)), (stemmed,),
            geometry=reported_adapter_end("oSQT1288 source-printed adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T", substrate_scenes=(tailed.state,),
                statement="Published oSQT1288 has a 3′T and the source explicitly dA-tails the duplex substrate. Full capped-duplex geometry is not reconstructed."))
    exo = g.input("lambda_exo", "Lambda Exonuclease plus E. coli Exonuclease I, 37 °C 1 h", MaterialKind.CATALYST)
    selected = g.product("exo_selected", "hairpin-closed molecules surviving exonuclease", MaterialKind.MOLECULAR, state=stemmed.state)
    waste = g.product("open_end_waste", "hydrolysis products of molecules with unprotected ends", MaterialKind.MOLECULAR)
    g.react("exo_select", "Digest molecules retaining an unprotected end", StepKind.DIGESTION, ((stemmed,InputRole.TEMPLATE),(exo,InputRole.CATALYST)), (selected,waste))
    g.mark_terminal(Terminal(waste.id,Disposition.UNRESOLVED,"Lambda Exonuclease/E. coli Exonuclease I degrade unprotected DNA. Hydrolysis does not establish physical removal; downstream handling of fragments/nucleotides is not followed in this graph, whose intermediate cleanups remain deferred."))
    user = g.input("user_enzyme", "USER and T4 PNK in T4 DNA ligase buffer, 37 °C 1 h", MaterialKind.CATALYST)
    opened = g.product("opened_stem", "USER-opened phosphorylated duplex circularization substrate", MaterialKind.MOLECULAR,
                       state=ds_state("opened stem-loop duplex substrate", "genomic insert with USER/PNK-processed ends; exact scar unassigned"))
    g.react("open_stem", "Excise dU and phosphorylate to expose palindromic cohesive ends", StepKind.DIGESTION, ((selected,InputRole.TEMPLATE),(user,InputRole.CATALYST)), (opened,))
    ligase2 = g.input("circle_ligase", "T4 DNA ligase, 5 ng/µl DNA, 16 °C 16 h", MaterialKind.CATALYST)
    circles = g.product("circles", "covalently closed duplex genomic circles", MaterialKind.MOLECULAR, state=circle_state())
    g.react("circularize", "Circularize the duplex fragments intramolecularly", StepKind.CIRCULARIZATION, ((opened,InputRole.TEMPLATE),(ligase2,InputRole.CATALYST)), (circles,),
            geometry=CircularizationGeometry.known("double-strand intramolecular ligation", statement="Figure 1 and the published protocol specify 4-nt palindromic overhangs, USER/PNK treatment and dilute T4 ligation; exact scar sequence is unassigned."))
    ps = g.input("exonuclease", "Plasmid-Safe ATP-dependent DNase with ATP", MaterialKind.CATALYST)
    survivors = g.product("selected_circles", "exonuclease-resistant circles", MaterialKind.MOLECULAR, state=circles.state)
    linear = g.product("linear_waste", "hydrolysis products of residual linear DNA", MaterialKind.MOLECULAR)
    g.react("digest_linear", "Digest residual linear DNA", StepKind.DIGESTION, ((circles,InputRole.TEMPLATE),(ps,InputRole.CATALYST)), (survivors,linear))
    g.mark_terminal(Terminal(linear.id,Disposition.UNRESOLVED,"Plasmid-Safe degrades residual linear DNA. Degraded products remain reaction material until a physical separation; their handling through source intermediate cleanup is outside this graph, not an asserted discard."))
    guide = g.input("guide_rna", "90 nM in-vitro-transcribed study-specific gRNA", MaterialKind.OLIGO)
    cas9 = g.input("cas9", "90 nM SpCas9 in Cas9 buffer on 250 ng circular DNA, 37 °C 1 h", MaterialKind.CATALYST)
    cut = g.product("cas9_linearized", "Cas9-linearized circles with two fresh ends", MaterialKind.MOLECULAR,
                    state=ds_state("Cas9-cleaved duplex circle", "cut-to-closure flank A", "original circularization junction", "closure-to-cut flank B"))
    uncut = g.product("uncut_circles", "uncleaved circles potentially remaining in reaction", MaterialKind.MOLECULAR, state=survivors.state)
    g.react("cas9_cut", "Cut target-bearing circles with Cas9–guide", StepKind.DIGESTION, ((survivors,InputRole.TEMPLATE),(guide,InputRole.STRUCTURAL),(cas9,InputRole.CATALYST)), (cut,uncut))
    g.mark_terminal(Terminal(uncut.id, Disposition.UNRESOLVED, "Uncleaved circles are not assigned a physical removal; they lack the fresh ends selected by adapter ligation."))
    tail2 = g.input("post_cut_tailing", "KAPA A-tailing enzyme/buffer, 30 °C 30 min", MaterialKind.CATALYST)
    datp2 = g.input("post_cut_datp", "dATP for post-cut A-tailing", MaterialKind.MOLECULAR)
    cut_tailed = g.product("cut_da_tailed", "dA-tailed Cas9-created ends", MaterialKind.MOLECULAR, state=tailed_cut_product())
    g.react("tail_cut", "Add 3′ dA to Cas9-created ends", StepKind.TAILING, ((cut,InputRole.TEMPLATE),(datp2,InputRole.STRUCTURAL),(tail2,InputRole.CATALYST)), (cut_tailed,))
    adapter = g.input("library_adapters", "NEBNext Adaptor for Illumina (E7601A), printed 64-nt sequence", MaterialKind.ADAPTER,
                      state=hairpin_reagent(LIBRARY_MODEL), chemical_state=LIBRARY_TOPOLOGY)
    ligase3 = g.input("library_ligase", "KAPA T4 DNA ligase/buffer, 20 °C 1 h", MaterialKind.CATALYST)
    ligated = g.product("adapter_ligated", "hairpin-adapted Cas9-cut DNA before USER", MaterialKind.MOLECULAR,
                        state=molecule("hairpin-capped cleavage product", (role("un-opened E7601A hairpin"),role("Cas9-cut circle-derived DNA"),role("opposite un-opened E7601A hairpin"))))
    g.react("ligate_library", "Ligate the named NEBNext hairpin adapter", StepKind.LIGATION, ((cut_tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase3,InputRole.CATALYST)), (ligated,),
            geometry=reported_adapter_end("E7601A printed reference", kind="cohesive", polarity="3-prime", terminal_sequence="T", substrate_scenes=(cut_tailed.state,),
                statement="Step 21 prints the adapter with a phosphorothioate-linked 3′T, and step 20 dA-tails the Cas9 ends. The 64/65-nt discrepancy is in the loop, not at this end."))
    opener = g.input("post_ligation_user", "USER enzyme, supplementary protocol step 23", MaterialKind.CATALYST)
    addressable = g.product("user_opened_library", "USER-opened adapter-bearing DNA entering PCR", MaterialKind.MOLECULAR,
                           state=opened_adapter_template())
    g.react("open_library_adapter", "Open adapter dU with USER before PCR", StepKind.DIGESTION, ((ligated,InputRole.TEMPLATE),(opener,InputRole.CATALYST)), (addressable,))
    forward_seq = il.nebnext_i5_primer("N"*8)
    reverse_seq = il.nebnext_i7_primer("N"*8)
    f = g.input("pcr_forward", "NEBNext Set 1 i5 primer architecture", MaterialKind.OLIGO,
                state=Construct([Segment("i5 primer", forward_seq)]), inferred=True,
                source="Supplementary Protocol reagent list and step 25 name NEBNext Dual Index Primers Set 1; canonical vendor primer architecture")
    r = g.input("pcr_reverse", "NEBNext Set 1 i7 primer architecture", MaterialKind.OLIGO,
                state=Construct([Segment("i7 primer", reverse_seq)]), inferred=True,
                source="Supplementary Protocol reagent list and step 25 name NEBNext Dual Index Primers Set 1; canonical vendor primer architecture")
    pol = g.input("pcr_polymerase", "KAPA HiFi HotStart ReadyMix, 22 cycles", MaterialKind.CATALYST)
    amplified = g.product("pcr_product", "dual-index CIRCLE-seq amplicons", MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    g.react("library_pcr", "INFERRED — amplify USER-opened DNA with NEBNext Set 1 i5/i7 primers", StepKind.PCR, ((addressable,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)), (amplified,),
            geometry=PCRGeometry.exact(addressable.state, PCRPrimer("Set 1 i5", forward_seq), PCRPrimer("Set 1 i7", reverse_seq),
                statement="Kit-qualified primer architectures on the actual USER-opened adapter template. The selected index members are unassigned."))
    beads = g.input("post_pcr_beads", "0.7× AMPure XP cleanup, supplementary protocol step 26", MaterialKind.SELECTION)
    library = g.product("sequencing_library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    wash = g.product("post_pcr_waste", "post-PCR cleanup supernatant and washes", MaterialKind.WASTE)
    g.react("post_pcr_cleanup", "Purify PCR library on AMPure beads", StepKind.CLEANUP, ((amplified,InputRole.TEMPLATE),(beads,InputRole.SELECTION)), (library,wash)); g.discard(wash,"removed during stated bead cleanup")
    g.sequence(library, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=("Read 1","Read 2"),
                                        unassigned_roles=("Index 1 (i7)","Index 2 (i5)"), read_lengths=READ_LENGTHS))
    g.annotate(SourceDiscrepancy("library_adapters", "Historical E7601A adapter sequence is unresolved",
        (SourceClaim("Published Supplementary Protocol step 21", "64 nt; ACACTCTTTCCTACACGACG"),
         SourceClaim("Later NEB E7600 Set 1 manual, adaptor overview/revision history", "65 nt; ACACTCTTTCCCTACACGACG; correction dated November 2017")),
        "Draw the defining protocol’s 64-nt printed sequence for the adapter and its USER-opened arm. The final library ends come from the canonical i5/i7 primers, which replace the loop interval.",
        "Second source pass (2026-10-16) read the NEB E7600 manual adaptor overview and revision history; the protocol predates the November 2017 correction.",
        "Whether the 2017 study lot carried the 64- or 65-nt loop is not established; the final library sequence is unaffected."))
    reviewed = ("genomic_dna","shearing","shear","repair_mix","end_repair","tailing_polymerase","datp","da_tail","stem_loop","stem_ligase","ligate_stem","lambda_exo","exo_select","user_enzyme","open_stem","circle_ligase","circularize","exonuclease","digest_linear","guide_rna","cas9","cas9_cut","post_cut_tailing","post_cut_datp","tail_cut","library_adapters","library_ligase","ligate_library","post_ligation_user","open_library_adapter","pcr_forward","pcr_reverse","pcr_polymerase","library_pcr","pcr_product","post_pcr_beads","post_pcr_cleanup","sequencing_library")
    g.declare_reviewed_scope(reviewed, SOURCE)
    return g.require_publishable()
