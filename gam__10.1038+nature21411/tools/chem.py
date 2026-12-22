"""GAM: independent nuclear-profile DNA with source-owned WGA/HT boundaries."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature
from protocol_model import molecule, role
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import DetailView, InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind,Disposition,Terminal
from illumina import CANONICAL_ARM_READ2, P5, P7, P7_RC, STEM, STEM_COMPLEMENT, TRUSEQ_READ1
import seqprimers as sp

TITLE="GAM — Genome Architecture Mapping by nuclear-profile co-segregation"
NOTES="01_gam.html"
SOURCE='<a href="https://doi.org/10.1038/nature21411">Beagrie et al., Nature (2017)</a>; Methods WGA/library preparation and Supplementary Table1.'
SUMMARY="One220nm nuclear profile is microdissected and amplified as its own library. Association is statistical co-segregation across profiles; independent loci are never a covalent contact chimera."
CAVEAT=("Selected route: original TruSeq DNA HT preparation, including Pippin300–500nt selection. The source’s Nano route uses a different350nt bead-selection branch. INFERRED — the TruSeq HT Y-adapter strands, outer arms and PPC PCR primers are standard Illumina chemistry combined with the recorded F5C2 index pair. The source describes 30-base WGA4 adapters at both ends; precise bases, retention across individual fragments, attachment geometry and PCR primer species remain open. The relation between 100 reported single-end bases and the first 30 dark cycles is unresolved. Published positive-control discrepancy: Isolation names E14mESC DNA, while WGA names human genomic DNA in an empty lid.")


def nuclear_profile_scene(label):
 sc=Scene()
 for n in range(1,4):
  sc.strand("region"+str(n),
            (role("independent genomic region "+str(n)+"; molecular extent unassigned"),),
            label=label+": region"+str(n))
 return sc


def omniplex_templates(precursor):
 scene = Scene()
 for name, strand in precursor.strands.items():
  ends = (role("5-prime WGA4 adapter "+name, length_bp=30),
          role("3-prime WGA4 adapter "+name, length_bp=30))
  scene.strand(name, (ends[0], *strand.segs, ends[1]),
               label="Representative OmniPlex template from "+name)
 return scene


def amplified_profiles(prepared):
 scene = Scene()
 for name, strand in prepared.strands.items():
  scene.strand(name, strand.segs, label="Amplified class of "+name)
 return scene


# Supplementary Table 1, F5C2 (one nuclear profile, TruSeq HT).
# Illumina 15026486 Rev. C Table 15 identifies these as D702 and D503.
I7 = Segment("F5C2 i7 / D702", "TCCGGAGA", "cbc", inferred=True,
             feature=feature("gam_i7", "sample_index", "fixed"))
I5 = Segment("F5C2 i5 / D503", "CCTATCCT", "cbc", inferred=True,
             feature=feature("gam_i5", "sample_index", "fixed"))
P5_ARM = (
 Segment("TruSeq HT P5", P5, "p5", inferred=True), I5,
 Segment("TruSeq HT Read 1 arm", TRUSEQ_READ1, "r1", inferred=True),
)
P7_ARM = (
 Segment("TruSeq HT opposite arm", CANONICAL_ARM_READ2, "r2", inferred=True), I7,
 Segment("TruSeq HT P7 complement", P7_RC, "p7", inferred=True),
)
# INFERRED TruSeq DNA HT Y-adapter strands (standard vendor chemistry, 2026-12-20 rule):
# i5 strand 5'-P5-[i5]-Read 1 site-3' ending in the ligating dT, and i7 strand
# 5'-GATCGGAAGAGC...-[i7]-P7 complement-3', paired only over the 12-base stem.
I5_STRAND = (*P5_ARM[:2],
             Segment("TruSeq HT Read 1 arm (fork)", TRUSEQ_READ1[:-len(STEM_COMPLEMENT) - 1], "r1", inferred=True),
             Segment("TruSeq HT stem (i5 strand)", STEM_COMPLEMENT, "r1", inferred=True))
I7_STRAND = (Segment("TruSeq HT stem (i7 strand)", STEM, "r2", inferred=True),
             Segment("TruSeq HT Read 2 arm (fork)", CANONICAL_ARM_READ2[len(STEM):], "r2", inferred=True),
             *P7_ARM[1:])
# TruSeq PCR Primer Cocktail (PPC) components, inferred standard vendor oligos.
PPC_P5 = P5[:20]
PPC_P7 = P7[:21]
PCR_PRIMER_EXCEPTIONS = {
    'wga': 'Sigma GenomePlex WGA4 (OmniPlex) amplification master mix: the published Methods and the '
           'Sigma WGA4 technical bulletin name the mix but Sigma does not disclose its universal primer '
           'sequence, so no ordered primer can be assigned.',
}
FINAL_LIBRARY=Construct([
 *P5_ARM,
 role("5-prime WGA4 adapter",length_bp=30),
 role("one profile-derived genomic interval; length unassigned"),
 role("3-prime WGA4 adapter",length_bp=30),
 Segment("DNA 3′ dA ligation junction", "A", inferred=True),
 *P7_ARM],name="INFERRED F5C2 TruSeq HT representative library")
SEQ_PRIMERS=()
READ_LENGTHS=None
FINAL_CAPTION="INFERRED — representative F5C2 nuclear-profile library with the reported D702/D503 pair, vendor HT arms and symbolic WGA4 and genomic regions."
SEQUENCING_INTRO="Methods reports single-end 100 bp HiSeq rapid-run on two lanes per library pool, with imaging skipped during the first 30 cycles of the custom recipe. Whether those dark cycles are inside or additional to the100 is unresolved. Table1 gives8-base i7/i5 index sequences for selected NP HT libraries; acquired index cycles remain unassigned. Supplementary Note 3.1 assesses saturation after mapping; this affects analysis rather than the molecules loaded."
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE="Exact physical sequencing-primer sites and imaged genomic coverage are unassigned."
READ_SPECS=(sp.read_spec("Read 1","100bp as printed;30 dark cycles, relation unresolved","profile genomic sequence after WGA4 end; imaged genomic extent unassigned","include"),)


def oligos():return ()


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nucleus=g.input("nucleus","fixed sucrose-embedded nucleus",MaterialKind.BIOLOGICAL,state=nuclear_profile_scene("nucleus"),primary=True)
 section=g.input("cryosection","approximately220nm random cryosection",MaterialKind.CONDITION)
 profile=g.product("profile","one thin nuclear profile",MaterialKind.MOLECULAR,state=nuclear_profile_scene("profile"))
 other=g.product("excluded_nucleus","nuclear material outside selected plane",MaterialKind.MOLECULAR)
 g.react("section","Sample a thin nuclear plane",StepKind.SAMPLING,((nucleus,InputRole.TEMPLATE),(section,InputRole.CONDITION)),(profile,other))
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"Outside this sampled profile; remaining section/nuclear material may persist and is not assigned a physical disposal."))
 cap=g.input("capture_cap","adhesive laser-microdissection cap",MaterialKind.SELECTION)
 isolated=g.product("isolated","individually captured nuclear profile",MaterialKind.MOLECULAR,state=profile.state)
 uncollected=g.product("uncaptured","section material not collected in this cap",MaterialKind.MOLECULAR)
 g.react("microdissect","Laser-microdissect one profile into its own cap",StepKind.SELECTION,((profile,InputRole.TEMPLATE),(cap,InputRole.SELECTION)),(isolated,uncollected))
 g.mark_terminal(Terminal(uncollected.id,Disposition.UNRESOLVED,"Not collected in this cap; physical disposal of other section material is unassigned."))
 wga_source = 'Beagrie et al., published Methods, Whole genome amplification'
 lysis=g.input("wga4_lysis","WGA4 Proteinase K",MaterialKind.CATALYST)
 lysis_buffer = g.input('wga4_lysis_buffer', 'Water and WGA4 single-cell lysis/fragmentation buffer',
                        MaterialKind.CONDITION, source=wga_source)
 lysed=g.product("lysed","Profile lysate in the inverted cap",MaterialKind.MOLECULAR,state=profile.state)
 g.react("lyse", "Lyse the profile in its inverted cap",
         StepKind.DEPROTEINIZATION, ((isolated, InputRole.TEMPLATE), (lysis, InputRole.CATALYST),
                                     (lysis_buffer, InputRole.CONDITION)), (lysed,),
         source=wga_source)
 transfer = g.input('wga_cap_transfer', 'Cool, invert the plate and centrifuge',
                    MaterialKind.CONDITION, source=wga_source)
 well_lysate = g.product('wga_well_lysate', 'Profile lysate collected in its own PCR well',
                         MaterialKind.MOLECULAR, state=lysed.state)
 g.react('transfer_profile_lysate', 'Move the cooled cap lysate into the corresponding PCR well',
         StepKind.GENERIC, ((lysed, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)),
         (well_lysate,), changes_molecule=False, source=wga_source)
 heat = g.input('wga_lysis_heat', 'Heat inactivation followed by cooling on ice',
                MaterialKind.CONDITION, source=wga_source)
 inactivated = g.product('wga_inactivated_lysate', 'Heat-inactivated profile lysate',
                          MaterialKind.MOLECULAR, state=lysed.state)
 g.react('inactivate_profile_lysis', 'Heat-inactivate the lysate before WGA template preparation',
         StepKind.THERMAL_TREATMENT, ((well_lysate, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
         (inactivated,), changes_molecule=False, source=wga_source)
 g.declare_reviewed_scope(('wga4_lysis_buffer', 'wga_cap_transfer', 'transfer_profile_lysate',
                           'wga_lysis_heat', 'inactivate_profile_lysis'), wga_source)
 preparation_source = "Beagrie et al. published Whole genome amplification Methods; Sigma WGA4 bulletin, Library Preparation"
 wga=g.input("wga4_reagent","2.9 µL single-cell library preparation buffer",
             MaterialKind.CONDITION,source=preparation_source)
 stabilizer=g.input("wga4_stabilizer","1.4 µL library stabilisation solution",
                     MaterialKind.CONDITION,source=preparation_source)
 buffered=g.product("wga_buffered","Profile lysate with both buffer additions in the same well",
                     MaterialKind.MOLECULAR,state=inactivated.state)
 g.react("add_wga_preparation_buffers","Add preparation buffer and stabilisation solution",
         StepKind.GENERIC,((inactivated,InputRole.TEMPLATE),(wga,InputRole.CONDITION),
                           (stabilizer,InputRole.CONDITION)),(buffered,),changes_molecule=False,
         source=preparation_source)
 denatured=g.product("wga_denatured","Profile DNA after the pre-enzyme heating and cooling",
                      MaterialKind.MOLECULAR,state=buffered.state)
 denaturation=g.input("wga_denaturation_conditions","95 °C for 4 min, then 2 min on ice",
                       MaterialKind.CONDITION,source=preparation_source)
 g.react("denature_wga_template","Heat the buffered well at 95 °C, then cool on ice",
         StepKind.THERMAL_TREATMENT,((buffered,InputRole.TEMPLATE),(denaturation,InputRole.CONDITION)),
         (denatured,),source=preparation_source)
 enzyme=g.input("wga4_preparation_enzyme","WGA4 Library Preparation Enzyme",
                MaterialKind.CATALYST,source=preparation_source)
 programme=g.input("wga4_prep_programme","20 min each at 16, 24 and 37 °C",
                   MaterialKind.CONDITION,source=preparation_source)
 prepared=g.product("prepared","WGA4 profile fragments with universal priming sites in the preparation mix",
                    MaterialKind.MOLECULAR,state=omniplex_templates(denatured.state))
 g.react("prepare","Generate the OmniPlex PCR template from the treated profile DNA",StepKind.MAGIC,
         ((denatured,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST),(programme,InputRole.CONDITION)),(prepared,),
         source=preparation_source,
         reason="The aliquot stays in its own well through template generation, the final hold and pre-PCR spin. "
                "Sigma WGA4 Technical Bulletin SG,AD,PHC 10/18-1 describes an OmniPlex product "
                "with universal priming sites and proprietary preparation chemistry. "
                "The historical attachment mechanism, oligos and contacts remain open.")
 final_hold = g.input("wga4_final_hold", "5 min at 75 °C before spinning the plate",
                      MaterialKind.CONDITION, source=preparation_source)
 heated = g.product("wga_wells_after_final_hold", "Prepared profile fragments after the final heat hold",
                    MaterialKind.MOLECULAR, state=prepared.state, source=preparation_source)
 g.react("hold_wga_precursor", "Hold the prepared wells at 75 °C", StepKind.THERMAL_TREATMENT,
         ((prepared, InputRole.TEMPLATE), (final_hold, InputRole.CONDITION)), (heated,),
         changes_molecule=False, source=preparation_source)
 g.declare_reviewed_scope((wga.id, stabilizer.id, "add_wga_preparation_buffers",
                           "denature_wga_template", denaturation.id, enzyme.id, programme.id,
                           final_hold.id, "hold_wga_precursor"),preparation_source)
 spin = g.input("wga_pre_pcr_spin", "Post-preparation centrifugation of the PCR plate",
                MaterialKind.CONDITION, source=preparation_source)
 spun = g.product("wga_spun_precursor", "Prepared profile DNA in the same wells after spinning",
                   MaterialKind.MOLECULAR, state=heated.state)
 g.react("spin_wga_precursor", "Centrifuge the prepared wells before adding PCR reagents",
         StepKind.GENERIC, ((heated, InputRole.TEMPLATE), (spin, InputRole.CONDITION)),
         (spun,), changes_molecule=False, source=preparation_source)
 g.declare_reviewed_scope((spin.id, "spin_wga_precursor"), preparation_source)
 amplification_source = "Beagrie et al., Whole genome amplification; Sigma WGA4 Technical Bulletin SG,AD,PHC 10/18-1, pp. 1–2 (later product reference)"
 primer_mix = g.input("wga_amplification_mix", "10.8 µL WGA4 10× Amplification Master Mix (A5604 in the later manufacturer bulletin)",
                      MaterialKind.MOLECULAR, source=amplification_source)
 f = g.product("wga_forward", "WGA4 universal primer contribution for one end",
               MaterialKind.OLIGO, inferred=True)
 r = g.product("wga_reverse", "WGA4 universal primer contribution for the other end",
               MaterialKind.OLIGO, inferred=True)
 g.react("wga_mix_components", "Identify co-present primer roles without assigning species",
         StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (f, r),
         changes_molecule=False, source=amplification_source)
 pol = g.input("wga_polymerase", "7.2 µL separately supplied WGA DNA Polymerase",
               MaterialKind.CATALYST, source=amplification_source)
 water = g.input("wga_pcr_water", "69.8 µL water added to each spun profile well",
                 MaterialKind.CONDITION, source=amplification_source)
 wga_pcr_programme = g.input("wga_pcr_programme", "Supplier WGA4 amplification programme cited in Methods",
                            MaterialKind.CONDITION, source=amplification_source)
 amp=g.product("amplified","WGA-amplified independent profile loci",MaterialKind.MOLECULAR,state=amplified_profiles(spun.state))
 g.react("wga","Amplify actual WGA4-prepared profile DNA",StepKind.PCR,
         ((spun,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
          (pol,InputRole.CATALYST),(water,InputRole.CONDITION),(wga_pcr_programme,InputRole.CONDITION)),
         (amp,),source=amplification_source,geometry=PCRGeometry.unavailable(
             spun.state,reason="The spun well supplies OmniPlex-prepared fragment classes. "
             "The source identifies the WGA4 mix but leaves the physical primer species, "
             "ordered sequences and paired footprint open."))
 g.declare_reviewed_scope((water.id,wga_pcr_programme.id),amplification_source)
 minelute=g.input("wga_cleanup","Qiagen MinElute PCR Purification;elute50µl",MaterialKind.SELECTION)
 clean=g.product("clean_wga","purified WGA profile DNA",MaterialKind.MOLECULAR,state=amp.state)
 wash=g.product("wga_cleanup_waste","MinElute flowthrough/washes",MaterialKind.WASTE)
 g.react("purify_wga","Purify WGA DNA before sequencing-library preparation",StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(minelute,InputRole.SELECTION)),(clean,wash));g.discard(wash,"Excluded by the source column transfer; component partition remains unassigned.")
 def measure_concentration(prefix, material, assay):
  aliquot = g.product(prefix + "_qc_aliquot", "Analytical DNA aliquot", MaterialKind.QC)
  retained = g.product(prefix + "_qc_stock", "DNA stock after analytical allocation",
                       MaterialKind.MOLECULAR, state=material.state)
  g.react(prefix + "_allocate_qc", "Withdraw a " + assay + " aliquot",
          StepKind.SPLIT, ((material, InputRole.TEMPLATE),), (aliquot, retained),
          changes_molecule=False)
  reagent = g.input(prefix + "_assay", assay + " DNA concentration assay", MaterialKind.CONDITION)
  spent = g.product(prefix + "_qc_spent", "Spent analytical material", MaterialKind.QC)
  concentration = g.product(prefix + "_concentration", "Measured DNA concentration", MaterialKind.CONDITION)
  g.react(prefix + "_measure", "Measure DNA concentration with " + assay,
          StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (reagent, InputRole.CONDITION)),
          (spent, concentration), changes_molecule=False)
  g.mark_terminal(Terminal(spent.id, Disposition.QC, "Analytical material outside the library."))
  g.declare_reviewed_scope((prefix + "_allocate_qc", reagent.id, prefix + "_measure"), SOURCE)
  return retained, concentration

 wga_stock, wga_concentration = measure_concentration("wga", clean, "PicoGreen")
 ht_input = g.product("ht_input", "Selected whole-genome-amplified DNA for the HT branch",
                      MaterialKind.MOLECULAR, state=clean.state)
 wga_reserve = g.product("wga_reserve", "Amplified DNA outside the selected HT input, if any",
                         MaterialKind.MOLECULAR)
 g.react("select_ht_input", "Select the available WGA DNA up to 1.1 µg for TruSeq HT",
         StepKind.SPLIT, ((wga_stock, InputRole.TEMPLATE), (wga_concentration, InputRole.CONDITION)),
         (ht_input, wga_reserve), changes_molecule=False)
 g.mark_terminal(Terminal(wga_reserve.id, Disposition.UNRESOLVED, "Amount and fate of any reserve are unassigned."))
 ht_guide = "Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev. C, High Sample protocol, pp. 95–119"
 fragmentation = g.input("ht_fragmentation_conditions", "HT fragmentation conditions",
                         MaterialKind.CONDITION, source=ht_guide)
 fragmented = g.product("ht_fragmented", "Fragmented WGA DNA preparation",
                        MaterialKind.MOLECULAR)
 g.react("ht_fragment", "INFERRED — fragment the selected WGA DNA",
         StepKind.FRAGMENTATION, ((ht_input, InputRole.TEMPLATE), (fragmentation, InputRole.CONDITION)),
         (fragmented,), source=ht_guide)
 repair = g.input("ht_end_prep", "HT end-repair enzyme mix", MaterialKind.CATALYST,
                  source=ht_guide)
 fragment = Segment("symbolic WGA-derived duplex fragment", "N" * 24, placeholder=True)
 blunt_view = Scene.duplex([fragment], label="INFERRED blunt HT fragment")
 blunt = g.product("ht_blunt", "End-repaired TruSeq HT fragment class",
                   MaterialKind.MOLECULAR, state=blunt_view, inferred=True)
 g.react("ht_repair", "INFERRED — repair the duplex ends",
         StepKind.END_REPAIR, ((fragmented, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
         (blunt,), source=ht_guide)
 tailing = g.input("ht_tailing_mix", "TruSeq HT A-tailing mix", MaterialKind.CATALYST, source=ht_guide)
 tail = Segment("3′ dA", "A", inferred=True)
 tail_view = Scene()
 tail_view.strand("fragment", [fragment, tail], label="INFERRED dA-tailed fragment")
 tail_view.anneal("opposite strand", [fragment, tail], to="fragment",
                  pair=(fragment.name, fragment.name))
 for strand in ("fragment", "opposite strand"):
  tail_view.ligation_end(strand, tail.name, kind="cohesive", polarity="3-prime", owner="substrate")
 tailed = g.product("ht_tailed", "TruSeq HT ligation-ready fragment class",
                    MaterialKind.MOLECULAR, state=tail_view, inferred=True)
 g.react("ht_tail", "INFERRED — add one 3′ dA to each end of the HT duplex",
         StepKind.TAILING, ((blunt, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
         (tailed,), source=ht_guide)
 index_inventory = Scene()
 for name, arm in (("i5", P5_ARM), ("i7", P7_ARM)):
  index_inventory.strand(name, arm, label="INFERRED F5C2 indexed arm reference")
 adapter_view = Scene()
 adapter_tip = Segment("TruSeq HT 3′ dT", "T", inferred=True)
 adapter_view.strand("HT donor end", [*I5_STRAND, adapter_tip],
                     label="INFERRED TruSeq HT i5 adapter strand; ligating 3′ dT")
 adapter_view.anneal("HT i7 strand", list(I7_STRAND), to="HT donor end",
                     pair=("TruSeq HT stem (i7 strand)", "TruSeq HT stem (i5 strand)"),
                     unpaired=tuple(seg.name for seg in I7_STRAND[1:]),
                     label="INFERRED TruSeq HT i7 adapter strand (Y fork)")
 adapter_view.ligation_end("HT donor end", adapter_tip.name, kind="cohesive",
                           polarity="3-prime", owner="adapter")
 indexes = g.input("ht_indexes", "HT indexed adapter stock for the F5C2 D702/D503 example",
                   MaterialKind.ADAPTER, state=adapter_view)
 ligase = g.input("ht_kit", "TruSeq HT adapter ligation mix", MaterialKind.CATALYST, source=ht_guide)
 adapted_view = Scene()
 adapted_view.strand("fragment", [fragment, tail, *I7_STRAND],
                     label="INFERRED — fragment with one representative sealed TruSeq HT end")
 copied_tip = Segment("Adapter-derived dT", adapter_tip.top, inferred=True)
 adapted_view.anneal("opposite strand", [*I5_STRAND, copied_tip, fragment], to="fragment",
                      pair=(fragment.name, fragment.name),
                      unpaired=tuple(seg.name for seg in I5_STRAND[:-1]) + tuple(seg.name for seg in I7_STRAND[1:]),
                      label="Opposite strand carrying the i5 adapter strand; Y fork beyond the stem")
 adapted_view.junction("fragment", tail.name, I7_STRAND[0].name,
                       "Recipient 3′ end joined to the adapter 5′ end")
 adapted_view.note("fragment", "INFERRED standard TruSeq HT adapter with the recorded F5C2 "
                   "D702/D503 indexes; the other fragment end carries the same adapter.")
 adapted = g.product("ht_adapted", "Representative adapter-bearing profile fragments",
                     MaterialKind.MOLECULAR, state=adapted_view, inferred=True, source=ht_guide)
 g.react("ht_ligate", "INFERRED — ligate indexed adapters to the prepared HT fragments",
         StepKind.LIGATION,
         ((tailed, InputRole.TEMPLATE), (indexes, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
         (adapted,), geometry=AdapterLigationGeometry.known(
             "cohesive", tail_view, adapter_view,
             statement="The source names TruSeq DNA HT. Guide 15026486 Rev. C, High Sample p. 103, "
                       "defines the compatible single 3′ dA/dT contact. INFERRED — the adapter "
                       "strands are the standard TruSeq HT Y adapter with the recorded F5C2 indexes."))
 g.annotate(DetailView("ht_ligate", "Separate F5C2 index-arm reference",
                       "The selected index identities do not determine the ordered ligation donor strands.",
                       state=index_inventory))
 beads = g.input("ht_cleanup_beads", "TruSeq HT post-ligation AMPure cleanup",
                 MaterialKind.SELECTION, source=ht_guide)
 recovered = g.product("ht_recovered", "Recovered adapter-bearing profile DNA",
                       MaterialKind.MOLECULAR, state=adapted_view)
 waste = g.product("ht_ligation_waste", "Post-ligation bead cleanup fractions", MaterialKind.WASTE)
 g.react("ht_cleanup", "INFERRED — recover the ligated DNA before amplification",
         StepKind.CLEANUP, ((adapted, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
         (recovered, waste))
 g.discard(waste, "Fractions removed in the reference cleanup.")
 cocktail = g.input("ht_primer_cocktail", "TruSeq HT PCR primer cocktail",
                    MaterialKind.MOLECULAR, source=ht_guide)
 forward = g.product("ht_forward", "INFERRED TruSeq PPC P5 primer", MaterialKind.OLIGO, inferred=True,
                     state=Construct([Segment("PPC P5 primer (inferred)", PPC_P5, "p5", inferred=True)],
                                     name="PPC P5 primer"))
 reverse = g.product("ht_reverse", "INFERRED TruSeq PPC P7 primer", MaterialKind.OLIGO, inferred=True,
                     state=Construct([Segment("PPC P7 primer (inferred)", PPC_P7, "p7", inferred=True)],
                                     name="PPC P7 primer"))
 g.react("ht_primer_components", "Identify the two primer components in the same cocktail",
         StepKind.GENERIC, ((cocktail, InputRole.TEMPLATE),), (forward, reverse), changes_molecule=False)
 enzyme = g.input("ht_enrichment_mix", "TruSeq HT PCR master mix", MaterialKind.CATALYST,
                  source=ht_guide)
 product = g.product("ht_product", "TruSeq HT profile library before the study size selection",
                     MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
 g.react("ht_library", "INFERRED — amplify the adapter-bearing profile DNA", StepKind.PCR,
         ((recovered, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
          (reverse, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (product,),
         geometry=PCRGeometry.unavailable(
             recovered.state, reason="The guide describes PCR enrichment of fragments with adapters "
             "at both ends. INFERRED — the standard TruSeq PPC primers copy from the P5 and P7 ends of "
             "the Y adapter; their first contacts form only after the first copy, so no exact "
             "binding view is drawn on the forked template."))
 pippin=g.input("pippin","Pippin Prep300–500nt,EtBr-free1.5%agarose cassette",MaterialKind.SELECTION)
 selected_library = g.product("selected_profile_library", "Size-selected indexed HT profile library",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
 offsize = g.product("off_size", "Library products outside the selected Pippin window", MaterialKind.WASTE)
 g.react("select_library", "Select the source HT 300–500 nt library window", StepKind.SELECTION,
         ((product, InputRole.TEMPLATE), (pippin, InputRole.SELECTION)), (selected_library, offsize))
 g.discard(offsize, "Outside the selected Pippin output fraction.")
 stock, measured = measure_concentration("indexed", selected_library, "Qubit")
 contribution = g.product("indexed_pool_contribution", "Selected contribution from the indexed profile",
                          MaterialKind.MOLECULAR, state=stock.state)
 reserve = g.product("indexed_pool_reserve", "Indexed profile DNA outside the selected pool input, if any",
                     MaterialKind.MOLECULAR)
 g.react("allocate_pool", "Allocate the measured profile library to the batch",
         StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (measured, InputRole.CONDITION)),
         (contribution, reserve), changes_molecule=False)
 g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Amount and fate of any reserve are unassigned."))
 others = g.input("other_indexed_profiles", "Other indexed libraries selected for the same 96-library batch",
                  MaterialKind.MOLECULAR)
 library = g.product("library", "Pooled indexed libraries with representative profile shown",
                     MaterialKind.LIBRARY, state=contribution.state)
 g.react("pool_libraries", "Pool the indexed libraries in a batch of 96",
         StepKind.POOL, ((contribution, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (library,), changes_molecule=False)
 lane_source = "Beagrie et al., published Methods, Library preparation and sequencing"
 lane_one = g.product("first_pooled_lane", "Pooled profile libraries for the first HiSeq lane",
                      MaterialKind.LIBRARY, state=library.state)
 lane_two = g.product("second_pooled_lane", "Pooled profile libraries for the second HiSeq lane",
                      MaterialKind.LIBRARY, state=library.state)
 g.react("allocate_hiseq_lanes", "Allocate each library pool across two HiSeq lanes",
         StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (lane_one, lane_two),
         changes_molecule=False, source=lane_source)
 g.declare_reviewed_scope(("allocate_hiseq_lanes", lane_one.id, lane_two.id), lane_source)
 platform = g.input("hiseq_rapid_run", "Illumina HiSeq rapid run with the reported dark-cycle recipe",
                    MaterialKind.CONDITION, source=lane_source)
 g.declare_reviewed_scope((platform.id,), lane_source)
 for lane in (lane_one, lane_two):
  step = "submit_" + lane.id
  submitted = g.product(lane.id + "_submitted", lane.label + " submitted for sequencing",
                        MaterialKind.LIBRARY, state=lane.state)
  g.react(step, "Submit the allocated portion for single-end acquisition", StepKind.GENERIC,
          ((lane, InputRole.TEMPLATE), (platform, InputRole.CONDITION)), (submitted,),
          changes_molecule=False, source=lane_source)
  g.declare_reviewed_scope((step, submitted.id), lane_source)
  g.sequence(submitted, SequencingPlan(library=submitted.state, acquired_roles=("Read 1",),
                                      limitation=SEQUENCING_INTRO))
 g.declare_reviewed_scope(("nucleus","cryosection","section","capture_cap","microdissect","wga4_lysis","lyse","prepare","wga_amplification_mix","wga_mix_components","wga_polymerase","wga","wga_cleanup","purify_wga","select_ht_input","ht_fragmentation_conditions","ht_fragment","ht_end_prep","ht_repair","ht_tailing_mix","ht_tail","ht_kit","ht_indexes","ht_ligate","ht_cleanup_beads","ht_cleanup","ht_primer_cocktail","ht_primer_components","ht_enrichment_mix","ht_library","pippin","select_library","allocate_pool","other_indexed_profiles","pool_libraries","library"),SOURCE)
 return g.require_publishable()

SPEC=SimpleNamespace(**{k:v for k,v in globals().copy().items() if k.isupper()},oligos=oligos,protocol_graph=protocol_graph)
