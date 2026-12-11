"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell, OpenedDumbbell
import illumina as il
import seqprimers as sp
from endprep import repair_and_dA_tail, dA_tailed_scene
from adapter_ligation import reported_adapter_end
from protocol_graph import InputRole
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import StepKind
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import DetailView, Disposition, Highlight, MolecularRelation, SequencingPlan, Terminal
from protocol_model import role

DEFINITION = SimpleNamespace(
    title='cfMeDIP-seq — cell-free DNA methylome enrichment',
    doi='10.1038/s41596-019-0202-2',
    source_label='Shen et al., Nature Protocols (2019)',
    summary='Adapter-ligated low-input cfDNA is supplemented with controls and filler, denatured, and enriched with a 5mC antibody without bisulfite conversion.',
    sequencing="Illumina reads report the sequence of immunoprecipitated cfDNA fragments. Procedure Step 158 sequences IP libraries paired-end 75 bp with at least 30 million reads (input-control libraries optionally); the 'Sequencing' section reports HiSeq and NextSeq runs with single-end or paired-end 50–125-bp reads (≥30–35 million per sample), paired-end when fragment size is wanted.",
    caveat='Selected E7335L branch. Independent filler and controls are separate molecular populations.')

TITLE = DEFINITION.title
NOTES = "01_cfmedip_seq.html"
NEB_MANUAL = (
    "https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf"
    "?rev=4bf1622b342b4d73a2b01443068ed2c5"
)
SOURCE = (
    f'<a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.source_label}</a>, Steps 26–45 and 124–131. '
    f'<a href="{NEB_MANUAL}">NEB E7335L manual v8.0_6/24</a>, adaptor overview and Set 1 table.'
)
SUMMARY = DEFINITION.summary
CAVEAT = (
    "The diagram selects the named E7335L non-methylated adapter option, using the "
    "hairpin published in the corresponding NEB manual. The study also permits "
    "equivalent adapters. Its precise kit revision and assigned sample indexes "
    "remain open. Filler and spike-in controls are separate molecular populations."
)
CFDNA_INSERT = Construct([Segment("cfDNA insert", "XXX...XXX", placeholder=True)])
TAILED = repair_and_dA_tail(CFDNA_INSERT)
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
CLOSED = Dumbbell(
    CFDNA_INSERT, HAIRPIN.sequence, HAIRPIN.sequence,
    name="E7335L hairpin-ligated cfDNA",
    left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
)
OPENED = OpenedDumbbell(CLOSED, il.NEBNEXT_USER_OPENED, il.NEBNEXT_USER_OPENED,
                       name="USER-opened E7335L cfDNA")
# Table 1, 20SCpG row. PCR incorporates both sequences into the unmethylated filler.
FILLER_SHORT_FORWARD = "CGATGGGTTAATTCGCTCGTTGTGG"
FILLER_SHORT_REVERSE = "GCACAACGGAAAGAGCACTG"
FILLER_SHORT = Construct(
    [Segment("20SCpG forward-primer-derived end", FILLER_SHORT_FORWARD),
     Segment("20SCpG internal λ sequence", "XXX...XXX", placeholder=True),
     Segment("20SCpG reverse-primer-derived end", revcomp(FILLER_SHORT_REVERSE))],
    name="Source-defined unmethylated 20SCpG filler",
)
SAMPLE_INDEX = feature("cfmedip_sample_index", "sample_index", "unknown")
FINAL_LIBRARY = Construct([role("NEB universal-primer-derived end; physical sequence unassigned", inferred=True),
    role("cfDNA insert from IP library"),
    role("NEB unique index-primer-derived end; physical sequence unassigned", inferred=True,
         molecular_feature=SAMPLE_INDEX)],
    name="cfMeDIP NEBNext library endpoint roles")
SEQ_PRIMERS = ()
FINAL_CAPTION = "Source-named NEBNext universal/unique index-primer endpoint; physical strand geometry unassigned."
SEQUENCING_INTRO = DEFINITION.sequencing
READ_LENGTHS = {"Read 1":75,"Read 2":75}
READ_SPECS = (
    sp.read_spec("Read 1", f"{READ_LENGTHS['Read 1']} (recommended)",
                 "Enriched cfDNA fragment", "include"),
    sp.read_spec("Read 2", f"{READ_LENGTHS['Read 2']} (recommended)",
                 "Opposite mate of the enriched cfDNA fragment", "include"),
)
READ_SPECS_NOTE = ("The paired-end recommendation is from Procedure step 158. "
                   "Native primer placement and index acquisition remain unassigned.")
SEQUENCING_UNAVAILABLE = "Source Step158 specifies paired75 reads; native sequencing-primer sites and index acquisition remain unassigned."
SEQUENCING_ENDING = "The broader Sequencing section reports single- or paired-end50–125bp runs; this graph selects Step158 paired75."

def oligos():
    return ()

def library_mixture(label, *, controls=False, single=False, enriched=False):
    sc = Scene()
    populations = [("methylated λ filler", "M.SssI-treated λ filler amplicons")]
    if single:
        for polarity in ("one polarity", "complementary polarity"):
            description = "5mC-enriched cfDNA" if enriched else "adapter-bearing cfDNA"
            sc.strand("cfDNA " + polarity, [
                Segment("NEBNext 3′-side opened arm", il.NEBNEXT_ARM_READ1),
                Segment("cfDNA insert", "XXX...XXX", placeholder=True),
                Segment("cfDNA terminal dA", TAILED.three_prime_overhang),
                Segment("NEBNext 5′-side opened arm", il.NEBNEXT_ARM_READ2),
            ], label=f"{description}, {polarity}")
        sc.strand("20SCpG plus", list(FILLER_SHORT), label=f"{label}: unmethylated 20SCpG")
        sc.strand(
            "20SCpG minus",
            [Segment("20SCpG reverse-primer-derived end", FILLER_SHORT_REVERSE),
             Segment("20SCpG internal λ sequence", "XXX...XXX", placeholder=True),
             Segment("20SCpG forward-primer-derived end", revcomp(FILLER_SHORT_FORWARD))],
            label=f"{label}: complementary unmethylated 20SCpG strand",
        )
    else:
        sc.strand("cfDNA library", [role("USER-opened cfDNA duplex as above")], label=label)
        body = list(FILLER_SHORT)
        sc.strand("20SCpG plus", body, label=f"{label}: unmethylated 20SCpG")
        complement = complement_segments(body)
        sc.anneal("20SCpG minus", complement, to="20SCpG plus",
                  pair=(complement[-1].name, body[0].name),
                  label=f"{label}: unmethylated 20SCpG duplex")
    if controls: populations.extend((("methylated control","methylated A. thaliana spike-in"),
                                     ("unmethylated control","unmethylated A. thaliana spike-in")))
    for key,description in populations:
        if single:
            for polarity in ("one polarity","complementary polarity"):
                sc.strand(key+polarity,[role(description+"; "+polarity)],label=label+": "+key+" strands")
        else:
            sc.strand(key,[role(description+"; native duplex architecture unresolved")],label=label+": "+key)
    return sc


def _local_graph(d):
    source = f"{d.source_label}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=SOURCE)
    dna = graph.input("cfdna", "naturally fragmented plasma cell-free DNA",
                      MaterialKind.BIOLOGICAL,
                      state=Scene.duplex(list(CFDNA_INSERT)), primary=True)
    end_prep_source = source + " (Procedure Steps 26–27)"
    repair = graph.input("repair_mix", "KAPA Hyper Prep End Repair and A-Tailing enzyme mix",
                         MaterialKind.CATALYST, source=end_prep_source)
    buffer = graph.input("repair_buffer", "KAPA End Repair and A-Tailing buffer",
                         MaterialKind.CONDITION, source=end_prep_source)
    tailed = graph.product("tailed", "End-repaired cfDNA with opposed 3′ dA overhangs",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(TAILED), chemical_state=TAILED)
    graph.react("end_repair", "Repair and dA-tail cfDNA in one reaction",
                StepKind.END_REPAIR, ((dna, InputRole.TEMPLATE), (repair, InputRole.CATALYST),
                                      (buffer, InputRole.CONDITION)), (tailed,),
                source=end_prep_source)
    adapters = graph.input("adapters", "E7335L hairpin adaptor; E7337AA in the vendor comparator",
                           MaterialKind.ADAPTER, source=NEB_MANUAL)
    ligase = graph.input("ligase", "adapter DNA ligase", MaterialKind.CATALYST)
    adapted = graph.product("adapted", "cfDNA sealed to two NEBNext hairpin adaptors",
                            MaterialKind.MOLECULAR, state=CLOSED)
    graph.react("ligate", "Ligate the E7335L hairpin adaptors to dA-tailed cfDNA", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=reported_adapter_end(
                    "E7335L hairpin adaptor", kind="cohesive", polarity="3-prime",
                    terminal_sequence=HAIRPIN.overhang_3, body_sequence=HAIRPIN.sequence[:-1],
                    substrate_scenes=(tailed.state,),
                    statement="The vendor v8.0 reference for the named kit specifies a "
                              "phosphorothioate-protected 3′ dT and 5′ phosphate. The "
                              "terminal dT pairs with the cfDNA dA. The historical lot "
                              "and allowed equivalent adaptors remain unassigned."))
    lig_beads=graph.input("ligation_beads","0.8× AMPure XP (88 µL into 110 µL ligation), two 80% ethanol washes and 27 µL elution",MaterialKind.SELECTION)
    lig_clean=graph.product("ligation_clean","purified adapter-ligated cfDNA before USER",MaterialKind.MOLECULAR,state=adapted.state)
    lig_waste=graph.product("ligation_waste","post-ligation bead supernatant and ethanol washes",MaterialKind.WASTE)
    graph.react("ligation_cleanup","Recover adapter-ligated DNA with AMPure",StepKind.CLEANUP,
        ((adapted,InputRole.TEMPLATE),(lig_beads,InputRole.SELECTION)),(lig_clean,lig_waste),changes_molecule=False)
    graph.discard(lig_waste,"Steps35–38 supernatant/ethanol physically removed")
    # Procedure Step 42: the NEBNext adaptor "must be cleaved with USER enzyme, in order
    # to ensure proper separation of the DNA strand under denaturation conditions";
    # 37 C 15 min, then MinElute purification.
    user = graph.input("user_enzyme", "USER enzyme (NEBNext Multiplex Oligos kit) with T4 DNA ligase buffer",
                       MaterialKind.CATALYST, source=source + " (Procedure Step 42)")
    user_incubation = graph.input("user_incubation", "37 °C for 15 min",
                                  MaterialKind.CONDITION, source=source + " (Procedure Step 42)")
    opened = graph.product("user_opened", "USER-cleaved adapter-ligated cfDNA", MaterialKind.MOLECULAR,
                           state=OPENED)
    graph.react("user_cleave", "Open the hairpin adaptor with USER enzyme",
                StepKind.DIGESTION, ((lig_clean, InputRole.TEMPLATE), (user, InputRole.CATALYST),
                                     (user_incubation, InputRole.CONDITION)),
                (opened,), source=source + " (Procedure Step 42)")
    minelute=graph.input("minelute","MinElute PCR Purification Kit;40µL EB elution (Step44)",MaterialKind.SELECTION)
    opened_clean=graph.product("opened_clean","purified USER-opened library",MaterialKind.MOLECULAR,state=opened.state)
    minelute_waste=graph.product("minelute_waste","MinElute flowthrough/washes",MaterialKind.WASTE)
    graph.react("user_cleanup","Purify USER-treated sample with MinElute",StepKind.CLEANUP,
        ((opened,InputRole.TEMPLATE),(minelute,InputRole.SELECTION)),(opened_clean,minelute_waste),changes_molecule=False)
    graph.discard(minelute_waste,"excluded by source column purification; exact component recovery unassigned")
    # Procedure Step 45 and 'Filler DNA generation': six lambda PCR amplicons (Table 1),
    # 1/5/10/15/20L-CpG M.SssI-methylated and 20S-CpG unmethylated, 50:50 w/w, topping the
    # DNA up to 100 ng. Filler is not adapter-ligated and yields no reads.
    filler = graph.input("filler", "λ filler DNA: M.SssI-methylated and unmethylated λ PCR amplicons, 50:50 w/w, to 100 ng total (not adapter-ligated)",
                         MaterialKind.MOLECULAR,
                         state=Scene.duplex(list(FILLER_SHORT), label="Unmethylated 20SCpG filler representative"),
                         source=source + " (Procedure Step 45; Table 1; 'Filler DNA generation')")
    with_filler = graph.product("with_filler", "adapter-ligated cfDNA topped up with λ filler",
                                MaterialKind.MOLECULAR,
                                state=library_mixture("library and filler"))
    graph.react("add_filler", "Add λ filler DNA to the adapter-ligated cfDNA", StepKind.POOL,
                ((opened_clean, InputRole.TEMPLATE), (filler, InputRole.TEMPLATE)), (with_filler,))
    graph.annotate(Highlight(
        "add_filler", "20SCpG length differs between sources",
        "Shen 2019 Table 1 gives 274 bp. Taiwo 2012 Table 2 prints 403 bp for the "
        "same primer pair, alongside reference coordinates 44,589–44,863 "
        "(275 bases inclusive). The 2019 preparation defines this route. Its diagram "
        "shows the published primer-derived ends and leaves the internal span symbolic."
    ))
    # Procedure Step 48: 1.5 ul each of methylated and unmethylated A. thaliana control
    # DNA (0.2 ng/ul; MagMeDIP kit) with MagBuffer A and B, before heat denaturation.
    controls = graph.input("controls", "methylated and unmethylated A. thaliana spike-in DNA, 0.3 ng each (Diagenode MagMeDIP kit)",
                           MaterialKind.MOLECULAR,
                           source=source + " (Procedure Step 48; 'QC of cfMeDIP-seq')")
    mixture = graph.product("mixture", "low-input cfDNA library mixture",
                            MaterialKind.MOLECULAR,
                            state=library_mixture("library mixture",controls=True))
    graph.react("pool_controls", "Add methylated and unmethylated A. thaliana spike-ins",
                StepKind.POOL,
                ((with_filler, InputRole.TEMPLATE), (controls, InputRole.TEMPLATE)), (mixture,))
    denaturing = graph.input("denaturing_condition", "95 °C for 10 min, then snap-cooling in ice-water slush (Steps 51–54)",
                             MaterialKind.CONDITION)
    single = graph.product("single_strand", "denatured cfDNA library strands of both polarities",
                           MaterialKind.MOLECULAR, state=library_mixture("denatured mixture",controls=True,single=True))
    plus = graph.product("plus_strands", "denatured library strands, one polarity", MaterialKind.MOLECULAR)
    minus = graph.product("minus_strands", "denatured library strands, complementary polarity", MaterialKind.MOLECULAR)
    graph.react("denature", "Denature the low-input library mixture",
                StepKind.STRAND_SEPARATION,
                ((mixture, InputRole.TEMPLATE), (denaturing, InputRole.CONDITION)),
                (plus, minus))
    graph.react("retain_both_polarities", "Account for both strand polarities in the same tube (no transfer)",
                StepKind.POOL, ((plus, InputRole.TEMPLATE), (minus, InputRole.TEMPLATE)), (single,))
    # Steps 62-64: 7.9 ul (10%) of the denatured sample becomes the input control (IC),
    # 79 ul the IP sample. The IC is purified side by side (Steps 89, 96-116), is the
    # reference for QC1/QC2 qPCR (Steps 117-128) and may optionally be sequenced (Step 158).
    ip_sample = graph.product("ip_sample", "denatured DNA retained for immunoprecipitation", MaterialKind.MOLECULAR,
                              state=single.state)
    input_control = graph.product("input_control", "input control for QC", MaterialKind.QC,state=single.state)
    split_setting = graph.input("input_split_setting", "Reserve 7.9 µL (10%) for the input control and retain 79 µL for IP",
                                MaterialKind.CONDITION, source=source + " (Procedure Steps 62–64)")
    graph.react("split_ic", "Retain denatured DNA for IP and set aside an input control",
                StepKind.SPLIT, ((single, InputRole.TEMPLATE), (split_setting, InputRole.CONDITION)),
                (ip_sample, input_control),
                source=source + " (Procedure Steps 62–64)")
    graph.mark_terminal(Terminal(input_control.id, Disposition.QC,
        "IC is purified with the IPure kit beside the IP sample and used as the qPCR recovery and cycle-number reference (Steps 89, 96–128); Step 158 says IC samples can also be sequenced when copy-number or enrichment metrics are needed, which is not modelled as a separate library here"))
    antibody = graph.input("antibody", "Diagenode MagMeDIP-kit 5-mC monoclonal antibody 33D3 (C15200081), 0.16 µg per reaction, with MagBuffer C and washed MagMeDIP Magbeads",
                           MaterialKind.SELECTION,
                           source=source + " (published Reporting Summary, 'Antibodies used'; Procedure Steps 56–71)")
    enriched = graph.product("enriched", "bead-bound 5mC-enriched adapter-ligated cfDNA strands",
                             MaterialKind.MOLECULAR, state=library_mixture("IP-enriched mixture; recovery of each population unresolved",controls=True,single=True,enriched=True))
    depleted = graph.product("depleted", "unbound supernatant and MagWash buffer 1/2 washes",
                             MaterialKind.WASTE)
    ip_setting = graph.input(
        "ip_setting", "Incubate at 4 °C for 17 h at 10 r.p.m. Wash 3× with MagWash Buffer-1 "
        "and 1× with MagWash Buffer-2 on an ice-cold magnet",
        MaterialKind.CONDITION, source=source + " (Procedure Steps 64–86)")
    graph.react("immunoprecipitate", "Retain 5mC-containing strands by immunoprecipitation",
                StepKind.AFFINITY_CAPTURE,
                ((ip_sample, InputRole.TEMPLATE), (antibody, InputRole.SELECTION), (ip_setting, InputRole.CONDITION)),
                (enriched, depleted), source=source + " (Procedure Steps 64–86)")
    graph.discard(depleted, "supernatant and washes removed from the bead-bound methylated fraction (Steps 79–86)")
    ipure = graph.input("ipure",
                        "Diagenode IPure Kit v2: elute twice with IP-EB (buffer A + B, 2 × 50 µL at room temperature), "
                        "bind DNA with carrier and isopropanol to magnetic beads, wash with buffers 1 and 2, "
                        "and elute with buffer C (25 + 23 µL, brought to 50 µL)",
                        MaterialKind.CONDITION, source=source + " (Procedure Steps 73–75, 87–116)")
    eluted = graph.product("eluted", "purified single-stranded IP DNA",
                           MaterialKind.MOLECULAR, state=enriched.state)
    ipure_waste = graph.product("ipure_waste", "MagMeDIP beads and IPure bead washes",
                                MaterialKind.WASTE)
    graph.react("elute_purify", "Recover and purify the enriched single strands",
                StepKind.CLEANUP, ((enriched, InputRole.TEMPLATE), (ipure, InputRole.CONDITION)),
                (eluted, ipure_waste), source=source + " (Procedure Steps 87–116)")
    graph.discard(ipure_waste, "beads and wash supernatants removed during IP elution and IPure purification (Steps 92–113)")
    qc_rule=graph.input("qc_aliquot_rule","QC1 four1µL aliquots; QC2 two1µL aliquots; retain44µL (Steps117–129)",MaterialKind.CONDITION)
    production=graph.product("production_template","purified IP DNA retained for library PCR",MaterialKind.MOLECULAR,state=eluted.state)
    qc_aliquots=graph.product("qc_aliquots","aliquots for QC1/QC2 qPCR",MaterialKind.QC,state=eluted.state)
    graph.react("qc_sampling","Sample duplicate recovery/specificity qPCR and cycle-number qPCR",StepKind.SAMPLING,
        ((eluted,InputRole.TEMPLATE),(qc_rule,InputRole.CONDITION)),(production,qc_aliquots),changes_molecule=False,
        source=source+" Steps117–129; QC1 two target pairs in duplicate, QC2 duplicate")
    graph.mark_terminal(Terminal(qc_aliquots.id,Disposition.QC,"QC1 compares methylated/unmethylated spike-in recovery; QC2 uses pooled indexing primers only for analytical cycle determination. These aliquots do not return to production PCR."))
    reviewed = ["ligation_beads","ligation_cleanup","minelute","user_cleanup","qc_aliquot_rule","qc_sampling","qc_aliquots","production_template","cfdna", "repair_mix", "repair_buffer", "end_repair", "adapters",
                "ligase", "ligate", "user_enzyme", user_incubation.id, "user_cleave", "filler", "add_filler",
                "controls", "pool_controls", "denaturing_condition",
                "denature", "retain_both_polarities", "ip_sample", "input_control", split_setting.id, "split_ic",
                "antibody", ip_setting.id, "enriched",
                "depleted", "immunoprecipitate", "ipure", "eluted", "ipure_waste", "elute_purify"]
    # Steps 124-131: PCR (inlined so the source post-PCR cleanups can follow it).
    primer_source = source + " (Procedure Steps 124–131)"
    forward = graph.input(
        "library_forward", "NEBNext E6861AA universal PCR primer; terminal phosphorothioate bond",
        MaterialKind.OLIGO, state=Construct([Segment("Universal primer", il.NEBNEXT_UNIVERSAL_PRIMER)]),
        source=NEB_MANUAL)
    reverse = graph.input(
        "library_reverse", "One E7335L Set 1 index primer per sample; selected index unassigned",
        MaterialKind.OLIGO, state=Construct([
            Segment("P7", il.P7),
            Segment("Selected Set 1 index", "N" * 6, "cbc", placeholder=True, feature=SAMPLE_INDEX),
            Segment("Read 2 arm; terminal phosphorothioate bond", il.TRUSEQ_READ2),
        ]), source=NEB_MANUAL)
    polymerase = graph.input("library_polymerase", "KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST)
    water = graph.input("pcr_water", "Molecular-grade water for the PCR mix", MaterialKind.CONDITION)
    pcr_mix_setting = graph.input("pcr_mix_setting", "44 µL IP eluate in 110 µL total reaction mix",
                                  MaterialKind.CONDITION, source=source + " (Procedure Step 129)")
    mixed = graph.product("pcr_mix", "production PCR mixture",
                          MaterialKind.MOLECULAR, state=production.state)
    graph.react("mix_pcr", "Combine the IP eluate and indexing PCR reagents",
                StepKind.GENERIC, ((production, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                   (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                                   (water, InputRole.CONDITION), (pcr_mix_setting, InputRole.CONDITION)), (mixed,),
                changes_molecule=False, source=source + " (Procedure Step 129)")
    native = Construct(mixed.state.strands["cfDNA one polarity"].segs,
                       name="Representative USER-opened IP cfDNA strand")
    selected_strand = Scene()
    selected_strand.strand("selected IP strand", list(native),
                           mod3="p", label="Representative strand in each mixed aliquot")
    tubes = tuple(
        graph.product(f"pcr_tube_{i}", f"production PCR aliquot {i}",
                      MaterialKind.MOLECULAR, state=selected_strand, chemical_state=native)
        for i in (1, 2)
    )
    pcr_aliquot_setting = graph.input("pcr_aliquot_setting", "55 µL per tube",
                                      MaterialKind.CONDITION, source=source + " (Procedure Step 130)")
    graph.react("split_pcr", "Split the prepared PCR mixture between two tubes",
                StepKind.SPLIT, ((mixed, InputRole.TEMPLATE), (pcr_aliquot_setting, InputRole.CONDITION)), tubes,
                changes_molecule=False, source=source + " (Procedure Step 130)")
    amplicons = []
    for tube, step_id in zip(tubes, ("library_pcr", "library_pcr_second")):
        first = PrimerExtension(
            tube.chemical_state, reverse.state, len(il.NEBNEXT_ARM_READ2) + 1,
            "The named Set 1 index primer pairs to the opened adapter and the adjoining insert dA.",
            template_mod3="p")
        first_copy = first.product("Representative indexed first copy")
        first_strand = Scene()
        first_strand.strand("first PCR copy", list(first_copy))
        copied = graph.product(tube.id + "_first_copy", first_copy.name,
                               MaterialKind.MOLECULAR, state=first_strand, chemical_state=first_copy, inferred=True)
        graph.react(tube.id + "_copy_reverse", "INFERRED within PCR — copy one selected IP strand",
                    StepKind.EXTENSION, ((tube, InputRole.TEMPLATE),(reverse, InputRole.STRUCTURAL),
                                         (polymerase, InputRole.CATALYST)), (copied,),
                    geometry=first, source=NEB_MANUAL)
        second = PrimerExtension(
            first_copy, forward.state, len(il.NEBNEXT_ARM_READ1),
            "The universal primer uses the complementary adapter arm on the first daughter.")
        complete = second.product("Representative indexed cfDNA amplicon")
        founding_pair = Scene()
        founding_pair.strand("second PCR copy", list(complete))
        founding_pair.anneal("first PCR copy", list(first_copy), to="second PCR copy",
                            pair=(first_copy.segments[0].name, complete.segments[-1].name))
        founded = graph.product(tube.id + "_second_copy", complete.name,
                                MaterialKind.MOLECULAR, state=founding_pair, chemical_state=complete, inferred=True)
        graph.react(tube.id + "_copy_forward", "INFERRED within PCR — copy from the new universal-primer site",
                    StepKind.EXTENSION, ((copied, InputRole.TEMPLATE),(forward, InputRole.STRUCTURAL),
                                         (polymerase, InputRole.CATALYST)), (founded,),
                    geometry=second, source=NEB_MANUAL)
        graph.declare_reviewed_scope((copied.id, founded.id, tube.id + "_copy_reverse",
                                      tube.id + "_copy_forward"), NEB_MANUAL)
        tube_product = graph.product(tube.id + "_product",
                                     "Indexed cfDNA amplicons with carried reaction material",
                                     MaterialKind.MOLECULAR, state=complete)
        graph.react(step_id, "Amplify with the QC2-selected program and the primer pair already mixed in",
                    StepKind.PCR, ((founded, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                   (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                    (tube_product,), source=source + " (Procedure Step 131)",
                    geometry=PCRGeometry.exact(
                        complete, PCRPrimer("NEBNext universal", forward.state.top(), len(il.NEBNEXT_ARM_READ1)),
                        PCRPrimer("Set 1 index primer", reverse.state.top(), len(il.TRUSEQ_READ2)),
                        statement="The depicted selected class has both sites after the two modelled copies. "
                                  "Native sample index, kit revision and co-carried products remain unresolved."),
                    relations=(MolecularRelation.PCR_PRODUCT,))
        graph.annotate(DetailView(tube.id, "Co-carried IP molecules",
                                  "The represented strand is one molecular lineage in the aliquot. "
                                  "The tube is a physical split of the whole IP mixture.",
                                  state=mixed.state))
        amplicons.append(tube_product)
    amplified = graph.product("amplified", "Pooled PCR products with co-carried nonlibrary material",
                              MaterialKind.MOLECULAR, state=amplicons[0].state)
    graph.react("pool_pcr", "Pool both amplified tubes for bead cleanup",
                StepKind.POOL, tuple((product, InputRole.TEMPLATE) for product in amplicons),
                (amplified,), changes_molecule=False, source=source + " (Procedure Step 133)")
    beads = graph.input("ampure", "1× AMPure XP bead cleanup, 80% ethanol, and elution in 100 µL low TE",
                        MaterialKind.CONDITION,
                        source=source + " (Procedure Steps 132–156)")
    cleaned = graph.product("cleaned", "purified indexed library",
                            MaterialKind.MOLECULAR, state=amplified.state)
    cleanup_waste = graph.product("cleanup_waste", "1× AMPure supernatant (primers, unincorporated reagents)",
                                  MaterialKind.WASTE)
    graph.react("ampure_cleanup", "Purify the pooled PCR products with AMPure",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.CONDITION)),
                (cleaned, cleanup_waste), source=source + " (Procedure Steps 132–143)")
    graph.discard(cleanup_waste, "1× AMPure supernatant removed")
    upper_beads = graph.input("upper_size_beads", "60 µL AMPure XP for the 100 µL input",
                              MaterialKind.SELECTION, source=source + " (Procedure Step 144)")
    supernatant = graph.product("size_selection_supernatant", "library supernatant after excluding large fragments",
                                MaterialKind.MOLECULAR, state=amplified.state)
    large = graph.product("large_fragments", "Large fragments bound at 0.6× AMPure", MaterialKind.WASTE)
    graph.react("remove_large_fragments", "Discard the first bead fraction and transfer the supernatant",
                StepKind.SELECTION, ((cleaned, InputRole.TEMPLATE), (upper_beads, InputRole.SELECTION)),
                (supernatant, large), changes_molecule=False,
                source=source + " (Procedure Steps 144–147)")
    graph.discard(large, "0.6× AMPure beads with the larger unwanted fragments are discarded (Step 147)")
    lower_beads = graph.input("lower_size_beads", "120 µL AMPure XP, relative to the original 100 µL input",
                              MaterialKind.SELECTION, source=source + " (Procedure Step 148)")
    bound = graph.product("bead_bound_selected_library", "Library fraction bound to the second bead addition",
                          MaterialKind.MOLECULAR, state=amplified.state)
    small = graph.product("small_fragments", "Small fragments left in the second supernatant", MaterialKind.WASTE)
    graph.react("capture_selected_fragments", "Bind library fragments from the transferred supernatant",
                StepKind.SELECTION, ((supernatant, InputRole.TEMPLATE), (lower_beads, InputRole.SELECTION)),
                (bound, small), changes_molecule=False, source=source + " (Procedure Steps 148–152)")
    graph.discard(small, "Discard supernatant after the second AMPure binding (Step 152)")
    library = graph.product("library_library", "size-selected cfMeDIP-seq library",
                            MaterialKind.LIBRARY, state=amplified.state)
    washes = graph.product("size_selection_washes", "Ethanol washes from the retained bead fraction",
                           MaterialKind.WASTE)
    wash_and_elute = graph.input("size_selection_elution", "80% ethanol washes and elution in 20 µL low TE",
                                 MaterialKind.CONDITION, source=source + " (Procedure Steps 152–156)")
    graph.react("elute_selected_library", "Recover the size-selected library from the beads",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (wash_and_elute, InputRole.CONDITION)),
                (library, washes), changes_molecule=False, source=source + " (Procedure Steps 152–156)")
    graph.discard(washes, "Removed during the two ethanol washes and bead drying.")
    analytical = graph.product("final_bioanalyzer_aliquot", "Final library aliquot for Bioanalyzer High Sensitivity DNA",
                               MaterialKind.QC, state=library.state)
    sequencing_stock = graph.product("final_sequencing_stock", "Retained cfMeDIP library after QC allocation",
                                     MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_bioanalyzer", "Allocate a separate final library quality-control aliquot",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sequencing_stock, analytical),
                changes_molecule=False, source=source + " (Procedure Steps 157–158)")
    qc_source = source + " (Procedure Step 157)"
    bioanalyzer = graph.input("final_bioanalyzer", "High Sensitivity DNA chip",
                              MaterialKind.CONDITION, source=qc_source)
    measured = graph.product("final_bioanalyzer_result", "Analytical size profile", MaterialKind.QC,
                             state=analytical.state)
    graph.react("measure_final_library", "Measure the final library size profile", StepKind.GENERIC,
                ((analytical, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)), (measured,),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Source final library Bioanalyzer analysis."))
    graph.declare_reviewed_scope((bioanalyzer.id, "measure_final_library"), qc_source)
    plan = SequencingPlan(
        library=sequencing_stock.state, acquired_roles=("Read 1", "Read 2"),
        read_lengths=READ_LENGTHS, read_length_basis="recommended",
        limitation=SEQUENCING_UNAVAILABLE + " " + SEQUENCING_ENDING)
    graph.sequence(sequencing_stock, plan)
    reviewed.extend(("library_forward", "library_reverse", "library_polymerase", "amplified",
                     "mix_pcr", "pcr_water", pcr_mix_setting.id, "split_pcr", pcr_aliquot_setting.id,
                     "library_pcr", "library_pcr_second", "pool_pcr", "ampure", "cleaned", "cleanup_waste", "ampure_cleanup",
                     "upper_size_beads", "remove_large_fragments", "lower_size_beads",
                     "capture_selected_fragments", "size_selection_elution", "elute_selected_library", "library_library",
                     "large_fragments", "small_fragments", "allocate_final_bioanalyzer", "final_sequencing_stock"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION)
