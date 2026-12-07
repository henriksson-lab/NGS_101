"""Protocol-owned source, molecular states and reaction graph for protein-interaction-profile PIP-seq.

Authority: Silverman et al., Genome Biology 15:R3 (2014), PMC4053792 JATS
(Materials and methods: Cross-linking experiments, PIP-seq library preparation;
Results/Figure 1A overview).  Library construction itself is delegated to refs 29/30
(Li et al. 2012 Cell Reports; Zheng et al. 2010 PLoS Genetics); the v1.5 ligation and amplification are reconstructed from those sources.
"""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
import illumina as il
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role
import seqprimers as sp


TITLE = 'PIP-seq — protein interaction profile sequencing'
NOTES = '01_protein_pip_seq.html'
SOURCE = 'Silverman et al., Genome Biology (2014), <a href="https://doi.org/10.1186/gb-2014-15-1-r3">doi:10.1186/gb-2014-15-1-r3</a>.'
SUMMARY = ('Cross-linked (formaldehyde or UV) or untreated HeLa lysate is split four ways: '
           'single- or double-strand-specific RNase, applied either with proteins present '
           '(footprint) or after SDS/proteinase K removal (digestion control). '
           'Comparing footprint with control libraries reveals protein-protected sites.')
CAVEAT = ('The two cited library methods both name Illumina Small RNA v1.5. '
          'INFERRED — the displayed junctions and products transfer that named kit chemistry '
          'to purified HeLa RNA. Exact local end-conditioning and size-selection details '
          'remain open. The later TruSeq PIP-seq procedure uses different reagents.')
READ_LENGTH = 50
V15_RA3 = "ATCTCGTATGCCGTCTTCTGCTTG"
V15_RA5 = il.TRUSEQ_SMALL_RNA_RA5.replace("T", "U")
V15_RT_PRIMER = il.P7[:21]
V15_FORWARD_TAIL = il.P5[:20] + "CAG"
V15_FORWARD = V15_FORWARD_TAIL + il.TRUSEQ_SMALL_RNA_RA5[:21]
INSERT = Segment("unassigned RNA-derived insert", "X" * 24, placeholder=True)
RT_TEMPLATE = Construct([
    Segment("copied v1.5 5′ adapter", il.TRUSEQ_SMALL_RNA_RA5, inferred=True),
    INSERT,
    Segment("copied v1.5 3′ adapter", V15_RA3, inferred=True),
], name="v1.5 cDNA duplex model for PCR")
FINAL_LIBRARY = Construct([
    Segment("v1.5 forward PCR extension", V15_FORWARD_TAIL, inferred=True),
    *RT_TEMPLATE,
], name="Inferred v1.5 strand-specific PIP-seq library")
PCR = PCRGeometry.exact(
    RT_TEMPLATE, PCRPrimer("v1.5 forward PCR primer", V15_FORWARD, len(V15_FORWARD) - len(V15_FORWARD_TAIL)),
    PCRPrimer("v1.5 reverse PCR primer", V15_RT_PRIMER, len(V15_RT_PRIMER)),
    statement="Both cited methods use v1.5. The forward primer adds the flow-cell "
              "extension, while the reverse primer already matches the copied adapter end. "
              "The geometry shows the duplex after the first cDNA-copying cycle.")
FINAL_CAPTION = ('INFERRED — conditional v1.5 layout of the retained DSN-normalized library. '
                 'Each footprint or control branch produces a separate library. The open workflow '
                 'follows the RNA isolated from the single-strand-specific RNase footprint.')
SEQ_PRIMERS = ()
READ_LENGTHS = None
SEQUENCING_INTRO = ''
SEQUENCING_ENDING = ('Each library was sequenced on an Illumina HiSeq2000 using the standard '
                     f'protocol for {READ_LENGTH}-bp single-read sequencing. The paper does not state whether libraries were '
                     'indexed or how they were assigned to lanes.')
SEQUENCING_UNAVAILABLE = ('The conditional v1.5 sequence model supplies an adapter context. '
                          'Illumina guide 15002615 Rev. E names the small RNA sequencing '
                          'primer 1001375 for its single-read flow cell. The 2014 study '
                          'does not assign that exact stock or its index and lane layout.')
READ_SPECS = (sp.read_spec('Read 1', READ_LENGTH,
                           'RNase-protected fragment (strand-specific); Additional file 1 reports raw, trimmed and mapped reads',
                           'include'),)


def oligos():
    return (f"Illumina v1.5 3′ adapter — 5′-/5rApp/{V15_RA3}/3ddC/-3′",
            f"Illumina v1.5 5′ adapter — 5′-{V15_RA5}-3′",
            f"Illumina v1.5 RT and reverse PCR primer — 5′-{V15_RT_PRIMER}-3′",
            f"Illumina v1.5 forward PCR primer — 5′-{V15_FORWARD}-3′")


def _ligate_v15(g, prefix, current, reviewed, *, at_three_prime):
    end = "3" if at_three_prime else "5"
    rna = INSERT
    a3 = Segment("v1.5 3′ adapter", V15_RA3, inferred=True)
    a5 = Segment("v1.5 5′ adapter", V15_RA5, inferred=True)
    block = Segment("terminal ddC blocker", "C", inferred=True)
    reagent_scene = Scene()
    if at_three_prime:
        reagent_scene.strand("adapter", [a3, block], mod5="/5rApp/", mod3="ddC-blocked")
        reagent_scene.ligation_end("adapter", a3.name, kind="single-strand",
                                   polarity="5-prime", owner="adapter")
        output_parts = [rna, a3, block]
        donor, acceptor = rna.name, a3.name
        enzyme = "truncated T4 RNA ligase 2"
    else:
        reagent_scene.strand("adapter", [a5])
        reagent_scene.ligation_end("adapter", a5.name, kind="single-strand",
                                   polarity="3-prime", owner="adapter")
        output_parts = [a5, rna, a3, block]
        donor, acceptor = a5.name, rna.name
        enzyme = "T4 RNA ligase with ATP"
    oligo = g.input(f"{prefix}_adapter{end}", f"Illumina v1.5 {end}′ adapter",
                    MaterialKind.ADAPTER, state=reagent_scene)
    ligase = g.input(f"{prefix}_ligase{end}", enzyme, MaterialKind.CATALYST)
    result_scene = Scene()
    result_scene.strand("product", output_parts, mod3="ddC-blocked")
    result_scene.junction("product", donor, acceptor, "ligation")
    product = g.product(f"{prefix}_ligated{end}", f"v1.5 {end}′ adapter ligation product",
                        MaterialKind.MOLECULAR, state=result_scene, inferred=True)
    ident = f"{prefix}_ligate{end}"
    g.react(ident, f"INFERRED v1.5 junction — ligate the {end}′ adapter", StepKind.LIGATION,
            ((current, InputRole.TEMPLATE), (oligo, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (product,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", reagent_scene,
                statement="Both cited methods specify the Illumina v1.5 kit. The kit guide "
                          "ligates the preadenylated 3′ adapter to eligible RNA first, then "
                          "ligates the 5′ adapter to a 5′-phosphorylated RNA end."))
    reviewed.extend((ident, oligo.id, ligase.id))
    return product


def protocol_graph():
    source = SOURCE
    g = ProtocolGraph(TITLE, authority=source)
    cells = g.input("cells", "adherent HeLa cells at 90% confluence (~18 million per 15-cm dish)",
                    MaterialKind.BIOLOGICAL,
                    state=molecule("cellular RNPs", (role("RNA"), role("bound proteins"))),
                    primary=True)
    crosslinker = g.input("crosslinker",
                          "1% formaldehyde 10 min RT then 125 mM glycine 5 min; or UV-C 254 nm "
                          "400 mJ/cm² (Stratalinker 2400); or no cross-linking",
                          MaterialKind.CONDITION)
    crosslinked = g.product("crosslinked_cells", "cross-linked (or untreated) HeLa cells",
                            MaterialKind.BIOLOGICAL, state=cells.state)
    g.react("crosslink", "Cross-link RNA–protein complexes in cells", StepKind.CROSS_LINKING,
            ((cells, InputRole.TEMPLATE), (crosslinker, InputRole.CONDITION)), (crosslinked,))
    rip = g.input("rip_lysis", "RIP buffer (25 mM Tris pH 7.4, 150 mM KCl, 5 mM EDTA, 0.5% NP40, "
                  "10 µM DTT, protease inhibitors; 850 µL per 10 million cells), manual grinding",
                  MaterialKind.CONDITION)
    dnase = g.input("dnase", "RNase-free DNase (Qiagen)", MaterialKind.CATALYST)
    lysate = g.product("lysate", "DNA-depleted cross-linked lysate", MaterialKind.MOLECULAR,
                       state=molecule("crosslinked RNPs", (role("RNA"), role("bound proteins"))))
    g.react("lyse", "Lyse cells in RIP buffer and treat with DNase", StepKind.EXTRACTION,
            ((crosslinked, InputRole.TEMPLATE), (rip, InputRole.CONDITION),
             (dnase, InputRole.CATALYST)), (lysate,))
    branches = []
    for identifier, label in (
            ("bound_ss", "footprint, ssRNase (RNaseONE)"),
            ("bound_ds", "footprint, dsRNase (RNaseV1)"),
            ("removed_ss", "digestion control, ssRNase (RNaseONE)"),
            ("removed_ds", "digestion control, dsRNase (RNaseV1)")):
        branches.append(g.product(identifier, label, MaterialKind.MOLECULAR, state=lysate.state))
    g.react("split", "Split lysate into footprint and RNase-digestion-control samples for each RNase",
            StepKind.SPLIT, ((lysate, InputRole.TEMPLATE),), tuple(branches),
            changes_molecule=False)
    reviewed = ["cells", "crosslinker", "crosslink", "crosslinked_cells", "rip_lysis",
                "dnase", "lyse", "lysate", "split", *(b.id for b in branches)]
    rnases = {
        "ss": ("RNaseONE (Promega) 100 U/mL, 200 µg/mL BSA, 1× RNaseONE buffer, 1 h RT",
               "single-strand-RNase-resistant RNA"),
        "ds": ("RNaseV1 (Ambion) 2.5 U/mL in 1× RNA structure buffer, 1 h 37 °C",
               "double-strand-RNase-resistant RNA"),
    }

    def step(prefix, name, label, kind, current, extra, state):
        out = g.product(f"{prefix}_{name}_out", label, MaterialKind.MOLECULAR, state=state)
        g.react(f"{prefix}_{name}", label, kind, ((current, InputRole.TEMPLATE), *extra), (out,))
        reviewed.extend((f"{prefix}_{name}", out.id, *(m.id for m, _ in extra)))
        return out

    for branch in branches:
        p, nuclease = branch.id, branch.id[-2:]
        current = branch
        if p.startswith("removed"):
            sds = g.input(f"{p}_strip_condition", "1% SDS + 0.1 mg/mL proteinase K (Roche), then ethanol "
                          "precipitation", MaterialKind.CONDITION)
            current = step(p, "strip", "Remove proteins before RNase digestion",
                           StepKind.DEPROTEINIZATION, current, ((sds, InputRole.CONDITION),),
                           molecule("protein-depleted RNA", (role("RNA"),)))
        enzyme = g.input(f"{p}_rnase", rnases[nuclease][0], MaterialKind.CATALYST)
        protected = ("protein-protected and " if p.startswith("bound") else "") + rnases[nuclease][1]
        current = step(p, "digest", "Digest with the structure-specific RNase", StepKind.DIGESTION,
                       current, ((enzyme, InputRole.CATALYST),),
                       molecule(protected, (role(protected),)))
        reverse = g.input(f"{p}_reverse_condition", "1% SDS + 0.1 mg/mL proteinase K 15 min RT; then 65 °C 2 h "
                          "(formaldehyde) or re-treatment with 1% SDS + 1 mg/mL proteinase K 30 min (UV)",
                          MaterialKind.CONDITION)
        current = step(p, "reverse", "Denature/digest proteins and reverse cross-links",
                       StepKind.DEPROTEINIZATION, current, ((reverse, InputRole.CONDITION),),
                       molecule("RNase-resistant RNA fragments", (role("RNase-resistant RNA fragment"),)))
        kit = g.input(f"{p}_mirneasy", "Qiagen miRNeasy RNA isolation", MaterialKind.CONDITION)
        current = step(p, "isolate", "Isolate digested RNA (miRNeasy)", StepKind.EXTRACTION,
                       current, ((kit, InputRole.CONDITION),), current.state)
        current = _ligate_v15(g, p, current, reviewed, at_three_prime=True)
        current = _ligate_v15(g, p, current, reviewed, at_three_prime=False)
        rtprimer = g.input(f"{p}_rtprimer", "v1.5 RT primer", MaterialKind.OLIGO,
                           state=Construct([Segment("RT primer", V15_RT_PRIMER)]))
        rt = g.input(f"{p}_rt", "SuperScript II reverse transcriptase", MaterialKind.CATALYST)
        cdna = Scene()
        cdna.strand("cDNA", [Segment("cDNA copy of 3′ adapter", revcomp(V15_RA3), inferred=True),
                            INSERT, Segment("cDNA copy of 5′ adapter",
                                            revcomp(il.TRUSEQ_SMALL_RNA_RA5), inferred=True)])
        copied = step(p, "rt_copies", "INFERRED v1.5 first strand — reverse transcribe",
                      StepKind.REVERSE_TRANSCRIPTION, current,
                      ((rtprimer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), cdna)
        forward = g.input(f"{p}_forward", "v1.5 forward PCR primer", MaterialKind.OLIGO,
                          state=Construct([Segment("forward PCR primer", V15_FORWARD)]))
        pcr_source = "Strand-specific library preparation reference, PMC5762119 steps 55–57"
        mix = g.input(f"{p}_pcr_mix", "Phusion Mix 2× in the delegated PCR reference",
                      MaterialKind.MOLECULAR, source=pcr_source, inferred=True)
        polymerase = g.product(f"{p}_pcr_enzyme", "Polymerase in the same Phusion Mix",
                               MaterialKind.CATALYST, inferred=True)
        components = g.product(f"{p}_pcr_mix_components", "Other Phusion Mix components",
                               MaterialKind.MOLECULAR, inferred=True)
        inventory = f"{p}_pcr_mix_inventory"
        g.react(inventory, "INFERRED — identify the reference Phusion Mix contributions",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (polymerase, components),
                changes_molecule=False, source=pcr_source)
        g.declare_reviewed_scope((mix.id, inventory), pcr_source)
        raw = g.product(f"{p}_raw_library", f"{branch.label}: strand-specific library before DSN",
                        MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True)
        g.react(f"{p}_libprep_step", "INFERRED v1.5 amplification — copy and amplify the cDNA",
                StepKind.PCR, ((copied, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                               (rtprimer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                               (components, InputRole.STRUCTURAL)),
                (raw,), geometry=PCRGeometry.unavailable(
                    copied.state, reason="Reverse transcription yields a first-strand cDNA. "
                    "The opposed v1.5 primer contacts are a reference for the duplex after the first copy."))
        g.annotate(DetailView(f"{p}_libprep_step", "INFERRED — v1.5 primer contacts after the first copy",
                              PCR.statement, state=PCR.rows()))
        reviewed.extend((forward.id, polymerase.id))
        dsn = g.input(f"{p}_dsn", "Illumina DSN normalization: 100 ng library denatured 95 °C, "
                      "re-annealed 5 h 68 °C, 2 µL DSN enzyme (1 U/µL)", MaterialKind.CATALYST)
        library = g.product(f"{p}_library", f"{branch.label}: DSN-normalized PIP-seq library",
                            MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True)
        g.react(f"{p}_dsn_step", "Deplete rapidly re-annealing abundant duplexes with DSN",
                StepKind.DIGESTION, ((raw, InputRole.TEMPLATE), (dsn, InputRole.CATALYST)),
                (library,))
        g.sequence(library, SequencingPlan(library=library.state,
            limitation="Run-specific trimming and adapter assignments remain open for the defining study.",
            acquired_roles=("Read 1",), read_lengths={"Read 1": READ_LENGTH},
            read_uses={"Read 1": "include"}))
        reviewed.extend((f"{p}_raw_library", f"{p}_libprep_step", f"{p}_dsn",
                         f"{p}_library", f"{p}_dsn_step"))
    g.annotate(SourceDiscrepancy(
        "bound_ss_library", "Raw reads per library: Results range vs Additional file 1",
        (SourceClaim("Results, PIP-seq overview paragraph (PMC4053792 JATS line 71)",
                     "approximately 31 to 60 million raw reads per library (Additional file 1)"),
         SourceClaim("Additional file 1 (S1.xlsx, Supplemental Table 1, raw reads column)",
                     "per-library raw reads from 24,604,010 (UV dsRNase footprint replicate 2) "
                     "to 103,702,805 (formaldehyde dsRNase footprint replicate 2)")),
        "The page gives no per-library read depth; only the 50-bp single-read format is modelled.",
        "Both are in the published article and its own supplement.",
        "It is unclear whether the Results range refers to a subset of the libraries."))
    g.declare_reviewed_scope(reviewed, source)
    return g.require_publishable()
